"""Package retained functional artifacts and restore saved typing runs in memory."""

from __future__ import annotations

import hashlib
import io
import json
import re
import stat
import zipfile
import zlib
from collections.abc import Mapping
from dataclasses import dataclass
from typing import TYPE_CHECKING

from functional.saved_runs import load_functional_run_bundle
from scheme.bundle_io import json_bytes

if TYPE_CHECKING:
    from functional.calls import FunctionalTypingResult

__all__ = [
    "FunctionalAnalysisBundle",
    "create_functional_analysis_bundle",
    "load_functional_analysis_bundle",
    "load_functional_analysis_runs",
]

_KIND = "functional-analysis"
_VERSION = 1
_MAX_ZIP_BYTES = 128 * 1024**2
_MAX_INFLATED_BYTES = 256 * 1024**2
_MAX_METADATA_BYTES = 1024**2
_MAX_MEMBERS = 512
_MAX_DIRECTORY_BYTES = 2 * 1024**2
_MAX_NESTED_INFLATED_BYTES = 256 * 1024**2
_ARTIFACT_GROUPS = ("runs", "comparisons", "validations")
_ARTIFACT_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,127}")
_RESERVED_NAME = re.compile(r"CON|PRN|AUX|NUL|COM[0-9]|LPT[0-9]", re.IGNORECASE)


@dataclass(frozen=True, slots=True)
class FunctionalAnalysisBundle:
    """Restored typing results and original artifact bytes for re-export."""

    runs: Mapping[str, FunctionalTypingResult]
    run_bundles: Mapping[str, bytes]
    comparisons: Mapping[str, bytes]
    validations: Mapping[str, bytes]
    stages: Mapping[str, object]


def _artifact_name(name: str) -> str:
    if (
        not isinstance(name, str)
        or not _ARTIFACT_NAME.fullmatch(name)
        or name.endswith(".")
        or _RESERVED_NAME.fullmatch(name.split(".", 1)[0])
    ):
        raise ValueError(f"invalid artifact name: {name!r}")
    return name


def _unique_object(items: list[tuple[str, object]]) -> dict[str, object]:
    result = dict(items)
    if len(result) != len(items):
        raise ValueError("duplicate key in JSON object")
    return result


def _reject_constant(value: str) -> None:
    raise ValueError(f"invalid JSON constant: {value}")


def _json_object(data: bytes, name: str) -> dict[str, object]:
    value = json.loads(
        data.decode("utf-8"),
        object_pairs_hook=_unique_object,
        parse_constant=_reject_constant,
    )
    if not isinstance(value, dict):
        raise TypeError(f"{name} must be a JSON object")
    return value


def _digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _stage_bytes(stages: Mapping[str, object]) -> bytes:
    return (
        json.dumps(
            dict(stages), indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False
        )
        + "\n"
    ).encode("utf-8")


def _open_bounded_zip(data: bytes) -> zipfile.ZipFile:
    buffer = io.BytesIO(data)
    # Use the same end record as ZipFile, before it allocates an object per entry.
    end = zipfile._EndRecData(buffer)
    if end is None:
        raise ValueError("missing ZIP central directory")
    if end[zipfile._ECD_SIZE] > _MAX_DIRECTORY_BYTES:
        raise ValueError("ZIP central directory exceeds the size limit")
    return zipfile.ZipFile(buffer)


def create_functional_analysis_bundle(
    *,
    run_bundles: Mapping[str, bytes],
    comparisons: Mapping[str, bytes],
    validations: Mapping[str, bytes],
    stages: Mapping[str, object],
) -> bytes:
    """Serialize existing artifacts and stage metadata without restoring or running them.

    Run keys are IDs (stored as ``runs/<id>.zip``). Comparison and validation
    keys are filenames, including any extension. Keys must be portable ASCII
    names, unique ignoring case within their group. Stages must be JSON data.
    """
    artifacts = {"stages.json": _stage_bytes(stages)}
    for group, values in zip(
        _ARTIFACT_GROUPS, (run_bundles, comparisons, validations), strict=True
    ):
        names = set()
        for name, payload in values.items():
            _artifact_name(name)
            if name.lower() in names:
                raise ValueError(f"duplicate artifact name in {group}: {name!r}")
            names.add(name.lower())
            if not isinstance(payload, bytes):
                raise TypeError(f"artifact {name!r} must be bytes")
            suffix = ".zip" if group == "runs" else ""
            artifacts[f"{group}/{name}{suffix}"] = payload

    if len(artifacts) + 1 > _MAX_MEMBERS:
        raise ValueError("ZIP exceeds the member count limit")
    if len(artifacts["stages.json"]) > _MAX_METADATA_BYTES:
        raise ValueError("stages.json exceeds the size limit")
    manifest = json_bytes(
        {
            "bundle_kind": _KIND,
            "bundle_version": _VERSION,
            "members": {name: _digest(payload) for name, payload in artifacts.items()},
        }
    )
    if len(manifest) > _MAX_METADATA_BYTES:
        raise ValueError("manifest.json exceeds the size limit")
    if len(manifest) + sum(map(len, artifacts.values())) > _MAX_ZIP_BYTES:
        raise ValueError("ZIP exceeds the input size limit")

    output = io.BytesIO()
    # Nested ZIPs are already compressed; preserve them verbatim.
    with zipfile.ZipFile(output, "w") as archive:
        for name, payload in (("manifest.json", manifest), *sorted(artifacts.items())):
            archive.writestr(zipfile.ZipInfo(name), payload)
    if output.tell() > _MAX_ZIP_BYTES:
        raise ValueError("ZIP exceeds the input size limit")
    return output.getvalue()


def _read_member(archive: zipfile.ZipFile, member: zipfile.ZipInfo) -> bytes:
    with archive.open(member) as stream:
        payload = stream.read(member.file_size + 1)
    if len(payload) != member.file_size:
        raise ValueError(f"incorrect uncompressed size for {member.orig_filename}")
    return payload


def _read_analysis(data: bytes) -> dict[str, bytes] | None:
    """Verify outer members before interpreting nested data; None means legacy."""
    if len(data) > _MAX_ZIP_BYTES:
        raise ValueError("ZIP exceeds the input size limit")
    with _open_bounded_zip(data) as archive:
        members = archive.infolist()
        by_name = {member.orig_filename: member for member in members}
        if len(by_name) != len(members):
            raise ValueError("duplicate ZIP member name")
        if len(members) > _MAX_MEMBERS:
            raise ValueError("ZIP exceeds the member count limit")
        if sum(member.file_size for member in members) > _MAX_INFLATED_BYTES:
            raise ValueError("ZIP exceeds the uncompressed size limit")
        if any(
            member.compress_type not in (zipfile.ZIP_STORED, zipfile.ZIP_DEFLATED)
            for member in members
        ):
            raise ValueError("unsupported ZIP compression method")
        manifest_info = by_name.get("manifest.json")
        if manifest_info is None:
            raise ValueError("missing manifest.json")
        if manifest_info.file_size > _MAX_METADATA_BYTES:
            raise ValueError("manifest.json exceeds the size limit")
        manifest = _json_object(_read_member(archive, manifest_info), "manifest.json")
        if "bundle_kind" not in manifest:
            return None
        if manifest["bundle_kind"] != _KIND:
            raise ValueError("unsupported functional analysis bundle kind")
        version = manifest.get("bundle_version")
        if type(version) is not int or version != _VERSION:
            raise ValueError(
                f"unsupported functional analysis bundle version: {version!r}"
            )
        digests = manifest.get("members")
        if (
            not isinstance(digests, dict)
            or by_name.keys() - {"manifest.json"} != digests.keys()
        ):
            raise ValueError("ZIP members do not match manifest members")
        if "stages.json" not in digests:
            raise ValueError("missing stages.json")
        if by_name["stages.json"].file_size > _MAX_METADATA_BYTES:
            raise ValueError("stages.json exceeds the size limit")

        names = set()
        for path, member in by_name.items():
            if member.compress_type != zipfile.ZIP_STORED:
                raise ValueError(f"analysis ZIP member must be stored: {path!r}")
            if member.compress_size != member.file_size:
                raise ValueError(f"incorrect stored member size: {path!r}")
            if stat.S_IFMT(member.external_attr >> 16) not in (0, stat.S_IFREG):
                raise ValueError(f"ZIP member is not a regular file: {path!r}")
            if path in {"manifest.json", "stages.json"}:
                continue
            group, _, name = path.partition("/")
            if group not in _ARTIFACT_GROUPS or (
                group == "runs" and not name.endswith(".zip")
            ):
                raise ValueError(f"invalid artifact path: {path!r}")
            _artifact_name(name.removesuffix(".zip") if group == "runs" else name)
            if path.lower() in names:
                raise ValueError(f"duplicate artifact path: {path!r}")
            names.add(path.lower())

        artifacts = {}
        for name, digest in digests.items():
            payload = _read_member(archive, by_name[name])
            if _digest(payload) != digest:
                raise ValueError(f"SHA-256 digest mismatch for {name}")
            artifacts[name] = payload
        return artifacts


def _load_runs(run_bundles: Mapping[str, bytes]) -> dict[str, FunctionalTypingResult]:
    # Individual legacy limits do not bound total inflation across multiple runs.
    total = 0
    for payload in run_bundles.values():
        with _open_bounded_zip(payload) as archive:
            total += sum(member.file_size for member in archive.infolist())
        if total > _MAX_NESTED_INFLATED_BYTES:
            raise ValueError(
                "nested run ZIPs exceed the combined uncompressed size limit"
            )
    return {
        name: load_functional_run_bundle(payload)
        for name, payload in run_bundles.items()
    }


def load_functional_analysis_bundle(data: bytes) -> FunctionalAnalysisBundle:
    """Restore a full analysis or a legacy v1 run ZIP without extracting files.

    A legacy ZIP has one run keyed by ``run-<ZIP SHA-256>`` and no outer stage,
    comparison, or validation metadata. Checksums check integrity, not origin.
    Malformed or oversized inputs raise ``ValueError``.
    """
    try:
        artifacts = _read_analysis(data)
        if artifacts is None:
            result = load_functional_run_bundle(data)
            run_id = f"run-{_digest(data)}"
            return FunctionalAnalysisBundle(
                {run_id: result}, {run_id: data}, {}, {}, {}
            )

        stages = _json_object(artifacts.pop("stages.json"), "stages.json")
        if len(_stage_bytes(stages)) > _MAX_METADATA_BYTES:
            raise ValueError("re-encoded stages.json exceeds the size limit")
        groups: dict[str, dict[str, bytes]] = {group: {} for group in _ARTIFACT_GROUPS}
        for path, payload in artifacts.items():
            group, name = path.split("/", 1)
            groups[group][name.removesuffix(".zip") if group == "runs" else name] = (
                payload
            )
        run_bundles = groups["runs"]
        return FunctionalAnalysisBundle(
            runs=_load_runs(run_bundles),
            run_bundles=run_bundles,
            comparisons=groups["comparisons"],
            validations=groups["validations"],
            stages=stages,
        )
    except (
        ValueError,
        TypeError,
        zipfile.BadZipFile,
        RuntimeError,
        EOFError,
        OSError,
        zlib.error,
    ) as error:
        raise ValueError(f"invalid functional analysis bundle: {error}") from error


def load_functional_analysis_runs(data: bytes) -> dict[str, FunctionalTypingResult]:
    """Return the normalized typing runs in a full analysis or legacy v1 ZIP."""
    return dict(load_functional_analysis_bundle(data).runs)
