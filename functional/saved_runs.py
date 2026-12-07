"""Load portable functional typing results without using local inputs or caches."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import zipfile
import zlib
from dataclasses import fields
from typing import TYPE_CHECKING, cast

from functional.calls import (
    SUCCESSFUL_CALL_STATES,
    FunctionalTypingResult,
    LocusFunctionalSummary,
    NormalizedAlleleCall,
    SampleTypingStatus,
)
from scheme.bundle_io import UNAVAILABLE_TSV_VALUE

if TYPE_CHECKING:
    from collections.abc import Iterator

    from functional.calls import FunctionalCallState, SampleTypingState

__all__ = ["load_functional_run_bundle"]

_MAX_ZIP_BYTES = 64 * 1024**2
_MAX_INFLATED_BYTES = 128 * 1024**2
_MAX_MANIFEST_BYTES = 1024**2
_MAX_STATUS_CALL_CHECKS = 100_000_000
_REQUIRED_MEMBERS = frozenset(
    {
        "dataset.json",
        "scheme.json",
        "run_provenance.json",
        "normalized_calls.tsv",
        "genome_summary.tsv",
        "locus_summary.tsv",
        "lineage_locus_summary.tsv",
        "excluded_loci.tsv",
        "summary.json",
    }
)
_SUMMARY_ONLY_MEMBERS = {
    "genome_summary.tsv",
    "lineage_locus_summary.tsv",
    "summary.json",
}


def _object(value: object, label: str) -> dict[str, object]:
    if not isinstance(value, dict):
        raise TypeError(f"{label} must be a JSON object")
    return value


def _unique_object(items: list[tuple[str, object]]) -> dict[str, object]:
    result = dict(items)
    if len(result) != len(items):
        raise ValueError("duplicate key in JSON object")
    return result


def _json_object(data: bytes, member: str) -> dict[str, object]:
    try:
        return _object(
            json.loads(data.decode("utf-8"), object_pairs_hook=_unique_object), member
        )
    except (ValueError, TypeError, RecursionError) as error:
        raise ValueError(f"invalid {member}: {error}") from error


def _text(value: object, label: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{label} must be a non-empty string")
    return value


def _objects(value: object, label: str) -> Iterator[dict[str, object]]:
    if not isinstance(value, list):
        raise TypeError(f"{label} must be a JSON array")
    yield from (_object(item, label) for item in value)


def _read_member(archive: zipfile.ZipFile, member: zipfile.ZipInfo) -> bytes:
    with archive.open(member) as stream:
        data = stream.read(member.file_size + 1)
    if len(data) != member.file_size:
        raise ValueError(f"incorrect uncompressed size for {member.orig_filename}")
    return data


def _read_verified_members(
    bundle_bytes: bytes,
) -> tuple[dict[str, object], dict[str, bytes]]:
    if len(bundle_bytes) > _MAX_ZIP_BYTES:
        raise ValueError("ZIP exceeds the input size limit")
    with zipfile.ZipFile(io.BytesIO(bundle_bytes)) as archive:
        members = archive.infolist()
        by_name = {member.orig_filename: member for member in members}
        if len(by_name) != len(members):
            raise ValueError("duplicate ZIP member name")
        if "manifest.json" not in by_name:
            raise ValueError("missing manifest.json")
        if sum(member.file_size for member in members) > _MAX_INFLATED_BYTES:
            raise ValueError("ZIP exceeds the uncompressed size limit")
        if by_name["manifest.json"].file_size > _MAX_MANIFEST_BYTES:
            raise ValueError("manifest.json exceeds the size limit")
        if any(
            member.compress_type not in (zipfile.ZIP_STORED, zipfile.ZIP_DEFLATED)
            for member in members
        ):
            raise ValueError("unsupported ZIP compression method")

        manifest = _json_object(
            _read_member(archive, by_name["manifest.json"]), "manifest.json"
        )
        version = manifest.get("bundle_version")
        if type(version) is not int or version != 1:
            raise ValueError(f"unsupported functional bundle version: {version!r}")
        digests = _object(manifest.get("members"), "manifest members")
        if not _REQUIRED_MEMBERS <= digests.keys():
            missing = ", ".join(sorted(_REQUIRED_MEMBERS - digests.keys()))
            raise ValueError(f"missing required manifest members: {missing}")
        if by_name.keys() - {"manifest.json"} != digests.keys():
            raise ValueError("ZIP members do not match manifest members")

        artifacts = {}
        for name, digest in digests.items():
            data = _read_member(archive, by_name[name])
            if hashlib.sha256(data).hexdigest() != digest:
                raise ValueError(f"SHA-256 digest mismatch for {name}")
            if name in _REQUIRED_MEMBERS - _SUMMARY_ONLY_MEMBERS:
                artifacts[name] = data
        return manifest, artifacts


def _rows(
    data: bytes, member: str, columns: tuple[str, ...]
) -> Iterator[dict[str, str]]:
    try:
        reader = csv.reader(
            io.StringIO(data.decode("utf-8"), newline=""),
            dialect="excel-tab",
            strict=True,
        )
        header = next(reader, [])
        if len(header) != len(columns) or set(header) != set(columns):
            raise ValueError("unexpected TSV columns")
        for values in reader:
            if len(values) != len(header):
                raise ValueError(f"invalid TSV row ending at line {reader.line_num}")
            yield dict(zip(header, values, strict=True))
    except (ValueError, csv.Error) as error:
        raise ValueError(f"invalid {member}: {error}") from error


def _available(value: str) -> str | None:
    return None if value == UNAVAILABLE_TSV_VALUE else value


def _canonical_parameters(run: dict[str, object], label: str) -> str:
    return json.dumps(
        _object(run.get(label), label), sort_keys=True, separators=(",", ":")
    )


def _restore_result(
    manifest: dict[str, object], artifacts: dict[str, bytes]
) -> FunctionalTypingResult:
    dataset = _json_object(artifacts["dataset.json"], "dataset.json")
    scheme = _json_object(artifacts["scheme.json"], "scheme.json")
    run = _json_object(artifacts["run_provenance.json"], "run_provenance.json")
    tool = _object(run.get("tool"), "run tool")
    identity = {}
    for kind, provenance in (("dataset", dataset), ("scheme", scheme)):
        for key in (f"{kind}_id", f"{kind}_content_sha256"):
            value = _text(manifest.get(key), key)
            if value != provenance.get(
                "content_sha256" if key.endswith("sha256") else key
            ):
                raise ValueError(f"manifest {key} does not match {kind}.json")
            identity[key] = value
    identity.update(
        tool_id=_text(tool.get("id"), "tool id"),
        tool_version=_text(tool.get("version"), "tool version"),
        method_identifier=_text(tool.get("method_identifier"), "method identifier"),
    )

    assemblies = {}
    for sample in _objects(dataset.get("samples"), "dataset samples"):
        sample_id = _text(sample.get("sample_id"), "dataset sample ID")
        if sample_id in assemblies:
            raise ValueError(f"duplicate dataset sample: {sample_id}")
        assemblies[sample_id] = _text(sample.get("assembly_sha256"), "assembly SHA-256")
    statuses = tuple(
        SampleTypingStatus(
            sample_id=_text(status.get("sample_id"), "status sample ID"),
            state=cast("SampleTypingState", _text(status.get("state"), "sample state")),
            cache_status=_text(status.get("cache_status"), "sample cache status"),
            message="",  # v1 does not export the original status message.
        )
        for status in _objects(run.get("sample_statuses"), "sample statuses")
    )
    if {status.sample_id for status in statuses} != assemblies.keys():
        raise ValueError("dataset samples and run sample statuses do not match")

    locus_ids = tuple(
        _text(row["locus_id"], "source locus ID")
        for row in _rows(
            artifacts["locus_summary.tsv"],
            "locus_summary.tsv",
            tuple(field.name for field in fields(LocusFunctionalSummary)),
        )
    )
    excluded = []
    for row in _rows(
        artifacts["excluded_loci.tsv"],
        "excluded_loci.tsv",
        ("locus_id", "state", "reason"),
    ):
        if row["state"] != "excluded":
            raise ValueError("invalid state in excluded_loci.tsv")
        excluded.append(_text(row["locus_id"], "excluded locus ID"))

    expected_calls = len(statuses) * len(locus_ids)
    # The result validator scans all calls for each sample.
    if len(statuses) * expected_calls > _MAX_STATUS_CALL_CHECKS:
        raise ValueError("sample-by-locus matrix exceeds the validation work limit")
    calls = []
    for row in _rows(
        artifacts["normalized_calls.tsv"],
        "normalized_calls.tsv",
        tuple(field.name for field in fields(NormalizedAlleleCall)),
    ):
        if len(calls) >= expected_calls:
            raise ValueError("normalized calls exceed the sample-by-locus matrix size")
        if assemblies.get(row["sample_id"]) != row["assembly_sha256"]:
            raise ValueError(
                "call sample or assembly SHA-256 does not match dataset.json"
            )
        if any(row[key] != value for key, value in identity.items()):
            raise ValueError(
                "call provenance does not match manifest and run provenance"
            )
        state = cast("FunctionalCallState", row["state"])
        calls.append(
            NormalizedAlleleCall(
                **identity,
                sample_id=row["sample_id"],
                assembly_sha256=row["assembly_sha256"],
                locus_id=row["locus_id"],
                state=state,
                raw_value=_available(row["raw_value"]),
                raw_classification=_available(row["raw_classification"]),
                allele_id=row["allele_id"]
                if state in SUCCESSFUL_CALL_STATES
                else _available(row["allele_id"]),
                allele_sequence_sha256=_available(row["allele_sequence_sha256"]),
                coordinate_evidence=_available(row["coordinate_evidence"]),
            )
        )
    if len(calls) != expected_calls:
        raise ValueError("normalized calls must form a complete sample-by-locus matrix")

    warnings = run.get("warnings")
    if not isinstance(warnings, list) or not all(
        isinstance(item, str) for item in warnings
    ):
        raise ValueError("run warnings must be an array of strings")
    native_input = run.get("native_input_sha256")
    prepared_scheme = run.get("prepared_scheme_identity")
    return FunctionalTypingResult(
        **identity,
        scientific_parameters_json=_canonical_parameters(run, "scientific_parameters"),
        operational_parameters_json=_canonical_parameters(
            run, "operational_parameters"
        ),
        calls=tuple(calls),
        sample_statuses=statuses,
        source_locus_ids=locus_ids,
        excluded_locus_ids=tuple(excluded),
        warnings=tuple(warnings),
        native_input_sha256=None
        if native_input is None
        else _text(native_input, "native input SHA-256"),
        prepared_scheme_identity=None
        if prepared_scheme is None
        else _text(prepared_scheme, "prepared scheme identity"),
    )


def load_functional_run_bundle(bundle_bytes: bytes) -> FunctionalTypingResult:
    """Restore a v1 result from an in-memory ZIP or raise ``ValueError``.

    Checksums establish internal consistency, not authenticity. Status messages
    are not exported, and TSV ``unavailable`` is ambiguous in nullable text
    fields: it is restored as ``None`` unless the call requires an allele ID.
    """
    try:
        manifest, artifacts = _read_verified_members(bundle_bytes)
        return _restore_result(manifest, artifacts)
    except (
        ValueError,
        TypeError,
        zipfile.BadZipFile,
        RuntimeError,
        EOFError,
        zlib.error,
    ) as error:
        raise ValueError(f"invalid functional run bundle: {error}") from error
