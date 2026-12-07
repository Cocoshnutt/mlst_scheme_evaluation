"""Persistent content identities and result caches for functional evaluation.

This module extends the repository's existing cache principles without
defining any typing-tool result schema.  It provides:

* an atomic, versioned file-checksum index used to avoid rehashing unchanged
  assemblies and scheme FASTA files;
* content-based scheme fingerprints;
* complete functional-operation identities containing dataset, scheme, tool,
  method, cache-version, and scientific-parameter provenance; and
* a small JSON envelope plus a typed orchestration helper for cache hits,
  misses, forced recomputation, and invalid-cache recovery.

Each future typing or analysis module remains responsible for its scientific
payload schema and serialization, matching the intrinsic analysis boundary.
"""

import hashlib
import json
import re
import shutil
from collections.abc import Callable, Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

from scheme.cache_io import write_json_atomically
from scheme.fasta import find_locus_fasta_paths

DEFAULT_FUNCTIONAL_CACHE_ROOT_DIRECTORY = Path(".cache/functional")
FILE_CHECKSUM_CACHE_FILENAME = "file-checksums.json"
FILE_CHECKSUM_CACHE_VERSION = 1
SCHEME_CONTENT_FINGERPRINT_VERSION = 1
FUNCTIONAL_RESULT_CACHE_ENVELOPE_VERSION = 1

type FileChecksumStatus = Literal["hit", "miss", "forced_recompute"]
type ChecksumCacheLoadStatus = Literal["not_loaded", "missing", "loaded", "invalid"]
type FunctionalInputScope = Literal["assembly", "dataset"]
type FunctionalCacheLookupStatus = Literal[
    "hit", "miss", "forced_recompute", "invalid"
]
type OperationCacheStatus = Literal[
    "hit", "miss", "forced_recompute", "invalid_recompute"
]

_SAFE_NAMESPACE_PATTERN = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
_OPERATIONAL_PARAMETER_NAMES = frozenset(
    {
        "maximum_threads",
        "maximum_workers",
        "thread_count",
        "threads",
        "worker_count",
        "workers",
    }
)

__all__ = [
    "DEFAULT_FUNCTIONAL_CACHE_ROOT_DIRECTORY",
    "FILE_CHECKSUM_CACHE_FILENAME",
    "FILE_CHECKSUM_CACHE_VERSION",
    "FUNCTIONAL_RESULT_CACHE_ENVELOPE_VERSION",
    "SCHEME_CONTENT_FINGERPRINT_VERSION",
    "CacheStoreResult",
    "CachedOperationResult",
    "FileChecksumCache",
    "FileChecksumResult",
    "FunctionalCacheLookup",
    "FunctionalOperationIdentity",
    "FunctionalResultCache",
    "SchemeContentFingerprint",
    "calculate_file_sha256",
    "clear_functional_cache",
    "create_scheme_content_fingerprint",
    "run_cached_operation",
]


@dataclass(frozen=True)
class _FileSignature:
    """Filesystem evidence used only to reuse an already calculated digest."""

    size: int
    modification_time_ns: int
    change_time_ns: int
    device: int
    inode: int


@dataclass(frozen=True)
class _FileChecksumEntry:
    """One path-local digest accelerator entry."""

    signature: _FileSignature
    sha256: str


@dataclass(frozen=True)
class FileChecksumResult:
    """A strong content checksum and whether hashing work was reused."""

    file_path: Path
    sha256: str
    status: FileChecksumStatus

    @property
    def reused_from_cache(self) -> bool:
        """Return whether the stored bytes were not read again."""
        return self.status == "hit"


@dataclass(frozen=True)
class SchemeContentFingerprint:
    """Content identity and checksum-cache feedback for one scheme input."""

    scheme_path: Path
    content_sha256: str
    file_count: int
    checksum_cache_hit_count: int
    checksum_cache_miss_count: int
    checksum_forced_recompute_count: int
    checksum_cache_write_error: str | None


@dataclass(frozen=True)
class FunctionalCacheLookup:
    """One low-level functional result-cache lookup."""

    status: FunctionalCacheLookupStatus
    cache_file_path: Path
    payload: object | None
    message: str


@dataclass(frozen=True)
class CacheStoreResult:
    """Outcome of a non-fatal atomic cache persistence attempt."""

    cache_file_path: Path
    persisted: bool
    error_message: str | None


@dataclass(frozen=True)
class CachedOperationResult[ResultType]:
    """Calculated or restored typed result with cache feedback."""

    result: ResultType
    cache_status: OperationCacheStatus
    cache_key: str
    cache_file_path: Path
    persisted: bool
    message: str

    @property
    def reused_from_cache(self) -> bool:
        """Return whether the scientific operation was skipped."""
        return self.cache_status == "hit"


def _is_sha256(value: str) -> bool:
    """Return whether text is one lowercase hexadecimal SHA-256 digest."""
    return len(value) == 64 and all(character in "0123456789abcdef" for character in value)


def calculate_file_sha256(file_path: str | Path) -> str:
    """Hash stored file bytes without loading the complete file into memory."""
    resolved_file_path = Path(file_path).expanduser().resolve()
    digest = hashlib.sha256()
    with resolved_file_path.open("rb") as input_file:
        for chunk in iter(lambda: input_file.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def clear_functional_cache(
    cache_root_directory_path: str | Path = (
        DEFAULT_FUNCTIONAL_CACHE_ROOT_DIRECTORY
    ),
) -> None:
    """Remove only the functional-evaluation cache tree.

    The intrinsic scheme cache has a separate root and clearing function.  A
    caller must pass the functional root explicitly when the current working
    directory is not the repository root.

    Args:
        cache_root_directory_path: Functional cache directory to remove.  The
            default is ``.cache/functional`` relative to the current working
            directory.

    Raises:
        ValueError: If the resolved path is a filesystem root or the current
            working directory.
    """
    resolved_cache_root_directory_path = Path(
        cache_root_directory_path
    ).expanduser().resolve()
    filesystem_root_directory_path = Path(
        resolved_cache_root_directory_path.anchor
    )
    current_working_directory_path = Path.cwd().resolve()

    if resolved_cache_root_directory_path in (
        filesystem_root_directory_path,
        current_working_directory_path,
    ):
        raise ValueError(
            "Refusing to clear unsafe functional cache path: "
            f"{resolved_cache_root_directory_path}"
        )

    shutil.rmtree(resolved_cache_root_directory_path, ignore_errors=True)


def _create_file_signature(file_path: Path) -> _FileSignature:
    """Return conservative stat evidence for path-local digest reuse."""
    file_status = file_path.stat()
    return _FileSignature(
        size=file_status.st_size,
        modification_time_ns=file_status.st_mtime_ns,
        change_time_ns=file_status.st_ctime_ns,
        device=file_status.st_dev,
        inode=file_status.st_ino,
    )


class FileChecksumCache:
    """Persist strong file digests behind conservative source signatures.

    Paths are only lookup accelerators.  Scientific identities use the
    returned SHA-256 values and therefore remain independent of location.
    Entries include size, modification time, change time, device, and inode so
    ordinary content changes invalidate reuse even if a modification time is
    restored manually.
    """

    def __init__(
        self,
        cache_file_path: str | Path = (
            DEFAULT_FUNCTIONAL_CACHE_ROOT_DIRECTORY / FILE_CHECKSUM_CACHE_FILENAME
        ),
    ) -> None:
        self.cache_file_path = Path(cache_file_path).expanduser().resolve()
        self._entries: dict[str, _FileChecksumEntry] = {}
        self._loaded = False
        self._dirty = False
        self.load_status: ChecksumCacheLoadStatus = "not_loaded"
        self.load_error_message: str | None = None
        self.last_write_error: str | None = None

    def _load(self) -> None:
        """Load compatible entries once, treating malformed caches as empty."""
        if self._loaded:
            return
        self._loaded = True
        if not self.cache_file_path.is_file():
            self.load_status = "missing"
            return
        try:
            cache_data = json.loads(
                self.cache_file_path.read_text(encoding="utf-8")
            )
            if int(cache_data["cache_version"]) != FILE_CHECKSUM_CACHE_VERSION:
                raise ValueError("unsupported file-checksum cache version")
            raw_entries = cache_data["entries"]
            if not isinstance(raw_entries, dict):
                raise TypeError("file-checksum entries must be an object")
            loaded_entries: dict[str, _FileChecksumEntry] = {}
            for path_text, raw_entry in raw_entries.items():
                if not isinstance(path_text, str) or not isinstance(raw_entry, dict):
                    raise TypeError("invalid file-checksum entry")
                sha256 = str(raw_entry["sha256"])
                if not _is_sha256(sha256):
                    raise ValueError("invalid cached SHA-256 digest")
                loaded_entries[path_text] = _FileChecksumEntry(
                    signature=_FileSignature(
                        size=int(raw_entry["size"]),
                        modification_time_ns=int(raw_entry["modification_time_ns"]),
                        change_time_ns=int(raw_entry["change_time_ns"]),
                        device=int(raw_entry["device"]),
                        inode=int(raw_entry["inode"]),
                    ),
                    sha256=sha256,
                )
            self._entries = loaded_entries
            self.load_status = "loaded"
        except (OSError, KeyError, TypeError, ValueError, json.JSONDecodeError) as error:
            self._entries = {}
            self.load_status = "invalid"
            self.load_error_message = str(error)

    def get_checksum(
        self,
        file_path: str | Path,
        *,
        force_recompute: bool = False,
    ) -> FileChecksumResult:
        """Return a reusable digest or hash changed bytes and stage an update."""
        self._load()
        resolved_file_path = Path(file_path).expanduser().resolve()
        if not resolved_file_path.is_file():
            raise FileNotFoundError(f"File does not exist: {resolved_file_path}")
        path_key = resolved_file_path.as_posix()
        source_signature = _create_file_signature(resolved_file_path)
        cached_entry = self._entries.get(path_key)
        if (
            not force_recompute
            and cached_entry is not None
            and cached_entry.signature == source_signature
        ):
            return FileChecksumResult(
                file_path=resolved_file_path,
                sha256=cached_entry.sha256,
                status="hit",
            )

        content_sha256 = calculate_file_sha256(resolved_file_path)
        final_signature = _create_file_signature(resolved_file_path)
        if final_signature != source_signature:
            content_sha256 = calculate_file_sha256(resolved_file_path)
            source_signature = _create_file_signature(resolved_file_path)
            if source_signature != final_signature:
                raise OSError(
                    f"File changed repeatedly while hashing: {resolved_file_path}"
                )
        else:
            source_signature = final_signature

        self._entries[path_key] = _FileChecksumEntry(
            signature=source_signature,
            sha256=content_sha256,
        )
        self._dirty = True
        return FileChecksumResult(
            file_path=resolved_file_path,
            sha256=content_sha256,
            status="forced_recompute" if force_recompute else "miss",
        )

    def checkpoint(self) -> bool:
        """Atomically persist staged entries; return false without blocking work."""
        self._load()
        self.last_write_error = None
        if not self._dirty:
            return True
        cache_data = {
            "cache_version": FILE_CHECKSUM_CACHE_VERSION,
            "entries": {
                path_text: {
                    "size": entry.signature.size,
                    "modification_time_ns": entry.signature.modification_time_ns,
                    "change_time_ns": entry.signature.change_time_ns,
                    "device": entry.signature.device,
                    "inode": entry.signature.inode,
                    "sha256": entry.sha256,
                }
                for path_text, entry in sorted(self._entries.items())
            },
        }
        try:
            self.cache_file_path.parent.mkdir(parents=True, exist_ok=True)
            write_json_atomically(self.cache_file_path, cache_data)
        except (OSError, TypeError, ValueError) as error:
            self.last_write_error = str(error)
            return False
        self._dirty = False
        return True

    def invalidate(self, file_path: str | Path) -> bool:
        """Remove and persist one exact path-local accelerator entry."""
        self._load()
        path_key = Path(file_path).expanduser().resolve().as_posix()
        if path_key not in self._entries:
            return False
        del self._entries[path_key]
        self._dirty = True
        return self.checkpoint()

    def clear(self) -> bool:
        """Remove only this checksum index and reset in-memory entries."""
        self._entries = {}
        self._loaded = True
        self._dirty = False
        self.load_status = "missing"
        self.load_error_message = None
        self.last_write_error = None
        try:
            existed = self.cache_file_path.exists()
            self.cache_file_path.unlink(missing_ok=True)
        except OSError as error:
            self.last_write_error = str(error)
            return False
        return existed


def _checkpoint_error(checksum_cache: FileChecksumCache | None) -> str | None:
    """Persist staged checksums and return any non-fatal write error."""
    if checksum_cache is None or checksum_cache.checkpoint():
        return None
    return checksum_cache.last_write_error or "unknown checksum-cache write error"


def create_scheme_content_fingerprint(
    scheme_path: str | Path,
    *,
    checksum_cache: FileChecksumCache | None = None,
    force_recompute: bool = False,
) -> SchemeContentFingerprint:
    """Hash an archive or the relative FASTA-to-content mapping in a directory.

    Analysis-cache files and extraction markers in a scheme directory are
    deliberately excluded.  Relative FASTA paths remain part of identity
    because they define stable locus identifiers.
    """
    resolved_scheme_path = Path(scheme_path).expanduser().resolve()
    checksum_results: list[FileChecksumResult] = []
    fingerprint_files: list[dict[str, str]] = []
    if resolved_scheme_path.is_file():
        if checksum_cache is None:
            checksum_result = FileChecksumResult(
                file_path=resolved_scheme_path,
                sha256=calculate_file_sha256(resolved_scheme_path),
                status="forced_recompute" if force_recompute else "miss",
            )
        else:
            checksum_result = checksum_cache.get_checksum(
                resolved_scheme_path,
                force_recompute=force_recompute,
            )
        checksum_results.append(checksum_result)
        fingerprint_kind = "archive"
        fingerprint_files.append(
            {"relative_path": "<archive>", "sha256": checksum_result.sha256}
        )
    elif resolved_scheme_path.is_dir():
        scheme_fasta_paths = find_locus_fasta_paths(resolved_scheme_path)
        if not scheme_fasta_paths:
            raise ValueError(
                f"Scheme directory contains no recognized FASTA files: {resolved_scheme_path}"
            )
        fingerprint_kind = "directory"
        for fasta_path in scheme_fasta_paths:
            if checksum_cache is None:
                checksum_result = FileChecksumResult(
                    file_path=fasta_path,
                    sha256=calculate_file_sha256(fasta_path),
                    status="forced_recompute" if force_recompute else "miss",
                )
            else:
                checksum_result = checksum_cache.get_checksum(
                    fasta_path,
                    force_recompute=force_recompute,
                )
            checksum_results.append(checksum_result)
            fingerprint_files.append(
                {
                    "relative_path": fasta_path.relative_to(
                        resolved_scheme_path
                    ).as_posix(),
                    "sha256": checksum_result.sha256,
                }
            )
    else:
        raise FileNotFoundError(f"Scheme path does not exist: {resolved_scheme_path}")

    canonical_payload = json.dumps(
        {
            "fingerprint_version": SCHEME_CONTENT_FINGERPRINT_VERSION,
            "kind": fingerprint_kind,
            "files": fingerprint_files,
        },
        sort_keys=True,
        separators=(",", ":"),
    ).encode("utf-8")
    return SchemeContentFingerprint(
        scheme_path=resolved_scheme_path,
        content_sha256=hashlib.sha256(canonical_payload).hexdigest(),
        file_count=len(fingerprint_files),
        checksum_cache_hit_count=sum(
            result.status == "hit" for result in checksum_results
        ),
        checksum_cache_miss_count=sum(
            result.status == "miss" for result in checksum_results
        ),
        checksum_forced_recompute_count=sum(
            result.status == "forced_recompute" for result in checksum_results
        ),
        checksum_cache_write_error=_checkpoint_error(checksum_cache),
    )


@dataclass(frozen=True)
class FunctionalOperationIdentity:
    """Complete scientific identity for one cached functional operation."""

    operation_namespace: str
    operation_cache_version: int
    method_identifier: str
    input_scope: FunctionalInputScope
    input_content_sha256: str
    scheme_content_sha256: str
    tool_versions_json: str
    scientific_parameters_json: str

    def __post_init__(self) -> None:
        """Reject incomplete, unsafe, or operationally contaminated keys."""
        if _SAFE_NAMESPACE_PATTERN.fullmatch(self.operation_namespace) is None:
            raise ValueError(
                "operation_namespace must use letters, digits, dots, dashes, or underscores"
            )
        if self.operation_cache_version < 1:
            raise ValueError("operation_cache_version must be positive")
        if not self.method_identifier.strip():
            raise ValueError("method_identifier must not be empty")
        if self.input_scope not in {"assembly", "dataset"}:
            raise ValueError("input_scope must be 'assembly' or 'dataset'")
        for field_name, field_value in (
            ("input_content_sha256", self.input_content_sha256),
            ("scheme_content_sha256", self.scheme_content_sha256),
        ):
            if not _is_sha256(field_value):
                raise ValueError(f"{field_name} must be a lowercase SHA-256 digest")
        try:
            tool_versions = json.loads(self.tool_versions_json)
        except json.JSONDecodeError as error:
            raise ValueError("tool_versions_json must be valid JSON") from error
        if not isinstance(tool_versions, dict):
            raise TypeError("tool versions must be a JSON object")
        if not tool_versions or any(
            not isinstance(tool_name, str)
            or not tool_name.strip()
            or not isinstance(tool_version, str)
            or not tool_version.strip()
            for tool_name, tool_version in tool_versions.items()
        ):
            raise ValueError("tool versions require non-empty tool names and versions")
        canonical_tool_versions_json = json.dumps(
            tool_versions,
            sort_keys=True,
            separators=(",", ":"),
            allow_nan=False,
        )
        if canonical_tool_versions_json != self.tool_versions_json:
            raise ValueError("tool_versions_json must be canonical JSON")
        try:
            parameters = json.loads(self.scientific_parameters_json)
        except json.JSONDecodeError as error:
            raise ValueError("scientific_parameters_json must be valid JSON") from error
        if not isinstance(parameters, dict):
            raise TypeError("scientific parameters must be a JSON object")
        canonical_parameters_json = json.dumps(
            parameters,
            sort_keys=True,
            separators=(",", ":"),
            allow_nan=False,
        )
        if canonical_parameters_json != self.scientific_parameters_json:
            raise ValueError("scientific_parameters_json must be canonical JSON")
        operational_names = _OPERATIONAL_PARAMETER_NAMES.intersection(parameters)
        if operational_names:
            names = ", ".join(sorted(operational_names))
            raise ValueError(
                f"Operational scheduling parameters must not enter cache identity: {names}"
            )

    @classmethod
    def create(
        cls,
        *,
        operation_namespace: str,
        operation_cache_version: int,
        method_identifier: str,
        input_scope: FunctionalInputScope,
        input_content_sha256: str,
        scheme_content_sha256: str,
        tool_versions: Mapping[str, str],
        scientific_parameters: Mapping[str, object],
    ) -> FunctionalOperationIdentity:
        """Create an immutable identity from JSON-serializable parameters."""
        tool_versions_json = json.dumps(
            dict(tool_versions),
            sort_keys=True,
            separators=(",", ":"),
            allow_nan=False,
        )
        parameters_json = json.dumps(
            dict(scientific_parameters),
            sort_keys=True,
            separators=(",", ":"),
            allow_nan=False,
        )
        return cls(
            operation_namespace=operation_namespace,
            operation_cache_version=operation_cache_version,
            method_identifier=method_identifier,
            input_scope=input_scope,
            input_content_sha256=input_content_sha256,
            scheme_content_sha256=scheme_content_sha256,
            tool_versions_json=tool_versions_json,
            scientific_parameters_json=parameters_json,
        )

    def as_json_object(self) -> dict[str, object]:
        """Return the canonical identity object stored in cache envelopes."""
        return {
            "operation_namespace": self.operation_namespace,
            "operation_cache_version": self.operation_cache_version,
            "method_identifier": self.method_identifier,
            "input_scope": self.input_scope,
            "input_content_sha256": self.input_content_sha256,
            "scheme_content_sha256": self.scheme_content_sha256,
            "tool_versions": json.loads(self.tool_versions_json),
            "scientific_parameters": json.loads(self.scientific_parameters_json),
        }

    @property
    def cache_key(self) -> str:
        """Return a full SHA-256 over canonical scientific provenance."""
        identity_bytes = json.dumps(
            self.as_json_object(),
            sort_keys=True,
            separators=(",", ":"),
            allow_nan=False,
        ).encode("utf-8")
        return hashlib.sha256(identity_bytes).hexdigest()


class FunctionalResultCache:
    """Own atomic, identity-addressed JSON envelopes for functional results."""

    def __init__(
        self,
        cache_root_directory_path: str | Path = DEFAULT_FUNCTIONAL_CACHE_ROOT_DIRECTORY,
    ) -> None:
        self.cache_root_directory_path = (
            Path(cache_root_directory_path).expanduser().resolve()
        )

    def cache_file_path(self, identity: FunctionalOperationIdentity) -> Path:
        """Return the collision-resistant path for one exact identity."""
        return (
            self.cache_root_directory_path
            / "results"
            / identity.operation_namespace
            / f"{identity.cache_key}.json"
        )

    def load(
        self,
        identity: FunctionalOperationIdentity,
        *,
        force_recompute: bool = False,
    ) -> FunctionalCacheLookup:
        """Load an exact compatible payload or return an explicit miss reason."""
        cache_file_path = self.cache_file_path(identity)
        if force_recompute:
            return FunctionalCacheLookup(
                status="forced_recompute",
                cache_file_path=cache_file_path,
                payload=None,
                message="Forced recomputation requested; compatible cache was bypassed.",
            )
        if not cache_file_path.is_file():
            return FunctionalCacheLookup(
                status="miss",
                cache_file_path=cache_file_path,
                payload=None,
                message="No compatible cached result exists.",
            )
        try:
            envelope = json.loads(cache_file_path.read_text(encoding="utf-8"))
            if not isinstance(envelope, dict):
                raise TypeError("cache envelope must be an object")
            if (
                int(envelope["envelope_version"])
                != FUNCTIONAL_RESULT_CACHE_ENVELOPE_VERSION
            ):
                raise ValueError("unsupported functional cache envelope version")
            if str(envelope["cache_key"]) != identity.cache_key:
                raise ValueError("functional cache key does not match its filename")
            if envelope["identity"] != identity.as_json_object():
                raise ValueError("functional cache identity does not match the request")
            payload = envelope["payload"]
        except (OSError, KeyError, TypeError, ValueError, json.JSONDecodeError) as error:
            return FunctionalCacheLookup(
                status="invalid",
                cache_file_path=cache_file_path,
                payload=None,
                message=f"Cached result is unreadable or incompatible: {error}",
            )
        return FunctionalCacheLookup(
            status="hit",
            cache_file_path=cache_file_path,
            payload=payload,
            message="Compatible functional result reused from cache.",
        )

    def store(
        self,
        identity: FunctionalOperationIdentity,
        payload: object,
    ) -> CacheStoreResult:
        """Atomically persist one payload without making write failure fatal."""
        cache_file_path = self.cache_file_path(identity)
        envelope = {
            "envelope_version": FUNCTIONAL_RESULT_CACHE_ENVELOPE_VERSION,
            "cache_key": identity.cache_key,
            "identity": identity.as_json_object(),
            "payload": payload,
        }
        try:
            cache_file_path.parent.mkdir(parents=True, exist_ok=True)
            write_json_atomically(cache_file_path, envelope)
        except (OSError, TypeError, ValueError) as error:
            return CacheStoreResult(
                cache_file_path=cache_file_path,
                persisted=False,
                error_message=str(error),
            )
        return CacheStoreResult(
            cache_file_path=cache_file_path,
            persisted=True,
            error_message=None,
        )

    def invalidate(self, identity: FunctionalOperationIdentity) -> bool:
        """Delete one exact cached operation result if it exists."""
        cache_file_path = self.cache_file_path(identity)
        existed = cache_file_path.exists()
        cache_file_path.unlink(missing_ok=True)
        return existed

    def clear_namespace(self, operation_namespace: str) -> int:
        """Delete JSON results for one validated operation namespace only."""
        if _SAFE_NAMESPACE_PATTERN.fullmatch(operation_namespace) is None:
            raise ValueError("Unsafe functional cache namespace")
        namespace_directory_path = (
            self.cache_root_directory_path / "results" / operation_namespace
        )
        if not namespace_directory_path.is_dir():
            return 0
        removed_count = 0
        for cache_file_path in namespace_directory_path.glob("*.json"):
            if cache_file_path.is_file():
                cache_file_path.unlink()
                removed_count += 1
        try:
            namespace_directory_path.rmdir()
        except OSError:
            pass
        return removed_count


def run_cached_operation[ResultType](
    *,
    identity: FunctionalOperationIdentity,
    calculate_result: Callable[[], ResultType],
    serialize_result: Callable[[ResultType], object],
    deserialize_result: Callable[[object], ResultType],
    result_cache: FunctionalResultCache | None = None,
    force_recompute: bool = False,
) -> CachedOperationResult[ResultType]:
    """Reuse an exact result or calculate, serialize, and atomically persist it.

    Calculation exceptions propagate and no failed biological result is
    stored.  Cache-read, deserialization, or persistence failures are non-fatal
    and produce explicit feedback for notebook presentation.
    """
    cache = result_cache or FunctionalResultCache()
    lookup = cache.load(identity, force_recompute=force_recompute)
    if lookup.status == "hit":
        try:
            restored_result = deserialize_result(lookup.payload)
        except (KeyError, TypeError, ValueError) as error:
            lookup = FunctionalCacheLookup(
                status="invalid",
                cache_file_path=lookup.cache_file_path,
                payload=None,
                message=f"Cached payload failed operation validation: {error}",
            )
        else:
            return CachedOperationResult(
                result=restored_result,
                cache_status="hit",
                cache_key=identity.cache_key,
                cache_file_path=lookup.cache_file_path,
                persisted=True,
                message=lookup.message,
            )

    calculated_result = calculate_result()
    serialized_result = serialize_result(calculated_result)
    store_result = cache.store(identity, serialized_result)
    cache_status: OperationCacheStatus
    if lookup.status == "forced_recompute":
        cache_status = "forced_recompute"
    elif lookup.status == "invalid":
        cache_status = "invalid_recompute"
    else:
        cache_status = "miss"
    message = lookup.message
    if not store_result.persisted:
        message = (
            f"{message} Result calculated but cache persistence failed: "
            f"{store_result.error_message}"
        )
    return CachedOperationResult(
        result=calculated_result,
        cache_status=cache_status,
        cache_key=identity.cache_key,
        cache_file_path=store_result.cache_file_path,
        persisted=store_result.persisted,
        message=message,
    )
