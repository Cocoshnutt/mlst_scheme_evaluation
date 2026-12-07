"""chewBBACA schema preparation, execution, and native-result normalization."""

import csv
import fcntl
import gzip
import hashlib
import importlib.metadata
import json
import os
import re
import shutil
import subprocess
import tempfile
from collections import Counter
from collections.abc import Mapping
from contextlib import contextmanager
from dataclasses import asdict, dataclass, replace
from pathlib import Path
from typing import Literal

from functional.cache import (
    CachedOperationResult,
    FunctionalOperationIdentity,
    FunctionalResultCache,
    calculate_file_sha256,
    run_cached_operation,
)
from functional.calls import (
    FUNCTIONAL_CALL_STATES,
    SUCCESSFUL_CALL_STATES,
    FunctionalCallState,
    FunctionalTypingResult,
    NormalizedAlleleCall,
    SampleTypingStatus,
    deserialize_functional_typing_result,
    serialize_functional_typing_result,
)
from functional.dataset import ResolvedAssemblyDataset, ResolvedAssemblySample
from functional.progress import TypingProgressCallback
from functional.schemes import ResolvedCgMLSTScheme
from scheme.blast import get_blast_version
from scheme.cache import cache_archive
from scheme.cache_io import write_json_atomically
from scheme.fasta import (
    find_locus_fasta_paths,
    iterate_fasta_records,
    locus_name_from_file_path,
    read_fasta_records,
    remove_fasta_filename_suffix,
)
from scheme.resources import resolve_worker_count

CHEWBBACA_IMPORT_CACHE_VERSION = 4
CHEWBBACA_IMPORT_METHOD_IDENTIFIER = "chewbbaca-native-import-v1"
CHEWBBACA_ALLELE_CALL_CACHE_VERSION = 3
CHEWBBACA_ALLELE_CALL_METHOD_IDENTIFIER = "chewbbaca-allele-call-v1"
CHEWBBACA_PREPARATION_CACHE_VERSION = 3
CHEWBBACA_TOOL_ID = "chewbbaca"
PREPARATION_MANIFEST_FILENAME = ".functional-preparation.json"
PREPARATION_REPORT_DIRECTORY_NAME = ".preparation-reports"

type PreparationCacheStatus = Literal["hit", "miss", "forced_recompute"]

_RESULT_ALLELES_FILENAME = "results_alleles.tsv"
_OPTIONAL_NATIVE_RESULT_FILENAMES = (
    "results_statistics.tsv",
    "loci_summary_stats.tsv",
    "results_contigsInfo.tsv",
    "paralogous_counts.tsv",
    "paralogous_loci.tsv",
    "logging_info.txt",
    "novel_alleles.fasta",
    "missing_classes.fasta",
    "missing_classes.tsv",
)
_PARTIAL_CLASSIFICATIONS = frozenset(
    {"PLOT3", "PLOT5", "LOTSC", "ASM", "ALM"}
)
_MULTICOPY_CLASSIFICATIONS = frozenset({"NIPH", "NIPHEM", "PAMA"})
_NATIVE_CLASSIFICATION_COLUMNS = frozenset(
    {
        "EXC",
        "INF",
        "PLOT3",
        "PLOT5",
        "LOTSC",
        "NIPH",
        "NIPHEM",
        "ALM",
        "ASM",
        "PAMA",
        "LNF",
        "PLNF",
    }
)
_CHEWBBACA_VERSION_PATTERN = re.compile(
    r"chewBBACA(?:\s+version)?\s*[:=]?\s*(\d+(?:\.\d+){1,3}(?:[-+._A-Za-z0-9]*)?)",
    re.IGNORECASE,
)

__all__ = [
    "CHEWBBACA_ALLELE_CALL_CACHE_VERSION",
    "CHEWBBACA_ALLELE_CALL_METHOD_IDENTIFIER",
    "CHEWBBACA_IMPORT_CACHE_VERSION",
    "CHEWBBACA_IMPORT_METHOD_IDENTIFIER",
    "CHEWBBACA_PREPARATION_CACHE_VERSION",
    "CHEWBBACA_TOOL_ID",
    "AssemblyStagingResult",
    "ChewBBACAPreparationSettings",
    "ChewBBACAToolVersions",
    "InspectedChewBBACASourceScheme",
    "PreparedChewBBACASchema",
    "classify_chewbbaca_value",
    "create_prepared_allele_sequence_hashes",
    "create_source_allele_sequence_hashes",
    "fingerprint_chewbbaca_result_directory",
    "get_chewbbaca_tool_versions",
    "import_chewbbaca_results",
    "inspect_chewbbaca_source_scheme",
    "locate_chewbbaca_result_directory",
    "parse_chewbbaca_results",
    "prepare_chewbbaca_schema",
    "run_chewbbaca_dataset",
    "stage_assembly_for_chewbbaca",
]


@dataclass(frozen=True)
class ChewBBACAToolVersions:
    """External and Python dependency versions affecting chewBBACA results."""

    chewbbaca: str
    pyrodigal: str
    blastp: str

    def as_mapping(self) -> dict[str, str]:
        """Return canonical cache-key names for every relevant tool."""
        return {
            "blastp": self.blastp,
            "chewbbaca": self.chewbbaca,
            "pyrodigal": self.pyrodigal,
        }


@dataclass(frozen=True)
class ChewBBACAPreparationSettings:
    """Scientifically meaningful external-schema adaptation settings."""

    blast_score_ratio: float = 0.6
    translation_table: int = 11
    minimum_length: int = 0
    size_threshold: float = 0.2
    apply_size_filter: bool = False
    training_file_path: Path | None = None

    def __post_init__(self) -> None:
        if not 0.0 < self.blast_score_ratio <= 1.0:
            raise ValueError("blast_score_ratio must be greater than 0 and at most 1")
        if self.translation_table < 1:
            raise ValueError("translation_table must be positive")
        if self.minimum_length < 0:
            raise ValueError("minimum_length must not be negative")
        if not 0.0 <= self.size_threshold <= 1.0:
            raise ValueError("size_threshold must be between 0 and 1")


@dataclass(frozen=True)
class PreparedChewBBACASchema:
    """One validated, content-addressed chewBBACA adaptation artifact."""

    scheme_id: str
    source_scheme_sha256: str
    preparation_identity: str
    prepared_schema_directory_path: Path
    source_locus_ids: tuple[str, ...]
    callable_locus_ids: tuple[str, ...]
    excluded_locus_ids: tuple[str, ...]
    scientific_parameters_json: str
    tool_versions: ChewBBACAToolVersions
    cache_status: PreparationCacheStatus
    warnings: tuple[str, ...]


@dataclass(frozen=True)
class AssemblyStagingResult:
    """Plain FASTA input selected or materialized for chewBBACA."""

    assembly_file_path: Path
    reused: bool
    materialized: bool


@dataclass(frozen=True)
class InspectedChewBBACASourceScheme:
    """Extracted registered source loci needed to validate native imports."""

    scheme_id: str
    source_scheme_sha256: str
    allele_directory_path: Path
    source_locus_ids: tuple[str, ...]


@dataclass(frozen=True)
class _ChewBBACASampleCall:
    locus_id: str
    state: FunctionalCallState
    raw_value: str | None
    raw_classification: str | None
    allele_id: str | None
    allele_sequence_sha256: str | None
    coordinate_evidence: str | None


@dataclass(frozen=True)
class _ChewBBACASampleResult:
    assembly_sha256: str
    scheme_id: str
    scheme_content_sha256: str
    tool_version: str
    method_identifier: str
    calls: tuple[_ChewBBACASampleCall, ...]
    source_locus_ids: tuple[str, ...]
    warnings: tuple[str, ...]
    native_input_sha256: str
    assembly_staging_status: str


def _serialize_sample_result(result: _ChewBBACASampleResult) -> object:
    return {"result_version": 3, **asdict(result)}


def _deserialize_sample_result(payload: object) -> _ChewBBACASampleResult:
    if not isinstance(payload, dict) or int(payload["result_version"]) != 3:
        raise ValueError("unsupported chewBBACA sample result payload")
    calls = tuple(_ChewBBACASampleCall(**call) for call in payload["calls"])
    source_locus_ids = tuple(str(value) for value in payload["source_locus_ids"])
    if not source_locus_ids or len(set(source_locus_ids)) != len(source_locus_ids):
        raise ValueError("cached chewBBACA source loci must be unique and non-empty")
    call_locus_ids = [call.locus_id for call in calls]
    if len(set(call_locus_ids)) != len(call_locus_ids):
        raise ValueError("cached chewBBACA sample calls contain duplicate loci")
    if set(call_locus_ids) != set(source_locus_ids):
        raise ValueError("cached chewBBACA sample calls do not cover source loci")
    for call in calls:
        if call.state not in FUNCTIONAL_CALL_STATES:
            raise ValueError(f"unsupported cached chewBBACA call state: {call.state}")
        if call.state in SUCCESSFUL_CALL_STATES and not call.allele_id:
            raise ValueError("cached successful call has no allele identifier")
        if call.state not in SUCCESSFUL_CALL_STATES and call.allele_id is not None:
            raise ValueError("cached non-successful call has an allele identifier")
        if call.allele_sequence_sha256 is not None and (
            len(call.allele_sequence_sha256) != 64
            or any(
                character not in "0123456789abcdef"
                for character in call.allele_sequence_sha256
            )
        ):
            raise ValueError("cached allele sequence identity is not SHA-256")
    result = _ChewBBACASampleResult(
        assembly_sha256=str(payload["assembly_sha256"]),
        scheme_id=str(payload["scheme_id"]),
        scheme_content_sha256=str(payload["scheme_content_sha256"]),
        tool_version=str(payload["tool_version"]),
        method_identifier=str(payload["method_identifier"]),
        calls=calls,
        source_locus_ids=source_locus_ids,
        warnings=tuple(str(value) for value in payload.get("warnings", ())),
        native_input_sha256=str(payload["native_input_sha256"]),
        assembly_staging_status=str(payload["assembly_staging_status"]),
    )
    for digest_name, digest_value in (
        ("assembly", result.assembly_sha256),
        ("scheme", result.scheme_content_sha256),
        ("native input", result.native_input_sha256),
    ):
        if len(digest_value) != 64 or any(
            character not in "0123456789abcdef" for character in digest_value
        ):
            raise ValueError(f"cached {digest_name} identity is not SHA-256")
    if not result.scheme_id or not result.tool_version or not result.method_identifier:
        raise ValueError("cached chewBBACA sample provenance is incomplete")
    return result


def _run_chewbbaca_command(
    command: tuple[str, ...],
    *,
    operation_name: str,
    timeout_seconds: float | None = None,
) -> subprocess.CompletedProcess[str]:
    """Run one chewBBACA command without a shell and retain diagnostics."""
    try:
        completed_process = subprocess.run(
            command,
            check=False,
            capture_output=True,
            text=True,
            timeout=timeout_seconds,
        )
    except FileNotFoundError as error:
        raise RuntimeError(
            f"{operation_name} executable was not found: {command[0]}"
        ) from error
    except subprocess.TimeoutExpired as error:
        raise RuntimeError(f"{operation_name} exceeded its execution timeout") from error
    if completed_process.returncode != 0:
        error_message = (
            completed_process.stderr.strip() or completed_process.stdout.strip()
        )
        if len(error_message) > 4000:
            error_message = f"{error_message[:4000]}…"
        raise RuntimeError(
            f"{operation_name} failed with exit code "
            f"{completed_process.returncode}: {error_message}"
        )
    return completed_process


def _chewbbaca_version(
    chewbbaca_executable: str | Path,
) -> str:
    """Return the version reported by the selected chewBBACA executable."""
    completed_process = _run_chewbbaca_command(
        (str(chewbbaca_executable), "--version"),
        operation_name="chewBBACA version discovery",
        timeout_seconds=30.0,
    )
    version_text = f"{completed_process.stdout}\n{completed_process.stderr}"
    version_match = _CHEWBBACA_VERSION_PATTERN.search(version_text)
    if version_match is None:
        raise RuntimeError(
            "chewBBACA version discovery returned no recognizable version"
        )
    return version_match.group(1)


def get_chewbbaca_tool_versions(
    *,
    chewbbaca_executable: str | Path = "chewBBACA.py",
    blastp_executable: str = "blastp",
) -> ChewBBACAToolVersions:
    """Discover every executable or package version used in cache identity."""
    try:
        pyrodigal_version = importlib.metadata.version("pyrodigal")
    except importlib.metadata.PackageNotFoundError as error:
        raise RuntimeError(
            "Pyrodigal is unavailable; install the locked chewBBACA dependency."
        ) from error
    return ChewBBACAToolVersions(
        chewbbaca=_chewbbaca_version(chewbbaca_executable),
        pyrodigal=pyrodigal_version,
        blastp=get_blast_version(blastp_executable),
    )


def _preparation_parameters(
    settings: ChewBBACAPreparationSettings,
) -> tuple[dict[str, object], Path | None]:
    """Return canonical scientific settings and the validated training path."""
    training_file_path: Path | None = None
    training_file_sha256: str | None = None
    if settings.training_file_path is not None:
        training_file_path = settings.training_file_path.expanduser().resolve()
        if not training_file_path.is_file():
            raise FileNotFoundError(
                f"Prodigal training file does not exist: {training_file_path}"
            )
        training_file_sha256 = calculate_file_sha256(training_file_path)
    return (
        {
            "apply_size_filter": settings.apply_size_filter,
            "blast_score_ratio": settings.blast_score_ratio,
            "minimum_length": settings.minimum_length,
            "size_threshold": settings.size_threshold,
            "training_file_sha256": training_file_sha256,
            "translation_table": settings.translation_table,
        },
        training_file_path,
    )


def _preparation_identity(
    *,
    source_scheme_sha256: str,
    tool_versions: ChewBBACAToolVersions,
    scientific_parameters: Mapping[str, object],
) -> str:
    """Hash the complete deterministic identity of one preparation artifact."""
    canonical_bytes = json.dumps(
        {
            "cache_version": CHEWBBACA_PREPARATION_CACHE_VERSION,
            "scientific_parameters": dict(scientific_parameters),
            "source_scheme_sha256": source_scheme_sha256,
            "tool_versions": tool_versions.as_mapping(),
        },
        sort_keys=True,
        separators=(",", ":"),
    ).encode("utf-8")
    return hashlib.sha256(canonical_bytes).hexdigest()


@contextmanager
def _exclusive_file_lock(lock_file_path: Path):
    """Serialize mutable operational access to one functional artifact."""
    lock_file_path.parent.mkdir(parents=True, exist_ok=True)
    with lock_file_path.open("a+", encoding="utf-8") as lock_file:
        fcntl.flock(lock_file.fileno(), fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(lock_file.fileno(), fcntl.LOCK_UN)


def _prepared_schema_lock_path(
    prepared_schema_parent_path: Path,
    preparation_identity: str,
) -> Path:
    """Return the one lock shared by preparation and schema-backed calls."""
    return (
        prepared_schema_parent_path
        / ".locks"
        / f"{preparation_identity}.lock"
    )


def _external_allele_directory(extracted_scheme_directory_path: Path) -> Path:
    """Locate one common directory containing all source locus FASTA files."""
    locus_file_paths = find_locus_fasta_paths(extracted_scheme_directory_path)
    if not locus_file_paths:
        raise ValueError(
            "The selected scheme archive contains no recognized locus FASTA files."
        )
    allele_directory_paths = {
        locus_file_path.parent.resolve() for locus_file_path in locus_file_paths
    }
    if len(allele_directory_paths) != 1:
        raise ValueError(
            "The scheme archive has multiple FASTA directories; exactly one "
            "external allele directory is required."
        )
    return allele_directory_paths.pop()


def _locus_ids_in_directory(
    locus_directory_path: Path,
    *,
    include_short_directory: bool = False,
) -> tuple[str, ...]:
    """Return stable locus identifiers, optionally excluding representatives."""
    paths = find_locus_fasta_paths(locus_directory_path)
    locus_ids = []
    for locus_file_path in paths:
        relative_parts = locus_file_path.relative_to(locus_directory_path).parts
        if not include_short_directory and "short" in relative_parts[:-1]:
            continue
        locus_ids.append(
            locus_name_from_file_path(locus_directory_path, locus_file_path)
        )
    if not locus_ids:
        raise ValueError(f"No callable locus FASTA files found in {locus_directory_path}")
    if len(set(locus_ids)) != len(locus_ids):
        raise ValueError("Prepared scheme contains duplicate locus identifiers")
    return tuple(sorted(locus_ids))


def inspect_chewbbaca_source_scheme(
    resolved_scheme: ResolvedCgMLSTScheme,
    *,
    cache_root_directory_path: str | Path,
) -> InspectedChewBBACASourceScheme:
    """Extract and inspect source loci without requiring chewBBACA itself."""
    cache_root = Path(cache_root_directory_path).expanduser().resolve()
    extracted_scheme_path = cache_archive(
        resolved_scheme.archive_path,
        cache_root / "source-schemes" / resolved_scheme.content_sha256,
    )
    allele_directory_path = _external_allele_directory(extracted_scheme_path)
    return InspectedChewBBACASourceScheme(
        scheme_id=resolved_scheme.scheme_id,
        source_scheme_sha256=resolved_scheme.content_sha256,
        allele_directory_path=allele_directory_path,
        source_locus_ids=_locus_ids_in_directory(allele_directory_path),
    )


def create_source_allele_sequence_hashes(
    source_scheme: InspectedChewBBACASourceScheme,
) -> dict[tuple[str, str], str]:
    """Map registered source allele identifiers to normalized sequence hashes."""
    return _create_allele_sequence_hashes(source_scheme.allele_directory_path)


def _preparation_manifest_payload(
    prepared_schema: PreparedChewBBACASchema,
) -> dict[str, object]:
    """Create the compact validation manifest stored beside prepared data."""
    return {
        "cache_version": CHEWBBACA_PREPARATION_CACHE_VERSION,
        "scheme_id": prepared_schema.scheme_id,
        "source_scheme_sha256": prepared_schema.source_scheme_sha256,
        "preparation_identity": prepared_schema.preparation_identity,
        "source_locus_ids": list(prepared_schema.source_locus_ids),
        "callable_locus_ids": list(prepared_schema.callable_locus_ids),
        "excluded_locus_ids": list(prepared_schema.excluded_locus_ids),
        "scientific_parameters": json.loads(
            prepared_schema.scientific_parameters_json
        ),
        "tool_versions": prepared_schema.tool_versions.as_mapping(),
        "warnings": list(prepared_schema.warnings),
        "immutable_artifacts": _prepared_immutable_artifact_fingerprints(
            prepared_schema.prepared_schema_directory_path
        ),
    }


def _prepared_immutable_artifact_fingerprints(
    prepared_schema_directory_path: Path,
) -> list[dict[str, str]]:
    """Hash immutable prepared-schema inputs while ignoring runtime indexes."""
    immutable_file_paths = set(
        find_locus_fasta_paths(prepared_schema_directory_path)
    )
    immutable_file_paths.update(
        {
            prepared_schema_directory_path / ".schema_config",
            prepared_schema_directory_path / ".genes_list",
            prepared_schema_directory_path
            / PREPARATION_REPORT_DIRECTORY_NAME
            / "schema_invalid_alleles.txt",
            prepared_schema_directory_path
            / PREPARATION_REPORT_DIRECTORY_NAME
            / "schema_invalid_loci.txt",
            prepared_schema_directory_path
            / PREPARATION_REPORT_DIRECTORY_NAME
            / "schema_summary_stats.tsv",
        }
    )
    if any(not file_path.is_file() for file_path in immutable_file_paths):
        raise ValueError("prepared schema is missing an immutable artifact")
    return [
        {
            "relative_path": file_path.relative_to(
                prepared_schema_directory_path
            ).as_posix(),
            "sha256": calculate_file_sha256(file_path),
        }
        for file_path in sorted(immutable_file_paths)
    ]


def _load_prepared_schema(
    prepared_schema_directory_path: Path,
    *,
    expected_preparation_identity: str,
    cache_status: PreparationCacheStatus,
) -> PreparedChewBBACASchema:
    """Load and validate one complete prepared-schema artifact."""
    manifest_path = prepared_schema_directory_path / PREPARATION_MANIFEST_FILENAME
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if int(manifest["cache_version"]) != CHEWBBACA_PREPARATION_CACHE_VERSION:
        raise ValueError("unsupported prepared-schema cache version")
    if manifest["preparation_identity"] != expected_preparation_identity:
        raise ValueError("prepared-schema identity does not match its cache path")
    if not (prepared_schema_directory_path / "short").is_dir():
        raise ValueError("prepared chewBBACA schema has no short directory")
    for required_filename in (".schema_config", ".genes_list"):
        if not (prepared_schema_directory_path / required_filename).is_file():
            raise ValueError(
                f"prepared chewBBACA schema has no {required_filename}"
            )
    report_directory_path = (
        prepared_schema_directory_path / PREPARATION_REPORT_DIRECTORY_NAME
    )
    for required_filename in (
        "schema_invalid_alleles.txt",
        "schema_invalid_loci.txt",
        "schema_summary_stats.tsv",
    ):
        if not (report_directory_path / required_filename).is_file():
            raise ValueError(
                f"prepared chewBBACA schema has no retained {required_filename}"
            )
    expected_immutable_artifacts = manifest.get("immutable_artifacts")
    observed_immutable_artifacts = _prepared_immutable_artifact_fingerprints(
        prepared_schema_directory_path
    )
    if expected_immutable_artifacts != observed_immutable_artifacts:
        raise ValueError("prepared-schema immutable artifact content changed")
    callable_locus_ids = tuple(str(value) for value in manifest["callable_locus_ids"])
    observed_callable_locus_ids = _locus_ids_in_directory(
        prepared_schema_directory_path
    )
    if observed_callable_locus_ids != tuple(sorted(callable_locus_ids)):
        raise ValueError("prepared-schema locus files do not match its manifest")
    source_locus_ids = tuple(str(value) for value in manifest["source_locus_ids"])
    excluded_locus_ids = tuple(
        str(value) for value in manifest["excluded_locus_ids"]
    )
    if (
        len(set(source_locus_ids)) != len(source_locus_ids)
        or len(set(callable_locus_ids)) != len(callable_locus_ids)
        or len(set(excluded_locus_ids)) != len(excluded_locus_ids)
    ):
        raise ValueError("prepared-schema manifest contains duplicate loci")
    if set(callable_locus_ids).intersection(excluded_locus_ids) or set(
        callable_locus_ids
    ).union(excluded_locus_ids) != set(source_locus_ids):
        raise ValueError(
            "prepared-schema callable and excluded loci do not partition source loci"
        )
    tool_versions = manifest["tool_versions"]
    scientific_parameters_json = json.dumps(
        manifest["scientific_parameters"], sort_keys=True, separators=(",", ":")
    )
    return PreparedChewBBACASchema(
        scheme_id=str(manifest["scheme_id"]),
        source_scheme_sha256=str(manifest["source_scheme_sha256"]),
        preparation_identity=str(manifest["preparation_identity"]),
        prepared_schema_directory_path=prepared_schema_directory_path,
        source_locus_ids=source_locus_ids,
        callable_locus_ids=callable_locus_ids,
        excluded_locus_ids=excluded_locus_ids,
        scientific_parameters_json=scientific_parameters_json,
        tool_versions=ChewBBACAToolVersions(
            chewbbaca=str(tool_versions["chewbbaca"]),
            pyrodigal=str(tool_versions["pyrodigal"]),
            blastp=str(tool_versions["blastp"]),
        ),
        cache_status=cache_status,
        warnings=tuple(str(value) for value in manifest.get("warnings", ())),
    )


def prepare_chewbbaca_schema(
    resolved_scheme: ResolvedCgMLSTScheme,
    *,
    cache_root_directory_path: str | Path,
    settings: ChewBBACAPreparationSettings | None = None,
    tool_versions: ChewBBACAToolVersions | None = None,
    chewbbaca_executable: str | Path = "chewBBACA.py",
    blastp_executable: str = "blastp",
    cpu_count: int | None = None,
    force_recompute: bool = False,
) -> PreparedChewBBACASchema:
    """Reuse or atomically prepare a registered external cgMLST scheme."""
    effective_settings = settings or ChewBBACAPreparationSettings()
    effective_versions = tool_versions or get_chewbbaca_tool_versions(
        chewbbaca_executable=chewbbaca_executable,
        blastp_executable=blastp_executable,
    )
    scientific_parameters, training_file_path = _preparation_parameters(
        effective_settings
    )
    scientific_parameters_json = json.dumps(
        scientific_parameters, sort_keys=True, separators=(",", ":")
    )
    preparation_identity = _preparation_identity(
        source_scheme_sha256=resolved_scheme.content_sha256,
        tool_versions=effective_versions,
        scientific_parameters=scientific_parameters,
    )
    cache_root = Path(cache_root_directory_path).expanduser().resolve()
    prepared_parent_path = cache_root / "prepared-schemes" / CHEWBBACA_TOOL_ID
    prepared_schema_directory_path = prepared_parent_path / preparation_identity
    lock_file_path = _prepared_schema_lock_path(
        prepared_parent_path, preparation_identity
    )
    with _exclusive_file_lock(lock_file_path):
        manifest_path = (
            prepared_schema_directory_path / PREPARATION_MANIFEST_FILENAME
        )
        if manifest_path.is_file() and not force_recompute:
            try:
                return _load_prepared_schema(
                    prepared_schema_directory_path,
                    expected_preparation_identity=preparation_identity,
                    cache_status="hit",
                )
            except (OSError, KeyError, TypeError, ValueError, json.JSONDecodeError):
                pass

        inspected_source_scheme = inspect_chewbbaca_source_scheme(
            resolved_scheme,
            cache_root_directory_path=cache_root,
        )
        allele_directory_path = inspected_source_scheme.allele_directory_path
        source_locus_ids = inspected_source_scheme.source_locus_ids
        warnings = []
        if training_file_path is None:
            warnings.append(
                "No Prodigal training file was supplied; gene prediction uses "
                "the schema/default translation settings."
            )
        prepared_parent_path.mkdir(parents=True, exist_ok=True)
        temporary_parent_path = Path(
            tempfile.mkdtemp(prefix=".prepare-", dir=prepared_parent_path)
        )
        temporary_output_path = temporary_parent_path / "schema"
        command = [
            str(chewbbaca_executable),
            "PrepExternalSchema",
            "-g",
            str(allele_directory_path),
            "-o",
            str(temporary_output_path),
            "--bsr",
            str(effective_settings.blast_score_ratio),
            "--l",
            str(effective_settings.minimum_length),
            "--t",
            str(effective_settings.translation_table),
            "--st",
            str(effective_settings.size_threshold),
            "--cpu",
            str(resolve_worker_count(cpu_count)),
        ]
        if effective_settings.apply_size_filter:
            command.append("--size-filter")
        if training_file_path is not None:
            command.extend(("--ptf", str(training_file_path)))
        try:
            _run_chewbbaca_command(
                tuple(command),
                operation_name="chewBBACA PrepExternalSchema",
            )
            if not temporary_output_path.is_dir():
                raise RuntimeError(
                    "PrepExternalSchema completed without creating its output schema"
                )
            if not (temporary_output_path / "short").is_dir():
                raise RuntimeError(
                    "PrepExternalSchema output has no representative short directory"
                )
            for required_filename in (".schema_config", ".genes_list"):
                if not (temporary_output_path / required_filename).is_file():
                    raise RuntimeError(
                        "PrepExternalSchema output is incomplete: missing "
                        f"{required_filename}"
                    )
            report_directory_path = (
                temporary_output_path / PREPARATION_REPORT_DIRECTORY_NAME
            )
            report_directory_path.mkdir()
            for report_filename in (
                "schema_invalid_alleles.txt",
                "schema_invalid_loci.txt",
                "schema_summary_stats.tsv",
            ):
                report_file_path = temporary_parent_path / report_filename
                if not report_file_path.is_file():
                    raise RuntimeError(
                        "PrepExternalSchema output is incomplete: missing "
                        f"{report_filename}"
                    )
                report_file_path.replace(report_directory_path / report_filename)
            callable_locus_ids = _locus_ids_in_directory(temporary_output_path)
            unknown_locus_ids = set(callable_locus_ids).difference(source_locus_ids)
            if unknown_locus_ids:
                raise RuntimeError(
                    "PrepExternalSchema produced unknown loci: "
                    + ", ".join(sorted(unknown_locus_ids))
                )
            excluded_locus_ids = tuple(
                sorted(set(source_locus_ids).difference(callable_locus_ids))
            )
            prepared_schema = PreparedChewBBACASchema(
                scheme_id=resolved_scheme.scheme_id,
                source_scheme_sha256=resolved_scheme.content_sha256,
                preparation_identity=preparation_identity,
                prepared_schema_directory_path=temporary_output_path,
                source_locus_ids=source_locus_ids,
                callable_locus_ids=callable_locus_ids,
                excluded_locus_ids=excluded_locus_ids,
                scientific_parameters_json=scientific_parameters_json,
                tool_versions=effective_versions,
                cache_status=("forced_recompute" if force_recompute else "miss"),
                warnings=tuple(warnings),
            )
            write_json_atomically(
                temporary_output_path / PREPARATION_MANIFEST_FILENAME,
                _preparation_manifest_payload(prepared_schema),
            )
            if prepared_schema_directory_path.exists():
                shutil.rmtree(prepared_schema_directory_path)
            temporary_output_path.rename(prepared_schema_directory_path)
        except Exception:
            shutil.rmtree(temporary_parent_path, ignore_errors=True)
            raise
        shutil.rmtree(temporary_parent_path, ignore_errors=True)
        return replace(
            prepared_schema,
            prepared_schema_directory_path=prepared_schema_directory_path,
        )


def stage_assembly_for_chewbbaca(
    assembly_file_path: str | Path,
    *,
    assembly_sha256: str,
    cache_root_directory_path: str | Path,
    force_recompute: bool = False,
) -> AssemblyStagingResult:
    """Reuse or atomically decompress one gzip assembly for chewBBACA."""
    resolved_assembly_file_path = Path(assembly_file_path).expanduser().resolve()
    if not resolved_assembly_file_path.is_file():
        raise FileNotFoundError(
            f"Assembly does not exist: {resolved_assembly_file_path}"
        )
    if not resolved_assembly_file_path.name.lower().endswith(".gz"):
        return AssemblyStagingResult(
            assembly_file_path=resolved_assembly_file_path,
            reused=True,
            materialized=False,
        )
    if len(assembly_sha256) != 64:
        raise ValueError("assembly_sha256 must identify the stored assembly bytes")
    staging_directory_path = (
        Path(cache_root_directory_path).expanduser().resolve() / "assemblies"
    )
    staging_directory_path.mkdir(parents=True, exist_ok=True)
    staged_assembly_file_path = staging_directory_path / f"{assembly_sha256}.fasta"
    if staged_assembly_file_path.is_file() and not force_recompute:
        return AssemblyStagingResult(
            assembly_file_path=staged_assembly_file_path,
            reused=True,
            materialized=True,
        )
    file_descriptor, temporary_path_text = tempfile.mkstemp(
        prefix=f".{assembly_sha256}.", suffix=".tmp", dir=staging_directory_path
    )
    temporary_path = Path(temporary_path_text)
    try:
        with (
            os.fdopen(file_descriptor, "wb") as output_file,
            gzip.open(resolved_assembly_file_path, "rb") as input_file,
        ):
            shutil.copyfileobj(input_file, output_file, length=1024 * 1024)
        with temporary_path.open("rb") as staged_file:
            first_non_whitespace = next(
                (
                    byte
                    for chunk in iter(lambda: staged_file.read(8192), b"")
                    for byte in chunk
                    if chr(byte).strip()
                ),
                None,
            )
        if first_non_whitespace != ord(">"):
            raise ValueError(
                f"Decompressed assembly is not FASTA: {resolved_assembly_file_path}"
            )
        temporary_path.replace(staged_assembly_file_path)
    except Exception:
        temporary_path.unlink(missing_ok=True)
        raise
    return AssemblyStagingResult(
        assembly_file_path=staged_assembly_file_path,
        reused=False,
        materialized=True,
    )


def _create_allele_sequence_hashes(
    schema_path: Path,
) -> dict[tuple[str, str], str]:
    """Map known allele identifiers below one schema root to sequence hashes."""
    hashes: dict[tuple[str, str], str] = {}
    ambiguous_keys: set[tuple[str, str]] = set()
    for locus_file_path in find_locus_fasta_paths(schema_path):
        relative_parts = locus_file_path.relative_to(schema_path).parts
        if "short" in relative_parts[:-1]:
            continue
        locus_id = locus_name_from_file_path(schema_path, locus_file_path)
        for record in read_fasta_records(locus_file_path):
            allele_id = record.identifier
            if not allele_id.isdecimal():
                trailing_identifier = re.search(r"(?:^|[_-])(\d+)$", allele_id)
                if trailing_identifier is not None:
                    allele_id = trailing_identifier.group(1)
            sequence = "".join(record.sequence.split()).upper()
            allele_key = (locus_id, allele_id)
            sequence_hash = hashlib.sha256(
                sequence.encode("ascii")
            ).hexdigest()
            previous_hash = hashes.get(allele_key)
            if previous_hash is not None and previous_hash != sequence_hash:
                ambiguous_keys.add(allele_key)
            elif allele_key not in ambiguous_keys:
                hashes[allele_key] = sequence_hash
    for ambiguous_key in ambiguous_keys:
        hashes.pop(ambiguous_key, None)
    return hashes


def create_prepared_allele_sequence_hashes(
    prepared_schema: PreparedChewBBACASchema,
) -> dict[tuple[str, str], str]:
    """Map prepared known allele identifiers to normalized sequence hashes."""
    return _create_allele_sequence_hashes(
        prepared_schema.prepared_schema_directory_path
    )


def locate_chewbbaca_result_directory(result_path: str | Path) -> Path:
    """Resolve a native result directory or its one unambiguous child."""
    resolved_result_path = Path(result_path).expanduser().resolve()
    if not resolved_result_path.exists():
        raise FileNotFoundError(
            f"chewBBACA result path does not exist: {resolved_result_path}"
        )
    if not resolved_result_path.is_dir():
        raise NotADirectoryError(
            f"chewBBACA result path is not a directory: {resolved_result_path}"
        )
    if (resolved_result_path / _RESULT_ALLELES_FILENAME).is_file():
        return resolved_result_path
    candidate_directories = tuple(
        sorted(
            child_path
            for child_path in resolved_result_path.iterdir()
            if child_path.is_dir()
            and (child_path / _RESULT_ALLELES_FILENAME).is_file()
        )
    )
    if not candidate_directories:
        raise FileNotFoundError(
            f"No {_RESULT_ALLELES_FILENAME} was found below {resolved_result_path}"
        )
    if len(candidate_directories) > 1:
        candidate_names = ", ".join(path.name for path in candidate_directories)
        raise ValueError(
            "Multiple chewBBACA result directories were found; select one "
            f"explicitly: {candidate_names}"
        )
    return candidate_directories[0]


def fingerprint_chewbbaca_result_directory(result_directory_path: Path) -> str:
    """Hash every native file consumed by the current importer."""
    resolved_result_directory_path = result_directory_path.resolve()
    native_file_paths = [
        resolved_result_directory_path / _RESULT_ALLELES_FILENAME
    ]
    native_file_paths.extend(
        file_path
        for filename in _OPTIONAL_NATIVE_RESULT_FILENAMES
        if (file_path := resolved_result_directory_path / filename).is_file()
    )
    canonical_files = [
        {
            "filename": file_path.name,
            "sha256": calculate_file_sha256(file_path),
        }
        for file_path in native_file_paths
    ]
    canonical_bytes = json.dumps(
        canonical_files,
        sort_keys=True,
        separators=(",", ":"),
    ).encode("utf-8")
    return hashlib.sha256(canonical_bytes).hexdigest()


def _read_tsv_rows(tsv_file_path: Path) -> tuple[tuple[str, ...], tuple[dict[str, str], ...]]:
    """Read one strict rectangular UTF-8 TSV file."""
    with tsv_file_path.open(encoding="utf-8", newline="") as input_file:
        reader = csv.DictReader(input_file, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"TSV file has no header: {tsv_file_path}")
        field_names = tuple(field.strip() for field in reader.fieldnames)
        if any(not field_name for field_name in field_names):
            raise ValueError(f"TSV file has an empty column name: {tsv_file_path}")
        if len(set(field_names)) != len(field_names):
            raise ValueError(f"TSV file has duplicate column names: {tsv_file_path}")
        rows: list[dict[str, str]] = []
        for row_number, raw_row in enumerate(reader, start=2):
            if None in raw_row:
                raise ValueError(
                    f"TSV row {row_number} has more fields than its header: "
                    f"{tsv_file_path}"
                )
            if any(raw_row.get(field_name) is None for field_name in reader.fieldnames):
                raise ValueError(
                    f"TSV row {row_number} has fewer fields than its header: "
                    f"{tsv_file_path}"
                )
            rows.append(
                {
                    normalized_field_name: str(raw_row[original_field_name]).strip()
                    for original_field_name, normalized_field_name in zip(
                        reader.fieldnames,
                        field_names,
                        strict=True,
                    )
                }
            )
    return field_names, tuple(rows)


def _normalized_locus_header(
    native_header: str,
    source_locus_ids: frozenset[str],
) -> str:
    """Map exact or FASTA-suffixed native headers to source locus IDs."""
    if native_header in source_locus_ids:
        return native_header
    stripped_header = remove_fasta_filename_suffix(native_header)
    if stripped_header in source_locus_ids:
        return stripped_header
    raise ValueError(f"Unknown chewBBACA result locus: {native_header}")


def _sample_aliases(dataset: ResolvedAssemblyDataset) -> dict[str, str]:
    """Create exact and unique basename aliases for native sample rows."""
    aliases = {sample.sample_id: sample.sample_id for sample in dataset.samples}
    basename_candidates: dict[str, list[str]] = {}
    for sample in dataset.samples:
        basename = remove_fasta_filename_suffix(sample.assembly_path.name)
        basename_candidates.setdefault(basename, []).append(sample.sample_id)
    for basename, sample_ids in basename_candidates.items():
        if len(sample_ids) == 1 and basename not in aliases:
            aliases[basename] = sample_ids[0]
    return aliases


def _resolve_native_sample_id(
    native_sample_value: str,
    aliases: Mapping[str, str],
) -> str:
    """Resolve a native sample cell through exact and basename forms."""
    candidates = (
        native_sample_value,
        Path(native_sample_value).name,
        remove_fasta_filename_suffix(Path(native_sample_value).name),
    )
    for candidate in candidates:
        if candidate in aliases:
            return aliases[candidate]
    raise ValueError(f"Unknown chewBBACA result sample: {native_sample_value}")


def classify_chewbbaca_value(
    native_value: str,
) -> tuple[FunctionalCallState, str | None, str]:
    """Map one non-empty native profile value without erasing its subtype."""
    value = native_value.strip()
    if not value:
        raise ValueError("chewBBACA allele profile contains an empty value")
    if value.isdecimal():
        return "exact", value, "EXC"
    if value.startswith("INF-") and value.removeprefix("INF-").isdecimal():
        return "novel", value, "INF"
    uppercase_value = value.upper()
    if uppercase_value == "LNF":
        return "absent", None, uppercase_value
    if uppercase_value == "PLNF":
        return "unevaluated", None, uppercase_value
    if uppercase_value in _PARTIAL_CLASSIFICATIONS:
        return "partial", None, uppercase_value
    if uppercase_value in _MULTICOPY_CLASSIFICATIONS:
        return "multicopy", None, uppercase_value
    raise ValueError(f"Unknown chewBBACA allele classification: {native_value}")


def _read_coordinate_evidence(
    result_directory_path: Path,
    *,
    aliases: Mapping[str, str],
    source_locus_ids: frozenset[str],
) -> dict[tuple[str, str], str]:
    """Read optional native contig/coordinate cells for matching calls."""
    coordinate_file_path = result_directory_path / "results_contigsInfo.tsv"
    if not coordinate_file_path.is_file():
        return {}
    field_names, rows = _read_tsv_rows(coordinate_file_path)
    sample_column = field_names[0]
    locus_columns: dict[str, str] = {}
    for native_header in field_names[1:]:
        locus_id = _normalized_locus_header(native_header, source_locus_ids)
        if locus_id in locus_columns.values():
            raise ValueError(f"Duplicate normalized coordinate locus: {locus_id}")
        locus_columns[native_header] = locus_id
    evidence: dict[tuple[str, str], str] = {}
    seen_samples: set[str] = set()
    for row in rows:
        sample_id = _resolve_native_sample_id(row[sample_column], aliases)
        if sample_id in seen_samples:
            raise ValueError(
                f"Duplicate chewBBACA coordinate sample: {sample_id}"
            )
        seen_samples.add(sample_id)
        for native_header, locus_id in locus_columns.items():
            coordinate_value = row[native_header]
            if (
                coordinate_value
                and coordinate_value.upper()
                not in _NATIVE_CLASSIFICATION_COLUMNS
            ):
                evidence_key = (sample_id, locus_id)
                if evidence_key in evidence:
                    raise ValueError(
                        "Duplicate chewBBACA coordinate evidence for "
                        f"{sample_id}/{locus_id}"
                    )
                evidence[evidence_key] = coordinate_value
    return evidence


def _native_profile_classification(native_value: str) -> str:
    """Return the native summary category represented by one profile cell."""
    value = native_value.strip()
    if value.isdecimal():
        return "EXC"
    if value.startswith("INF-") and value.removeprefix("INF-").isdecimal():
        return "INF"
    uppercase_value = value.upper()
    if uppercase_value in _NATIVE_CLASSIFICATION_COLUMNS:
        return uppercase_value
    raise ValueError(f"Unknown chewBBACA allele classification: {native_value}")


def _nonnegative_integer(value: str, *, context: str) -> int:
    """Parse one native count with a precise consistency error."""
    try:
        parsed_value = int(value)
    except ValueError as error:
        raise ValueError(f"{context} must be an integer: {value}") from error
    if parsed_value < 0:
        raise ValueError(f"{context} must be non-negative: {value}")
    return parsed_value


def _classification_counts(values: Mapping[str, str]) -> dict[str, int]:
    """Count native matrix classifications without changing their meaning."""
    counts = {classification: 0 for classification in _NATIVE_CLASSIFICATION_COLUMNS}
    for value in values.values():
        counts[_native_profile_classification(value)] += 1
    return counts


def _cross_check_results_statistics(
    result_directory_path: Path,
    *,
    aliases: Mapping[str, str],
    profile_rows: Mapping[str, Mapping[str, str]],
    native_locus_headers: tuple[str, ...],
) -> None:
    """Verify optional per-input counts against the imported allele matrix."""
    statistics_file_path = result_directory_path / "results_statistics.tsv"
    if not statistics_file_path.is_file():
        return
    field_names, rows = _read_tsv_rows(statistics_file_path)
    if not field_names or field_names[0] != "FILE":
        raise ValueError("results_statistics.tsv must start with a FILE column")
    classification_columns = tuple(
        field_name
        for field_name in field_names[1:]
        if field_name in _NATIVE_CLASSIFICATION_COLUMNS
    )
    seen_samples: set[str] = set()
    for row in rows:
        sample_id = _resolve_native_sample_id(row[field_names[0]], aliases)
        if sample_id in seen_samples:
            raise ValueError(f"Duplicate chewBBACA statistics sample: {sample_id}")
        seen_samples.add(sample_id)
        if sample_id not in profile_rows:
            raise ValueError(
                "results_statistics.tsv contains a sample absent from "
                f"results_alleles.tsv: {sample_id}"
            )
        profile_values = {
            header: profile_rows[sample_id][header]
            for header in native_locus_headers
        }
        expected_counts = _classification_counts(profile_values)
        for column_name in field_names[1:]:
            observed_count = _nonnegative_integer(
                row[column_name],
                context=f"results_statistics.tsv {sample_id}/{column_name}",
            )
            if (
                column_name in classification_columns
                and observed_count != expected_counts[column_name]
            ):
                raise ValueError(
                    "results_statistics.tsv disagrees with results_alleles.tsv "
                    f"for {sample_id}/{column_name}: expected "
                    f"{expected_counts[column_name]}, observed {observed_count}"
                )
    if seen_samples != set(profile_rows):
        missing_samples = ", ".join(sorted(set(profile_rows) - seen_samples))
        raise ValueError(
            "results_statistics.tsv is missing profile samples: "
            f"{missing_samples}"
        )


def _cross_check_locus_statistics(
    result_directory_path: Path,
    *,
    source_locus_ids: frozenset[str],
    native_to_locus: Mapping[str, str],
    profile_rows: Mapping[str, Mapping[str, str]],
) -> None:
    """Verify optional per-locus counts against the imported allele matrix."""
    statistics_file_path = result_directory_path / "loci_summary_stats.tsv"
    if not statistics_file_path.is_file():
        return
    field_names, rows = _read_tsv_rows(statistics_file_path)
    if not field_names or field_names[0] != "Locus":
        raise ValueError("loci_summary_stats.tsv must start with a Locus column")
    native_header_by_locus = {
        locus_id: native_header for native_header, locus_id in native_to_locus.items()
    }
    expected_loci = set(native_header_by_locus)
    seen_loci: set[str] = set()
    for row in rows:
        locus_id = _normalized_locus_header(row[field_names[0]], source_locus_ids)
        if locus_id in seen_loci:
            raise ValueError(f"Duplicate chewBBACA locus statistics row: {locus_id}")
        seen_loci.add(locus_id)
        if locus_id not in expected_loci:
            raise ValueError(
                "loci_summary_stats.tsv contains a locus absent from "
                f"results_alleles.tsv: {locus_id}"
            )
        native_header = native_header_by_locus[locus_id]
        expected_counts = _classification_counts(
            {
                sample_id: profile_row[native_header]
                for sample_id, profile_row in profile_rows.items()
            }
        )
        for column_name in field_names[1:]:
            observed_count = _nonnegative_integer(
                row[column_name],
                context=f"loci_summary_stats.tsv {locus_id}/{column_name}",
            )
            if column_name in _NATIVE_CLASSIFICATION_COLUMNS:
                expected_count = expected_counts[column_name]
                if column_name == "LNF":
                    expected_count += expected_counts["PLNF"]
                if observed_count != expected_count:
                    raise ValueError(
                        "loci_summary_stats.tsv disagrees with "
                        f"results_alleles.tsv for {locus_id}/{column_name}: "
                        f"expected {expected_count}, observed {observed_count}"
                    )
    if seen_loci != expected_loci:
        missing_loci = ", ".join(sorted(expected_loci - seen_loci))
        raise ValueError(
            f"loci_summary_stats.tsv is missing profile loci: {missing_loci}"
        )


def _validate_paralogy_tables(
    result_directory_path: Path,
    *,
    aliases: Mapping[str, str],
    source_locus_ids: frozenset[str],
    profile_locus_ids: frozenset[str],
) -> None:
    """Validate optional paralogy identifiers and non-negative counts."""
    counts_file_path = result_directory_path / "paralogous_counts.tsv"
    reported_counts: dict[str, int] | None = None
    if counts_file_path.is_file():
        field_names, rows = _read_tsv_rows(counts_file_path)
        if field_names != ("Locus", "Count"):
            raise ValueError(
                "paralogous_counts.tsv must have Locus and Count columns"
            )
        seen_loci: set[str] = set()
        reported_counts = {}
        for row in rows:
            locus_id = _normalized_locus_header(row["Locus"], source_locus_ids)
            if locus_id not in profile_locus_ids:
                raise ValueError(
                    "paralogous_counts.tsv contains a locus absent from "
                    f"results_alleles.tsv: {locus_id}"
                )
            if locus_id in seen_loci:
                raise ValueError(f"Duplicate paralogous-count locus: {locus_id}")
            seen_loci.add(locus_id)
            reported_counts[locus_id] = _nonnegative_integer(
                row["Count"], context=f"paralogous_counts.tsv {locus_id}/Count"
            )

    loci_file_path = result_directory_path / "paralogous_loci.tsv"
    observed_counts: Counter[str] | None = None
    if loci_file_path.is_file():
        field_names, rows = _read_tsv_rows(loci_file_path)
        if field_names != ("Genome", "Loci", "CDS"):
            raise ValueError(
                "paralogous_loci.tsv must have Genome, Loci, and CDS columns"
            )
        seen_rows: set[tuple[str, tuple[str, ...], str]] = set()
        observed_counts = Counter()
        for row in rows:
            sample_id = _resolve_native_sample_id(row["Genome"], aliases)
            native_loci = tuple(value for value in row["Loci"].split("|") if value)
            if not native_loci:
                raise ValueError("paralogous_loci.tsv contains an empty Loci value")
            loci = tuple(
                _normalized_locus_header(value, source_locus_ids)
                for value in native_loci
            )
            if len(set(loci)) != len(loci):
                raise ValueError(
                    f"paralogous_loci.tsv repeats a locus for sample {sample_id}"
                )
            unknown_profile_loci = set(loci) - profile_locus_ids
            if unknown_profile_loci:
                raise ValueError(
                    "paralogous_loci.tsv contains loci absent from "
                    "results_alleles.tsv: "
                    + ", ".join(sorted(unknown_profile_loci))
                )
            row_identity = (sample_id, loci, row["CDS"])
            if row_identity in seen_rows:
                raise ValueError(
                    f"Duplicate paralogous-loci row for sample {sample_id}"
                )
            seen_rows.add(row_identity)
            observed_counts.update(loci)
    if (
        reported_counts is not None
        and observed_counts is not None
        and reported_counts != dict(observed_counts)
    ):
        raise ValueError(
            "paralogous_counts.tsv disagrees with paralogous_loci.tsv"
        )


def _cross_check_missing_evidence(
    result_directory_path: Path,
    *,
    aliases: Mapping[str, str],
    source_locus_ids: frozenset[str],
    native_to_locus: Mapping[str, str],
    profile_rows: Mapping[str, Mapping[str, str]],
) -> None:
    """Cross-check optional missing-call TSV/FASTA evidence with the profile."""
    missing_tsv_path = result_directory_path / "missing_classes.tsv"
    missing_fasta_path = result_directory_path / "missing_classes.fasta"
    if not missing_tsv_path.is_file() and not missing_fasta_path.is_file():
        return
    if not missing_tsv_path.is_file():
        raise ValueError("missing_classes.fasta has no matching missing_classes.tsv")
    expected_header = (
        "Index",
        "Genome",
        "Locus",
        "Locus_classification",
        "CDS",
        "CDS_classification",
    )
    field_names, rows = _read_tsv_rows(missing_tsv_path)
    if field_names != expected_header:
        raise ValueError("missing_classes.tsv has an unsupported header")
    native_header_by_locus = {
        locus_id: native_header for native_header, locus_id in native_to_locus.items()
    }
    tsv_indexes: set[str] = set()
    for row in rows:
        row_index = row["Index"]
        if not row_index.isdecimal() or row_index in tsv_indexes:
            raise ValueError(f"Invalid or duplicate missing-class index: {row_index}")
        tsv_indexes.add(row_index)
        sample_id = _resolve_native_sample_id(row["Genome"], aliases)
        locus_id = _normalized_locus_header(row["Locus"], source_locus_ids)
        if sample_id not in profile_rows or locus_id not in native_header_by_locus:
            raise ValueError(
                "missing_classes.tsv contains evidence absent from the allele matrix: "
                f"{sample_id}/{locus_id}"
            )
        expected_classification = _native_profile_classification(
            profile_rows[sample_id][native_header_by_locus[locus_id]]
        )
        if row["Locus_classification"].upper() != expected_classification:
            raise ValueError(
                "missing_classes.tsv disagrees with results_alleles.tsv for "
                f"{sample_id}/{locus_id}"
            )
        if not row["CDS"] or not row["CDS_classification"]:
            raise ValueError("missing_classes.tsv contains incomplete CDS evidence")

    fasta_indexes: set[str] = set()
    if missing_fasta_path.is_file():
        records = read_fasta_records(missing_fasta_path)
        for record in records:
            record_index = record.identifier.partition("|")[0]
            if not record_index.isdecimal() or record_index in fasta_indexes:
                raise ValueError(
                    f"Invalid or duplicate missing-class FASTA index: {record_index}"
                )
            fasta_indexes.add(record_index)
            if not record.sequence:
                raise ValueError(
                    f"missing_classes.fasta has an empty record: {record.identifier}"
                )
    if fasta_indexes != tsv_indexes:
        raise ValueError(
            "missing_classes FASTA and TSV evidence use different indexes"
        )


def _native_tool_version(result_directory_path: Path) -> tuple[str, tuple[str, ...]]:
    """Extract a chewBBACA version from logging output when possible."""
    logging_file_path = result_directory_path / "logging_info.txt"
    if not logging_file_path.is_file():
        return "unknown", ("Native chewBBACA output has no logging_info.txt.",)
    logging_text = logging_file_path.read_text(encoding="utf-8", errors="replace")
    version_match = _CHEWBBACA_VERSION_PATTERN.search(logging_text)
    if version_match is None:
        return "unknown", (
            "The chewBBACA version could not be determined from logging_info.txt.",
        )
    return version_match.group(1), ()


def _native_log_parameters(
    result_directory_path: Path,
    *,
    profile_sample_count: int,
    profile_locus_count: int,
) -> tuple[dict[str, object], dict[str, object], tuple[str, ...]]:
    """Extract and cross-check provenance available in the native run log."""
    logging_file_path = result_directory_path / "logging_info.txt"
    scientific_parameters: dict[str, object] = {
        "allele_call_mode": "unknown",
        "blast_score_ratio": "unknown",
    }
    operational_parameters: dict[str, object] = {"cpu_count": "unknown"}
    if not logging_file_path.is_file():
        return (
            scientific_parameters,
            operational_parameters,
            ("Native chewBBACA parameters are unavailable without logging_info.txt.",),
        )
    logging_text = logging_file_path.read_text(encoding="utf-8", errors="replace")
    warnings: list[str] = []
    integer_fields = (
        ("Number of inputs", profile_sample_count),
        ("Number of loci", profile_locus_count),
    )
    for label, expected_value in integer_fields:
        match = re.search(rf"{re.escape(label)}:\s*(\d+)", logging_text)
        if match is not None and int(match.group(1)) != expected_value:
            raise ValueError(
                f"logging_info.txt {label.lower()} disagrees with "
                f"results_alleles.tsv: expected {expected_value}, "
                f"observed {match.group(1)}"
            )
    cpu_match = re.search(
        r"Used this number of CPU cores:\s*(\d+)", logging_text
    )
    if cpu_match is None:
        warnings.append("Native chewBBACA CPU provenance is unknown.")
    else:
        operational_parameters["cpu_count"] = int(cpu_match.group(1))
    bsr_match = re.search(
        r"Used a BSR of:\s*([0-9]+(?:\.[0-9]+)?)", logging_text
    )
    if bsr_match is None:
        warnings.append("Native chewBBACA BSR provenance is unknown.")
    else:
        scientific_parameters["blast_score_ratio"] = float(bsr_match.group(1))
    warnings.append(
        "Native chewBBACA logging does not record the AlleleCall mode; it is unknown."
    )
    return scientific_parameters, operational_parameters, tuple(warnings)


def _novel_sequence_hashes(
    result_directory_path: Path,
    source_locus_ids: tuple[str, ...],
) -> dict[tuple[str, str], str]:
    """Best-effort map documented novel FASTA headers to sequence hashes."""
    novel_file_path = result_directory_path / "novel_alleles.fasta"
    if not novel_file_path.is_file():
        return {}
    records = tuple(
        iterate_fasta_records(
            novel_file_path.read_text(encoding="utf-8").splitlines()
        )
    )
    hashes: dict[tuple[str, str], str] = {}
    loci_by_length = sorted(source_locus_ids, key=len, reverse=True)
    for record in records:
        matched_locus = next(
            (
                locus_id
                for locus_id in loci_by_length
                if record.identifier == locus_id
                or record.identifier.startswith(f"{locus_id}_")
                or record.identifier.startswith(f"{locus_id}-")
                or record.identifier.startswith(f"{locus_id}|")
            ),
            None,
        )
        allele_match = re.search(r"(?:INF-)?(\d+)$", record.identifier)
        if matched_locus is None or allele_match is None:
            raise ValueError(
                f"Unrecognized novel-allele FASTA identifier: {record.identifier}"
            )
        sequence = "".join(record.sequence.split()).upper()
        if not sequence:
            raise ValueError(
                f"novel_alleles.fasta has an empty record: {record.identifier}"
            )
        novel_key = (matched_locus, f"INF-{allele_match.group(1)}")
        if novel_key in hashes:
            raise ValueError(
                "Duplicate novel-allele FASTA identifier for "
                f"{matched_locus}/{novel_key[1]}"
            )
        hashes[novel_key] = hashlib.sha256(
            sequence.encode("ascii")
        ).hexdigest()
    return hashes


def parse_chewbbaca_results(
    result_directory_path: str | Path,
    *,
    dataset: ResolvedAssemblyDataset,
    scheme_id: str,
    scheme_content_sha256: str,
    source_locus_ids: tuple[str, ...],
    excluded_locus_ids: tuple[str, ...] = (),
    exact_allele_sequence_hashes: Mapping[tuple[str, str], str] | None = None,
    native_input_sha256: str | None = None,
    tool_version: str | None = None,
) -> FunctionalTypingResult:
    """Normalize one native chewBBACA result directory into typed calls."""
    resolved_result_directory_path = locate_chewbbaca_result_directory(
        result_directory_path
    )
    if not source_locus_ids or len(set(source_locus_ids)) != len(source_locus_ids):
        raise ValueError("source_locus_ids must contain unique scheme loci")
    source_locus_set = frozenset(source_locus_ids)
    excluded_locus_set = frozenset(excluded_locus_ids)
    if not excluded_locus_set.issubset(source_locus_set):
        raise ValueError("excluded loci must belong to the source scheme")

    profile_file_path = resolved_result_directory_path / _RESULT_ALLELES_FILENAME
    field_names, rows = _read_tsv_rows(profile_file_path)
    if len(field_names) < 2:
        raise ValueError("results_alleles.tsv must contain FILE and locus columns")
    sample_column = field_names[0]
    aliases = _sample_aliases(dataset)
    native_to_locus: dict[str, str] = {}
    for native_header in field_names[1:]:
        locus_id = _normalized_locus_header(native_header, source_locus_set)
        if locus_id in native_to_locus.values():
            raise ValueError(f"Duplicate normalized locus column: {locus_id}")
        if locus_id in excluded_locus_set:
            raise ValueError(
                f"A preparation-excluded locus appears in native results: {locus_id}"
            )
        native_to_locus[native_header] = locus_id

    profile_rows: dict[str, dict[str, str]] = {}
    for row in rows:
        native_sample_value = row[sample_column]
        if not native_sample_value:
            raise ValueError("results_alleles.tsv contains an empty sample identifier")
        sample_id = _resolve_native_sample_id(native_sample_value, aliases)
        if sample_id in profile_rows:
            raise ValueError(f"Duplicate chewBBACA result sample: {sample_id}")
        profile_rows[sample_id] = row

    native_locus_headers = tuple(native_to_locus)
    _cross_check_results_statistics(
        resolved_result_directory_path,
        aliases=aliases,
        profile_rows=profile_rows,
        native_locus_headers=native_locus_headers,
    )
    _cross_check_locus_statistics(
        resolved_result_directory_path,
        source_locus_ids=source_locus_set,
        native_to_locus=native_to_locus,
        profile_rows=profile_rows,
    )
    _validate_paralogy_tables(
        resolved_result_directory_path,
        aliases=aliases,
        source_locus_ids=source_locus_set,
        profile_locus_ids=frozenset(native_to_locus.values()),
    )
    _cross_check_missing_evidence(
        resolved_result_directory_path,
        aliases=aliases,
        source_locus_ids=source_locus_set,
        native_to_locus=native_to_locus,
        profile_rows=profile_rows,
    )

    coordinate_evidence = _read_coordinate_evidence(
        resolved_result_directory_path,
        aliases=aliases,
        source_locus_ids=source_locus_set,
    )
    invalid_coordinate_keys = tuple(
        sorted(
            evidence_key
            for evidence_key in coordinate_evidence
            if evidence_key[0] not in profile_rows
            or evidence_key[1] not in native_to_locus.values()
        )
    )
    if invalid_coordinate_keys:
        sample_id, locus_id = invalid_coordinate_keys[0]
        raise ValueError(
            "results_contigsInfo.tsv contains evidence absent from the allele "
            f"matrix: {sample_id}/{locus_id}"
        )
    novel_hashes = _novel_sequence_hashes(
        resolved_result_directory_path,
        source_locus_ids,
    )
    if novel_hashes:
        inferred_profile_keys = {
            (locus_id, raw_value)
            for profile_row in profile_rows.values()
            for native_header, locus_id in native_to_locus.items()
            if (raw_value := profile_row[native_header]).startswith("INF-")
        }
        extra_novel_keys = set(novel_hashes) - inferred_profile_keys
        if extra_novel_keys:
            locus_id, allele_id = min(extra_novel_keys)
            raise ValueError(
                "novel_alleles.fasta contains an allele absent from the profile: "
                f"{locus_id}/{allele_id}"
            )
    detected_tool_version, version_warnings = _native_tool_version(
        resolved_result_directory_path
    )
    (
        native_scientific_parameters,
        native_operational_parameters,
        parameter_warnings,
    ) = _native_log_parameters(
        resolved_result_directory_path,
        profile_sample_count=len(profile_rows),
        profile_locus_count=len(native_to_locus),
    )
    effective_tool_version = tool_version or detected_tool_version
    native_fingerprint = native_input_sha256 or fingerprint_chewbbaca_result_directory(
        resolved_result_directory_path
    )
    calls: list[NormalizedAlleleCall] = []
    warnings = list(version_warnings if tool_version is None else ())
    warnings.extend(parameter_warnings)
    missing_novel_hash_count = 0
    exact_hashes = exact_allele_sequence_hashes or {}
    for sample in dataset.samples:
        profile_row = profile_rows.get(sample.sample_id)
        for locus_id in source_locus_ids:
            raw_value: str | None = None
            raw_classification: str | None = None
            allele_id: str | None = None
            allele_sequence_sha256: str | None = None
            if locus_id in excluded_locus_set:
                state: FunctionalCallState = "excluded"
                raw_classification = "PREP_EXTERNAL_SCHEMA_EXCLUDED"
            elif profile_row is None:
                state = "unevaluated"
            else:
                native_header = next(
                    (
                        header
                        for header, normalized_locus_id in native_to_locus.items()
                        if normalized_locus_id == locus_id
                    ),
                    None,
                )
                if native_header is None:
                    state = "unevaluated"
                else:
                    raw_value = profile_row[native_header]
                    state, allele_id, raw_classification = classify_chewbbaca_value(
                        raw_value
                    )
                    if state == "exact" and allele_id is not None:
                        allele_sequence_sha256 = exact_hashes.get(
                            (locus_id, allele_id)
                        )
                    elif state == "novel" and allele_id is not None:
                        allele_sequence_sha256 = novel_hashes.get(
                            (locus_id, allele_id)
                        )
                        if allele_sequence_sha256 is None:
                            missing_novel_hash_count += 1
            calls.append(
                NormalizedAlleleCall(
                    dataset_id=dataset.dataset_id,
                    dataset_content_sha256=dataset.content_sha256,
                    sample_id=sample.sample_id,
                    assembly_sha256=sample.assembly_sha256,
                    scheme_id=scheme_id,
                    scheme_content_sha256=scheme_content_sha256,
                    locus_id=locus_id,
                    state=state,
                    raw_value=raw_value,
                    raw_classification=raw_classification,
                    allele_id=allele_id,
                    allele_sequence_sha256=allele_sequence_sha256,
                    coordinate_evidence=coordinate_evidence.get(
                        (sample.sample_id, locus_id)
                    ),
                    tool_id=CHEWBBACA_TOOL_ID,
                    tool_version=effective_tool_version,
                    method_identifier=CHEWBBACA_IMPORT_METHOD_IDENTIFIER,
                )
            )

    if missing_novel_hash_count:
        warnings.append(
            f"{missing_novel_hash_count} inferred calls lack a resolvable novel "
            "allele sequence hash."
        )
    sample_statuses = tuple(
        SampleTypingStatus(
            sample_id=sample.sample_id,
            state="success" if sample.sample_id in profile_rows else "unevaluated",
            cache_status="imported",
            message=(
                "Native chewBBACA profile imported."
                if sample.sample_id in profile_rows
                else "The native profile contains no row for this dataset sample."
            ),
        )
        for sample in dataset.samples
    )
    scientific_parameters = {
        **native_scientific_parameters,
        "imported_native_results": True,
        "native_input_sha256": native_fingerprint,
    }
    return FunctionalTypingResult(
        dataset_id=dataset.dataset_id,
        dataset_content_sha256=dataset.content_sha256,
        scheme_id=scheme_id,
        scheme_content_sha256=scheme_content_sha256,
        tool_id=CHEWBBACA_TOOL_ID,
        tool_version=effective_tool_version,
        method_identifier=CHEWBBACA_IMPORT_METHOD_IDENTIFIER,
        scientific_parameters_json=json.dumps(
            scientific_parameters, sort_keys=True, separators=(",", ":")
        ),
        operational_parameters_json=json.dumps(
            native_operational_parameters, sort_keys=True, separators=(",", ":")
        ),
        calls=tuple(calls),
        sample_statuses=sample_statuses,
        source_locus_ids=source_locus_ids,
        excluded_locus_ids=tuple(sorted(excluded_locus_set)),
        warnings=tuple(warnings),
        native_input_sha256=native_fingerprint,
    )


def import_chewbbaca_results(
    result_directory_path: str | Path,
    *,
    dataset: ResolvedAssemblyDataset,
    scheme_id: str,
    scheme_content_sha256: str,
    source_locus_ids: tuple[str, ...],
    excluded_locus_ids: tuple[str, ...] = (),
    exact_allele_sequence_hashes: Mapping[tuple[str, str], str] | None = None,
    result_cache: FunctionalResultCache | None = None,
    force_reparse: bool = False,
) -> CachedOperationResult[FunctionalTypingResult]:
    """Import or reuse one content-addressed native chewBBACA result matrix."""
    resolved_result_directory_path = locate_chewbbaca_result_directory(
        result_directory_path
    )
    native_input_sha256 = fingerprint_chewbbaca_result_directory(
        resolved_result_directory_path
    )
    exact_hash_mapping_bytes = json.dumps(
        [
            {
                "allele_id": allele_id,
                "locus_id": locus_id,
                "sequence_sha256": sequence_sha256,
            }
            for (locus_id, allele_id), sequence_sha256 in sorted(
                (exact_allele_sequence_hashes or {}).items()
            )
        ],
        sort_keys=True,
        separators=(",", ":"),
    ).encode("utf-8")
    exact_hash_mapping_sha256 = hashlib.sha256(
        exact_hash_mapping_bytes
    ).hexdigest()
    tool_version, _ = _native_tool_version(resolved_result_directory_path)
    identity = FunctionalOperationIdentity.create(
        operation_namespace="chewbbaca-import",
        operation_cache_version=CHEWBBACA_IMPORT_CACHE_VERSION,
        method_identifier=CHEWBBACA_IMPORT_METHOD_IDENTIFIER,
        input_scope="dataset",
        input_content_sha256=dataset.content_sha256,
        scheme_content_sha256=scheme_content_sha256,
        tool_versions={CHEWBBACA_TOOL_ID: tool_version},
        scientific_parameters={
            "dataset_id": dataset.dataset_id,
            "scheme_id": scheme_id,
            "native_input_sha256": native_input_sha256,
            "exact_allele_hash_mapping_sha256": exact_hash_mapping_sha256,
            "source_locus_ids": list(source_locus_ids),
            "excluded_locus_ids": sorted(excluded_locus_ids),
        },
    )
    return run_cached_operation(
        identity=identity,
        calculate_result=lambda: parse_chewbbaca_results(
            resolved_result_directory_path,
            dataset=dataset,
            scheme_id=scheme_id,
            scheme_content_sha256=scheme_content_sha256,
            source_locus_ids=source_locus_ids,
            excluded_locus_ids=excluded_locus_ids,
            exact_allele_sequence_hashes=exact_allele_sequence_hashes,
            native_input_sha256=native_input_sha256,
            tool_version=tool_version,
        ),
        serialize_result=serialize_functional_typing_result,
        deserialize_result=deserialize_functional_typing_result,
        result_cache=result_cache,
        force_recompute=force_reparse,
    )


def _sample_result_from_normalized(
    normalized_result: FunctionalTypingResult,
    *,
    assembly_sha256: str,
    assembly_staging_status: str,
) -> _ChewBBACASampleResult:
    """Remove dataset-local identity before persisting an assembly-scoped call."""
    return _ChewBBACASampleResult(
        assembly_sha256=assembly_sha256,
        scheme_id=normalized_result.scheme_id,
        scheme_content_sha256=normalized_result.scheme_content_sha256,
        tool_version=normalized_result.tool_version,
        method_identifier=CHEWBBACA_ALLELE_CALL_METHOD_IDENTIFIER,
        calls=tuple(
            _ChewBBACASampleCall(
                locus_id=call.locus_id,
                state=call.state,
                raw_value=call.raw_value,
                raw_classification=call.raw_classification,
                allele_id=call.allele_id,
                allele_sequence_sha256=call.allele_sequence_sha256,
                coordinate_evidence=call.coordinate_evidence,
            )
            for call in normalized_result.calls
        ),
        source_locus_ids=normalized_result.source_locus_ids,
        warnings=normalized_result.warnings,
        native_input_sha256=normalized_result.native_input_sha256 or "0" * 64,
        assembly_staging_status=assembly_staging_status,
    )


def _execute_chewbbaca_sample(
    *,
    sample,
    dataset: ResolvedAssemblyDataset,
    prepared_schema: PreparedChewBBACASchema,
    cache_root_directory_path: Path,
    identity: FunctionalOperationIdentity,
    exact_allele_sequence_hashes: Mapping[tuple[str, str], str],
    chewbbaca_executable: str | Path,
    cpu_count: int,
) -> _ChewBBACASampleResult:
    """Execute and normalize one sample without publishing a failed artifact."""
    staged_assembly = stage_assembly_for_chewbbaca(
        sample.assembly_path,
        assembly_sha256=sample.assembly_sha256,
        cache_root_directory_path=cache_root_directory_path,
    )
    work_parent_path = cache_root_directory_path / "work"
    work_parent_path.mkdir(parents=True, exist_ok=True)
    temporary_run_path = Path(
        tempfile.mkdtemp(prefix=".chewbbaca-", dir=work_parent_path)
    )
    input_directory_path = temporary_run_path / "input"
    input_directory_path.mkdir()
    input_assembly_path = input_directory_path / f"{sample.sample_id}.fasta"
    input_assembly_path.symlink_to(staged_assembly.assembly_file_path)
    input_list_path = temporary_run_path / "assemblies.txt"
    input_list_path.write_text(f"{input_assembly_path}\n", encoding="utf-8")
    native_output_path = temporary_run_path / "output"
    command = (
        str(chewbbaca_executable),
        "AlleleCall",
        "-i",
        str(input_list_path),
        "-g",
        str(prepared_schema.prepared_schema_directory_path),
        "-o",
        str(native_output_path),
        "--cpu",
        str(cpu_count),
        "--mode",
        "4",
        "--pm",
        "single",
        "--no-inferred",
        "--output-novel",
        "--output-missing",
    )
    try:
        _run_chewbbaca_command(
            command,
            operation_name=f"chewBBACA AlleleCall for {sample.sample_id}",
        )
        resolved_native_result_path = locate_chewbbaca_result_directory(
            native_output_path
        )
        one_sample_dataset = replace(dataset, samples=(sample,))
        normalized_result = parse_chewbbaca_results(
            resolved_native_result_path,
            dataset=one_sample_dataset,
            scheme_id=prepared_schema.scheme_id,
            scheme_content_sha256=prepared_schema.source_scheme_sha256,
            source_locus_ids=prepared_schema.source_locus_ids,
            excluded_locus_ids=prepared_schema.excluded_locus_ids,
            exact_allele_sequence_hashes=exact_allele_sequence_hashes,
            tool_version=prepared_schema.tool_versions.chewbbaca,
        )
        sample_result = _sample_result_from_normalized(
            normalized_result,
            assembly_sha256=sample.assembly_sha256,
            assembly_staging_status=(
                "direct plain FASTA input"
                if not staged_assembly.materialized
                else (
                    "reused content-addressed decompression"
                    if staged_assembly.reused
                    else "created content-addressed decompression"
                )
            ),
        )
        native_result_target_path = (
            cache_root_directory_path
            / "native-results"
            / CHEWBBACA_TOOL_ID
            / identity.cache_key
        )
        native_result_target_path.parent.mkdir(parents=True, exist_ok=True)
        if native_result_target_path.exists():
            shutil.rmtree(native_result_target_path)
        resolved_native_result_path.rename(native_result_target_path)
        return sample_result
    finally:
        shutil.rmtree(temporary_run_path, ignore_errors=True)


def run_chewbbaca_dataset(
    dataset: ResolvedAssemblyDataset,
    prepared_schema: PreparedChewBBACASchema,
    *,
    cache_root_directory_path: str | Path,
    result_cache: FunctionalResultCache | None = None,
    chewbbaca_executable: str | Path = "chewBBACA.py",
    cpu_count: int | None = None,
    force_recompute: bool = False,
    on_progress: TypingProgressCallback | None = None,
) -> FunctionalTypingResult:
    """Run or reuse chewBBACA calls per assembly, optionally reporting progress."""
    total = len(dataset.samples)
    resolved_cpu_count = resolve_worker_count(cpu_count)
    cache_root = Path(cache_root_directory_path).expanduser().resolve()
    cache = result_cache or FunctionalResultCache(cache_root)
    scientific_parameters = {
        "allele_call_mode": 4,
        "no_inferred": True,
        "output_missing": True,
        "output_novel": True,
        "prepared_schema_identity": prepared_schema.preparation_identity,
        "prodigal_mode": "single",
        "schema_parameters": json.loads(
            prepared_schema.scientific_parameters_json
        ),
    }
    scientific_parameters_json = json.dumps(
        scientific_parameters, sort_keys=True, separators=(",", ":")
    )
    operational_parameters_json = json.dumps(
        {"cpu_count": resolved_cpu_count}, sort_keys=True, separators=(",", ":")
    )
    all_calls: list[NormalizedAlleleCall] = []
    statuses: list[SampleTypingStatus] = []
    warnings = list(prepared_schema.warnings)
    exact_allele_sequence_hashes: dict[tuple[str, str], str] | None = None

    for sample_number, sample in enumerate(dataset.samples, 1):
        if on_progress is not None:
            on_progress(
                sample_number - 1, total,
                f"chewBBACA: running or reusing calls for {sample.sample_id!r}",
            )
        identity = FunctionalOperationIdentity.create(
            operation_namespace="chewbbaca-allele-call",
            operation_cache_version=CHEWBBACA_ALLELE_CALL_CACHE_VERSION,
            method_identifier=CHEWBBACA_ALLELE_CALL_METHOD_IDENTIFIER,
            input_scope="assembly",
            input_content_sha256=sample.assembly_sha256,
            scheme_content_sha256=prepared_schema.source_scheme_sha256,
            tool_versions=prepared_schema.tool_versions.as_mapping(),
            scientific_parameters=scientific_parameters,
        )

        def calculate_sample_result(
            sample_to_calculate: ResolvedAssemblySample = sample,
            identity_to_calculate: FunctionalOperationIdentity = identity,
        ) -> _ChewBBACASampleResult:
            nonlocal exact_allele_sequence_hashes
            schema_lock_path = _prepared_schema_lock_path(
                prepared_schema.prepared_schema_directory_path.parent,
                prepared_schema.preparation_identity,
            )
            with _exclusive_file_lock(schema_lock_path):
                if exact_allele_sequence_hashes is None:
                    exact_allele_sequence_hashes = (
                        create_prepared_allele_sequence_hashes(prepared_schema)
                    )
                return _execute_chewbbaca_sample(
                    sample=sample_to_calculate,
                    dataset=dataset,
                    prepared_schema=prepared_schema,
                    cache_root_directory_path=cache_root,
                    identity=identity_to_calculate,
                    exact_allele_sequence_hashes=exact_allele_sequence_hashes,
                    chewbbaca_executable=chewbbaca_executable,
                    cpu_count=resolved_cpu_count,
                )

        try:
            cached_result = run_cached_operation(
                identity=identity,
                calculate_result=calculate_sample_result,
                serialize_result=_serialize_sample_result,
                deserialize_result=_deserialize_sample_result,
                result_cache=cache,
                force_recompute=force_recompute,
            )
        except (OSError, RuntimeError, ValueError) as error:
            error_message = str(error)
            statuses.append(
                SampleTypingStatus(
                    sample_id=sample.sample_id,
                    state="tool_failure",
                    cache_status="not_cached",
                    message=error_message,
                )
            )
            warnings.append(
                f"chewBBACA failed for {sample.sample_id}; the sample is "
                "represented as tool_failure. See the live execution status "
                "for local diagnostics."
            )
            for locus_id in prepared_schema.source_locus_ids:
                excluded = locus_id in prepared_schema.excluded_locus_ids
                all_calls.append(
                    NormalizedAlleleCall(
                        dataset_id=dataset.dataset_id,
                        dataset_content_sha256=dataset.content_sha256,
                        sample_id=sample.sample_id,
                        assembly_sha256=sample.assembly_sha256,
                        scheme_id=prepared_schema.scheme_id,
                        scheme_content_sha256=prepared_schema.source_scheme_sha256,
                        locus_id=locus_id,
                        state="excluded" if excluded else "tool_failure",
                        raw_value=None,
                        raw_classification=(
                            "PREP_EXTERNAL_SCHEMA_EXCLUDED"
                            if excluded
                            else "TOOL_FAILURE"
                        ),
                        tool_id=CHEWBBACA_TOOL_ID,
                        tool_version=prepared_schema.tool_versions.chewbbaca,
                        method_identifier=CHEWBBACA_ALLELE_CALL_METHOD_IDENTIFIER,
                    )
                )
            if on_progress is not None:
                on_progress(
                    sample_number, total,
                    f"chewBBACA: {sample.sample_id!r}: tool_failure (not_cached)",
                )
            continue

        sample_result = cached_result.result
        if (
            sample_result.assembly_sha256 != sample.assembly_sha256
            or sample_result.scheme_id != prepared_schema.scheme_id
            or sample_result.scheme_content_sha256
            != prepared_schema.source_scheme_sha256
            or sample_result.tool_version
            != prepared_schema.tool_versions.chewbbaca
            or sample_result.method_identifier
            != CHEWBBACA_ALLELE_CALL_METHOD_IDENTIFIER
            or sample_result.source_locus_ids
            != prepared_schema.source_locus_ids
        ):
            raise ValueError("cached chewBBACA sample result has mismatched identity")
        statuses.append(
            SampleTypingStatus(
                sample_id=sample.sample_id,
                state="success",
                cache_status=cached_result.cache_status,
                message=(
                    f"{cached_result.message} Assembly staging was not needed."
                    if cached_result.cache_status == "hit"
                    else (
                        f"{cached_result.message} Assembly staging: "
                        f"{sample_result.assembly_staging_status}."
                    )
                ),
            )
        )
        warnings.extend(sample_result.warnings)
        for sample_call in sample_result.calls:
            all_calls.append(
                NormalizedAlleleCall(
                    dataset_id=dataset.dataset_id,
                    dataset_content_sha256=dataset.content_sha256,
                    sample_id=sample.sample_id,
                    assembly_sha256=sample.assembly_sha256,
                    scheme_id=prepared_schema.scheme_id,
                    scheme_content_sha256=prepared_schema.source_scheme_sha256,
                    locus_id=sample_call.locus_id,
                    state=sample_call.state,
                    raw_value=sample_call.raw_value,
                    raw_classification=sample_call.raw_classification,
                    allele_id=sample_call.allele_id,
                    allele_sequence_sha256=sample_call.allele_sequence_sha256,
                    coordinate_evidence=sample_call.coordinate_evidence,
                    tool_id=CHEWBBACA_TOOL_ID,
                    tool_version=prepared_schema.tool_versions.chewbbaca,
                    method_identifier=CHEWBBACA_ALLELE_CALL_METHOD_IDENTIFIER,
                )
            )
        if on_progress is not None:
            on_progress(
                sample_number, total,
                f"chewBBACA: {sample.sample_id!r}: success ({cached_result.cache_status})",
            )

    return FunctionalTypingResult(
        dataset_id=dataset.dataset_id,
        dataset_content_sha256=dataset.content_sha256,
        scheme_id=prepared_schema.scheme_id,
        scheme_content_sha256=prepared_schema.source_scheme_sha256,
        tool_id=CHEWBBACA_TOOL_ID,
        tool_version=prepared_schema.tool_versions.chewbbaca,
        method_identifier=CHEWBBACA_ALLELE_CALL_METHOD_IDENTIFIER,
        scientific_parameters_json=scientific_parameters_json,
        operational_parameters_json=operational_parameters_json,
        calls=tuple(all_calls),
        sample_statuses=tuple(statuses),
        source_locus_ids=prepared_schema.source_locus_ids,
        excluded_locus_ids=prepared_schema.excluded_locus_ids,
        warnings=tuple(dict.fromkeys(warnings)),
        prepared_scheme_identity=prepared_schema.preparation_identity,
    )
