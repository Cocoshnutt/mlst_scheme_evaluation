"""Resolve assembly inputs into one validated functional dataset contract.

The functional notebook supports repository examples, user assembly
directories, and explicit genome-set manifests.  This module keeps those
input-specific details at the boundary and returns the same immutable dataset
type for downstream typing tools and analyses.
"""

import gzip
import hashlib
import json
import tomllib
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

from functional.cache import FileChecksumCache, calculate_file_sha256
from functional.manifest import (
    GenomeRecord,
    GenomeSetManifest,
    load_genome_set_manifest,
    validate_genome_set_manifest,
)
from scheme.fasta import (
    FASTA_FILENAME_SUFFIXES,
    find_locus_fasta_paths,
    remove_fasta_filename_suffix,
)

DATASET_FINGERPRINT_VERSION = 1
DEFAULT_EXAMPLE_DATASET_ID = "yersinia"
REPOSITORY_ROOT_DIRECTORY = Path(__file__).resolve().parents[1]

type DatasetInputMode = Literal["example", "directory", "manifest"]
type DatasetIssueSeverity = Literal["error", "warning"]
type DatasetChecksumStatus = Literal[
    "uncached", "hit", "miss", "forced_recompute"
]

__all__ = [
    "DATASET_FINGERPRINT_VERSION",
    "DEFAULT_EXAMPLE_DATASET_ID",
    "AssemblySampleMetadata",
    "DatasetIssue",
    "DatasetResolution",
    "ExampleDatasetDefinition",
    "ResolvedAssemblyDataset",
    "ResolvedAssemblySample",
    "create_dataset_content_fingerprint",
    "get_example_dataset_definition",
    "get_example_dataset_definitions",
    "resolve_assembly_directory",
    "resolve_example_dataset",
    "resolve_genome_set_manifest",
    "resolve_user_input_path",
]


@dataclass(frozen=True)
class AssemblySampleMetadata:
    """Available manifest metadata for one sample.

    Directory-discovered samples use an empty instance.  Explicit ``unknown``
    values from a manifest are preserved rather than silently inferred.
    """

    scientific_name: str | None = None
    taxonomy_identifier: str | None = None
    assembly_accession: str | None = None
    source_url: str | None = None
    retrieved_date: str | None = None
    assembly_level: str | None = None
    contig_count: int | None = None
    total_length_bp: int | None = None
    n50_bp: int | None = None
    completeness_percentage: float | None = None
    contamination_percentage: float | None = None
    lineage: str | None = None
    inclusion_rationale: str | None = None
    source_license: str | None = None
    source_citation: str | None = None
    notes: str | None = None


@dataclass(frozen=True)
class ResolvedAssemblySample:
    """One accessible assembly with its content identity and metadata."""

    sample_id: str
    assembly_path: Path
    assembly_sha256: str
    metadata: AssemblySampleMetadata
    checksum_cache_status: DatasetChecksumStatus = "uncached"


@dataclass(frozen=True)
class ResolvedAssemblyDataset:
    """A valid assembly collection independent of its original input mode."""

    dataset_id: str
    content_sha256: str
    samples: tuple[ResolvedAssemblySample, ...]
    title: str | None = None
    description: str | None = None
    scheme_id: str | None = None
    dataset_version: str | None = None
    provenance_status: str | None = None
    manifest_path: Path | None = None
    manifest_sha256: str | None = None


@dataclass(frozen=True)
class DatasetIssue:
    """One deterministic dataset validation error or warning."""

    severity: DatasetIssueSeverity
    code: str
    location: str
    message: str


@dataclass(frozen=True)
class DatasetResolution:
    """Resolution result used for previews and downstream execution gating."""

    input_mode: DatasetInputMode
    source_path: Path
    dataset_id: str
    resolved_samples: tuple[ResolvedAssemblySample, ...]
    issues: tuple[DatasetIssue, ...]
    dataset: ResolvedAssemblyDataset | None
    manifest: GenomeSetManifest | None = None

    @property
    def error_count(self) -> int:
        """Return the number of findings that prevent downstream execution."""
        return sum(issue.severity == "error" for issue in self.issues)

    @property
    def warning_count(self) -> int:
        """Return the number of non-blocking findings."""
        return sum(issue.severity == "warning" for issue in self.issues)

    @property
    def is_valid(self) -> bool:
        """Return whether a complete normalized dataset is available."""
        return self.dataset is not None and self.error_count == 0

    @property
    def checksum_cache_hit_count(self) -> int:
        """Return the number of assembly digests reused without rereading bytes."""
        return sum(
            sample.checksum_cache_status == "hit"
            for sample in self.resolved_samples
        )

    @property
    def checksum_cache_miss_count(self) -> int:
        """Return the number of assembly digests calculated on ordinary misses."""
        return sum(
            sample.checksum_cache_status in {"miss", "uncached"}
            for sample in self.resolved_samples
        )

    @property
    def checksum_forced_recompute_count(self) -> int:
        """Return the number of assembly digests intentionally recalculated."""
        return sum(
            sample.checksum_cache_status == "forced_recompute"
            for sample in self.resolved_samples
        )


@dataclass(frozen=True)
class ExampleDatasetDefinition:
    """Repository paths needed to resolve or provision one example."""

    example_id: str
    title: str
    manifest_path: Path
    atb_source_path: Path
    assembly_directory_path: Path


def _example_definition(example_id: str, title: str) -> ExampleDatasetDefinition:
    """Create one definition from the repository example layout."""
    example_directory_path = (
        REPOSITORY_ROOT_DIRECTORY / "examples" / "functional_datasets" / example_id
    )
    return ExampleDatasetDefinition(
        example_id=example_id,
        title=title,
        manifest_path=example_directory_path / "genome-set.toml",
        atb_source_path=example_directory_path / "atb-source.tsv",
        assembly_directory_path=(
            REPOSITORY_ROOT_DIRECTORY
            / ".cache"
            / "functional"
            / "datasets"
            / example_id
            / "assemblies"
        ),
    )


_EXAMPLE_DATASET_DEFINITIONS = (
    _example_definition("yersinia", "Yersinia example"),
    _example_definition("corynebacterium", "Corynebacterium example"),
)


def get_example_dataset_definitions() -> tuple[ExampleDatasetDefinition, ...]:
    """Return documented examples in stable display order."""
    return _EXAMPLE_DATASET_DEFINITIONS


def get_example_dataset_definition(example_id: str) -> ExampleDatasetDefinition:
    """Return one documented example or raise an actionable value error."""
    normalized_example_id = example_id.strip().lower()
    for definition in _EXAMPLE_DATASET_DEFINITIONS:
        if definition.example_id == normalized_example_id:
            return definition
    available_ids = ", ".join(
        definition.example_id for definition in _EXAMPLE_DATASET_DEFINITIONS
    )
    raise ValueError(
        f"Unknown example dataset {example_id!r}; choose one of: {available_ids}."
    )


def resolve_user_input_path(
    input_path: str | Path,
    *,
    base_directory_path: str | Path | None = None,
) -> Path:
    """Resolve absolute paths directly and relative paths from a stable base.

    The repository root is the default base so notebook startup location does
    not change the meaning of a submitted path.  Tests and other callers may
    provide a different explicit base.
    """
    expanded_input_path = Path(input_path).expanduser()
    if expanded_input_path.is_absolute():
        return expanded_input_path.resolve()
    base_path = (
        Path(base_directory_path).expanduser().resolve()
        if base_directory_path is not None
        else REPOSITORY_ROOT_DIRECTORY
    )
    return (base_path / expanded_input_path).resolve()


def _optional_text(value: str) -> str | None:
    """Return non-empty manifest text while preserving explicit unknowns."""
    return value if value else None


def _metadata_from_genome(genome: GenomeRecord) -> AssemblySampleMetadata:
    """Project a manifest record into input-mode-independent metadata."""
    return AssemblySampleMetadata(
        scientific_name=_optional_text(genome.scientific_name),
        taxonomy_identifier=_optional_text(genome.taxonomy_identifier),
        assembly_accession=_optional_text(genome.assembly_accession),
        source_url=_optional_text(genome.source_url),
        retrieved_date=_optional_text(genome.retrieved_date),
        assembly_level=_optional_text(genome.assembly_level),
        contig_count=genome.contig_count,
        total_length_bp=genome.total_length_bp,
        n50_bp=genome.n50_bp,
        completeness_percentage=genome.completeness_percentage,
        contamination_percentage=genome.contamination_percentage,
        lineage=_optional_text(genome.lineage),
        inclusion_rationale=_optional_text(genome.inclusion_rationale),
        source_license=_optional_text(genome.source_license),
        source_citation=_optional_text(genome.source_citation),
        notes=_optional_text(genome.notes),
    )


def _is_recognized_fasta_path(assembly_path: Path) -> bool:
    """Return whether a path name has a shared recognized FASTA suffix."""
    return assembly_path.name.lower().endswith(FASTA_FILENAME_SUFFIXES)


def _validate_identifier(identifier: str) -> str | None:
    """Return an identifier problem, or ``None`` when it is stable and safe."""
    if not identifier:
        return "The identifier is empty."
    if identifier.upper().startswith("TODO"):
        return "Replace the placeholder with a stable identifier."
    if identifier != identifier.strip():
        return "Remove leading or trailing whitespace from the identifier."
    if identifier in {".", ".."} or "/" in identifier or "\\" in identifier:
        return "Use an identifier without path separators or dot path segments."
    if any(ord(character) < 32 or ord(character) == 127 for character in identifier):
        return "Remove control characters from the identifier."
    return None


def _validate_fasta_prefix(file_path: Path) -> str | None:
    """Check that a plain or gzip assembly opens with a FASTA header.

    Only a bounded prefix is decompressed.  Full sequence parsing belongs to
    typing tools, while content identity is calculated from the stored bytes.
    """
    maximum_prefix_bytes = 1024 * 1024
    consumed_bytes = 0
    open_function = gzip.open if file_path.name.lower().endswith(".gz") else open
    try:
        with open_function(file_path, "rb") as fasta_file:
            while consumed_bytes < maximum_prefix_bytes:
                fasta_line = fasta_file.readline(
                    maximum_prefix_bytes - consumed_bytes + 1
                )
                if not fasta_line:
                    break
                consumed_bytes += len(fasta_line)
                if consumed_bytes > maximum_prefix_bytes:
                    break
                stripped_line = fasta_line.strip()
                if stripped_line:
                    if stripped_line.startswith(b">"):
                        return None
                    return "The first non-empty FASTA line is not a header."
    except (OSError, EOFError) as error:
        return f"The assembly cannot be opened as FASTA: {error}"
    return "The assembly contains no FASTA header in its first 1 MiB."


def create_dataset_content_fingerprint(
    samples: tuple[ResolvedAssemblySample, ...],
) -> str:
    """Identify a sample-to-content mapping independently of filesystem paths.

    Dataset labels, source paths, display metadata, and tuple order are not
    scientific input identity.  Sample identifiers are included because
    functional results are keyed by them.
    """
    fingerprint_payload = {
        "fingerprint_version": DATASET_FINGERPRINT_VERSION,
        "samples": [
            {
                "sample_id": sample.sample_id,
                "assembly_sha256": sample.assembly_sha256,
            }
            for sample in sorted(samples, key=lambda sample: sample.sample_id)
        ],
    }
    canonical_payload = json.dumps(
        fingerprint_payload,
        sort_keys=True,
        separators=(",", ":"),
    ).encode("utf-8")
    return hashlib.sha256(canonical_payload).hexdigest()


def _resolve_sample(
    *,
    sample_id: str,
    assembly_path: Path,
    metadata: AssemblySampleMetadata,
    location: str,
    expected_sha256: str | None,
    issues: list[DatasetIssue],
    checksum_cache: FileChecksumCache | None,
    force_rehash: bool,
) -> ResolvedAssemblySample | None:
    """Validate and hash one assembly, accumulating actionable findings."""
    identifier_problem = _validate_identifier(sample_id)
    if identifier_problem is not None:
        issues.append(
            DatasetIssue(
                severity="error",
                code="invalid_sample_id",
                location=f"{location}.sample_id",
                message=identifier_problem,
            )
        )

    resolved_assembly_path = assembly_path.expanduser().resolve()
    if not resolved_assembly_path.exists():
        issues.append(
            DatasetIssue(
                severity="error",
                code="missing_assembly",
                location=f"{location}.assembly_path",
                message=f"Assembly file does not exist: {resolved_assembly_path}",
            )
        )
        return None
    if not resolved_assembly_path.is_file():
        issues.append(
            DatasetIssue(
                severity="error",
                code="assembly_not_file",
                location=f"{location}.assembly_path",
                message=f"Assembly path is not a regular file: {resolved_assembly_path}",
            )
        )
        return None
    if not _is_recognized_fasta_path(resolved_assembly_path):
        issues.append(
            DatasetIssue(
                severity="error",
                code="unsupported_assembly_suffix",
                location=f"{location}.assembly_path",
                message=(
                    "Use .fa, .fas, .fna, .fasta, or a corresponding "
                    "gzip-compressed filename."
                ),
            )
        )
        return None

    fasta_problem = _validate_fasta_prefix(resolved_assembly_path)
    if fasta_problem is not None:
        issues.append(
            DatasetIssue(
                severity="error",
                code="invalid_fasta",
                location=f"{location}.assembly_path",
                message=fasta_problem,
            )
        )
        return None
    try:
        if checksum_cache is None:
            actual_sha256 = calculate_file_sha256(resolved_assembly_path)
            checksum_cache_status: DatasetChecksumStatus = "uncached"
        else:
            checksum_result = checksum_cache.get_checksum(
                resolved_assembly_path,
                force_recompute=force_rehash,
            )
            actual_sha256 = checksum_result.sha256
            checksum_cache_status = checksum_result.status
    except OSError as error:
        issues.append(
            DatasetIssue(
                severity="error",
                code="unreadable_assembly",
                location=f"{location}.assembly_path",
                message=f"Cannot read assembly bytes: {error}",
            )
        )
        return None

    if expected_sha256 is not None and actual_sha256 != expected_sha256.lower():
        issues.append(
            DatasetIssue(
                severity="error",
                code="assembly_checksum_mismatch",
                location=f"{location}.assembly_sha256",
                message=(
                    f"Expected {expected_sha256.lower()}, calculated {actual_sha256}."
                ),
            )
        )
    return ResolvedAssemblySample(
        sample_id=sample_id,
        assembly_path=resolved_assembly_path,
        assembly_sha256=actual_sha256,
        metadata=metadata,
        checksum_cache_status=checksum_cache_status,
    )


def _checkpoint_checksum_cache(
    checksum_cache: FileChecksumCache | None,
    issues: list[DatasetIssue],
) -> None:
    """Persist staged digests and surface non-fatal cache recovery feedback."""
    if checksum_cache is None:
        return
    if checksum_cache.load_status == "invalid":
        issues.append(
            DatasetIssue(
                severity="warning",
                code="checksum_cache_rebuilt",
                location="checksum_cache",
                message=(
                    "The checksum cache was unreadable or incompatible; its "
                    "entries were ignored and available digests were recalculated."
                ),
            )
        )
    if not checksum_cache.checkpoint():
        issues.append(
            DatasetIssue(
                severity="warning",
                code="checksum_cache_write_failed",
                location="checksum_cache",
                message=(
                    "Assembly validation succeeded, but checksum reuse could not "
                    f"be persisted: {checksum_cache.last_write_error}"
                ),
            )
        )


def _append_entry_duplicate_issues(
    entries: tuple[tuple[str, Path, str], ...],
    issues: list[DatasetIssue],
) -> None:
    """Reject duplicate identifiers and resolved paths, even when files are missing."""
    seen_identifiers: dict[str, int] = {}
    seen_paths: dict[Path, int] = {}
    for entry_index, (sample_id, assembly_path, location) in enumerate(entries):
        if sample_id and sample_id in seen_identifiers:
            issues.append(
                DatasetIssue(
                    severity="error",
                    code="duplicate_sample_id",
                    location=f"{location}.sample_id",
                    message=(
                        f"Duplicate sample identifier {sample_id!r}; first used by "
                        f"entry {seen_identifiers[sample_id]}."
                    ),
                )
            )
        elif sample_id:
            seen_identifiers[sample_id] = entry_index

        resolved_assembly_path = assembly_path.expanduser().resolve()
        if resolved_assembly_path in seen_paths:
            issues.append(
                DatasetIssue(
                    severity="error",
                    code="duplicate_assembly_path",
                    location=f"{location}.assembly_path",
                    message=(
                        "The resolved assembly path is already used by entry "
                        f"{seen_paths[resolved_assembly_path]}."
                    ),
                )
            )
        else:
            seen_paths[resolved_assembly_path] = entry_index


def _append_duplicate_content_warnings(
    samples: tuple[ResolvedAssemblySample, ...],
    issues: list[DatasetIssue],
) -> None:
    """Warn when distinct entries resolve to identical stored assembly bytes."""
    seen_checksums: dict[str, int] = {}
    for sample_index, sample in enumerate(samples):
        location = f"samples[{sample_index}]"
        if sample.assembly_sha256 in seen_checksums:
            issues.append(
                DatasetIssue(
                    severity="warning",
                    code="duplicate_assembly_content",
                    location=f"{location}.assembly_sha256",
                    message=(
                        "Assembly content is identical to "
                        f"samples[{seen_checksums[sample.assembly_sha256]}]; verify "
                        "that this is an intentional replicate."
                    ),
                )
            )
        else:
            seen_checksums[sample.assembly_sha256] = sample_index


def _sort_samples(
    samples: list[ResolvedAssemblySample],
) -> tuple[ResolvedAssemblySample, ...]:
    """Return a deterministic order independent of discovery or manifest order."""
    return tuple(
        sorted(
            samples,
            key=lambda sample: (sample.sample_id, sample.assembly_path.as_posix()),
        )
    )


def _dataset_if_valid(
    *,
    dataset_id: str,
    samples: tuple[ResolvedAssemblySample, ...],
    issues: list[DatasetIssue],
    title: str | None = None,
    description: str | None = None,
    scheme_id: str | None = None,
    dataset_version: str | None = None,
    provenance_status: str | None = None,
    manifest_path: Path | None = None,
    manifest_sha256: str | None = None,
) -> ResolvedAssemblyDataset | None:
    """Construct the execution value only when no blocking issue remains."""
    if any(issue.severity == "error" for issue in issues) or not samples:
        return None
    return ResolvedAssemblyDataset(
        dataset_id=dataset_id,
        content_sha256=create_dataset_content_fingerprint(samples),
        samples=samples,
        title=title,
        description=description,
        scheme_id=scheme_id,
        dataset_version=dataset_version,
        provenance_status=provenance_status,
        manifest_path=manifest_path,
        manifest_sha256=manifest_sha256,
    )


def resolve_assembly_directory(
    assembly_directory_path: str | Path,
    *,
    dataset_id: str | None = None,
    base_directory_path: str | Path | None = None,
    checksum_cache: FileChecksumCache | None = None,
    force_rehash: bool = False,
) -> DatasetResolution:
    """Recursively discover and normalize assemblies from a directory."""
    resolved_directory_path = resolve_user_input_path(
        assembly_directory_path,
        base_directory_path=base_directory_path,
    )
    resolved_dataset_id = (
        dataset_id.strip() if dataset_id is not None else resolved_directory_path.name
    )
    issues: list[DatasetIssue] = []
    identifier_problem = _validate_identifier(resolved_dataset_id)
    if identifier_problem is not None:
        issues.append(
            DatasetIssue(
                severity="error",
                code="invalid_dataset_id",
                location="dataset_id",
                message=identifier_problem,
            )
        )
    if not resolved_directory_path.exists():
        issues.append(
            DatasetIssue(
                severity="error",
                code="missing_directory",
                location="assembly_directory",
                message=f"Directory does not exist: {resolved_directory_path}",
            )
        )
    elif not resolved_directory_path.is_dir():
        issues.append(
            DatasetIssue(
                severity="error",
                code="not_a_directory",
                location="assembly_directory",
                message=f"Path is not a directory: {resolved_directory_path}",
            )
        )

    assembly_paths = (
        find_locus_fasta_paths(resolved_directory_path)
        if resolved_directory_path.is_dir()
        else ()
    )
    if resolved_directory_path.is_dir() and not assembly_paths:
        issues.append(
            DatasetIssue(
                severity="error",
                code="no_assemblies",
                location="assembly_directory",
                message="No recognized FASTA assembly files were found recursively.",
            )
        )

    directory_entries = tuple(
        (
            remove_fasta_filename_suffix(assembly_path.name),
            assembly_path,
            f"assemblies[{assembly_index}]",
        )
        for assembly_index, assembly_path in enumerate(assembly_paths)
    )
    _append_entry_duplicate_issues(directory_entries, issues)
    resolved_samples: list[ResolvedAssemblySample] = []
    for sample_id, assembly_path, location in directory_entries:
        resolved_sample = _resolve_sample(
            sample_id=sample_id,
            assembly_path=assembly_path,
            metadata=AssemblySampleMetadata(),
            location=location,
            expected_sha256=None,
            issues=issues,
            checksum_cache=checksum_cache,
            force_rehash=force_rehash,
        )
        if resolved_sample is not None:
            resolved_samples.append(resolved_sample)

    samples = _sort_samples(resolved_samples)
    _checkpoint_checksum_cache(checksum_cache, issues)
    _append_duplicate_content_warnings(samples, issues)
    dataset = _dataset_if_valid(
        dataset_id=resolved_dataset_id,
        samples=samples,
        issues=issues,
    )
    return DatasetResolution(
        input_mode="directory",
        source_path=resolved_directory_path,
        dataset_id=resolved_dataset_id,
        resolved_samples=samples,
        issues=tuple(issues),
        dataset=dataset,
    )


def _manifest_load_failure(
    manifest_path: Path,
    error: Exception,
    *,
    input_mode: DatasetInputMode,
) -> DatasetResolution:
    """Create a non-throwing result for a manifest that cannot be loaded."""
    return DatasetResolution(
        input_mode=input_mode,
        source_path=manifest_path,
        dataset_id="",
        resolved_samples=(),
        issues=(
            DatasetIssue(
                severity="error",
                code="manifest_load_failed",
                location="manifest_path",
                message=f"Cannot load genome-set manifest: {error}",
            ),
        ),
        dataset=None,
    )


def _resolve_loaded_manifest(
    manifest: GenomeSetManifest,
    *,
    input_mode: DatasetInputMode,
    checksum_cache: FileChecksumCache | None,
    force_rehash: bool,
) -> DatasetResolution:
    """Normalize one already loaded manifest and verify its assembly bytes."""
    manifest_validation = validate_genome_set_manifest(manifest)
    issues = [
        DatasetIssue(
            severity=issue.severity,
            code="manifest_validation",
            location=issue.location,
            message=issue.message,
        )
        for issue in manifest_validation.issues
        if not issue.location.endswith(".local_path")
        and not (
            issue.location.endswith(".genome_id")
            and issue.message.startswith("Duplicate genome identifier")
        )
    ]
    manifest_entries: list[tuple[str, Path, str]] = []
    for genome_index, genome in enumerate(manifest.genomes):
        assembly_path = Path(genome.local_path).expanduser()
        if not assembly_path.is_absolute():
            assembly_path = manifest.manifest_path.parent / assembly_path
        manifest_entries.append(
            (genome.genome_id, assembly_path, f"genomes[{genome_index}]")
        )
    _append_entry_duplicate_issues(tuple(manifest_entries), issues)

    resolved_samples: list[ResolvedAssemblySample] = []
    for genome, entry in zip(manifest.genomes, manifest_entries, strict=True):
        _, assembly_path, location = entry
        expected_sha256 = (
            genome.sha256
            if len(genome.sha256) == 64
            and all(
                character in "0123456789abcdefABCDEF"
                for character in genome.sha256
            )
            else None
        )
        resolved_sample = _resolve_sample(
            sample_id=genome.genome_id,
            assembly_path=assembly_path,
            metadata=_metadata_from_genome(genome),
            location=location,
            expected_sha256=expected_sha256,
            issues=issues,
            checksum_cache=checksum_cache,
            force_rehash=force_rehash,
        )
        if resolved_sample is not None:
            resolved_samples.append(resolved_sample)

    samples = _sort_samples(resolved_samples)
    _checkpoint_checksum_cache(checksum_cache, issues)
    _append_duplicate_content_warnings(samples, issues)
    dataset = _dataset_if_valid(
        dataset_id=manifest.dataset_id,
        samples=samples,
        issues=issues,
        title=_optional_text(manifest.title),
        description=_optional_text(manifest.description),
        scheme_id=_optional_text(manifest.scheme_id),
        dataset_version=_optional_text(manifest.dataset_version),
        provenance_status=_optional_text(manifest.provenance_status),
        manifest_path=manifest.manifest_path,
        manifest_sha256=manifest.manifest_sha256,
    )
    return DatasetResolution(
        input_mode=input_mode,
        source_path=manifest.manifest_path,
        dataset_id=manifest.dataset_id,
        resolved_samples=samples,
        issues=tuple(issues),
        dataset=dataset,
        manifest=manifest,
    )


def resolve_genome_set_manifest(
    manifest_file_path: str | Path,
    *,
    base_directory_path: str | Path | None = None,
    checksum_cache: FileChecksumCache | None = None,
    force_rehash: bool = False,
) -> DatasetResolution:
    """Load, validate, checksum, and normalize a TOML genome-set manifest."""
    resolved_manifest_path = resolve_user_input_path(
        manifest_file_path,
        base_directory_path=base_directory_path,
    )
    try:
        manifest = load_genome_set_manifest(resolved_manifest_path)
    except (OSError, UnicodeDecodeError, tomllib.TOMLDecodeError) as error:
        return _manifest_load_failure(
            resolved_manifest_path,
            error,
            input_mode="manifest",
        )
    return _resolve_loaded_manifest(
        manifest,
        input_mode="manifest",
        checksum_cache=checksum_cache,
        force_rehash=force_rehash,
    )


def resolve_example_dataset(
    example_id: str,
    *,
    checksum_cache: FileChecksumCache | None = None,
    force_rehash: bool = False,
) -> DatasetResolution:
    """Resolve a documented example without downloading missing assemblies."""
    definition = get_example_dataset_definition(example_id)
    try:
        manifest = load_genome_set_manifest(definition.manifest_path)
    except (OSError, UnicodeDecodeError, tomllib.TOMLDecodeError) as error:
        return _manifest_load_failure(
            definition.manifest_path,
            error,
            input_mode="example",
        )
    return _resolve_loaded_manifest(
        manifest,
        input_mode="example",
        checksum_cache=checksum_cache,
        force_rehash=force_rehash,
    )
