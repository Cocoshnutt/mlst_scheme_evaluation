"""Tool-independent functional allele calls and summary calculations."""

from __future__ import annotations

import json
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from typing import TYPE_CHECKING, Literal

if TYPE_CHECKING:
    from functional.dataset import ResolvedAssemblyDataset

type FunctionalCallState = Literal[
    "exact",
    "novel",
    "missing",
    "absent",
    "partial",
    "multicopy",
    "tool_failure",
    "excluded",
    "unevaluated",
]
type SampleTypingState = Literal["success", "tool_failure", "unevaluated"]

FUNCTIONAL_CALL_RESULT_VERSION = 1
FUNCTIONAL_CALL_STATES: tuple[FunctionalCallState, ...] = (
    "exact",
    "novel",
    "missing",
    "absent",
    "partial",
    "multicopy",
    "tool_failure",
    "excluded",
    "unevaluated",
)
SUCCESSFUL_CALL_STATES = frozenset({"exact", "novel"})
EVALUATED_CALL_STATES = frozenset(
    {"exact", "novel", "missing", "absent", "partial", "multicopy"}
)

__all__ = [
    "EVALUATED_CALL_STATES",
    "FUNCTIONAL_CALL_RESULT_VERSION",
    "FUNCTIONAL_CALL_STATES",
    "SUCCESSFUL_CALL_STATES",
    "DatasetFunctionalSummary",
    "FunctionalSummaries",
    "FunctionalTypingResult",
    "GenomeFunctionalSummary",
    "LineageFunctionalSummary",
    "LocusFunctionalSummary",
    "LocusLineageSummary",
    "NormalizedAlleleCall",
    "SampleTypingStatus",
    "calculate_functional_summaries",
    "calculate_lineage_summary",
    "deserialize_functional_typing_result",
    "serialize_functional_typing_result",
]


def _is_sha256(value: str) -> bool:
    return len(value) == 64 and all(character in "0123456789abcdef" for character in value)


@dataclass(frozen=True)
class NormalizedAlleleCall:
    """One tool-independent sample-by-locus functional call."""

    dataset_id: str
    dataset_content_sha256: str
    sample_id: str
    assembly_sha256: str
    scheme_id: str
    scheme_content_sha256: str
    locus_id: str
    state: FunctionalCallState
    raw_value: str | None
    raw_classification: str | None
    allele_id: str | None = None
    allele_sequence_sha256: str | None = None
    coordinate_evidence: str | None = None
    tool_id: str = "unknown"
    tool_version: str = "unknown"
    method_identifier: str = "unknown"

    def __post_init__(self) -> None:
        """Reject incomplete identities and semantically inconsistent calls."""
        for field_name in (
            "dataset_id",
            "sample_id",
            "scheme_id",
            "locus_id",
            "tool_id",
            "tool_version",
            "method_identifier",
        ):
            if not str(getattr(self, field_name)).strip():
                raise ValueError(f"{field_name} must not be empty")
        for field_name in (
            "dataset_content_sha256",
            "assembly_sha256",
            "scheme_content_sha256",
        ):
            if not _is_sha256(str(getattr(self, field_name))):
                raise ValueError(f"{field_name} must be a lowercase SHA-256 digest")
        if self.state not in FUNCTIONAL_CALL_STATES:
            raise ValueError(f"Unsupported functional call state: {self.state}")
        if self.allele_sequence_sha256 is not None and not _is_sha256(
            self.allele_sequence_sha256
        ):
            raise ValueError("allele_sequence_sha256 must be a SHA-256 digest")
        if self.state in SUCCESSFUL_CALL_STATES and not self.allele_id:
            raise ValueError("successful calls require an allele identifier")
        if self.state not in SUCCESSFUL_CALL_STATES and self.allele_id is not None:
            raise ValueError("non-successful calls must not expose an allele identifier")


@dataclass(frozen=True)
class SampleTypingStatus:
    """Execution and cache feedback for one dataset sample."""

    sample_id: str
    state: SampleTypingState
    cache_status: str
    message: str

    def __post_init__(self) -> None:
        """Reject unknown states and incomplete execution provenance."""
        if not self.sample_id.strip():
            raise ValueError("sample status identifier must not be empty")
        if self.state not in ("success", "tool_failure", "unevaluated"):
            raise ValueError(f"Unsupported sample typing state: {self.state}")
        if not self.cache_status.strip():
            raise ValueError("sample cache status must not be empty")


@dataclass(frozen=True)
class FunctionalTypingResult:
    """Complete normalized output of one functional typing operation."""

    dataset_id: str
    dataset_content_sha256: str
    scheme_id: str
    scheme_content_sha256: str
    tool_id: str
    tool_version: str
    method_identifier: str
    scientific_parameters_json: str
    operational_parameters_json: str
    calls: tuple[NormalizedAlleleCall, ...]
    sample_statuses: tuple[SampleTypingStatus, ...]
    source_locus_ids: tuple[str, ...]
    excluded_locus_ids: tuple[str, ...] = ()
    warnings: tuple[str, ...] = ()
    native_input_sha256: str | None = None
    prepared_scheme_identity: str | None = None

    def __post_init__(self) -> None:
        """Validate complete identities, canonical JSON, and unique call keys."""
        for field_name in (
            "dataset_id",
            "scheme_id",
            "tool_id",
            "tool_version",
            "method_identifier",
        ):
            if not str(getattr(self, field_name)).strip():
                raise ValueError(f"{field_name} must not be empty")
        for field_name in ("dataset_content_sha256", "scheme_content_sha256"):
            if not _is_sha256(str(getattr(self, field_name))):
                raise ValueError(f"{field_name} must be a lowercase SHA-256 digest")
        if self.native_input_sha256 is not None and not _is_sha256(
            self.native_input_sha256
        ):
            raise ValueError("native_input_sha256 must be a SHA-256 digest")
        for field_name in (
            "scientific_parameters_json",
            "operational_parameters_json",
        ):
            raw_json = str(getattr(self, field_name))
            value = json.loads(raw_json)
            if not isinstance(value, dict):
                raise TypeError(f"{field_name} must contain a JSON object")
            if json.dumps(value, sort_keys=True, separators=(",", ":")) != raw_json:
                raise ValueError(f"{field_name} must use canonical JSON")

        if len(set(self.source_locus_ids)) != len(self.source_locus_ids):
            raise ValueError("source_locus_ids must be unique")
        source_locus_set = set(self.source_locus_ids)
        excluded_locus_set = set(self.excluded_locus_ids)
        if not excluded_locus_set.issubset(source_locus_set):
            raise ValueError("excluded loci must be part of the source scheme")
        if len(excluded_locus_set) != len(self.excluded_locus_ids):
            raise ValueError("excluded_locus_ids must be unique")

        call_keys: set[tuple[str, str]] = set()
        for call in self.calls:
            if (
                call.dataset_id != self.dataset_id
                or call.dataset_content_sha256 != self.dataset_content_sha256
                or call.scheme_id != self.scheme_id
                or call.scheme_content_sha256 != self.scheme_content_sha256
                or call.tool_id != self.tool_id
                or call.tool_version != self.tool_version
                or call.method_identifier != self.method_identifier
            ):
                raise ValueError("call provenance does not match its typing result")
            if call.locus_id not in source_locus_set:
                raise ValueError(f"call uses an unknown source locus: {call.locus_id}")
            call_key = (call.sample_id, call.locus_id)
            if call_key in call_keys:
                raise ValueError(
                    f"duplicate normalized call for {call.sample_id}/{call.locus_id}"
                )
            call_keys.add(call_key)
        sample_status_ids = [status.sample_id for status in self.sample_statuses]
        if len(set(sample_status_ids)) != len(sample_status_ids):
            raise ValueError("sample statuses must use unique sample identifiers")
        call_sample_ids = {call.sample_id for call in self.calls}
        if call_sample_ids != set(sample_status_ids):
            raise ValueError("sample statuses and normalized calls must agree")
        expected_call_keys = {
            (sample_id, locus_id)
            for sample_id in sample_status_ids
            for locus_id in self.source_locus_ids
        }
        if call_keys != expected_call_keys:
            raise ValueError(
                "normalized calls must form a complete sample-by-locus matrix"
            )
        assembly_hashes_by_sample: dict[str, set[str]] = {}
        for call in self.calls:
            assembly_hashes_by_sample.setdefault(call.sample_id, set()).add(
                call.assembly_sha256
            )
            if call.locus_id in excluded_locus_set and call.state != "excluded":
                raise ValueError("preparation-excluded loci require excluded calls")
        if any(
            len(assembly_hashes) != 1
            for assembly_hashes in assembly_hashes_by_sample.values()
        ):
            raise ValueError("one sample cannot use multiple assembly identities")
        calls_by_sample = {
            sample_id: tuple(
                call for call in self.calls if call.sample_id == sample_id
            )
            for sample_id in sample_status_ids
        }
        for status in self.sample_statuses:
            nonexcluded_states = {
                call.state
                for call in calls_by_sample[status.sample_id]
                if call.locus_id not in excluded_locus_set
            }
            if status.state == "tool_failure" and nonexcluded_states - {
                "tool_failure"
            }:
                raise ValueError(
                    "failed sample status requires tool_failure calls"
                )
            if status.state == "unevaluated" and nonexcluded_states - {
                "unevaluated"
            }:
                raise ValueError(
                    "unevaluated sample status requires unevaluated calls"
                )
            if status.state == "success" and "tool_failure" in nonexcluded_states:
                raise ValueError("successful sample status cannot contain tool failures")


@dataclass(frozen=True)
class LocusFunctionalSummary:
    """Call-state counts and functional rates for one scheme locus."""

    locus_id: str
    sample_count: int
    exact_count: int
    novel_count: int
    missing_count: int
    absent_count: int
    partial_count: int
    multicopy_count: int
    tool_failure_count: int
    excluded_count: int
    unevaluated_count: int
    successful_call_count: int
    evaluated_genome_count: int
    prevalence_percentage: float | None
    multicopy_frequency_percentage: float | None


@dataclass(frozen=True)
class GenomeFunctionalSummary:
    """Call-state counts and completeness for one assembly genome."""

    sample_id: str
    source_locus_count: int
    exact_count: int
    novel_count: int
    missing_count: int
    absent_count: int
    partial_count: int
    multicopy_count: int
    tool_failure_count: int
    excluded_count: int
    unevaluated_count: int
    successful_call_count: int
    evaluated_locus_count: int
    completeness_percentage: float | None


@dataclass(frozen=True)
class DatasetFunctionalSummary:
    """Dataset-wide totals that keep callable and unavailable states explicit."""

    sample_count: int
    source_locus_count: int
    callable_locus_count: int
    excluded_locus_count: int
    evaluated_sample_count: int
    failed_sample_count: int
    total_call_count: int


@dataclass(frozen=True)
class FunctionalSummaries:
    """All inexpensive projections derived from normalized functional calls."""

    dataset: DatasetFunctionalSummary
    genomes: tuple[GenomeFunctionalSummary, ...]
    loci: tuple[LocusFunctionalSummary, ...]


def _state_counts(calls: list[NormalizedAlleleCall]) -> Counter[str]:
    return Counter(call.state for call in calls)


def _percentage(numerator: int, denominator: int) -> float | None:
    return numerator / denominator * 100.0 if denominator else None


def calculate_functional_summaries(
    typing_result: FunctionalTypingResult,
) -> FunctionalSummaries:
    """Calculate threshold-independent genome, locus, and dataset summaries."""
    calls_by_sample: dict[str, list[NormalizedAlleleCall]] = defaultdict(list)
    calls_by_locus: dict[str, list[NormalizedAlleleCall]] = defaultdict(list)
    for call in typing_result.calls:
        calls_by_sample[call.sample_id].append(call)
        calls_by_locus[call.locus_id].append(call)

    genome_summaries: list[GenomeFunctionalSummary] = []
    for sample_id in sorted(calls_by_sample):
        calls = calls_by_sample[sample_id]
        counts = _state_counts(calls)
        successful_count = sum(counts[state] for state in SUCCESSFUL_CALL_STATES)
        evaluated_count = sum(counts[state] for state in EVALUATED_CALL_STATES)
        genome_summaries.append(
            GenomeFunctionalSummary(
                sample_id=sample_id,
                source_locus_count=len(typing_result.source_locus_ids),
                exact_count=counts["exact"],
                novel_count=counts["novel"],
                missing_count=counts["missing"],
                absent_count=counts["absent"],
                partial_count=counts["partial"],
                multicopy_count=counts["multicopy"],
                tool_failure_count=counts["tool_failure"],
                excluded_count=counts["excluded"],
                unevaluated_count=counts["unevaluated"],
                successful_call_count=successful_count,
                evaluated_locus_count=evaluated_count,
                completeness_percentage=_percentage(
                    successful_count, evaluated_count
                ),
            )
        )

    locus_summaries: list[LocusFunctionalSummary] = []
    for locus_id in typing_result.source_locus_ids:
        calls = calls_by_locus.get(locus_id, [])
        counts = _state_counts(calls)
        successful_count = sum(counts[state] for state in SUCCESSFUL_CALL_STATES)
        evaluated_count = sum(counts[state] for state in EVALUATED_CALL_STATES)
        locus_summaries.append(
            LocusFunctionalSummary(
                locus_id=locus_id,
                sample_count=len(calls),
                exact_count=counts["exact"],
                novel_count=counts["novel"],
                missing_count=counts["missing"],
                absent_count=counts["absent"],
                partial_count=counts["partial"],
                multicopy_count=counts["multicopy"],
                tool_failure_count=counts["tool_failure"],
                excluded_count=counts["excluded"],
                unevaluated_count=counts["unevaluated"],
                successful_call_count=successful_count,
                evaluated_genome_count=evaluated_count,
                prevalence_percentage=_percentage(successful_count, evaluated_count),
                multicopy_frequency_percentage=_percentage(
                    counts["multicopy"], evaluated_count
                ),
            )
        )

    excluded_locus_set = set(typing_result.excluded_locus_ids)
    evaluated_sample_count = sum(
        summary.evaluated_locus_count > 0 for summary in genome_summaries
    )
    failed_sample_count = sum(
        summary.tool_failure_count > 0 and summary.evaluated_locus_count == 0
        for summary in genome_summaries
    )
    return FunctionalSummaries(
        dataset=DatasetFunctionalSummary(
            sample_count=len(genome_summaries),
            source_locus_count=len(typing_result.source_locus_ids),
            callable_locus_count=(
                len(typing_result.source_locus_ids) - len(excluded_locus_set)
            ),
            excluded_locus_count=len(excluded_locus_set),
            evaluated_sample_count=evaluated_sample_count,
            failed_sample_count=failed_sample_count,
            total_call_count=len(typing_result.calls),
        ),
        genomes=tuple(genome_summaries),
        loci=tuple(locus_summaries),
    )


@dataclass(frozen=True)
class LocusLineageSummary:
    """Call recovery for one locus in a manifest-declared lineage."""

    lineage: str
    locus_id: str
    sample_count: int
    evaluated_genome_count: int
    absent_count: int
    missing_count: int
    partial_count: int
    multicopy_count: int
    unsuccessful_percentage: float | None


@dataclass(frozen=True)
class LineageFunctionalSummary:
    """Lineage coverage and per-locus results, excluding unlabeled samples."""

    lineage_count: int
    unlabeled_sample_count: int
    loci: tuple[LocusLineageSummary, ...]


def calculate_lineage_summary(
    typing_result: FunctionalTypingResult,
    dataset: ResolvedAssemblyDataset,
) -> LineageFunctionalSummary:
    """Group calls by sample ID and declared lineage, without inferring labels."""
    if (dataset.dataset_id, dataset.content_sha256) != (
        typing_result.dataset_id, typing_result.dataset_content_sha256,
    ):
        raise ValueError("dataset identity does not match the typing result")
    sample_ids = {status.sample_id for status in typing_result.sample_statuses}
    lineages: dict[str, str] = {}
    for sample in dataset.samples:
        label = (sample.metadata.lineage or "").strip()
        if (
            sample.sample_id in sample_ids
            and label.casefold() not in {"", "unknown", "unassigned", "n/a", "na"}
            and not label.upper().startswith("TODO")
        ):
            lineages[sample.sample_id] = label
    if not lineages:
        return LineageFunctionalSummary(0, len(sample_ids), ())
    lineage_sizes = Counter(lineages.values())
    counts_by_group: dict[tuple[str, str], Counter[str]] = defaultdict(Counter)
    for call in typing_result.calls:
        if (lineage := lineages.get(call.sample_id)) is not None:
            counts_by_group[lineage, call.locus_id][call.state] += 1
    rows: list[LocusLineageSummary] = []
    for (lineage, locus_id), counts in sorted(counts_by_group.items()):
        evaluated = sum(counts[state] for state in EVALUATED_CALL_STATES)
        successful = sum(counts[state] for state in SUCCESSFUL_CALL_STATES)
        rows.append(
            LocusLineageSummary(
                lineage=lineage,
                locus_id=locus_id,
                sample_count=lineage_sizes[lineage],
                evaluated_genome_count=evaluated,
                absent_count=counts["absent"],
                missing_count=counts["missing"],
                partial_count=counts["partial"],
                multicopy_count=counts["multicopy"],
                unsuccessful_percentage=_percentage(evaluated - successful, evaluated),
            )
        )
    return LineageFunctionalSummary(
        lineage_count=len(lineage_sizes),
        unlabeled_sample_count=len(sample_ids) - len(lineages),
        loci=tuple(rows),
    )


def serialize_functional_typing_result(
    typing_result: FunctionalTypingResult,
) -> object:
    """Serialize one validated typing result for an operation-owned cache."""
    return {
        "result_version": FUNCTIONAL_CALL_RESULT_VERSION,
        **asdict(typing_result),
    }


def deserialize_functional_typing_result(payload: object) -> FunctionalTypingResult:
    """Restore and validate one cached normalized typing result."""
    if not isinstance(payload, dict):
        raise TypeError("functional typing payload must be an object")
    if int(payload["result_version"]) != FUNCTIONAL_CALL_RESULT_VERSION:
        raise ValueError("unsupported functional typing result version")
    return FunctionalTypingResult(
        dataset_id=str(payload["dataset_id"]),
        dataset_content_sha256=str(payload["dataset_content_sha256"]),
        scheme_id=str(payload["scheme_id"]),
        scheme_content_sha256=str(payload["scheme_content_sha256"]),
        tool_id=str(payload["tool_id"]),
        tool_version=str(payload["tool_version"]),
        method_identifier=str(payload["method_identifier"]),
        scientific_parameters_json=str(payload["scientific_parameters_json"]),
        operational_parameters_json=str(payload["operational_parameters_json"]),
        calls=tuple(NormalizedAlleleCall(**call) for call in payload["calls"]),
        sample_statuses=tuple(
            SampleTypingStatus(**status) for status in payload["sample_statuses"]
        ),
        source_locus_ids=tuple(str(value) for value in payload["source_locus_ids"]),
        excluded_locus_ids=tuple(
            str(value) for value in payload.get("excluded_locus_ids", ())
        ),
        warnings=tuple(str(value) for value in payload.get("warnings", ())),
        native_input_sha256=(
            None
            if payload.get("native_input_sha256") is None
            else str(payload["native_input_sha256"])
        ),
        prepared_scheme_identity=(
            None
            if payload.get("prepared_scheme_identity") is None
            else str(payload["prepared_scheme_identity"])
        ),
    )
