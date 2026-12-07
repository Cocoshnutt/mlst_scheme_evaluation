"""Paired agreement between normalized typing results, not caller accuracy."""

import io
import json
from collections import Counter
from dataclasses import asdict, dataclass
from hashlib import sha256
from zipfile import ZIP_DEFLATED, ZipFile

from functional.calls import (
    EVALUATED_CALL_STATES,
    FUNCTIONAL_CALL_RESULT_VERSION,
    FUNCTIONAL_CALL_STATES,
    SUCCESSFUL_CALL_STATES,
    FunctionalCallState,
    FunctionalTypingResult,
    NormalizedAlleleCall,
)
from scheme.bundle_io import json_bytes

FUNCTIONAL_COMPARISON_VERSION = 1
FUNCTIONAL_COMPARISON_BUNDLE_VERSION = 1


@dataclass(frozen=True)
class ComparisonRunIdentity:
    """Provenance supplied by one normalized typing result."""

    dataset_id: str
    tool_id: str
    tool_version: str
    method_identifier: str
    scientific_parameters_json: str
    prepared_scheme_identity: str | None
    native_input_sha256: str | None


@dataclass(frozen=True)
class ComparisonEngineCounts:
    """Source-pair counts for one engine (not sample-level counts)."""

    evaluated_count: int
    successful_count: int
    only_successful_count: int
    excluded_count: int
    tool_failure_count: int
    unevaluated_count: int


@dataclass(frozen=True)
class ComparisonStateCount:
    """One cell of the jointly evaluated state matrix, including zeros."""

    left_state: FunctionalCallState
    right_state: FunctionalCallState
    count: int


@dataclass(frozen=True)
class ComparisonEvidence:
    """Paired calls with state/hash discordance or unavailable evidence.

    None means the corresponding agreement was not assessable. A missing hash
    is reported as missing sequence evidence only if both calls succeeded.
    """

    left: NormalizedAlleleCall
    right: NormalizedAlleleCall
    state_agrees: bool | None
    hash_agrees: bool | None


@dataclass(frozen=True)
class FunctionalTypingComparison:
    """Immutable paired coverage, agreement, and evidence for two callers."""

    scheme_id: str
    scheme_content_sha256: str
    dataset_content_sha256: str
    source_locus_ids: tuple[str, ...]
    sample_assembly_sha256: tuple[tuple[str, str], ...]
    left_run: ComparisonRunIdentity
    right_run: ComparisonRunIdentity
    left_counts: ComparisonEngineCounts
    right_counts: ComparisonEngineCounts
    total_pair_count: int
    jointly_evaluated_pair_count: int
    state_agreement_count: int
    state_disagreement_count: int
    both_successful_pair_count: int
    hash_comparable_pair_count: int
    hash_agreement_count: int
    hash_disagreement_count: int
    missing_hash_pair_count: int
    state_matrix: tuple[ComparisonStateCount, ...]
    evidence: tuple[ComparisonEvidence, ...]

    @property
    def state_agreement_percentage(self) -> float | None:
        """State agreement among jointly evaluated pairs, or unavailable."""
        if self.jointly_evaluated_pair_count:
            return (
                100.0 * self.state_agreement_count / self.jointly_evaluated_pair_count
            )
        return None

    @property
    def hash_agreement_percentage(self) -> float | None:
        """Hash agreement among successful pairs with two hashes, or unavailable."""
        if self.hash_comparable_pair_count:
            return 100.0 * self.hash_agreement_count / self.hash_comparable_pair_count
        return None


def _run_identity(result: FunctionalTypingResult) -> ComparisonRunIdentity:
    return ComparisonRunIdentity(
        dataset_id=result.dataset_id,
        tool_id=result.tool_id,
        tool_version=result.tool_version,
        method_identifier=result.method_identifier,
        scientific_parameters_json=result.scientific_parameters_json,
        prepared_scheme_identity=result.prepared_scheme_identity,
        native_input_sha256=result.native_input_sha256,
    )


def _engine_counts(
    states: Counter[FunctionalCallState], both_successful_count: int
) -> ComparisonEngineCounts:
    successful_count = sum(states[state] for state in SUCCESSFUL_CALL_STATES)
    return ComparisonEngineCounts(
        evaluated_count=sum(states[state] for state in EVALUATED_CALL_STATES),
        successful_count=successful_count,
        only_successful_count=successful_count - both_successful_count,
        excluded_count=states["excluded"],
        tool_failure_count=states["tool_failure"],
        unevaluated_count=states["unevaluated"],
    )


def compare_functional_typing_results(
    left: FunctionalTypingResult, right: FunctionalTypingResult
) -> FunctionalTypingComparison:
    """Compare complete source matrices by sample and locus, without I/O.

    Raise ValueError for incompatible inputs. Display dataset IDs may differ;
    dataset content and each sample's stored assembly digest must match.
    Allele IDs are retained as evidence but never used for sequence agreement.
    """
    caller_ids = {result.tool_id.strip().casefold() for result in (left, right)}
    if len(caller_ids) != 2 or "unknown" in caller_ids:
        raise ValueError("comparison requires distinct, identified callers")
    if (left.scheme_id, left.scheme_content_sha256) != (
        right.scheme_id,
        right.scheme_content_sha256,
    ):
        raise ValueError("source scheme identities do not match")
    if left.dataset_content_sha256 != right.dataset_content_sha256:
        raise ValueError("dataset content identities do not match")
    if set(left.source_locus_ids) != set(right.source_locus_ids):
        raise ValueError("source locus IDs do not match")
    left_assemblies = {call.sample_id: call.assembly_sha256 for call in left.calls}
    right_assemblies = {call.sample_id: call.assembly_sha256 for call in right.calls}
    if left_assemblies.keys() != right_assemblies.keys():
        raise ValueError("sample IDs do not match")
    if left_assemblies != right_assemblies:
        raise ValueError("sample assembly digests do not match")

    right_calls = {(call.sample_id, call.locus_id): call for call in right.calls}
    matrix: Counter[tuple[FunctionalCallState, FunctionalCallState]] = Counter()
    hashes: Counter[bool | None] = Counter()
    evidence = []
    for left_call in sorted(
        left.calls, key=lambda call: (call.sample_id, call.locus_id)
    ):
        right_call = right_calls[left_call.sample_id, left_call.locus_id]
        left_state, right_state = left_call.state, right_call.state
        state_agrees = None
        if left_state in EVALUATED_CALL_STATES and right_state in EVALUATED_CALL_STATES:
            matrix[left_state, right_state] += 1
            state_agrees = left_state == right_state
        hash_agrees = None
        both_successful = (
            left_state in SUCCESSFUL_CALL_STATES
            and right_state in SUCCESSFUL_CALL_STATES
        )
        if both_successful:
            left_hash, right_hash = (
                left_call.allele_sequence_sha256,
                right_call.allele_sequence_sha256,
            )
            if left_hash is not None and right_hash is not None:
                hash_agrees = left_hash == right_hash
            hashes[hash_agrees] += 1
        if state_agrees is not True or (both_successful and hash_agrees is not True):
            evidence.append(
                ComparisonEvidence(left_call, right_call, state_agrees, hash_agrees)
            )

    evaluated_states = tuple(
        state for state in FUNCTIONAL_CALL_STATES if state in EVALUATED_CALL_STATES
    )
    jointly_evaluated_count = sum(matrix.values())
    state_agreement_count = sum(matrix[state, state] for state in evaluated_states)
    both_successful_count = sum(hashes.values())
    return FunctionalTypingComparison(
        scheme_id=left.scheme_id,
        scheme_content_sha256=left.scheme_content_sha256,
        dataset_content_sha256=left.dataset_content_sha256,
        source_locus_ids=tuple(sorted(left.source_locus_ids)),
        sample_assembly_sha256=tuple(sorted(left_assemblies.items())),
        left_run=_run_identity(left),
        right_run=_run_identity(right),
        left_counts=_engine_counts(
            Counter(call.state for call in left.calls), both_successful_count
        ),
        right_counts=_engine_counts(
            Counter(call.state for call in right.calls), both_successful_count
        ),
        total_pair_count=len(left.calls),
        jointly_evaluated_pair_count=jointly_evaluated_count,
        state_agreement_count=state_agreement_count,
        state_disagreement_count=jointly_evaluated_count - state_agreement_count,
        both_successful_pair_count=both_successful_count,
        hash_comparable_pair_count=hashes[True] + hashes[False],
        hash_agreement_count=hashes[True],
        hash_disagreement_count=hashes[False],
        missing_hash_pair_count=hashes[None],
        state_matrix=tuple(
            ComparisonStateCount(
                left_state, right_state, matrix[left_state, right_state]
            )
            for left_state in evaluated_states
            for right_state in evaluated_states
        ),
        evidence=tuple(evidence),
    )


def create_functional_comparison_bundle(
    comparison: FunctionalTypingComparison,
) -> bytes:
    """Build a separate in-memory ZIP on demand; never rerun either caller."""
    summary = asdict(comparison)
    evidence = summary.pop("evidence")
    for side in ("left_run", "right_run"):
        run = summary[side]
        run["scientific_parameters"] = json.loads(run.pop("scientific_parameters_json"))
    summary["state_agreement_percentage"] = comparison.state_agreement_percentage
    summary["hash_agreement_percentage"] = comparison.hash_agreement_percentage
    members = {
        "summary.json": json_bytes(summary),
        "discordance_evidence.json": json_bytes(evidence),
    }
    manifest = {
        "bundle_version": FUNCTIONAL_COMPARISON_BUNDLE_VERSION,
        "comparison_version": FUNCTIONAL_COMPARISON_VERSION,
        "functional_call_result_version": FUNCTIONAL_CALL_RESULT_VERSION,
        "members": {name: sha256(data).hexdigest() for name, data in members.items()},
    }
    output = io.BytesIO()
    with ZipFile(output, "w", compression=ZIP_DEFLATED) as archive:
        archive.writestr("manifest.json", json_bytes(manifest))
        for name, data in members.items():
            archive.writestr(name, data)
    return output.getvalue()
