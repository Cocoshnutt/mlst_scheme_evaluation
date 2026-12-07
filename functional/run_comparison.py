"""Compare saved typing results without reading assemblies or running callers."""

import csv
import io
import json
from collections import Counter
from dataclasses import asdict, dataclass
from hashlib import sha256
from math import isfinite
from zipfile import ZIP_DEFLATED, ZipFile

from functional.calls import (
    EVALUATED_CALL_STATES,
    FUNCTIONAL_CALL_RESULT_VERSION,
    SUCCESSFUL_CALL_STATES,
    FunctionalTypingResult,
    NormalizedAlleleCall,
    calculate_functional_summaries,
)
from functional.comparison import ComparisonEvidence, compare_functional_typing_results
from functional.validation import calculate_allelic_distances
from scheme.bundle_io import json_bytes

type Row = dict[str, str | int | float | bool | None]
type SamplePair = tuple[str, str, float | None, float | None]

_PAIRING_COLUMNS = ("left_sample_id", "right_sample_id", "left_depth", "right_depth")
_LOCUS_COLUMNS = ("left_locus_id", "right_locus_id")
_AGREEMENT_COUNTS = (
    "total_pair_count",
    "jointly_evaluated_pair_count",
    "state_agreement_count",
    "state_disagreement_count",
    "both_successful_pair_count",
    "hash_comparable_pair_count",
    "hash_agreement_count",
    "hash_disagreement_count",
    "missing_hash_pair_count",
)


@dataclass(frozen=True)
class SavedRunComparison:
    """Summary and complete, untruncated tables for a saved-run comparison.

    Sample rows describe matched pairs. Overlap rows account for all samples;
    distance rows compare within-scheme distances on the matched cohort only.
    Evidence rows retain discordant or unassessable paired calls.
    """

    mode: str
    summary: Row
    sample_rows: tuple[Row, ...]
    evidence_rows: tuple[Row, ...]
    overlap_rows: tuple[Row, ...]
    distance_rows: tuple[Row, ...]
    locus_mapping_rows: tuple[Row, ...]
    state_matrix_rows: tuple[Row, ...]
    provenance: dict[str, object]


def _read_one_to_one_tsv(
    text: str, columns: tuple[str, ...], left_ids: set[str], right_ids: set[str]
) -> list[list[str]]:
    reader = csv.reader(
        io.StringIO(text.removeprefix("\ufeff")), delimiter="\t", strict=True
    )
    try:
        if next(reader, None) != list(columns):
            raise ValueError(f"Expected TSV columns: {', '.join(columns)}")
        rows = []
        used_left: set[str] = set()
        used_right: set[str] = set()
        for row in reader:
            if not row:
                continue
            if len(row) != len(columns):
                raise ValueError(f"Wrong TSV column count at line {reader.line_num}")
            left_id, right_id = row[:2]
            if left_id not in left_ids or right_id not in right_ids:
                raise ValueError(
                    f"Unknown left or right ID at TSV line {reader.line_num}"
                )
            if left_id in used_left or right_id in used_right:
                raise ValueError(
                    f"TSV pairs must be one-to-one (line {reader.line_num})"
                )
            used_left.add(left_id)
            used_right.add(right_id)
            rows.append(row)
    except csv.Error as error:
        raise ValueError(f"Invalid TSV at line {reader.line_num}: {error}") from error
    if not rows:
        raise ValueError("TSV must contain at least one pair")
    return sorted(rows)


def _depth_pairs(
    text: str, left_ids: set[str], right_ids: set[str]
) -> tuple[SamplePair, ...]:
    pairs = []
    for left_id, right_id, raw_left, raw_right in _read_one_to_one_tsv(
        text, _PAIRING_COLUMNS, left_ids, right_ids
    ):
        try:
            left_depth, right_depth = float(raw_left), float(raw_right)
        except ValueError as error:
            raise ValueError("Depths must be positive finite numbers") from error
        if not all(
            isfinite(depth) and depth > 0 for depth in (left_depth, right_depth)
        ):
            raise ValueError("Depths must be positive finite numbers")
        if left_depth == right_depth:
            raise ValueError("Paired sequencing depths must differ")
        pairs.append((left_id, right_id, left_depth, right_depth))
    return tuple(pairs)


def _agreement_rates(counts: Counter[str]) -> Row:
    row: Row = {key: counts[key] for key in _AGREEMENT_COUNTS}
    for kind, denominator in (
        ("state", counts["jointly_evaluated_pair_count"]),
        ("hash", counts["hash_comparable_pair_count"]),
    ):
        row[f"{kind}_agreement_percentage"] = (
            counts[f"{kind}_agreement_count"] / denominator * 100
            if denominator
            else None
        )
    return row


def _score_call_pair(
    left: NormalizedAlleleCall,
    right: NormalizedAlleleCall,
    counts: Counter[str],
    matrix: Counter[tuple[str, str]],
) -> ComparisonEvidence | None:
    counts["total_pair_count"] += 1
    state_agrees = hash_agrees = None
    if left.state in EVALUATED_CALL_STATES and right.state in EVALUATED_CALL_STATES:
        matrix[left.state, right.state] += 1
        counts["jointly_evaluated_pair_count"] += 1
        state_agrees = left.state == right.state
        counts[
            "state_agreement_count" if state_agrees else "state_disagreement_count"
        ] += 1
    both_successful = (
        left.state in SUCCESSFUL_CALL_STATES and right.state in SUCCESSFUL_CALL_STATES
    )
    if both_successful:
        counts["both_successful_pair_count"] += 1
        if left.allele_sequence_sha256 is None or right.allele_sequence_sha256 is None:
            counts["missing_hash_pair_count"] += 1
        else:
            counts["hash_comparable_pair_count"] += 1
            hash_agrees = left.allele_sequence_sha256 == right.allele_sequence_sha256
            counts[
                "hash_agreement_count" if hash_agrees else "hash_disagreement_count"
            ] += 1
    if state_agrees is not True or (both_successful and hash_agrees is not True):
        return ComparisonEvidence(left, right, state_agrees, hash_agrees)
    return None


def _evidence_row(evidence: ComparisonEvidence) -> Row:
    return {
        "state_agrees": evidence.state_agrees,
        "hash_agrees": evidence.hash_agrees,
        **{
            f"{side}_{key}": value
            for side, call in (("left", evidence.left), ("right", evidence.right))
            for key, value in asdict(call).items()
        },
    }


def _sample_metrics(result: FunctionalTypingResult) -> dict[str, Row]:
    statuses = {status.sample_id: status for status in result.sample_statuses}
    rows = {}
    for sample in calculate_functional_summaries(result).genomes:
        row = asdict(sample)
        status = statuses[sample.sample_id]
        row.update(typing_state=status.state, cache_status=status.cache_status)
        rows[sample.sample_id] = row
    return rows


def _run_provenance(result: FunctionalTypingResult) -> dict[str, object]:
    provenance: dict[str, object] = {
        key: getattr(result, key)
        for key in (
            "dataset_id",
            "dataset_content_sha256",
            "scheme_id",
            "scheme_content_sha256",
            "tool_id",
            "tool_version",
            "method_identifier",
            "prepared_scheme_identity",
            "native_input_sha256",
            "source_locus_ids",
            "excluded_locus_ids",
            "warnings",
        )
    }
    provenance["scientific_parameters"] = json.loads(result.scientific_parameters_json)
    provenance["operational_parameters"] = json.loads(
        result.operational_parameters_json
    )
    provenance["sample_statuses"] = [
        asdict(status)
        for status in sorted(
            result.sample_statuses, key=lambda status: status.sample_id
        )
    ]
    return provenance


def _scheme_distances(
    left: FunctionalTypingResult,
    right: FunctionalTypingResult,
    shared_ids: set[str],
    minimum_shared_loci: int,
) -> tuple[Row, ...]:
    left_rows = calculate_allelic_distances(
        left, minimum_shared_loci=minimum_shared_loci, sample_ids=shared_ids
    )
    right_rows = calculate_allelic_distances(
        right, minimum_shared_loci=minimum_shared_loci, sample_ids=shared_ids
    )
    return tuple(
        {
            "sample_a_id": left_row.left_sample_id,
            "sample_b_id": left_row.right_sample_id,
            "left_comparable_locus_count": left_row.comparable_locus_count,
            "right_comparable_locus_count": right_row.comparable_locus_count,
            "left_discordant_locus_count": left_row.discordant_locus_count,
            "right_discordant_locus_count": right_row.discordant_locus_count,
            "left_distance_percentage": left_row.distance_percentage,
            "right_distance_percentage": right_row.distance_percentage,
        }
        for left_row, right_row in zip(left_rows, right_rows, strict=True)
    )


def compare_saved_runs(
    left: FunctionalTypingResult,
    right: FunctionalTypingResult,
    *,
    mode: str,
    minimum_shared_loci: int = 1,
    pairing_tsv: str | None = None,
    locus_mapping_tsv: str | None = None,
) -> SavedRunComparison:
    """Join saved calls using mode-specific input and pairing constraints.

    Repeat requires identical sample-to-assembly mappings. Depth uses declared
    pairs and does not infer a relationship from the sample name or depth.
    Scheme comparisons join identical sample IDs and assembly digests. The
    optional locus map is a user assertion of equivalence; this function checks
    membership and uniqueness, not biological homology. Allele agreement uses
    only sequence hashes, never allele IDs. Changed settings are reported.
    """
    if mode not in ("callers", "schemes", "repeat", "depth"):
        raise ValueError(f"Unsupported saved-run comparison mode: {mode}")
    if type(minimum_shared_loci) is not int or minimum_shared_loci < 1:
        raise ValueError("minimum_shared_loci must be a positive integer")
    if mode == "depth" and pairing_tsv is None:
        raise ValueError("Depth comparison requires an explicit sample pairing TSV")
    if mode != "depth" and pairing_tsv is not None:
        raise ValueError("Sample pairing TSV is only supported for depth comparisons")
    if mode != "schemes" and locus_mapping_tsv is not None:
        raise ValueError("Locus mapping TSV is only supported for scheme comparisons")

    caller_comparison = (
        compare_functional_typing_results(left, right) if mode == "callers" else None
    )
    if caller_comparison is None:
        callers = {run.tool_id.strip().casefold() for run in (left, right)}
        if len(callers) != 1 or "unknown" in callers:
            raise ValueError(f"{mode} comparison requires the same identified caller")
        if mode == "schemes":
            if left.scheme_content_sha256 == right.scheme_content_sha256:
                raise ValueError("Scheme comparison requires different scheme content")
        elif (left.scheme_id, left.scheme_content_sha256) != (
            right.scheme_id,
            right.scheme_content_sha256,
        ):
            raise ValueError("Source scheme identities do not match")

    left_assemblies = {call.sample_id: call.assembly_sha256 for call in left.calls}
    right_assemblies = {call.sample_id: call.assembly_sha256 for call in right.calls}
    left_ids, right_ids = set(left_assemblies), set(right_assemblies)
    same_ids = left_ids & right_ids
    mismatches = {
        sample_id
        for sample_id in same_ids
        if left_assemblies[sample_id] != right_assemblies[sample_id]
    }
    if mode == "repeat" and (
        left.dataset_content_sha256 != right.dataset_content_sha256
        or left_assemblies != right_assemblies
    ):
        raise ValueError(
            "Repeat comparison requires matching dataset and sample assembly identities"
        )

    left_loci, right_loci = set(left.source_locus_ids), set(right.source_locus_ids)
    if mode == "schemes":
        loci = (
            tuple(
                (left_id, right_id)
                for left_id, right_id in _read_one_to_one_tsv(
                    locus_mapping_tsv, _LOCUS_COLUMNS, left_loci, right_loci
                )
            )
            if locus_mapping_tsv is not None
            else ()
        )
    else:
        if left_loci != right_loci:
            raise ValueError("Source locus IDs do not match")
        loci = tuple((locus_id, locus_id) for locus_id in sorted(left_loci))
    pairs: tuple[SamplePair, ...] = (
        _depth_pairs(pairing_tsv, left_ids, right_ids)
        if pairing_tsv is not None
        else tuple(
            (sample_id, sample_id, None, None)
            for sample_id in sorted(same_ids - mismatches)
        )
    )

    left_metrics, right_metrics = _sample_metrics(left), _sample_metrics(right)
    left_calls = {(call.sample_id, call.locus_id): call for call in left.calls}
    right_calls = {(call.sample_id, call.locus_id): call for call in right.calls}
    sample_rows, overlap_rows, evidence_rows = [], [], []
    totals: Counter[str] = Counter()
    matrix: Counter[tuple[str, str]] = Counter()
    paired_left = {left_id for left_id, _, _, _ in pairs}
    paired_right = {right_id for _, right_id, _, _ in pairs}
    for left_id, right_id, left_depth, right_depth in pairs:
        identity: Row = {
            "left_sample_id": left_id,
            "right_sample_id": right_id,
            "left_assembly_sha256": left_assemblies[left_id],
            "right_assembly_sha256": right_assemblies[right_id],
            "assembly_sha256_matches": left_assemblies[left_id]
            == right_assemblies[right_id],
        }
        overlap_rows.append({**identity, "status": "paired"})
        counts: Counter[str] = Counter()
        for left_locus, right_locus in loci:
            evidence = _score_call_pair(
                left_calls[left_id, left_locus],
                right_calls[right_id, right_locus],
                counts,
                matrix,
            )
            if evidence is not None and caller_comparison is None:
                evidence_rows.append(_evidence_row(evidence))
        totals.update(counts)
        sample_rows.append(
            {
                **identity,
                "left_depth": left_depth,
                "right_depth": right_depth,
                **{
                    f"left_{key}": value for key, value in left_metrics[left_id].items()
                },
                **{
                    f"right_{key}": value
                    for key, value in right_metrics[right_id].items()
                },
                **_agreement_rates(counts),
            }
        )
    for side, assemblies, metrics, unpaired in (
        ("left", left_assemblies, left_metrics, left_ids - paired_left),
        ("right", right_assemblies, right_metrics, right_ids - paired_right),
    ):
        for sample_id in sorted(unpaired):
            overlap_rows.append(
                {
                    "status": "checksum_mismatch"
                    if mode == "schemes" and sample_id in mismatches
                    else f"unpaired_{side}",
                    f"{side}_assembly_sha256": assemblies[sample_id],
                    **{
                        f"{side}_{key}": value
                        for key, value in metrics[sample_id].items()
                    },
                }
            )

    agreement = _agreement_rates(totals)
    if caller_comparison is not None:
        agreement = {key: getattr(caller_comparison, key) for key in agreement}
        agreement.update({
            f"{side}_{key}": value
            for side, counts in (("left", caller_comparison.left_counts), ("right", caller_comparison.right_counts))
            for key, value in asdict(counts).items()
        })
        evidence_rows = [
            _evidence_row(evidence) for evidence in caller_comparison.evidence
        ]
        matrix_rows = tuple(asdict(cell) for cell in caller_comparison.state_matrix)
    else:
        matrix_rows = tuple(
            {"left_state": a, "right_state": b, "count": matrix[a, b]}
            for a in sorted(EVALUATED_CALL_STATES)
            for b in sorted(EVALUATED_CALL_STATES)
        )
    distances = (
        _scheme_distances(left, right, paired_left, minimum_shared_loci)
        if mode == "schemes"
        else ()
    )
    summary: Row = {
        "left_sample_count": len(left_ids),
        "right_sample_count": len(right_ids),
        "same_sample_id_count": len(same_ids),
        "paired_sample_count": len(pairs),
        "assembly_checksum_mismatch_count": len(mismatches),
        "left_unpaired_sample_count": len(left_ids - paired_left),
        "right_unpaired_sample_count": len(right_ids - paired_right),
        "left_source_locus_count": len(left_loci),
        "right_source_locus_count": len(right_loci),
        "left_call_count": len(left.calls),
        "right_call_count": len(right.calls),
        "mapped_locus_count": len(loci),
        "distance_pair_count": len(distances),
        "jointly_available_distance_pair_count": sum(
            row["left_distance_percentage"] is not None
            and row["right_distance_percentage"] is not None
            for row in distances
        ),
        "left_cache_hit_sample_count": sum(
            status.cache_status == "hit" for status in left.sample_statuses
        ),
        "right_cache_hit_sample_count": sum(
            status.cache_status == "hit" for status in right.sample_statuses
        ),
        "scientific_parameters_match": left.scientific_parameters_json
        == right.scientific_parameters_json,
        "tool_version_match": left.tool_version == right.tool_version,
        "method_identifier_match": left.method_identifier == right.method_identifier,
        "prepared_scheme_identity_match": left.prepared_scheme_identity
        == right.prepared_scheme_identity,
        **agreement,
    }
    return SavedRunComparison(
        mode=mode,
        summary=summary,
        sample_rows=tuple(sample_rows),
        evidence_rows=tuple(evidence_rows),
        overlap_rows=tuple(overlap_rows),
        distance_rows=distances,
        locus_mapping_rows=tuple(
            dict(zip(_LOCUS_COLUMNS, pair, strict=True)) for pair in loci
        ),
        state_matrix_rows=matrix_rows,
        provenance={
            "left_run": _run_provenance(left),
            "right_run": _run_provenance(right),
            "minimum_shared_loci": minimum_shared_loci,
            "pairing_tsv_sha256": sha256(pairing_tsv.encode()).hexdigest()
            if pairing_tsv is not None
            else None,
            "locus_mapping_tsv_sha256": sha256(locus_mapping_tsv.encode()).hexdigest()
            if locus_mapping_tsv is not None
            else None,
        },
    )


def create_saved_comparison_bundle(report: SavedRunComparison) -> bytes:
    """Export provenance and untruncated JSON tables with member SHA-256 digests."""
    members = {
        f"{name}.json": json_bytes(getattr(report, name))
        for name in (
            "summary",
            "provenance",
            "sample_rows",
            "evidence_rows",
            "overlap_rows",
            "distance_rows",
            "locus_mapping_rows",
            "state_matrix_rows",
        )
    }
    manifest = {
        "bundle_version": 1,
        "functional_call_result_version": FUNCTIONAL_CALL_RESULT_VERSION,
        "mode": report.mode,
        "members": {name: sha256(data).hexdigest() for name, data in members.items()},
    }
    with io.BytesIO() as output:
        with ZipFile(output, "w", compression=ZIP_DEFLATED) as archive:
            archive.writestr("manifest.json", json_bytes(manifest))
            for name, data in members.items():
                archive.writestr(name, data)
        return output.getvalue()
