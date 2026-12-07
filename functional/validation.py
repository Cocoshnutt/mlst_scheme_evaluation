"""Pure extended validation metrics for normalized typing results."""

from __future__ import annotations

from collections.abc import Collection, Iterable, Mapping
from dataclasses import dataclass
from io import StringIO
from itertools import combinations
from math import comb
from string import hexdigits

from Bio import Phylo
from Bio.Phylo.Newick import Clade
from Bio.Phylo.NewickIO import NewickError

from functional.calls import (
    SUCCESSFUL_CALL_STATES,
    FunctionalTypingResult,
    NormalizedAlleleCall,
)


@dataclass(frozen=True)
class AllelicDistance:
    """One unordered sample pair and its pairwise-deletion distance."""

    left_sample_id: str
    right_sample_id: str
    comparable_locus_count: int
    discordant_locus_count: int
    distance_percentage: float | None


def _sequence_digest(call: NormalizedAlleleCall) -> str | None:
    if call.allele_sequence_sha256 is not None:
        return call.allele_sequence_sha256
    if call.tool_id == "mist" and call.state == "novel" and call.allele_id:
        prefix, _, digest = call.allele_id.partition(":")
        if (
            prefix == "sha256"
            and len(digest) == 64
            and all(character in hexdigits for character in digest)
        ):
            return digest.lower()
    return None


def _alleles_disagree(
    left: NormalizedAlleleCall, right: NormalizedAlleleCall
) -> bool | None:
    left_digest, right_digest = _sequence_digest(left), _sequence_digest(right)
    if left_digest is not None and right_digest is not None:
        return left_digest != right_digest
    if left.tool_id == "mist" and left.state == right.state == "exact":
        return left.allele_id != right.allele_id
    return None


def calculate_allelic_distances(
    result: FunctionalTypingResult,
    *,
    minimum_shared_loci: int = 1,
    sample_ids: Collection[str] | None = None,
) -> tuple[AllelicDistance, ...]:
    """Compare exact/novel calls at shared loci within a single typing result.

    Prefer sequence hashes, including MiST's full digest in novel IDs. For
    MiST exact calls without both hashes, compare canonical source FASTA IDs
    in the common scheme namespace; that measures ID, not sequence, discordance.
    Hashless chewBBACA calls are not comparable: novel IDs can be local to
    per-sample runs and missing exact hashes can reflect ambiguous schema IDs.
    Imported hash evidence is taken as supplied by the adapter. Other call
    states never enter the denominator, even when both samples share that state.

    Return pairs in sample-ID order, including pairs below the minimum with no
    percentage. Unknown sample IDs raise ValueError. Materialized reports are
    limited to one million pairs to bound memory use.
    """
    if minimum_shared_loci < 1:
        raise ValueError("minimum_shared_loci must be positive")
    available = {status.sample_id for status in result.sample_statuses}
    selected = available if sample_ids is None else set(sample_ids)
    if unknown := selected - available:
        raise ValueError(f"Unknown sample IDs: {', '.join(sorted(unknown))}")
    if comb(len(selected), 2) > 1_000_000:
        raise ValueError("More than one million sample pairs; use a smaller cohort.")

    profiles: dict[str, dict[str, NormalizedAlleleCall]] = {
        sample_id: {} for sample_id in selected
    }
    for call in result.calls:
        if call.sample_id in profiles and call.state in SUCCESSFUL_CALL_STATES:
            profiles[call.sample_id][call.locus_id] = call

    distances: list[AllelicDistance] = []
    for left_id, right_id in combinations(sorted(selected), 2):
        left, right = profiles[left_id], profiles[right_id]
        comparable = discordant = 0
        for locus_id in left.keys() & right.keys():
            disagreement = _alleles_disagree(left[locus_id], right[locus_id])
            if disagreement is not None:
                comparable += 1
                discordant += int(disagreement)
        distances.append(
            AllelicDistance(
                left_id,
                right_id,
                comparable,
                discordant,
                100 * discordant / comparable
                if comparable >= minimum_shared_loci
                else None,
            )
        )
    return tuple(distances)


@dataclass(frozen=True)
class ReferenceTreeComparison:
    """Tip overlap and nontrivial unrooted split agreement after pruning."""

    shared_tip_ids: tuple[str, ...]
    scheme_pruned_tip_ids: tuple[str, ...]
    reference_pruned_tip_ids: tuple[str, ...]
    scheme_split_count: int
    reference_split_count: int
    shared_split_count: int
    robinson_foulds_distance: int


def _read_tree(newick: str, label: str) -> tuple[list[Clade], set[str]]:
    try:
        tree = Phylo.read(StringIO(newick), "newick")
    except (ValueError, NewickError) as error:
        raise ValueError(f"Invalid {label} Newick tree: {error}") from error
    clades = list(tree.find_clades(order="level"))
    tips: set[str] = set()
    for clade in clades:
        if clade.clades:
            continue
        name = clade.name
        if name is None or not name.strip():
            raise ValueError(f"All {label} tree tips must be named")
        if name in tips:
            raise ValueError(f"Duplicate {label} tree tip: {name}")
        tips.add(name)
    return clades, tips


def _unrooted_splits(clades: list[Clade], tip_bits: Mapping[str, int]) -> set[int]:
    all_tips = (1 << len(tip_bits)) - 1
    descendant_bits: dict[Clade, int] = {}
    splits: set[int] = set()
    for clade in reversed(clades):
        side = 0
        if clade.clades:
            for child in clade.clades:
                side |= descendant_bits.pop(child)
        elif clade.name is not None:
            side = tip_bits.get(clade.name, 0)
        descendant_bits[clade] = side
        other_side = all_tips ^ side
        if side.bit_count() >= 2 and other_side.bit_count() >= 2:
            splits.add(min(side, other_side))
    return splits


def compare_reference_trees(
    scheme_newick: str, reference_newick: str
) -> ReferenceTreeComparison:
    """Compare one Newick tree per input, by exact, unique tip labels.

    Restrict each edge to the shared tips and count each nontrivial split once,
    independent of root, branch lengths, and child order. Raw Robinson–Foulds
    distance is the number of splits found in only one tree. Unresolved nodes
    are not resolved artificially. With fewer than four shared tips, there are
    no informative splits and a raw distance of zero is not evidence of agreement.
    """
    scheme_clades, scheme_tips = _read_tree(scheme_newick, "scheme")
    reference_clades, reference_tips = _read_tree(reference_newick, "reference")
    shared_tips = tuple(sorted(scheme_tips & reference_tips))
    tip_bits = {name: 1 << index for index, name in enumerate(shared_tips)}
    scheme_splits = _unrooted_splits(scheme_clades, tip_bits)
    reference_splits = _unrooted_splits(reference_clades, tip_bits)
    return ReferenceTreeComparison(
        shared_tip_ids=shared_tips,
        scheme_pruned_tip_ids=tuple(sorted(scheme_tips - reference_tips)),
        reference_pruned_tip_ids=tuple(sorted(reference_tips - scheme_tips)),
        scheme_split_count=len(scheme_splits),
        reference_split_count=len(reference_splits),
        shared_split_count=len(scheme_splits & reference_splits),
        robinson_foulds_distance=len(scheme_splits ^ reference_splits),
    )


@dataclass(frozen=True)
class EpidemiologicalConcordance:
    """Pair counts by known group relationship and distance threshold."""

    maximum_distance_percentage: float
    total_pair_count: int
    unknown_group_pair_count: int
    unavailable_distance_pair_count: int
    within_group_pair_count: int
    between_group_pair_count: int
    within_group_close_pair_count: int
    between_group_close_pair_count: int


def evaluate_epidemiological_concordance(
    distances: Iterable[AllelicDistance],
    group_by_sample: Mapping[str, str],
    *,
    maximum_distance_percentage: float,
) -> EpidemiologicalConcordance:
    """Count close pairs at an inclusive percentage threshold in [0, 100].

    Each input row is one unordered pair. Missing or blank groups are unknown
    and counted first; the unavailable-distance count covers known-group pairs
    only. Neither exclusion enters the within- or between-group denominators.
    """
    if not 0 <= maximum_distance_percentage <= 100:
        raise ValueError("maximum_distance_percentage must be between 0 and 100")

    total = unknown_group = unavailable = within = between = 0
    close_within = close_between = 0
    for pair in distances:
        total += 1
        left_group = group_by_sample.get(pair.left_sample_id, "")
        right_group = group_by_sample.get(pair.right_sample_id, "")
        if not left_group.strip() or not right_group.strip():
            unknown_group += 1
        elif pair.distance_percentage is None:
            unavailable += 1
        else:
            close = pair.distance_percentage <= maximum_distance_percentage
            if left_group == right_group:
                within += 1
                close_within += int(close)
            else:
                between += 1
                close_between += int(close)
    return EpidemiologicalConcordance(
        maximum_distance_percentage=maximum_distance_percentage,
        total_pair_count=total,
        unknown_group_pair_count=unknown_group,
        unavailable_distance_pair_count=unavailable,
        within_group_pair_count=within,
        between_group_pair_count=between,
        within_group_close_pair_count=close_within,
        between_group_close_pair_count=close_between,
    )
