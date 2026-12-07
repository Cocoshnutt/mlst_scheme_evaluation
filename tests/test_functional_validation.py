"""Synthetic tests for pure extended functional validation."""

import unittest

from functional.calls import (
    FunctionalCallState,
    FunctionalTypingResult,
    NormalizedAlleleCall,
    SampleTypingStatus,
)
from functional.validation import (
    AllelicDistance,
    EpidemiologicalConcordance,
    ReferenceTreeComparison,
    calculate_allelic_distances,
    compare_reference_trees,
    evaluate_epidemiological_concordance,
)

type Call = tuple[FunctionalCallState, str | None, str | None]


def _result(tool_id: str, **profiles: tuple[Call, ...]) -> FunctionalTypingResult:
    provenance = {
        "dataset_id": "synthetic",
        "dataset_content_sha256": "a" * 64,
        "scheme_id": "scheme",
        "scheme_content_sha256": "b" * 64,
        "tool_id": tool_id,
        "tool_version": "test",
        "method_identifier": "test",
    }
    loci = tuple(f"locus-{i}" for i in range(len(next(iter(profiles.values())))))
    return FunctionalTypingResult(
        **provenance,
        scientific_parameters_json="{}",
        operational_parameters_json="{}",
        source_locus_ids=loci,
        sample_statuses=tuple(
            SampleTypingStatus(sample_id, "success", "miss", "fixture")
            for sample_id in profiles
        ),
        calls=tuple(
            NormalizedAlleleCall(
                **provenance,
                sample_id=sample_id,
                assembly_sha256="c" * 64,
                locus_id=locus_id,
                state=state,
                raw_value=None,
                raw_classification=None,
                allele_id=allele_id,
                allele_sequence_sha256=digest,
            )
            for sample_id, profile in profiles.items()
            for locus_id, (state, allele_id, digest) in zip(loci, profile, strict=True)
        ),
    )


class AllelicDistanceTest(unittest.TestCase):
    def test_hashes_override_labels_and_unsupported_calls_do_not_count(self) -> None:
        absent = ("absent", None, None)
        result = _result(
            "chewbbaca",
            B=(
                ("novel", "INF-7", "e" * 64),
                ("novel", "INF-9", "d" * 64),
                ("novel", "INF-1", None),
                ("exact", "2", None),
                absent,
                ("partial", None, None),
            ),
            A=(
                ("novel", "INF-7", "d" * 64),
                ("exact", "2", "d" * 64),
                ("novel", "INF-1", "d" * 64),
                ("exact", "2", None),
                absent,
                ("exact", "3", "e" * 64),
            ),
            C=(absent,) * 6,
        )
        self.assertEqual(
            calculate_allelic_distances(result, minimum_shared_loci=2),
            (
                AllelicDistance("A", "B", 2, 1, 50.0),
                AllelicDistance("A", "C", 0, 0, None),
                AllelicDistance("B", "C", 0, 0, None),
            ),
        )
        self.assertEqual(
            calculate_allelic_distances(
                result, minimum_shared_loci=3, sample_ids={"A", "B"}
            ),
            (AllelicDistance("A", "B", 2, 1, None),),
        )
        self.assertEqual(calculate_allelic_distances(result, sample_ids=[]), ())
        with self.assertRaisesRegex(ValueError, "Unknown sample IDs: Z"):
            calculate_allelic_distances(result, sample_ids=["Z"])
        with self.assertRaisesRegex(ValueError, "minimum_shared_loci"):
            calculate_allelic_distances(result, minimum_shared_loci=0)

    def test_mist_falls_back_to_canonical_exact_and_digest_ids(self) -> None:
        digest = "d" * 64
        result = _result(
            "mist",
            A=(
                ("exact", "source_1", None),
                ("exact", "source_2", None),
                ("novel", f"sha256:{digest}", None),
                ("novel", "*abcd", None),
            ),
            B=(
                ("exact", "source_1", digest),
                ("exact", "source_3", None),
                ("exact", "source_4", digest),
                ("novel", "*abcd", None),
            ),
        )
        self.assertEqual(
            calculate_allelic_distances(result),
            (AllelicDistance("A", "B", 3, 1, 100 / 3),),
        )


class ReferenceTreeComparisonTest(unittest.TestCase):
    def test_pruned_rerooted_trees_have_identical_unrooted_splits(self) -> None:
        result = compare_reference_trees(
            "((('A 1':1,B:2),X),(C,D));", "('A 1',(B,Y),(D,C):2);"
        )
        self.assertEqual(
            result,
            ReferenceTreeComparison(("A 1", "B", "C", "D"), ("X",), ("Y",), 1, 1, 1, 0),
        )

    def test_raw_rf_counts_each_unique_split_in_either_tree(self) -> None:
        result = compare_reference_trees("((A,B),(C,(D,E)));", "((A,C),(B,(D,E)));")
        self.assertEqual(
            result,
            ReferenceTreeComparison(("A", "B", "C", "D", "E"), (), (), 2, 2, 1, 2),
        )
        unresolved = compare_reference_trees("((A,B),(C,D));", "(A,B,C,D);")
        self.assertEqual(
            (unresolved.shared_split_count, unresolved.robinson_foulds_distance), (0, 1)
        )

    def test_low_tip_overlap_has_no_nontrivial_splits(self) -> None:
        result = compare_reference_trees("((A,B),(C,X));", "((A,C),(B,Y));")
        self.assertEqual(
            result, ReferenceTreeComparison(("A", "B", "C"), ("X",), ("Y",), 0, 0, 0, 0)
        )

    def test_rejects_missing_duplicate_and_invalid_tree_inputs(self) -> None:
        for invalid in ("", "(A,B", "(A,B);\n(C,D);", "(A,A);", "(A,);"):
            with (
                self.subTest(invalid=invalid),
                self.assertRaisesRegex(ValueError, "reference"),
            ):
                compare_reference_trees("(A,B,C,D);", invalid)


class EpidemiologicalConcordanceTest(unittest.TestCase):
    def test_close_pairs_and_exclusions_have_explicit_denominators(self) -> None:
        distances = (
            AllelicDistance("A", "B", 10, 1, 10.0),
            AllelicDistance("A", "C", 10, 0, 0.0),
            AllelicDistance("B", "C", 10, 2, 20.0),
            AllelicDistance("A", "F", 10, 2, 20.0),
            AllelicDistance("A", "D", 5, 0, None),
            AllelicDistance("A", "E", 10, 0, 0.0),
            AllelicDistance("A", "G", 0, 0, None),
        )
        groups = {"A": "g1", "B": "g1", "C": "g2", "D": "g2", "F": "g1", "G": " "}
        self.assertEqual(
            evaluate_epidemiological_concordance(
                iter(distances), groups, maximum_distance_percentage=10
            ),
            EpidemiologicalConcordance(10, 7, 2, 1, 2, 2, 1, 1),
        )

    def test_threshold_must_be_explicit_and_in_percentage_range(self) -> None:
        for invalid in (-1, 101, float("nan"), float("inf")):
            with (
                self.subTest(invalid=invalid),
                self.assertRaisesRegex(ValueError, "maximum_distance_percentage"),
            ):
                evaluate_epidemiological_concordance(
                    (), {}, maximum_distance_percentage=invalid
                )
        self.assertEqual(
            evaluate_epidemiological_concordance((), {}, maximum_distance_percentage=0),
            EpidemiologicalConcordance(0, 0, 0, 0, 0, 0, 0, 0),
        )
