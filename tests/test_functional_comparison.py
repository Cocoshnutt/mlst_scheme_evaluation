"""Focused tests for paired functional concordance and its separate ZIP."""

import io
import json
import unittest
from dataclasses import FrozenInstanceError, replace
from hashlib import sha256
from zipfile import ZipFile

from functional.calls import (
    FunctionalCallState,
    FunctionalTypingResult,
    NormalizedAlleleCall,
    SampleTypingStatus,
)
from functional.comparison import (
    compare_functional_typing_results,
    create_functional_comparison_bundle,
)


def _result(
    tool_id: str,
    states: tuple[FunctionalCallState, ...],
    hashes: dict[int, str] | None = None,
    *,
    dataset_content_sha256: str = "a" * 64,
    scheme_id: str = "source",
    scheme_content_sha256: str = "b" * 64,
    sample_id: str = "sample-a",
    assembly_sha256: str = "c" * 64,
) -> FunctionalTypingResult:
    provenance = {
        "dataset_id": f"{tool_id}-display-name",
        "dataset_content_sha256": dataset_content_sha256,
        "scheme_id": scheme_id,
        "scheme_content_sha256": scheme_content_sha256,
        "tool_id": tool_id,
        "tool_version": "1.2" if tool_id == "mist" else "3.5.4",
        "method_identifier": f"{tool_id}-run-v1",
    }
    loci = tuple(f"locus-{index}" for index in range(len(states)))
    calls = tuple(
        NormalizedAlleleCall(
            **provenance,
            sample_id=sample_id,
            assembly_sha256=assembly_sha256,
            locus_id=locus_id,
            state=state,
            raw_value=state.upper(),
            raw_classification=state.upper(),
            allele_id="1"
            if state == "exact"
            else "INF-7"
            if state == "novel"
            else None,
            allele_sequence_sha256=(hashes or {}).get(index),
        )
        for index, (locus_id, state) in enumerate(zip(loci, states, strict=True))
    )
    sample_state = (
        "tool_failure"
        if "tool_failure" in states
        else "unevaluated"
        if set(states) - {"excluded"} == {"unevaluated"}
        else "success"
    )
    return FunctionalTypingResult(
        **provenance,
        scientific_parameters_json='{"mode":4}',
        operational_parameters_json="{}",
        calls=calls,
        sample_statuses=(
            (SampleTypingStatus(sample_id, sample_state, "miss", "fixture"),)
            if calls
            else ()
        ),
        source_locus_ids=loci,
        excluded_locus_ids=tuple(
            call.locus_id for call in calls if call.state == "excluded"
        ),
        prepared_scheme_identity=f"{tool_id}-reference",
        native_input_sha256="f" * 64 if tool_id == "mist" else None,
    )


class FunctionalComparisonTest(unittest.TestCase):
    def test_pairs_by_key_and_separates_state_agreement_from_hash_evidence(
        self,
    ) -> None:
        left = _result(
            "mist",
            (
                "exact",
                "exact",
                "exact",
                "absent",
                "exact",
                "partial",
                "excluded",
                "missing",
            ),
            {0: "d" * 64, 1: "d" * 64, 2: "d" * 64, 3: "d" * 64},
        )
        right = _result(
            "chewbbaca",
            (
                "novel",
                "exact",
                "exact",
                "absent",
                "missing",
                "exact",
                "exact",
                "absent",
            ),
            {0: "d" * 64, 1: "e" * 64, 3: "d" * 64, 6: "e" * 64},
        )
        comparison = compare_functional_typing_results(
            left,
            replace(
                right,
                calls=right.calls[::-1],
                source_locus_ids=right.source_locus_ids[::-1],
            ),
        )
        self.assertEqual(comparison, compare_functional_typing_results(left, right))
        self.assertEqual(comparison.total_pair_count, 8)
        self.assertEqual(comparison.jointly_evaluated_pair_count, 7)
        self.assertEqual(comparison.state_agreement_count, 3)
        self.assertEqual(comparison.state_disagreement_count, 4)
        self.assertAlmostEqual(comparison.state_agreement_percentage, 300 / 7)
        self.assertEqual(comparison.both_successful_pair_count, 3)
        self.assertEqual(comparison.hash_comparable_pair_count, 2)
        self.assertEqual(comparison.hash_agreement_count, 1)
        self.assertEqual(comparison.hash_disagreement_count, 1)
        self.assertEqual(comparison.missing_hash_pair_count, 1)
        self.assertEqual(comparison.hash_agreement_percentage, 50.0)
        self.assertEqual(comparison.left_counts.only_successful_count, 1)
        self.assertEqual(comparison.right_counts.only_successful_count, 2)
        self.assertEqual(comparison.left_counts.excluded_count, 1)
        self.assertEqual(comparison.right_counts.excluded_count, 0)
        matrix = {
            (cell.left_state, cell.right_state): cell.count
            for cell in comparison.state_matrix
        }
        self.assertEqual(sum(matrix.values()), 7)
        self.assertEqual(matrix["exact", "novel"], 1)
        self.assertEqual(matrix["exact", "exact"], 2)
        self.assertEqual(matrix["novel", "exact"], 0)
        evidence = {row.left.locus_id: row for row in comparison.evidence}
        self.assertNotIn("locus-3", evidence)
        self.assertFalse(evidence["locus-0"].state_agrees)
        self.assertTrue(evidence["locus-0"].hash_agrees)
        self.assertTrue(evidence["locus-1"].state_agrees)
        self.assertFalse(evidence["locus-1"].hash_agrees)
        self.assertEqual(
            evidence["locus-2"].left.allele_id, evidence["locus-2"].right.allele_id
        )
        self.assertIsNone(evidence["locus-2"].hash_agrees)
        self.assertIsNone(evidence["locus-6"].state_agrees)
        with self.assertRaises(FrozenInstanceError):
            comparison.total_pair_count = 0

    def test_unavailable_calls_do_not_create_agreement_or_hash_denominators(
        self,
    ) -> None:
        comparison = compare_functional_typing_results(
            _result("mist", ("tool_failure", "excluded")),
            _result("chewbbaca", ("unevaluated", "excluded")),
        )
        self.assertEqual(comparison.left_counts.tool_failure_count, 1)
        self.assertEqual(comparison.right_counts.unevaluated_count, 1)
        self.assertEqual(comparison.left_counts.evaluated_count, 0)
        self.assertEqual(comparison.right_counts.evaluated_count, 0)
        self.assertEqual(comparison.jointly_evaluated_pair_count, 0)
        self.assertEqual(comparison.hash_comparable_pair_count, 0)
        self.assertEqual(comparison.missing_hash_pair_count, 0)
        self.assertIsNone(comparison.state_agreement_percentage)
        self.assertIsNone(comparison.hash_agreement_percentage)
        self.assertEqual(len(comparison.evidence), 2)

        no_hashes = compare_functional_typing_results(
            _result("mist", ("exact",)), _result("chewbbaca", ("exact",))
        )
        self.assertEqual(no_hashes.state_agreement_percentage, 100.0)
        self.assertEqual(no_hashes.missing_hash_pair_count, 1)
        self.assertIsNone(no_hashes.hash_agreement_percentage)

    def test_rejects_incompatible_pairing(self) -> None:
        left = _result("mist", ("exact",))
        for right, message in (
            (_result("MiST", ("exact",)), "distinct, identified callers"),
            (_result("unknown", ("exact",)), "distinct, identified callers"),
            (_result("chewbbaca", ("exact",), scheme_id="other"), "source scheme"),
            (
                _result("chewbbaca", ("exact",), scheme_content_sha256="e" * 64),
                "source scheme",
            ),
            (
                _result("chewbbaca", ("exact",), dataset_content_sha256="e" * 64),
                "dataset content",
            ),
            (_result("chewbbaca", ("exact", "exact")), "source locus IDs"),
            (_result("chewbbaca", ("exact",), sample_id="other"), "sample IDs"),
            (
                _result("chewbbaca", ("exact",), assembly_sha256="e" * 64),
                "assembly digests",
            ),
        ):
            with (
                self.subTest(message=message),
                self.assertRaisesRegex(ValueError, message),
            ):
                compare_functional_typing_results(left, right)

    def test_assembly_digests_must_match_by_sample_not_just_as_a_set(self) -> None:
        left = _result("mist", ("exact",))
        right = _result("chewbbaca", ("absent",))
        left = replace(
            left,
            calls=left.calls
            + (replace(left.calls[0], sample_id="sample-b", assembly_sha256="e" * 64),),
            sample_statuses=left.sample_statuses
            + (replace(left.sample_statuses[0], sample_id="sample-b"),),
        )
        right = replace(
            right,
            calls=(
                replace(right.calls[0], sample_id="sample-b"),
                replace(right.calls[0], assembly_sha256="e" * 64),
            ),
            sample_statuses=(
                replace(right.sample_statuses[0], sample_id="sample-b"),
                *right.sample_statuses,
            ),
        )
        with self.assertRaisesRegex(ValueError, "assembly digests"):
            compare_functional_typing_results(left, right)

    def test_bundle_includes_versions_identities_counts_and_checksummed_evidence(
        self,
    ) -> None:
        comparison = compare_functional_typing_results(
            _result("mist", ("exact",), {0: "d" * 64}),
            _result("chewbbaca", ("exact",), {0: "e" * 64}),
        )
        with ZipFile(
            io.BytesIO(create_functional_comparison_bundle(comparison))
        ) as archive:
            manifest = json.loads(archive.read("manifest.json"))
            self.assertEqual(manifest["bundle_version"], 1)
            self.assertEqual(manifest["comparison_version"], 1)
            self.assertEqual(manifest["functional_call_result_version"], 1)
            self.assertEqual(
                set(manifest["members"]), set(archive.namelist()) - {"manifest.json"}
            )
            for name, digest in manifest["members"].items():
                self.assertEqual(sha256(archive.read(name)).hexdigest(), digest)
            summary = json.loads(archive.read("summary.json"))
            self.assertEqual(summary["scheme_id"], "source")
            self.assertEqual(summary["scheme_content_sha256"], "b" * 64)
            self.assertEqual(summary["dataset_content_sha256"], "a" * 64)
            self.assertEqual(
                summary["sample_assembly_sha256"], [["sample-a", "c" * 64]]
            )
            self.assertEqual(summary["source_locus_ids"], ["locus-0"])
            self.assertEqual(summary["left_run"]["native_input_sha256"], "f" * 64)
            self.assertEqual(summary["left_run"]["tool_version"], "1.2")
            self.assertEqual(summary["right_run"]["tool_id"], "chewbbaca")
            self.assertEqual(summary["right_run"]["tool_version"], "3.5.4")
            self.assertEqual(
                summary["right_run"]["prepared_scheme_identity"], "chewbbaca-reference"
            )
            self.assertEqual(summary["right_run"]["scientific_parameters"], {"mode": 4})
            self.assertEqual(summary["hash_agreement_percentage"], 0.0)
            self.assertEqual(summary["hash_comparable_pair_count"], 1)
            (evidence,) = json.loads(archive.read("discordance_evidence.json"))
            self.assertTrue(evidence["state_agrees"])
            self.assertFalse(evidence["hash_agrees"])
            self.assertEqual(evidence["left"]["allele_sequence_sha256"], "d" * 64)
            self.assertEqual(evidence["right"]["allele_sequence_sha256"], "e" * 64)
