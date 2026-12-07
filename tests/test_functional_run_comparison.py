"""Synthetic tests for saved functional run comparisons and their ZIP export."""

import io
import json
import unittest
from dataclasses import replace
from hashlib import sha256
from zipfile import ZipFile

from functional.calls import (
    FunctionalTypingResult,
    NormalizedAlleleCall,
    SampleTypingStatus,
)
from functional.comparison import compare_functional_typing_results
from functional.run_comparison import (
    compare_saved_runs,
    create_saved_comparison_bundle,
)

PAIRING_HEADER = "left_sample_id\tright_sample_id\tleft_depth\tright_depth\n"
LOCUS_HEADER = "left_locus_id\tright_locus_id\n"


def _run(
    samples: tuple[tuple[str, str], ...] = (("sample-a", "a"),),
    loci: tuple[str, ...] = ("shared",),
    *,
    tool_id: str = "mist",
    scheme_id: str = "source",
    cache_status: str = "miss",
) -> FunctionalTypingResult:
    provenance = {
        "dataset_id": "fixture",
        "dataset_content_sha256": sha256(repr(sorted(samples)).encode()).hexdigest(),
        "scheme_id": scheme_id,
        "scheme_content_sha256": sha256(scheme_id.encode()).hexdigest(),
        "tool_id": tool_id,
        "tool_version": "1.5.0" if tool_id == "mist" else "3.5.4",
        "method_identifier": f"{tool_id}-run-v1",
    }
    return FunctionalTypingResult(
        **provenance,
        scientific_parameters_json='{"mode":4}',
        operational_parameters_json="{}",
        calls=tuple(
            NormalizedAlleleCall(
                **provenance,
                sample_id=sample_id,
                assembly_sha256=digest * 64,
                locus_id=locus_id,
                state="exact",
                raw_value="1",
                raw_classification="EXACT",
                allele_id="1",
                allele_sequence_sha256="d" * 64,
            )
            for sample_id, digest in samples
            for locus_id in loci
        ),
        sample_statuses=tuple(
            SampleTypingStatus(sample_id, "success", cache_status, "fixture")
            for sample_id, _ in samples
        ),
        source_locus_ids=loci,
    )


class SavedRunComparisonTest(unittest.TestCase):
    def test_callers_preserves_strict_identity_and_agreement_counts(self) -> None:
        left = _run(loci=("agree", "disagree", "no-hash"))
        right = _run(loci=left.source_locus_ids, tool_id="chewbbaca")
        agree, disagree, no_hash = right.calls
        right = replace(
            right,
            calls=(
                replace(no_hash, allele_sequence_sha256=None),
                replace(disagree, allele_sequence_sha256="e" * 64),
                replace(agree, state="novel", allele_id="INF-1"),
            ),
        )
        expected = compare_functional_typing_results(left, right)
        report = compare_saved_runs(left, right, mode="callers")
        self.assertEqual(report.mode, "callers")
        self.assertEqual(report.summary["paired_sample_count"], 1)
        for field in (
            "state_agreement_count",
            "jointly_evaluated_pair_count",
            "hash_agreement_count",
            "hash_disagreement_count",
            "hash_comparable_pair_count",
            "missing_hash_pair_count",
        ):
            with self.subTest(field=field):
                self.assertEqual(report.summary[field], getattr(expected, field))
        with self.assertRaises(ValueError):
            compare_saved_runs(left, left, mode="callers")
        with self.assertRaises(ValueError):
            compare_saved_runs(
                left,
                _run((("sample-a", "b"),), left.source_locus_ids, tool_id="chewbbaca"),
                mode="callers",
            )

    def test_schemes_require_explicit_locus_equivalence_and_keep_overlap(self) -> None:
        left = _run(
            (
                ("sample-a", "a"),
                ("sample-b", "b"),
                ("left-only", "c"),
                ("mismatch", "d"),
            ),
            ("shared", "left-locus"),
        )
        right = _run(
            (
                ("sample-b", "b"),
                ("sample-a", "a"),
                ("right-only", "f"),
                ("mismatch", "e"),
            ),
            ("shared", "right-locus"),
            scheme_id="other",
        )
        right = replace(
            right,
            calls=(
                replace(
                    right.calls[0],
                    state="absent",
                    raw_value="LNF",
                    raw_classification="LNF",
                    allele_id=None,
                    allele_sequence_sha256=None,
                ),
                replace(right.calls[1], allele_sequence_sha256="e" * 64),
                *right.calls[2:],
            ),
        )
        unmapped = compare_saved_runs(left, right, mode="schemes")
        self.assertEqual(unmapped.summary["mapped_locus_count"], 0)
        self.assertEqual(unmapped.summary["hash_comparable_pair_count"], 0)
        report = compare_saved_runs(
            left,
            right,
            mode="schemes",
            minimum_shared_loci=2,
            locus_mapping_tsv=LOCUS_HEADER + "left-locus\tright-locus\n",
        )
        self.assertEqual(report.mode, "schemes")
        for field, expected in {
            "left_sample_count": 4,
            "right_sample_count": 4,
            "assembly_checksum_mismatch_count": 1,
            "paired_sample_count": 2,
            "mapped_locus_count": 1,
            "hash_comparable_pair_count": 2,
            "hash_agreement_count": 1,
            "hash_disagreement_count": 1,
        }.items():
            with self.subTest(field=field):
                self.assertEqual(report.summary[field], expected)
        for sample_id in ("left-only", "right-only"):
            with self.subTest(sample_id=sample_id):
                self.assertTrue(
                    any(sample_id in row.values() for row in report.overlap_rows)
                )
        # Distances use each run's own loci, not just the cross-scheme mapping.
        (distance,) = report.distance_rows
        self.assertEqual(distance["left_comparable_locus_count"], 2)
        self.assertEqual(distance["right_comparable_locus_count"], 1)
        self.assertEqual(distance["left_distance_percentage"], 0.0)
        self.assertIsNone(distance["right_distance_percentage"])

    def test_schemes_rejects_unknown_and_non_bijective_locus_mappings(self) -> None:
        left = _run(loci=("shared", "left-locus"))
        right = _run(loci=("shared", "right-locus"), scheme_id="other")
        for rows in (
            "unknown\tright-locus\n",
            "left-locus\tunknown\n",
            "shared\tshared\nshared\tright-locus\n",
            "shared\tshared\nleft-locus\tshared\n",
        ):
            with self.subTest(rows=rows), self.assertRaises(ValueError):
                compare_saved_runs(
                    left, right, mode="schemes", locus_mapping_tsv=LOCUS_HEADER + rows
                )

    def test_repeat_requires_same_caller_scheme_and_full_sample_identity(self) -> None:
        samples = (("sample-a", "a"), ("sample-b", "b"))
        left = _run(samples)
        right = replace(
            _run(samples[::-1], cache_status="hit"),
            scientific_parameters_json='{"mode":5}',
        )
        report = compare_saved_runs(left, right, mode="repeat")
        self.assertEqual(report.mode, "repeat")
        self.assertEqual(report.summary["paired_sample_count"], 2)
        self.assertFalse(report.summary["scientific_parameters_match"])
        self.assertEqual(report.summary["left_cache_hit_sample_count"], 0)
        self.assertEqual(report.summary["right_cache_hit_sample_count"], 2)
        self.assertTrue(
            compare_saved_runs(left, left, mode="repeat").summary[
                "scientific_parameters_match"
            ]
        )
        for incompatible in (
            _run(samples[:1]),
            _run((("sample-a", "b"), ("sample-b", "a"))),
            _run(samples, tool_id="chewbbaca"),
            _run(samples, scheme_id="other"),
        ):
            with self.subTest(incompatible=incompatible), self.assertRaises(ValueError):
                compare_saved_runs(left, incompatible, mode="repeat")

    def test_depth_pairs_distinct_assemblies_and_exports_checksummed_evidence(
        self,
    ) -> None:
        left = _run((("original", "a"), ("same-id", "b")), ("shared", "other"))
        right = _run(
            (("downsampled", "c"), ("same-id", "f")),
            left.source_locus_ids,
            cache_status="hit",
        )
        right = replace(
            right,
            calls=(
                replace(right.calls[0], allele_sequence_sha256="e" * 64),
                replace(
                    right.calls[1],
                    state="absent",
                    raw_value="LNF",
                    raw_classification="LNF",
                    allele_id=None,
                    allele_sequence_sha256=None,
                ),
                *right.calls[2:],
            ),
        )
        report = compare_saved_runs(
            left,
            right,
            mode="depth",
            pairing_tsv=PAIRING_HEADER + "original\tdownsampled\t40\t12.5\n",
        )
        self.assertEqual(report.mode, "depth")
        self.assertEqual(report.summary["paired_sample_count"], 1)
        self.assertEqual(report.summary["assembly_checksum_mismatch_count"], 1)
        (row,) = report.sample_rows
        for field, expected in {
            "left_sample_id": "original",
            "right_sample_id": "downsampled",
            "left_depth": 40,
            "right_depth": 12.5,
            "left_cache_status": "miss",
            "right_cache_status": "hit",
            "left_completeness_percentage": 100.0,
            "right_completeness_percentage": 50.0,
            "state_agreement_count": 1,
            "hash_disagreement_count": 1,
        }.items():
            with self.subTest(field=field):
                self.assertEqual(row[field], expected)

        with ZipFile(io.BytesIO(create_saved_comparison_bundle(report))) as archive:
            manifest = json.loads(archive.read("manifest.json"))
            self.assertEqual(
                set(manifest["members"]), set(archive.namelist()) - {"manifest.json"}
            )
            self.assertTrue(
                {
                    "provenance.json",
                    "summary.json",
                    "sample_rows.json",
                    "evidence_rows.json",
                    "overlap_rows.json",
                    "distance_rows.json",
                }.issubset(manifest["members"])
            )
            for name, digest in manifest["members"].items():
                self.assertEqual(sha256(archive.read(name)).hexdigest(), digest)
            self.assertEqual(json.loads(archive.read("sample_rows.json")), [row])
            evidence = {
                item["left_locus_id"]: item
                for item in json.loads(archive.read("evidence_rows.json"))
            }
            shared = evidence["shared"]
            self.assertEqual(shared["left_sample_id"], "original")
            self.assertEqual(shared["right_sample_id"], "downsampled")
            self.assertEqual(shared["right_locus_id"], "shared")
            self.assertTrue(shared["state_agrees"])
            self.assertIs(shared["hash_agrees"], False)
            self.assertEqual(evidence["other"]["left_raw_value"], "1")
            self.assertEqual(evidence["other"]["right_raw_value"], "LNF")
            self.assertIsNone(evidence["other"]["hash_agrees"])

    def test_depth_rejects_invalid_tsv(self) -> None:
        left = _run((("a", "a"), ("b", "b")))
        right = _run((("x", "c"), ("y", "f")))
        for tsv in (
            None,
            PAIRING_HEADER.replace("left_depth", "depth") + "a\tx\t40\t10\n",
            PAIRING_HEADER + "unknown\tx\t40\t10\n",
            PAIRING_HEADER + "a\tunknown\t40\t10\n",
            PAIRING_HEADER + "a\tx\t40\t10\na\ty\t40\t10\n",
            PAIRING_HEADER + "a\tx\t40\t10\nb\tx\t40\t10\n",
            PAIRING_HEADER + "a\tx\t0\t10\n",
            PAIRING_HEADER + "a\tx\t40\t-1\n",
            PAIRING_HEADER + "a\tx\t40\t40\n",
            PAIRING_HEADER + "a\tx\tNaN\t10\n",
            PAIRING_HEADER + "a\tx\t40\tinf\n",
        ):
            with self.subTest(tsv=tsv), self.assertRaises(ValueError):
                compare_saved_runs(left, right, mode="depth", pairing_tsv=tsv)
