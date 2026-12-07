"""Tests for normalized functional call validation and measurements."""

import json
import unittest
from pathlib import Path

from functional.calls import (
    FunctionalTypingResult,
    NormalizedAlleleCall,
    SampleTypingStatus,
    calculate_functional_summaries,
    calculate_lineage_summary,
    deserialize_functional_typing_result,
    serialize_functional_typing_result,
)
from functional.dataset import (
    AssemblySampleMetadata,
    ResolvedAssemblyDataset,
    ResolvedAssemblySample,
)


def _dataset_with_lineages(
    result: FunctionalTypingResult, *labels: str | None,
) -> ResolvedAssemblyDataset:
    assembly_hashes = {call.sample_id: call.assembly_sha256 for call in result.calls}
    return ResolvedAssemblyDataset(
        dataset_id=result.dataset_id,
        content_sha256=result.dataset_content_sha256,
        samples=tuple(
            ResolvedAssemblySample(
                sample_id=status.sample_id,
                assembly_path=Path(f"{status.sample_id}.fasta"),
                assembly_sha256=assembly_hashes[status.sample_id],
                metadata=AssemblySampleMetadata(lineage=label),
            )
            for status, label in zip(result.sample_statuses, labels, strict=True)
        ),
    )


def _call(sample_id: str, locus_id: str, state: str) -> NormalizedAlleleCall:
    allele_id = "1" if state == "exact" else "INF-1" if state == "novel" else None
    return NormalizedAlleleCall(
        dataset_id="dataset",
        dataset_content_sha256="a" * 64,
        sample_id=sample_id,
        assembly_sha256=("b" if sample_id == "sample-1" else "c") * 64,
        scheme_id="cgmlst-example",
        scheme_content_sha256="d" * 64,
        locus_id=locus_id,
        state=state,
        raw_value=allele_id or state.upper(),
        raw_classification=state.upper(),
        allele_id=allele_id,
        tool_id="chewbbaca",
        tool_version="3.5.4",
        method_identifier="chewbbaca-allele-call-v1",
    )


def _result() -> FunctionalTypingResult:
    calls = (
        _call("sample-1", "locus-a", "exact"),
        _call("sample-1", "locus-b", "novel"),
        _call("sample-1", "locus-c", "multicopy"),
        _call("sample-1", "locus-d", "excluded"),
        _call("sample-2", "locus-a", "absent"),
        _call("sample-2", "locus-b", "partial"),
        _call("sample-2", "locus-c", "missing"),
        _call("sample-2", "locus-d", "excluded"),
    )
    return FunctionalTypingResult(
        dataset_id="dataset",
        dataset_content_sha256="a" * 64,
        scheme_id="cgmlst-example",
        scheme_content_sha256="d" * 64,
        tool_id="chewbbaca",
        tool_version="3.5.4",
        method_identifier="chewbbaca-allele-call-v1",
        scientific_parameters_json=json.dumps(
            {"mode": 4}, sort_keys=True, separators=(",", ":")
        ),
        operational_parameters_json=json.dumps(
            {"cpu_count": 2}, sort_keys=True, separators=(",", ":")
        ),
        calls=calls,
        sample_statuses=(
            SampleTypingStatus("sample-1", "success", "miss", "calculated"),
            SampleTypingStatus("sample-2", "success", "hit", "reused"),
        ),
        source_locus_ids=("locus-a", "locus-b", "locus-c", "locus-d"),
        excluded_locus_ids=("locus-d",),
    )


class FunctionalCallTest(unittest.TestCase):
    """Protect state semantics, denominators, and cache round trips."""

    def test_calculates_explicit_denominators_and_multicopy_frequency(self) -> None:
        summaries = calculate_functional_summaries(_result())
        genomes = {summary.sample_id: summary for summary in summaries.genomes}
        loci = {summary.locus_id: summary for summary in summaries.loci}

        self.assertEqual(genomes["sample-1"].successful_call_count, 2)
        self.assertEqual(genomes["sample-1"].evaluated_locus_count, 3)
        self.assertAlmostEqual(
            genomes["sample-1"].completeness_percentage or 0.0,
            200.0 / 3.0,
        )
        self.assertEqual(loci["locus-a"].evaluated_genome_count, 2)
        self.assertEqual(loci["locus-a"].prevalence_percentage, 50.0)
        self.assertEqual(loci["locus-c"].multicopy_frequency_percentage, 50.0)
        self.assertIsNone(loci["locus-d"].prevalence_percentage)
        self.assertEqual(summaries.dataset.callable_locus_count, 3)
        self.assertEqual(summaries.dataset.excluded_locus_count, 1)

    def test_lineage_summary_groups_calls_and_preserves_distinct_states(self) -> None:
        result = _result()
        by_lineage = calculate_lineage_summary(
            result, _dataset_with_lineages(result, "test-A", "test-B")
        )
        rows = {(row.lineage, row.locus_id): row for row in by_lineage.loci}
        self.assertEqual(by_lineage.lineage_count, 2)
        self.assertEqual(rows["test-A", "locus-a"].unsuccessful_percentage, 0.0)
        self.assertEqual(rows["test-B", "locus-a"].absent_count, 1)
        self.assertEqual(rows["test-B", "locus-c"].missing_count, 1)
        self.assertEqual(rows["test-B", "locus-c"].unsuccessful_percentage, 100.0)
        self.assertIsNone(rows["test-A", "locus-d"].unsuccessful_percentage)

        pooled = calculate_lineage_summary(
            result, _dataset_with_lineages(result, "test-A", " test-A ")
        )
        first = pooled.loci[0]
        self.assertEqual((first.sample_count, first.evaluated_genome_count), (2, 2))
        self.assertEqual(first.unsuccessful_percentage, 50.0)
        self.assertEqual(pooled.loci[2].multicopy_count, 1)
        self.assertEqual(pooled.loci[1].partial_count, 1)

    def test_lineage_summary_does_not_infer_labels(self) -> None:
        result = _result()
        summary = calculate_lineage_summary(
            result, _dataset_with_lineages(result, "test-A", " Unknown ")
        )
        self.assertEqual(summary.unlabeled_sample_count, 1)
        self.assertEqual({row.lineage for row in summary.loci}, {"test-A"})
        self.assertEqual(summary.loci[0].evaluated_genome_count, 1)
        for placeholder in (None, "unknown", "TODO verify"):
            with self.subTest(placeholder=placeholder):
                unavailable = calculate_lineage_summary(
                    result, _dataset_with_lineages(result, placeholder, placeholder)
                )
                self.assertEqual(unavailable.unlabeled_sample_count, 2)
                self.assertEqual(unavailable.lineage_count, 0)
                self.assertEqual(unavailable.loci, ())

    def test_serialization_round_trip_revalidates_payload(self) -> None:
        result = _result()
        restored = deserialize_functional_typing_result(
            serialize_functional_typing_result(result)
        )
        self.assertEqual(restored, result)

    def test_failure_and_unevaluated_samples_remain_outside_denominators(
        self,
    ) -> None:
        locus_ids = ("locus-a", "locus-b", "locus-c")
        calls = (
            _call("sample-1", "locus-a", "exact"),
            _call("sample-1", "locus-b", "missing"),
            _call("sample-1", "locus-c", "excluded"),
            _call("sample-2", "locus-a", "tool_failure"),
            _call("sample-2", "locus-b", "tool_failure"),
            _call("sample-2", "locus-c", "excluded"),
            _call("sample-3", "locus-a", "unevaluated"),
            _call("sample-3", "locus-b", "unevaluated"),
            _call("sample-3", "locus-c", "excluded"),
        )
        result = FunctionalTypingResult(
            dataset_id="dataset",
            dataset_content_sha256="a" * 64,
            scheme_id="cgmlst-example",
            scheme_content_sha256="d" * 64,
            tool_id="chewbbaca",
            tool_version="3.5.4",
            method_identifier="chewbbaca-allele-call-v1",
            scientific_parameters_json='{"mode":4}',
            operational_parameters_json='{"cpu_count":2}',
            calls=calls,
            sample_statuses=(
                SampleTypingStatus("sample-1", "success", "miss", "called"),
                SampleTypingStatus(
                    "sample-2", "tool_failure", "not_cached", "failed"
                ),
                SampleTypingStatus(
                    "sample-3", "unevaluated", "imported", "no row"
                ),
            ),
            source_locus_ids=locus_ids,
            excluded_locus_ids=("locus-c",),
        )

        summaries = calculate_functional_summaries(result)
        genomes = {summary.sample_id: summary for summary in summaries.genomes}
        loci = {summary.locus_id: summary for summary in summaries.loci}

        self.assertEqual(genomes["sample-1"].evaluated_locus_count, 2)
        self.assertEqual(genomes["sample-2"].evaluated_locus_count, 0)
        self.assertEqual(genomes["sample-2"].tool_failure_count, 2)
        self.assertEqual(genomes["sample-3"].evaluated_locus_count, 0)
        self.assertEqual(genomes["sample-3"].unevaluated_count, 2)
        self.assertEqual(loci["locus-a"].evaluated_genome_count, 1)
        self.assertEqual(loci["locus-a"].tool_failure_count, 1)
        self.assertEqual(loci["locus-a"].unevaluated_count, 1)
        self.assertEqual(summaries.dataset.evaluated_sample_count, 1)
        self.assertEqual(summaries.dataset.failed_sample_count, 1)
        lineage = calculate_lineage_summary(
            result, _dataset_with_lineages(result, "test-A", "test-A", "test-A")
        )
        first, second, _excluded = lineage.loci
        self.assertEqual((first.sample_count, first.evaluated_genome_count), (3, 1))
        self.assertEqual(first.unsuccessful_percentage, 0.0)
        self.assertEqual(second.unsuccessful_percentage, 100.0)

    def test_rejects_success_without_allele_and_duplicate_call(self) -> None:
        with self.assertRaisesRegex(ValueError, "require an allele"):
            NormalizedAlleleCall(
                dataset_id="dataset",
                dataset_content_sha256="a" * 64,
                sample_id="sample",
                assembly_sha256="b" * 64,
                scheme_id="scheme",
                scheme_content_sha256="c" * 64,
                locus_id="locus",
                state="exact",
                raw_value="1",
                raw_classification="EXC",
            )

        result = _result()
        with self.assertRaisesRegex(ValueError, "duplicate normalized call"):
            FunctionalTypingResult(
                **{
                    **result.__dict__,
                    "calls": result.calls + (result.calls[0],),
                }
            )

        with self.assertRaisesRegex(ValueError, "complete sample-by-locus"):
            FunctionalTypingResult(
                **{
                    **result.__dict__,
                    "calls": result.calls[:-1],
                }
            )

        with self.assertRaisesRegex(ValueError, "Unsupported sample typing state"):
            SampleTypingStatus("sample", "unknown", "miss", "invalid")


if __name__ == "__main__":
    unittest.main()
