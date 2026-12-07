"""Tests for the portable functional evaluation result bundle."""

import csv
import hashlib
import io
import json
import unittest
import zipfile
from dataclasses import replace
from datetime import UTC, datetime
from pathlib import Path

from functional.calls import (
    FunctionalTypingResult,
    NormalizedAlleleCall,
    SampleTypingStatus,
)
from functional.dataset import (
    AssemblySampleMetadata,
    ResolvedAssemblyDataset,
    ResolvedAssemblySample,
)
from functional.export import (
    create_functional_evaluation_bundle,
    functional_evaluation_bundle_filename,
)
from functional.schemes import RegisteredCgMLSTScheme


def _fixture() -> tuple[
    FunctionalTypingResult,
    ResolvedAssemblyDataset,
    RegisteredCgMLSTScheme,
]:
    dataset = ResolvedAssemblyDataset(
        dataset_id="example/dataset",
        content_sha256="a" * 64,
        samples=(
            ResolvedAssemblySample(
                sample_id="sample-1",
                assembly_path=Path("/private/assembly.fa.gz"),
                assembly_sha256="b" * 64,
                metadata=AssemblySampleMetadata(
                    source_license="example license",
                    source_citation="example citation",
                ),
            ),
        ),
        scheme_id="cgmlst-example",
        manifest_path=Path("/private/genome-set.toml"),
        manifest_sha256="c" * 64,
    )
    calls = (
        NormalizedAlleleCall(
            dataset_id=dataset.dataset_id,
            dataset_content_sha256=dataset.content_sha256,
            sample_id="sample-1",
            assembly_sha256="b" * 64,
            scheme_id="cgmlst-example",
            scheme_content_sha256="d" * 64,
            locus_id="locus-a",
            state="exact",
            raw_value="1",
            raw_classification="EXC",
            allele_id="1",
            tool_id="chewbbaca",
            tool_version="3.5.4",
            method_identifier="chewbbaca-allele-call-v1",
        ),
        NormalizedAlleleCall(
            dataset_id=dataset.dataset_id,
            dataset_content_sha256=dataset.content_sha256,
            sample_id="sample-1",
            assembly_sha256="b" * 64,
            scheme_id="cgmlst-example",
            scheme_content_sha256="d" * 64,
            locus_id="locus-b",
            state="excluded",
            raw_value=None,
            raw_classification="PREPARATION_EXCLUDED",
            tool_id="chewbbaca",
            tool_version="3.5.4",
            method_identifier="chewbbaca-allele-call-v1",
        ),
    )
    result = FunctionalTypingResult(
        dataset_id=dataset.dataset_id,
        dataset_content_sha256=dataset.content_sha256,
        scheme_id="cgmlst-example",
        scheme_content_sha256="d" * 64,
        tool_id="chewbbaca",
        tool_version="3.5.4",
        method_identifier="chewbbaca-allele-call-v1",
        scientific_parameters_json='{"mode":4}',
        operational_parameters_json='{"cpu_count":2}',
        calls=calls,
        sample_statuses=(
            SampleTypingStatus("sample-1", "success", "hit", "reused"),
        ),
        source_locus_ids=("locus-a", "locus-b"),
        excluded_locus_ids=("locus-b",),
        prepared_scheme_identity="e" * 64,
    )
    scheme = RegisteredCgMLSTScheme(
        scheme_id="cgmlst-example",
        organism_label="Example organism",
        archive_path=Path("/private/scheme.tar.zst"),
        inventory_record=(
            ("scheme_id", "cgmlst-example"),
            ("source_license", "example scheme license"),
        ),
        placeholder_fields=(),
    )
    return result, dataset, scheme


class FunctionalExportTest(unittest.TestCase):
    """Protect open members, checksums, and local-path exclusion."""

    def test_creates_self_describing_bundle_without_absolute_paths(self) -> None:
        result, dataset, scheme = _fixture()
        bundle = create_functional_evaluation_bundle(
            result,
            dataset=dataset,
            registered_scheme=scheme,
            preparation_findings=("one locus excluded",),
            citations=("tool citation",),
            licensing_information=("tool license",),
            dependency_versions={"pyrodigal": "3.6.3", "blastp": "2.17"},
            created_at=datetime(2026, 1, 2, tzinfo=UTC),
        )
        repeated_bundle = create_functional_evaluation_bundle(
            result,
            dataset=dataset,
            registered_scheme=scheme,
            preparation_findings=("one locus excluded",),
            citations=("tool citation",),
            licensing_information=("tool license",),
            dependency_versions={"pyrodigal": "3.6.3", "blastp": "2.17"},
            created_at=datetime(2026, 1, 2, tzinfo=UTC),
        )
        with zipfile.ZipFile(io.BytesIO(bundle)) as archive:
            member_names = set(archive.namelist())
            manifest = json.loads(archive.read("manifest.json"))
            lineage_table = archive.read("lineage_locus_summary.tsv").decode()
            lineage_rows = csv.DictReader(io.StringIO(lineage_table), dialect="excel-tab")
            self.assertEqual(list(lineage_rows), [])
            for member_name, expected_sha256 in manifest["members"].items():
                self.assertEqual(
                    hashlib.sha256(archive.read(member_name)).hexdigest(),
                    expected_sha256,
                )

        self.assertEqual(manifest["stage_status"], "complete")
        self.assertEqual(bundle, repeated_bundle)
        with zipfile.ZipFile(io.BytesIO(bundle)) as archive:
            provenance = json.loads(archive.read("run_provenance.json"))
        self.assertEqual(
            provenance["tool_versions"],
            {
                "blastp": "2.17",
                "chewbbaca": "3.5.4",
                "pyrodigal": "3.6.3",
            },
        )
        self.assertTrue(
            {
                "manifest.json",
                "normalized_calls.tsv",
                "genome_summary.tsv",
                "locus_summary.tsv",
                "lineage_locus_summary.tsv",
                "excluded_loci.tsv",
                "dataset.json",
                "scheme.json",
                "run_provenance.json",
                "summary.json",
            }.issubset(member_names)
        )
        self.assertNotIn(b"/private/", bundle)
        self.assertEqual(
            functional_evaluation_bundle_filename(result),
            "example-dataset-cgmlst-example-chewbbaca-functional-evaluation.zip",
        )

    def test_exports_full_lineage_table_when_labels_are_declared(self) -> None:
        result, dataset, scheme = _fixture()
        (sample,) = dataset.samples
        sample = replace(sample, metadata=replace(sample.metadata, lineage="test-A"))
        bundle = create_functional_evaluation_bundle(
            result, dataset=replace(dataset, samples=(sample,)), registered_scheme=scheme
        )
        with zipfile.ZipFile(io.BytesIO(bundle)) as archive:
            table = archive.read("lineage_locus_summary.tsv").decode()
        called, excluded = csv.DictReader(io.StringIO(table), dialect="excel-tab")
        self.assertEqual(called["lineage"], "test-A")
        self.assertEqual(called["locus_id"], "locus-a")
        self.assertEqual(called["unsuccessful_percentage"], "0.0")
        self.assertEqual(excluded["evaluated_genome_count"], "0")
        self.assertEqual(excluded["unsuccessful_percentage"], "unavailable")

    def test_mist_bundle_attributes_versions_to_the_selected_caller(self) -> None:
        result, dataset, scheme = _fixture()
        tool = {
            "tool_id": "mist",
            "tool_version": "1.5.0",
            "method_identifier": "mist-call-v1",
        }
        result = replace(
            result,
            **tool,
            calls=tuple(replace(call, **tool) for call in result.calls),
        )
        bundle = create_functional_evaluation_bundle(
            result, dataset=dataset, registered_scheme=scheme,
            dependency_versions={"minimap2": "2.26"},
        )
        with zipfile.ZipFile(io.BytesIO(bundle)) as archive:
            provenance = json.loads(archive.read("run_provenance.json"))
            self.assertEqual(
                provenance["tool_versions"], {"mist": "1.5.0", "minimap2": "2.26"}
            )
            self.assertNotIn(b"chewBBACA", archive.read("excluded_loci.tsv"))
        self.assertIn("-mist-", functional_evaluation_bundle_filename(result))
        with self.assertRaisesRegex(ValueError, "conflicting"):
            create_functional_evaluation_bundle(
                result, dataset=dataset, dependency_versions={"mist": "other"}
            )

    def test_rejects_mismatched_dataset_identity(self) -> None:
        result, dataset, _scheme = _fixture()
        mismatched = ResolvedAssemblyDataset(
            **{**dataset.__dict__, "content_sha256": "f" * 64}
        )
        with self.assertRaisesRegex(ValueError, "does not match"):
            create_functional_evaluation_bundle(result, dataset=mismatched)

        mismatched_scheme = RegisteredCgMLSTScheme(
            **{**_scheme.__dict__, "scheme_id": "different-scheme"}
        )
        with self.assertRaisesRegex(ValueError, "scheme identity"):
            create_functional_evaluation_bundle(
                result,
                dataset=dataset,
                registered_scheme=mismatched_scheme,
            )

    def test_partial_bundle_preserves_failure_state_without_status_message(
        self,
    ) -> None:
        result, dataset, scheme = _fixture()
        partial_result = replace(
            result,
            calls=(
                *result.calls,
                *(
                    replace(
                        call,
                        sample_id="sample-2",
                        assembly_sha256="f" * 64,
                        state=(
                            "excluded"
                            if call.locus_id in result.excluded_locus_ids
                            else "tool_failure"
                        ),
                        raw_value=None,
                        raw_classification=(
                            "PREPARATION_EXCLUDED"
                            if call.locus_id in result.excluded_locus_ids
                            else "TOOL_FAILURE"
                        ),
                        allele_id=None,
                    )
                    for call in result.calls
                ),
            ),
            sample_statuses=(
                *result.sample_statuses,
                SampleTypingStatus(
                    "sample-2",
                    "tool_failure",
                    "miss",
                    "failure details at /private/native-output",
                ),
            ),
        )
        partial_result = replace(
            partial_result,
            calls=tuple(
                replace(
                    call,
                    state="missing",
                    raw_value="MISSING",
                    raw_classification="MISSING",
                    allele_id=None,
                )
                if call.sample_id == "sample-1" and call.locus_id == "locus-a"
                else call
                for call in partial_result.calls
            ),
        )
        bundle = create_functional_evaluation_bundle(
            partial_result,
            dataset=dataset,
            registered_scheme=scheme,
            created_at=datetime(2026, 1, 2, tzinfo=UTC),
        )
        with zipfile.ZipFile(io.BytesIO(bundle)) as archive:
            manifest = json.loads(archive.read("manifest.json"))
            provenance = json.loads(archive.read("run_provenance.json"))
            normalized_calls = archive.read("normalized_calls.tsv")

        self.assertEqual(manifest["stage_status"], "partial")
        self.assertEqual(
            provenance["sample_statuses"][1],
            {
                "sample_id": "sample-2",
                "state": "tool_failure",
                "cache_status": "miss",
            },
        )
        self.assertNotIn(b"/private/native-output", bundle)
        self.assertIn(b"\tmissing\t", normalized_calls)

    def test_all_unevaluated_samples_still_form_a_partial_artifact(self) -> None:
        result, dataset, scheme = _fixture()
        unevaluated_result = replace(
            result,
            calls=tuple(
                replace(
                    call,
                    state=(
                        "excluded"
                        if call.locus_id in result.excluded_locus_ids
                        else "unevaluated"
                    ),
                    raw_value=None,
                    raw_classification=(
                        "PREPARATION_EXCLUDED"
                        if call.locus_id in result.excluded_locus_ids
                        else None
                    ),
                    allele_id=None,
                )
                for call in result.calls
            ),
            sample_statuses=(
                SampleTypingStatus(
                    "sample-1", "unevaluated", "imported", "no native row"
                ),
            ),
        )
        bundle = create_functional_evaluation_bundle(
            unevaluated_result,
            dataset=dataset,
            registered_scheme=scheme,
            created_at=datetime(2026, 1, 2, tzinfo=UTC),
        )
        with zipfile.ZipFile(io.BytesIO(bundle)) as archive:
            manifest = json.loads(archive.read("manifest.json"))

        self.assertEqual(manifest["stage_status"], "partial")


if __name__ == "__main__":
    unittest.main()
