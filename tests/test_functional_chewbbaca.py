"""Tests for chewBBACA native-result normalization and import caching."""

import gzip
import json
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from unittest import mock

import functional.chewbbaca as chewbbaca_module
from functional.cache import (
    FunctionalResultCache,
    SchemeContentFingerprint,
)
from functional.chewbbaca import (
    ChewBBACAPreparationSettings,
    ChewBBACAToolVersions,
    PreparedChewBBACASchema,
    classify_chewbbaca_value,
    create_prepared_allele_sequence_hashes,
    import_chewbbaca_results,
    inspect_chewbbaca_source_scheme,
    locate_chewbbaca_result_directory,
    parse_chewbbaca_results,
    prepare_chewbbaca_schema,
    run_chewbbaca_dataset,
    stage_assembly_for_chewbbaca,
)
from functional.dataset import (
    AssemblySampleMetadata,
    ResolvedAssemblyDataset,
    ResolvedAssemblySample,
)
from functional.schemes import RegisteredCgMLSTScheme, ResolvedCgMLSTScheme


def _dataset(directory_path: Path) -> ResolvedAssemblyDataset:
    samples = []
    for index, sample_id in enumerate(("sample-1", "sample-2"), start=1):
        assembly_path = directory_path / f"{sample_id}.fa.gz"
        assembly_path.write_bytes(b"compressed fixture")
        samples.append(
            ResolvedAssemblySample(
                sample_id=sample_id,
                assembly_path=assembly_path,
                assembly_sha256=str(index) * 64,
                metadata=AssemblySampleMetadata(),
            )
        )
    return ResolvedAssemblyDataset(
        dataset_id="dataset",
        content_sha256="a" * 64,
        samples=tuple(samples),
        scheme_id="cgmlst-example",
    )


def _write_native_results(result_path: Path) -> None:
    result_path.mkdir(parents=True)
    (result_path / "results_alleles.tsv").write_text(
        "FILE\tlocus-a\tlocus-b\tlocus-c\tlocus-d\tlocus-e\tlocus-f\n"
        "sample-1\t1\tINF-2\tLNF\tPLOT3\tNIPH\tPLNF\n",
        encoding="utf-8",
    )
    (result_path / "results_contigsInfo.tsv").write_text(
        "FILE\tlocus-a\tlocus-b\tlocus-c\tlocus-d\tlocus-e\tlocus-f\n"
        "sample-1\tcontig1&1-9&1\tcontig2&1-9&1\tLNF\tPLOT3\tNIPH\tPLNF\n",
        encoding="utf-8",
    )
    (result_path / "logging_info.txt").write_text(
        "chewBBACA version: 3.5.4\n"
        "Number of inputs: 1\n"
        "Number of loci: 6\n"
        "Used this number of CPU cores: 2\n"
        "Used a BSR of: 0.6\n",
        encoding="utf-8",
    )
    (result_path / "novel_alleles.fasta").write_text(
        ">locus-b_INF-2\nATGAAATAA\n",
        encoding="utf-8",
    )


def _write_consistent_native_summaries(result_path: Path) -> None:
    (result_path / "results_statistics.tsv").write_text(
        "FILE\tEXC\tINF\tPLOT3\tNIPH\tLNF\tPLNF\tTotal_CDSs\n"
        "sample-1\t1\t1\t1\t1\t1\t1\t6\n",
        encoding="utf-8",
    )
    (result_path / "loci_summary_stats.tsv").write_text(
        "Locus\tEXC\tINF\tPLOT3\tNIPH\tLNF\tTotal_CDS\n"
        "locus-a\t1\t0\t0\t0\t0\t1\n"
        "locus-b\t0\t1\t0\t0\t0\t1\n"
        "locus-c\t0\t0\t0\t0\t1\t0\n"
        "locus-d\t0\t0\t1\t0\t0\t1\n"
        "locus-e\t0\t0\t0\t1\t0\t1\n"
        "locus-f\t0\t0\t0\t0\t1\t0\n",
        encoding="utf-8",
    )
    (result_path / "paralogous_counts.tsv").write_text(
        "Locus\tCount\nlocus-a\t1\nlocus-e\t1\n", encoding="utf-8"
    )
    (result_path / "paralogous_loci.tsv").write_text(
        "Genome\tLoci\tCDS\nsample-1\tlocus-e|locus-a\tcds-1\n",
        encoding="utf-8",
    )
    (result_path / "missing_classes.tsv").write_text(
        "Index\tGenome\tLocus\tLocus_classification\tCDS\tCDS_classification\n"
        "1\tsample-1\tlocus-d\tPLOT3\tcds-2\tPLOT3\n",
        encoding="utf-8",
    )
    (result_path / "missing_classes.fasta").write_text(
        ">1|sample-1|locus-d&PLOT3|cds-2&PLOT3\nATGAAATAA\n",
        encoding="utf-8",
    )


class ChewBBACAImportTest(unittest.TestCase):
    """Protect native state mapping, identity validation, and cache reuse."""

    def test_classifies_all_supported_native_values(self) -> None:
        expected = {
            "1": "exact",
            "INF-2": "novel",
            "LNF": "absent",
            "PLNF": "unevaluated",
            "PLOT3": "partial",
            "PLOT5": "partial",
            "LOTSC": "partial",
            "ASM": "partial",
            "ALM": "partial",
            "NIPH": "multicopy",
            "NIPHEM": "multicopy",
            "PAMA": "multicopy",
        }
        for value, state in expected.items():
            with self.subTest(value=value):
                self.assertEqual(classify_chewbbaca_value(value)[0], state)
        with self.assertRaisesRegex(ValueError, "Unknown"):
            classify_chewbbaca_value("unexpected")

    def test_parses_calls_coordinates_novel_hash_and_missing_sample(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory_path = Path(temporary_directory)
            dataset = _dataset(directory_path)
            result_path = directory_path / "results"
            _write_native_results(result_path)
            result = parse_chewbbaca_results(
                result_path,
                dataset=dataset,
                scheme_id="cgmlst-example",
                scheme_content_sha256="b" * 64,
                source_locus_ids=(
                    "locus-a",
                    "locus-b",
                    "locus-c",
                    "locus-d",
                    "locus-e",
                    "locus-f",
                    "locus-g",
                ),
                excluded_locus_ids=("locus-g",),
                exact_allele_sequence_hashes={("locus-a", "1"): "c" * 64},
            )

        calls = {(call.sample_id, call.locus_id): call for call in result.calls}
        self.assertEqual(calls[("sample-1", "locus-a")].state, "exact")
        self.assertEqual(
            calls[("sample-1", "locus-a")].allele_sequence_sha256,
            "c" * 64,
        )
        self.assertEqual(calls[("sample-1", "locus-b")].state, "novel")
        self.assertIsNotNone(
            calls[("sample-1", "locus-b")].allele_sequence_sha256
        )
        self.assertEqual(calls[("sample-1", "locus-e")].state, "multicopy")
        self.assertEqual(calls[("sample-1", "locus-f")].state, "unevaluated")
        self.assertEqual(calls[("sample-1", "locus-g")].state, "excluded")
        self.assertEqual(calls[("sample-2", "locus-a")].state, "unevaluated")
        self.assertEqual(
            calls[("sample-1", "locus-a")].coordinate_evidence,
            "contig1&1-9&1",
        )
        self.assertIsNone(
            calls[("sample-1", "locus-c")].coordinate_evidence
        )
        self.assertEqual(result.tool_version, "3.5.4")
        self.assertEqual(
            json.loads(result.scientific_parameters_json)["blast_score_ratio"],
            0.6,
        )
        self.assertEqual(
            json.loads(result.operational_parameters_json)["cpu_count"], 2
        )

    def test_import_cache_uses_native_content_and_force_reparse(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory_path = Path(temporary_directory)
            dataset = _dataset(directory_path)
            result_path = directory_path / "parent" / "results_20260101"
            _write_native_results(result_path)
            result_cache = FunctionalResultCache(directory_path / "cache")
            arguments = {
                "dataset": dataset,
                "scheme_id": "cgmlst-example",
                "scheme_content_sha256": "b" * 64,
                "source_locus_ids": (
                    "locus-a",
                    "locus-b",
                    "locus-c",
                    "locus-d",
                    "locus-e",
                    "locus-f",
                ),
                "result_cache": result_cache,
            }
            first = import_chewbbaca_results(
                directory_path / "parent", **arguments
            )
            second = import_chewbbaca_results(result_path, **arguments)
            forced = import_chewbbaca_results(
                result_path, force_reparse=True, **arguments
            )
            relabelled_dataset = replace(dataset, dataset_id="renamed-dataset")
            with_dataset_label = import_chewbbaca_results(
                result_path, **{**arguments, "dataset": relabelled_dataset}
            )
            with_scheme_label = import_chewbbaca_results(
                result_path, **{**arguments, "scheme_id": "renamed-scheme"}
            )
            with_exact_hashes = import_chewbbaca_results(
                result_path,
                exact_allele_sequence_hashes={
                    ("locus-a", "1"): "c" * 64
                },
                **arguments,
            )
            self.assertEqual(
                locate_chewbbaca_result_directory(result_path), result_path
            )

        self.assertEqual(first.cache_status, "miss")
        self.assertEqual(second.cache_status, "hit")
        self.assertEqual(forced.cache_status, "forced_recompute")
        self.assertEqual(with_dataset_label.cache_status, "miss")
        self.assertEqual(with_dataset_label.result.dataset_id, "renamed-dataset")
        self.assertEqual(with_scheme_label.cache_status, "miss")
        self.assertEqual(with_scheme_label.result.scheme_id, "renamed-scheme")
        self.assertEqual(with_exact_hashes.cache_status, "miss")
        exact_call = next(
            call
            for call in with_exact_hashes.result.calls
            if call.sample_id == "sample-1" and call.locus_id == "locus-a"
        )
        self.assertEqual(exact_call.allele_sequence_sha256, "c" * 64)

    def test_maps_unique_assembly_basename_and_rejects_ambiguous_alias(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory_path = Path(temporary_directory)
            unique_assembly_path = directory_path / "native-name.fa.gz"
            unique_assembly_path.write_bytes(b"assembly")
            unique_dataset = ResolvedAssemblyDataset(
                dataset_id="unique",
                content_sha256="a" * 64,
                samples=(
                    ResolvedAssemblySample(
                        sample_id="stable-id",
                        assembly_path=unique_assembly_path,
                        assembly_sha256="b" * 64,
                        metadata=AssemblySampleMetadata(),
                    ),
                ),
            )
            unique_result_path = directory_path / "unique-results"
            unique_result_path.mkdir()
            (unique_result_path / "results_alleles.tsv").write_text(
                "FILE\tlocus-a\nnative-name\t1\n", encoding="utf-8"
            )
            unique_result = parse_chewbbaca_results(
                unique_result_path,
                dataset=unique_dataset,
                scheme_id="scheme",
                scheme_content_sha256="c" * 64,
                source_locus_ids=("locus-a",),
            )

            ambiguous_samples = []
            for index in (1, 2):
                assembly_path = directory_path / str(index) / "shared.fa.gz"
                assembly_path.parent.mkdir()
                assembly_path.write_bytes(b"assembly")
                ambiguous_samples.append(
                    ResolvedAssemblySample(
                        sample_id=f"sample-{index}",
                        assembly_path=assembly_path,
                        assembly_sha256=str(index) * 64,
                        metadata=AssemblySampleMetadata(),
                    )
                )
            ambiguous_dataset = ResolvedAssemblyDataset(
                dataset_id="ambiguous",
                content_sha256="d" * 64,
                samples=tuple(ambiguous_samples),
            )
            ambiguous_result_path = directory_path / "ambiguous-results"
            ambiguous_result_path.mkdir()
            (ambiguous_result_path / "results_alleles.tsv").write_text(
                "FILE\tlocus-a\nshared\t1\n", encoding="utf-8"
            )
            with self.assertRaisesRegex(ValueError, "Unknown.*sample"):
                parse_chewbbaca_results(
                    ambiguous_result_path,
                    dataset=ambiguous_dataset,
                    scheme_id="scheme",
                    scheme_content_sha256="c" * 64,
                    source_locus_ids=("locus-a",),
                )

        self.assertEqual(unique_result.calls[0].sample_id, "stable-id")

    def test_cross_checks_optional_native_summary_and_paralogy_tables(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory_path = Path(temporary_directory)
            dataset = _dataset(directory_path)
            result_path = directory_path / "results"
            _write_native_results(result_path)
            _write_consistent_native_summaries(result_path)

            result = parse_chewbbaca_results(
                result_path,
                dataset=dataset,
                scheme_id="cgmlst-example",
                scheme_content_sha256="b" * 64,
                source_locus_ids=(
                    "locus-a",
                    "locus-b",
                    "locus-c",
                    "locus-d",
                    "locus-e",
                    "locus-f",
                ),
            )

        self.assertEqual(len(result.calls), 12)

    def test_rejects_native_summary_disagreement_and_duplicate_coordinates(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory_path = Path(temporary_directory)
            dataset = _dataset(directory_path)
            result_path = directory_path / "results"
            _write_native_results(result_path)
            _write_consistent_native_summaries(result_path)
            (result_path / "results_statistics.tsv").write_text(
                "FILE\tEXC\nsample-1\t2\n", encoding="utf-8"
            )
            with self.assertRaisesRegex(ValueError, "disagrees"):
                parse_chewbbaca_results(
                    result_path,
                    dataset=dataset,
                    scheme_id="cgmlst-example",
                    scheme_content_sha256="b" * 64,
                    source_locus_ids=(
                        "locus-a",
                        "locus-b",
                        "locus-c",
                        "locus-d",
                        "locus-e",
                        "locus-f",
                    ),
                )

            (result_path / "results_statistics.tsv").unlink()
            coordinate_path = result_path / "results_contigsInfo.tsv"
            coordinate_path.write_text(
                coordinate_path.read_text(encoding="utf-8")
                + "sample-1\tcontig1&1-9&1\t\t\t\t\t\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "Duplicate.*coordinate"):
                parse_chewbbaca_results(
                    result_path,
                    dataset=dataset,
                    scheme_id="cgmlst-example",
                    scheme_content_sha256="b" * 64,
                    source_locus_ids=(
                        "locus-a",
                        "locus-b",
                        "locus-c",
                        "locus-d",
                        "locus-e",
                        "locus-f",
                    ),
                )

    def test_rejects_unknown_samples_loci_and_ambiguous_children(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory_path = Path(temporary_directory)
            dataset = _dataset(directory_path)
            result_path = directory_path / "results"
            result_path.mkdir()
            (result_path / "results_alleles.tsv").write_text(
                "FILE\tunknown-locus\nunknown-sample\t1\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "Unknown.*locus"):
                parse_chewbbaca_results(
                    result_path,
                    dataset=dataset,
                    scheme_id="cgmlst-example",
                    scheme_content_sha256="b" * 64,
                    source_locus_ids=("locus-a",),
                )

            parent_path = directory_path / "ambiguous"
            for child_name in ("results_1", "results_2"):
                child_path = parent_path / child_name
                child_path.mkdir(parents=True)
                (child_path / "results_alleles.tsv").write_text(
                    "FILE\tlocus-a\n",
                    encoding="utf-8",
                )
            with self.assertRaisesRegex(ValueError, "Multiple"):
                locate_chewbbaca_result_directory(parent_path)


class ChewBBACAExecutionTest(unittest.TestCase):
    """Protect preparation, staging, execution, and failure cache behavior."""

    def test_gzip_staging_is_content_addressed_and_reused(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory_path = Path(temporary_directory)
            assembly_path = directory_path / "sample.fa.gz"
            with gzip.open(assembly_path, "wt", encoding="utf-8") as output_file:
                output_file.write(">contig\nATGAAATAA\n")
            first = stage_assembly_for_chewbbaca(
                assembly_path,
                assembly_sha256="a" * 64,
                cache_root_directory_path=directory_path / "cache",
            )
            second = stage_assembly_for_chewbbaca(
                assembly_path,
                assembly_sha256="a" * 64,
                cache_root_directory_path=directory_path / "cache",
            )

            self.assertEqual(
                first.assembly_file_path.read_text(encoding="utf-8"),
                ">contig\nATGAAATAA\n",
            )
            self.assertFalse(first.reused)
            self.assertTrue(second.reused)
            self.assertEqual(first.assembly_file_path, second.assembly_file_path)

    def test_exact_allele_hashes_require_unambiguous_normalized_identifiers(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            schema_path = Path(temporary_directory)
            (schema_path / "locus-a.fasta").write_text(
                ">locus-a_1\nATGAAATAA\n>1\nATGCCCTAA\n"
                ">locus-a_2\nATGAAATAA\n>2\nATGAAATAA\n",
                encoding="utf-8",
            )
            prepared = PreparedChewBBACASchema(
                scheme_id="scheme",
                source_scheme_sha256="a" * 64,
                preparation_identity="b" * 64,
                prepared_schema_directory_path=schema_path,
                source_locus_ids=("locus-a",),
                callable_locus_ids=("locus-a",),
                excluded_locus_ids=(),
                scientific_parameters_json="{}",
                tool_versions=ChewBBACAToolVersions("3.5.4", "3.6.3", "2.17"),
                cache_status="miss",
                warnings=(),
            )
            hashes = create_prepared_allele_sequence_hashes(prepared)

        self.assertNotIn(("locus-a", "1"), hashes)
        self.assertIn(("locus-a", "2"), hashes)

    def test_checked_command_reports_missing_executable_and_bounded_failure(
        self,
    ) -> None:
        with (
            mock.patch(
                "functional.chewbbaca.subprocess.run",
                side_effect=FileNotFoundError,
            ),
            self.assertRaisesRegex(RuntimeError, "executable was not found"),
        ):
            chewbbaca_module._run_chewbbaca_command(
                ("missing-chewbbaca", "--version"),
                operation_name="version check",
            )

        with (
            mock.patch(
                "functional.chewbbaca.subprocess.run",
                return_value=mock.Mock(
                    returncode=2,
                    stderr="diagnostic" * 1000,
                    stdout="",
                ),
            ),
            self.assertRaises(RuntimeError) as raised_error,
        ):
            chewbbaca_module._run_chewbbaca_command(
                ("chewBBACA.py", "AlleleCall"),
                operation_name="allele call",
            )

        self.assertLess(len(str(raised_error.exception)), 4200)
        self.assertTrue(str(raised_error.exception).endswith("…"))

    def test_source_inspection_rejects_multiple_external_allele_directories(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory_path = Path(temporary_directory)
            extracted_path = directory_path / "extracted"
            for subdirectory_name in ("first", "second"):
                subdirectory_path = extracted_path / subdirectory_name
                subdirectory_path.mkdir(parents=True)
                (subdirectory_path / f"{subdirectory_name}.fasta").write_text(
                    ">1\nATGAAATAA\n", encoding="utf-8"
                )
            archive_path = directory_path / "scheme.tar.zst"
            archive_path.write_bytes(b"archive")
            resolved = ResolvedCgMLSTScheme(
                registered_scheme=RegisteredCgMLSTScheme(
                    scheme_id="scheme",
                    organism_label="Example",
                    archive_path=archive_path,
                    inventory_record=(),
                    placeholder_fields=(),
                ),
                content_fingerprint=SchemeContentFingerprint(
                    scheme_path=archive_path,
                    content_sha256="a" * 64,
                    file_count=1,
                    checksum_cache_hit_count=0,
                    checksum_cache_miss_count=1,
                    checksum_forced_recompute_count=0,
                    checksum_cache_write_error=None,
                ),
            )
            with (
                mock.patch(
                    "functional.chewbbaca.cache_archive",
                    return_value=extracted_path,
                ),
                self.assertRaisesRegex(ValueError, "exactly one"),
            ):
                inspect_chewbbaca_source_scheme(
                    resolved,
                    cache_root_directory_path=directory_path / "cache",
                )

    def test_prepares_external_schema_atomically_and_reuses_it(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory_path = Path(temporary_directory)
            archive_path = directory_path / "scheme.tar.zst"
            archive_path.write_bytes(b"archive")
            extracted_path = directory_path / "extracted"
            allele_path = extracted_path / "alleles"
            allele_path.mkdir(parents=True)
            (allele_path / "locus-a.fasta").write_text(
                ">1\nATGAAATAA\n", encoding="utf-8"
            )
            (allele_path / "locus-b.fasta").write_text(
                ">1\nnot-a-valid-cds\n", encoding="utf-8"
            )
            registered = RegisteredCgMLSTScheme(
                scheme_id="cgmlst-example",
                organism_label="Example",
                archive_path=archive_path,
                inventory_record=(),
                placeholder_fields=(),
            )
            resolved = ResolvedCgMLSTScheme(
                registered_scheme=registered,
                content_fingerprint=SchemeContentFingerprint(
                    scheme_path=archive_path,
                    content_sha256="b" * 64,
                    file_count=1,
                    checksum_cache_hit_count=0,
                    checksum_cache_miss_count=1,
                    checksum_forced_recompute_count=0,
                    checksum_cache_write_error=None,
                ),
            )
            versions = ChewBBACAToolVersions("3.5.4", "3.6.3", "blastp 2.17")

            def fake_prepare(command, **_kwargs):
                output_path = Path(command[command.index("-o") + 1])
                output_path.mkdir()
                (output_path / "short").mkdir()
                (output_path / ".schema_config").write_text(
                    "{}", encoding="utf-8"
                )
                (output_path / ".genes_list").write_text(
                    "locus-a.fasta\n", encoding="utf-8"
                )
                (output_path / "locus-a.fasta").write_text(
                    ">1\nATGAAATAA\n", encoding="utf-8"
                )
                (output_path / "short" / "locus-a_short.fasta").write_text(
                    ">1\nATGAAATAA\n", encoding="utf-8"
                )
                for report_filename in (
                    "schema_invalid_alleles.txt",
                    "schema_invalid_loci.txt",
                    "schema_summary_stats.tsv",
                ):
                    (output_path.parent / report_filename).write_text(
                        "report\n", encoding="utf-8"
                    )
                return mock.Mock(stdout="", stderr="", returncode=0)

            with (
                mock.patch(
                    "functional.chewbbaca.cache_archive",
                    return_value=extracted_path,
                ),
                mock.patch(
                    "functional.chewbbaca._run_chewbbaca_command",
                    side_effect=fake_prepare,
                ) as run_command,
            ):
                first = prepare_chewbbaca_schema(
                    resolved,
                    cache_root_directory_path=directory_path / "cache",
                    tool_versions=versions,
                    settings=ChewBBACAPreparationSettings(),
                    cpu_count=2,
                )
                second = prepare_chewbbaca_schema(
                    resolved,
                    cache_root_directory_path=directory_path / "cache",
                    tool_versions=versions,
                    cpu_count=8,
                )
                (
                    first.prepared_schema_directory_path
                    / ".preparation-reports"
                    / "schema_summary_stats.tsv"
                ).write_text("corrupt report\n", encoding="utf-8")
                recovered = prepare_chewbbaca_schema(
                    resolved,
                    cache_root_directory_path=directory_path / "cache",
                    tool_versions=versions,
                )
                changed_settings = prepare_chewbbaca_schema(
                    resolved,
                    cache_root_directory_path=directory_path / "cache",
                    tool_versions=versions,
                    settings=ChewBBACAPreparationSettings(minimum_length=30),
                )
                changed_versions = prepare_chewbbaca_schema(
                    resolved,
                    cache_root_directory_path=directory_path / "cache",
                    tool_versions=ChewBBACAToolVersions(
                        "3.5.5", "3.6.3", "blastp 2.17"
                    ),
                )
                training_path = directory_path / "training.trn"
                training_path.write_bytes(b"training")
                with_training = prepare_chewbbaca_schema(
                    resolved,
                    cache_root_directory_path=directory_path / "cache",
                    tool_versions=versions,
                    settings=ChewBBACAPreparationSettings(
                        training_file_path=training_path
                    ),
                )

            self.assertEqual(run_command.call_count, 5)
            self.assertEqual(first.cache_status, "miss")
            self.assertEqual(second.cache_status, "hit")
            self.assertEqual(recovered.cache_status, "miss")
            self.assertNotEqual(
                recovered.preparation_identity,
                changed_settings.preparation_identity,
            )
            self.assertNotEqual(
                recovered.preparation_identity,
                changed_versions.preparation_identity,
            )
            self.assertNotEqual(
                recovered.preparation_identity,
                with_training.preparation_identity,
            )
            self.assertEqual(first.preparation_identity, second.preparation_identity)
            self.assertEqual(first.callable_locus_ids, ("locus-a",))
            self.assertEqual(first.excluded_locus_ids, ("locus-b",))
            self.assertTrue(
                (first.prepared_schema_directory_path / "short").is_dir()
            )
            self.assertEqual(
                (allele_path / "locus-a.fasta").read_text(encoding="utf-8"),
                ">1\nATGAAATAA\n",
            )
            self.assertEqual(
                (allele_path / "locus-b.fasta").read_text(encoding="utf-8"),
                ">1\nnot-a-valid-cds\n",
            )

    def test_per_sample_execution_reuses_success_and_retries_failure(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory_path = Path(temporary_directory)
            dataset = _dataset(directory_path)
            for sample in dataset.samples:
                with gzip.open(
                    sample.assembly_path, "wt", encoding="utf-8"
                ) as output_file:
                    output_file.write(">contig\nATGAAATAA\n")
            schema_path = directory_path / "prepared"
            (schema_path / "short").mkdir(parents=True)
            (schema_path / "locus-a.fasta").write_text(
                ">1\nATGAAATAA\n", encoding="utf-8"
            )
            prepared = PreparedChewBBACASchema(
                scheme_id="cgmlst-example",
                source_scheme_sha256="b" * 64,
                preparation_identity="c" * 64,
                prepared_schema_directory_path=schema_path,
                source_locus_ids=("locus-a",),
                callable_locus_ids=("locus-a",),
                excluded_locus_ids=(),
                scientific_parameters_json=json.dumps(
                    {"translation_table": 11},
                    sort_keys=True,
                    separators=(",", ":"),
                ),
                tool_versions=ChewBBACAToolVersions(
                    "3.5.4", "3.6.3", "blastp 2.17"
                ),
                cache_status="miss",
                warnings=(),
            )

            def fake_allele_call(command, **_kwargs):
                self.assertIn("--no-inferred", command)
                self.assertIn("--output-novel", command)
                self.assertIn("--output-missing", command)
                self.assertNotIn("--force-continue", command)
                output_path = Path(command[command.index("-o") + 1])
                output_path.mkdir()
                input_list_path = Path(command[command.index("-i") + 1])
                sample_name = Path(
                    input_list_path.read_text(encoding="utf-8").strip()
                ).stem
                (output_path / "results_alleles.tsv").write_text(
                    f"FILE\tlocus-a\n{sample_name}\t1\n",
                    encoding="utf-8",
                )
                return mock.Mock(stdout="", stderr="", returncode=0)

            result_cache = FunctionalResultCache(directory_path / "cache")
            with mock.patch(
                "functional.chewbbaca._run_chewbbaca_command",
                side_effect=fake_allele_call,
            ) as run_command:
                first = run_chewbbaca_dataset(
                    dataset,
                    prepared,
                    cache_root_directory_path=directory_path / "cache",
                    result_cache=result_cache,
                    cpu_count=2,
                )
                cache_files = sorted(
                    (
                        directory_path
                        / "cache"
                        / "results"
                        / "chewbbaca-allele-call"
                    ).glob("*.json")
                )
                corrupted_envelope = json.loads(
                    cache_files[0].read_text(encoding="utf-8")
                )
                corrupted_envelope["payload"]["calls"] = []
                cache_files[0].write_text(
                    json.dumps(corrupted_envelope), encoding="utf-8"
                )
                second = run_chewbbaca_dataset(
                    dataset,
                    prepared,
                    cache_root_directory_path=directory_path / "cache",
                    result_cache=result_cache,
                    cpu_count=8,
                )
                warm_progress = mock.Mock()
                warm_after_recovery = run_chewbbaca_dataset(
                    dataset,
                    prepared,
                    cache_root_directory_path=directory_path / "cache",
                    result_cache=result_cache,
                    cpu_count=4,
                    on_progress=warm_progress,
                )
                self.assertEqual(
                    [event.args[:2] for event in warm_progress.call_args_list],
                    [(0, 2), (1, 2), (1, 2), (2, 2)],
                )
                self.assertTrue(
                    warm_progress.call_args.args[2].endswith("'sample-2': success (hit)")
                )
                changed_second_sample = replace(
                    dataset.samples[1], assembly_sha256="9" * 64
                )
                changed_dataset = replace(
                    dataset,
                    content_sha256="e" * 64,
                    samples=(dataset.samples[0], changed_second_sample),
                )
                changed = run_chewbbaca_dataset(
                    changed_dataset,
                    prepared,
                    cache_root_directory_path=directory_path / "cache",
                    result_cache=result_cache,
                    cpu_count=2,
                )
                alternate_prepared = replace(
                    prepared,
                    scheme_id="cgmlst-alternate",
                    source_scheme_sha256="d" * 64,
                    preparation_identity="e" * 64,
                )
                alternate = run_chewbbaca_dataset(
                    dataset,
                    alternate_prepared,
                    cache_root_directory_path=directory_path / "cache",
                    result_cache=result_cache,
                    cpu_count=2,
                )

            self.assertEqual(run_command.call_count, 6)
            self.assertTrue(all(call.state == "exact" for call in first.calls))
            self.assertTrue(
                {status.cache_status for status in second.sample_statuses}
                == {"hit", "invalid_recompute"}
            )
            self.assertTrue(
                all(
                    status.cache_status == "hit"
                    for status in warm_after_recovery.sample_statuses
                )
            )
            self.assertEqual(
                [status.cache_status for status in changed.sample_statuses],
                ["hit", "miss"],
            )
            self.assertEqual(alternate.scheme_id, "cgmlst-alternate")
            self.assertTrue(
                all(status.cache_status == "miss" for status in alternate.sample_statuses)
            )

            failing_cache = FunctionalResultCache(directory_path / "failure-cache")
            failure_progress = mock.Mock()
            with mock.patch(
                "functional.chewbbaca._run_chewbbaca_command",
                side_effect=RuntimeError("tool failed"),
            ) as failing_command:
                failed_first = run_chewbbaca_dataset(
                    dataset,
                    prepared,
                    cache_root_directory_path=directory_path / "failure-cache",
                    result_cache=failing_cache,
                    cpu_count=2,
                    on_progress=failure_progress,
                )
                failed_second = run_chewbbaca_dataset(
                    dataset,
                    prepared,
                    cache_root_directory_path=directory_path / "failure-cache",
                    result_cache=failing_cache,
                    cpu_count=2,
                )

            self.assertEqual(failure_progress.call_args.args[:2], (2, 2))
            self.assertTrue(
                failure_progress.call_args.args[2].endswith("tool_failure (not_cached)")
            )
            self.assertEqual(failing_command.call_count, 4)
            self.assertTrue(
                all(call.state == "tool_failure" for call in failed_first.calls)
            )
            self.assertTrue(
                all(call.state == "tool_failure" for call in failed_second.calls)
            )

            missing_output_cache = FunctionalResultCache(
                directory_path / "missing-output-cache"
            )

            def fake_missing_output(command, **_kwargs):
                Path(command[command.index("-o") + 1]).mkdir()
                return mock.Mock(stdout="", stderr="", returncode=0)

            with mock.patch(
                "functional.chewbbaca._run_chewbbaca_command",
                side_effect=fake_missing_output,
            ) as missing_output_command:
                missing_first = run_chewbbaca_dataset(
                    dataset,
                    prepared,
                    cache_root_directory_path=(
                        directory_path / "missing-output-cache"
                    ),
                    result_cache=missing_output_cache,
                    cpu_count=2,
                )
                missing_second = run_chewbbaca_dataset(
                    dataset,
                    prepared,
                    cache_root_directory_path=(
                        directory_path / "missing-output-cache"
                    ),
                    result_cache=missing_output_cache,
                    cpu_count=2,
                )

            self.assertEqual(missing_output_command.call_count, 4)
            self.assertTrue(
                all(call.state == "tool_failure" for call in missing_first.calls)
            )
            self.assertTrue(
                all(call.state == "tool_failure" for call in missing_second.calls)
            )


if __name__ == "__main__":
    unittest.main()
