"""Tests for functional assembly discovery and normalized dataset identity."""

import gzip
import hashlib
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from functional.cache import FileChecksumCache
from functional.dataset import (
    DEFAULT_EXAMPLE_DATASET_ID,
    get_example_dataset_definitions,
    resolve_assembly_directory,
    resolve_example_dataset,
    resolve_genome_set_manifest,
)


def _write_fasta(file_path: Path, sequence: str = "ACGT") -> str:
    """Write one plain or compressed FASTA and return its byte checksum."""
    fasta_bytes = f">contig\n{sequence}\n".encode()
    file_path.parent.mkdir(parents=True, exist_ok=True)
    if file_path.name.endswith(".gz"):
        with gzip.GzipFile(filename=file_path, mode="wb", mtime=0) as fasta_file:
            fasta_file.write(fasta_bytes)
    else:
        file_path.write_bytes(fasta_bytes)
    return hashlib.sha256(file_path.read_bytes()).hexdigest()


def _genome_record(
    *,
    genome_id: str,
    local_path: str,
    sha256: str,
) -> str:
    """Return one complete genome table for a temporary manifest."""
    return f'''[[genomes]]
genome_id = "{genome_id}"
scientific_name = "Yersinia enterocolitica"
taxonomy_identifier = "NCBITaxon:630"
assembly_accession = "GCF_000000001.1"
source_url = "https://example.org/{genome_id}.fna"
retrieved_date = "2026-11-24"
local_path = "{local_path}"
sha256 = "{sha256}"
assembly_level = "Complete Genome"
contig_count = 1
total_length_bp = 4
n50_bp = 4
completeness_percentage = 99.5
contamination_percentage = 0.1
lineage = "lineage-1"
inclusion_rationale = "Temporary test fixture"
source_license = "test license"
source_citation = "test citation"
notes = "preserved note"
'''


def _manifest_text(*records: str) -> str:
    """Return a complete version-one dataset manifest."""
    return '''schema_version = 1
dataset_id = "test-dataset-v1"
title = "Temporary dataset"
description = "Dataset-resolution fixture."
scheme_id = "cgmlst-yersinia-genus"
created_date = "2026-11-24"
dataset_version = "1"
provenance_status = "complete"

''' + "\n".join(records)


class FunctionalDatasetTest(unittest.TestCase):
    """Protect input-mode normalization, validation, and fingerprints."""

    def test_directory_discovers_plain_and_gzip_fasta_recursively(self) -> None:
        """Recognize supported suffixes and derive stable filename IDs."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            base_path = Path(temporary_directory)
            assemblies_path = base_path / "assemblies"
            _write_fasta(assemblies_path / "sample-a.fa")
            _write_fasta(assemblies_path / "nested" / "sample-b.fna.gz")
            (assemblies_path / "ignore.txt").write_text("ignored", encoding="utf-8")

            resolution = resolve_assembly_directory(
                "assemblies",
                base_directory_path=base_path,
            )

        self.assertTrue(resolution.is_valid)
        self.assertEqual(resolution.dataset_id, "assemblies")
        self.assertEqual(
            tuple(sample.sample_id for sample in resolution.resolved_samples),
            ("sample-a", "sample-b"),
        )
        dataset = resolution.dataset
        self.assertIsNotNone(dataset)
        assert dataset is not None
        self.assertEqual(len(dataset.content_sha256), 64)

    def test_fingerprint_ignores_paths_and_dataset_labels(self) -> None:
        """Reuse scientific identity when the same mapping moves directories."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            base_path = Path(temporary_directory)
            for directory_name in ("first", "second"):
                _write_fasta(base_path / directory_name / "sample.fasta", "ACGTACGT")

            first = resolve_assembly_directory(
                base_path / "first",
                dataset_id="display-name-one",
            )
            second = resolve_assembly_directory(
                base_path / "second",
                dataset_id="display-name-two",
            )

        self.assertTrue(first.is_valid)
        self.assertTrue(second.is_valid)
        first_dataset = first.dataset
        second_dataset = second.dataset
        assert first_dataset is not None
        assert second_dataset is not None
        self.assertEqual(
            first_dataset.content_sha256,
            second_dataset.content_sha256,
        )

    def test_persistent_checksum_cache_reports_hits_and_forced_rehashes(self) -> None:
        """Avoid rereading unchanged assembly bytes and expose reuse feedback."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory_path = Path(temporary_directory)
            assemblies_path = directory_path / "assemblies"
            cache_path = directory_path / "file-checksums.json"
            _write_fasta(assemblies_path / "sample.fa")

            first = resolve_assembly_directory(
                assemblies_path,
                checksum_cache=FileChecksumCache(cache_path),
            )
            second = resolve_assembly_directory(
                assemblies_path,
                checksum_cache=FileChecksumCache(cache_path),
            )
            forced = resolve_assembly_directory(
                assemblies_path,
                checksum_cache=FileChecksumCache(cache_path),
                force_rehash=True,
            )

        self.assertEqual(first.checksum_cache_miss_count, 1)
        self.assertEqual(second.checksum_cache_hit_count, 1)
        self.assertEqual(forced.checksum_forced_recompute_count, 1)
        first_dataset = first.dataset
        second_dataset = second.dataset
        assert first_dataset is not None
        assert second_dataset is not None
        self.assertEqual(
            first_dataset.content_sha256,
            second_dataset.content_sha256,
        )

    def test_checksum_cache_write_failure_does_not_block_dataset(self) -> None:
        """Return validated inputs with a warning when persistence is read-only."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory_path = Path(temporary_directory)
            assemblies_path = directory_path / "assemblies"
            _write_fasta(assemblies_path / "sample.fa")
            with mock.patch(
                "functional.cache.write_json_atomically",
                side_effect=PermissionError("read-only"),
            ):
                resolution = resolve_assembly_directory(
                    assemblies_path,
                    checksum_cache=FileChecksumCache(
                        directory_path / "file-checksums.json"
                    ),
                )

        self.assertTrue(resolution.is_valid)
        self.assertIn(
            "checksum_cache_write_failed",
            {issue.code for issue in resolution.issues},
        )

    def test_directory_rejects_duplicate_ids_and_warns_for_content(self) -> None:
        """Nested filename collisions block while identical bytes remain visible."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory_path = Path(temporary_directory)
            _write_fasta(directory_path / "one" / "duplicate.fa")
            _write_fasta(directory_path / "two" / "duplicate.fasta")

            resolution = resolve_assembly_directory(directory_path)

        issue_codes = {issue.code for issue in resolution.issues}
        self.assertIn("duplicate_sample_id", issue_codes)
        self.assertIn("duplicate_assembly_content", issue_codes)
        self.assertFalse(resolution.is_valid)
        self.assertIsNone(resolution.dataset)

    def test_invalid_or_empty_fasta_blocks_resolution(self) -> None:
        """Reject recognized files that are not accessible FASTA assemblies."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory_path = Path(temporary_directory)
            (directory_path / "broken.fa").write_text("ACGT\n", encoding="utf-8")

            resolution = resolve_assembly_directory(directory_path)

        self.assertIn("invalid_fasta", {issue.code for issue in resolution.issues})
        self.assertFalse(resolution.is_valid)

    def test_manifest_resolves_relative_path_and_preserves_metadata(self) -> None:
        """Verify stored bytes and project manifest metadata into common samples."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory_path = Path(temporary_directory)
            checksum = _write_fasta(directory_path / "data" / "sample.fa.gz")
            manifest_path = directory_path / "genome-set.toml"
            manifest_path.write_text(
                _manifest_text(
                    _genome_record(
                        genome_id="sample-1",
                        local_path="data/sample.fa.gz",
                        sha256=checksum,
                    )
                ),
                encoding="utf-8",
            )

            resolution = resolve_genome_set_manifest(manifest_path)

        self.assertTrue(resolution.is_valid)
        sample = resolution.resolved_samples[0]
        self.assertEqual(sample.sample_id, "sample-1")
        self.assertEqual(sample.assembly_sha256, checksum)
        self.assertEqual(sample.metadata.scientific_name, "Yersinia enterocolitica")
        self.assertEqual(sample.metadata.notes, "preserved note")
        dataset = resolution.dataset
        assert dataset is not None
        self.assertEqual(dataset.manifest_path, manifest_path)

    def test_manifest_checksum_mismatch_and_duplicate_path_block(self) -> None:
        """Keep changed content and repeated assembly entries out of execution."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory_path = Path(temporary_directory)
            checksum = _write_fasta(directory_path / "sample.fna")
            manifest_path = directory_path / "genome-set.toml"
            manifest_path.write_text(
                _manifest_text(
                    _genome_record(
                        genome_id="sample-1",
                        local_path="sample.fna",
                        sha256="a" * 64,
                    ),
                    _genome_record(
                        genome_id="sample-2",
                        local_path="sample.fna",
                        sha256=checksum,
                    ),
                ),
                encoding="utf-8",
            )

            resolution = resolve_genome_set_manifest(manifest_path)

        issue_codes = {issue.code for issue in resolution.issues}
        self.assertIn("assembly_checksum_mismatch", issue_codes)
        self.assertIn("duplicate_assembly_path", issue_codes)
        self.assertFalse(resolution.is_valid)

    def test_manifest_load_failure_is_an_actionable_result(self) -> None:
        """Return a blocking issue instead of crashing notebook orchestration."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            base_path = Path(temporary_directory)
            resolution = resolve_genome_set_manifest(
                "missing.toml",
                base_directory_path=base_path,
            )

        self.assertFalse(resolution.is_valid)
        self.assertEqual(resolution.issues[0].code, "manifest_load_failed")

    def test_yersinia_is_the_first_and_default_example(self) -> None:
        """Keep the approved example default explicit in the library API."""
        definitions = get_example_dataset_definitions()
        resolution = resolve_example_dataset(DEFAULT_EXAMPLE_DATASET_ID)

        self.assertEqual(DEFAULT_EXAMPLE_DATASET_ID, "yersinia")
        self.assertEqual(definitions[0].example_id, DEFAULT_EXAMPLE_DATASET_ID)
        self.assertEqual(
            {definition.example_id for definition in definitions},
            {"yersinia", "corynebacterium"},
        )
        self.assertEqual(resolution.input_mode, "example")
        self.assertEqual(resolution.dataset_id, "atb-yersinia-example-v1")
        manifest = resolution.manifest
        self.assertIsNotNone(manifest)
        assert manifest is not None
        self.assertEqual(len(manifest.genomes), 10)


if __name__ == "__main__":
    unittest.main()
