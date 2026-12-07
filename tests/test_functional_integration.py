"""End-to-end integration tests for functional dataset selection and reuse."""

import gzip
import hashlib
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from functional.cache import FileChecksumCache
from functional.dataset import (
    ExampleDatasetDefinition,
    resolve_assembly_directory,
    resolve_example_dataset,
    resolve_genome_set_manifest,
)


def _write_fasta(file_path: Path, sequence: str) -> str:
    """Write one deterministic plain or gzip FASTA and return its checksum."""
    file_path.parent.mkdir(parents=True, exist_ok=True)
    fasta_bytes = f">contig\n{sequence}\n".encode()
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
    """Return one complete genome record for an integration manifest."""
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
total_length_bp = 8
n50_bp = 8
completeness_percentage = 100
contamination_percentage = 0
lineage = "integration-lineage"
inclusion_rationale = "Phase 5 integration fixture"
source_license = "test-only"
source_citation = "test-only"
notes = "test-only"
'''


def _manifest_text(dataset_id: str, *records: str) -> str:
    """Return one complete version-one integration manifest."""
    return f'''schema_version = 1
dataset_id = "{dataset_id}"
title = "Phase 5 integration dataset"
description = "Cross-mode normalization fixture."
scheme_id = "cgmlst-yersinia-genus"
created_date = "2026-11-24"
dataset_version = "1"
provenance_status = "complete"

''' + "\n".join(records)


class FunctionalDatasetIntegrationTest(unittest.TestCase):
    """Exercise complete selection flows rather than isolated helpers."""

    def test_all_modes_normalize_same_content_and_reuse_checksums(self) -> None:
        """Resolve directory, manifest, and example modes to one identity."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            root_path = Path(temporary_directory)
            assemblies_path = root_path / "assemblies"
            first_checksum = _write_fasta(
                assemblies_path / "sample-a.fa",
                "ACGTACGT",
            )
            second_checksum = _write_fasta(
                assemblies_path / "sample-b.fna.gz",
                "TGCATGCA",
            )
            example_path = root_path / "example"
            example_path.mkdir()
            manifest_path = example_path / "genome-set.toml"
            manifest_path.write_text(
                _manifest_text(
                    "phase-5-example",
                    _genome_record(
                        genome_id="sample-a",
                        local_path="../assemblies/sample-a.fa",
                        sha256=first_checksum,
                    ),
                    _genome_record(
                        genome_id="sample-b",
                        local_path="../assemblies/sample-b.fna.gz",
                        sha256=second_checksum,
                    ),
                ),
                encoding="utf-8",
            )
            definition = ExampleDatasetDefinition(
                example_id="yersinia",
                title="Yersinia example",
                manifest_path=manifest_path,
                atb_source_path=example_path / "atb-source.tsv",
                assembly_directory_path=assemblies_path,
            )
            checksum_cache_path = root_path / ".cache" / "file-checksums.json"

            directory_resolution = resolve_assembly_directory(
                "assemblies",
                base_directory_path=root_path,
                checksum_cache=FileChecksumCache(checksum_cache_path),
            )
            manifest_resolution = resolve_genome_set_manifest(
                "example/genome-set.toml",
                base_directory_path=root_path,
                checksum_cache=FileChecksumCache(checksum_cache_path),
            )
            with mock.patch(
                "functional.dataset.get_example_dataset_definition",
                return_value=definition,
            ):
                example_resolution = resolve_example_dataset(
                    "yersinia",
                    checksum_cache=FileChecksumCache(checksum_cache_path),
                )

        self.assertTrue(directory_resolution.is_valid)
        self.assertTrue(manifest_resolution.is_valid)
        self.assertTrue(example_resolution.is_valid)
        self.assertEqual(directory_resolution.checksum_cache_miss_count, 2)
        self.assertEqual(manifest_resolution.checksum_cache_hit_count, 2)
        self.assertEqual(example_resolution.checksum_cache_hit_count, 2)
        identities = {
            resolution.dataset.content_sha256
            for resolution in (
                directory_resolution,
                manifest_resolution,
                example_resolution,
            )
            if resolution.dataset is not None
        }
        self.assertEqual(len(identities), 1)
        self.assertEqual(
            tuple(
                sample.sample_id
                for sample in example_resolution.resolved_samples
            ),
            ("sample-a", "sample-b"),
        )

    def test_directory_accepts_every_documented_fasta_suffix(self) -> None:
        """Cover plain and gzip forms of every documented assembly suffix."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory_path = Path(temporary_directory)
            suffixes = (
                ".fa",
                ".fa.gz",
                ".fas",
                ".fas.gz",
                ".fna",
                ".fna.gz",
                ".fasta",
                ".fasta.gz",
            )
            for index, suffix in enumerate(suffixes):
                _write_fasta(
                    directory_path / f"sample-{index}{suffix}",
                    "ACGTACGT",
                )

            resolution = resolve_assembly_directory(directory_path)

        self.assertTrue(resolution.is_valid)
        self.assertEqual(len(resolution.resolved_samples), len(suffixes))
        self.assertEqual(
            {sample.sample_id for sample in resolution.resolved_samples},
            {f"sample-{index}" for index in range(len(suffixes))},
        )

    def test_switching_datasets_reuses_files_without_mixing_identities(self) -> None:
        """Reuse shared bytes while keeping dataset fingerprints separate."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            root_path = Path(temporary_directory)
            assemblies_path = root_path / "assemblies"
            shared_checksum = _write_fasta(
                assemblies_path / "shared.fa",
                "ACGTACGT",
            )
            first_checksum = _write_fasta(
                assemblies_path / "first.fa",
                "AAAACCCC",
            )
            second_checksum = _write_fasta(
                assemblies_path / "second.fa",
                "GGGGTTTT",
            )
            first_manifest_path = root_path / "first.toml"
            second_manifest_path = root_path / "second.toml"
            first_manifest_path.write_text(
                _manifest_text(
                    "dataset-one",
                    _genome_record(
                        genome_id="shared",
                        local_path="assemblies/shared.fa",
                        sha256=shared_checksum,
                    ),
                    _genome_record(
                        genome_id="first",
                        local_path="assemblies/first.fa",
                        sha256=first_checksum,
                    ),
                ),
                encoding="utf-8",
            )
            second_manifest_path.write_text(
                _manifest_text(
                    "dataset-two",
                    _genome_record(
                        genome_id="shared",
                        local_path="assemblies/shared.fa",
                        sha256=shared_checksum,
                    ),
                    _genome_record(
                        genome_id="second",
                        local_path="assemblies/second.fa",
                        sha256=second_checksum,
                    ),
                ),
                encoding="utf-8",
            )
            checksum_cache_path = root_path / "file-checksums.json"

            first_resolution = resolve_genome_set_manifest(
                first_manifest_path,
                checksum_cache=FileChecksumCache(checksum_cache_path),
            )
            second_resolution = resolve_genome_set_manifest(
                second_manifest_path,
                checksum_cache=FileChecksumCache(checksum_cache_path),
            )
            repeated_first_resolution = resolve_genome_set_manifest(
                first_manifest_path,
                checksum_cache=FileChecksumCache(checksum_cache_path),
            )

        self.assertTrue(first_resolution.is_valid)
        self.assertTrue(second_resolution.is_valid)
        self.assertEqual(first_resolution.checksum_cache_miss_count, 2)
        self.assertEqual(second_resolution.checksum_cache_hit_count, 1)
        self.assertEqual(second_resolution.checksum_cache_miss_count, 1)
        self.assertEqual(repeated_first_resolution.checksum_cache_hit_count, 2)
        first_dataset = first_resolution.dataset
        second_dataset = second_resolution.dataset
        repeated_first_dataset = repeated_first_resolution.dataset
        assert first_dataset is not None
        assert second_dataset is not None
        assert repeated_first_dataset is not None
        self.assertNotEqual(
            first_dataset.content_sha256,
            second_dataset.content_sha256,
        )
        self.assertEqual(
            first_dataset.content_sha256,
            repeated_first_dataset.content_sha256,
        )


if __name__ == "__main__":
    unittest.main()
