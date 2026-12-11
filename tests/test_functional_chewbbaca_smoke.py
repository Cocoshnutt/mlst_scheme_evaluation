"""Small real-command smoke coverage for the pinned chewBBACA adapter."""

import hashlib
import shutil
import subprocess
import sys
import tarfile
import tempfile
import unittest
from pathlib import Path

from functional.analysis_bundle import load_functional_analysis_runs
from functional.cache import SchemeContentFingerprint
from functional.chewbbaca import (
    prepare_chewbbaca_schema,
    run_chewbbaca_dataset,
)
from functional.dataset import (
    AssemblySampleMetadata,
    ResolvedAssemblyDataset,
    ResolvedAssemblySample,
    create_dataset_content_fingerprint,
)
from functional.schemes import RegisteredCgMLSTScheme, ResolvedCgMLSTScheme

CHEWBBACA_EXECUTABLE = shutil.which("chewBBACA.py")
BLASTP_EXECUTABLE = shutil.which("blastp")


@unittest.skipUnless(
    CHEWBBACA_EXECUTABLE and BLASTP_EXECUTABLE,
    "requires installed chewBBACA.py and blastp executables",
)
class ChewBBACARealCommandSmokeTest(unittest.TestCase):
    """Exercise PrepExternalSchema and AlleleCall on one temporary locus."""

    def test_prepares_and_calls_one_locus(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            source_schema_path = root / "source-schema"
            source_schema_path.mkdir()
            coding_sequence = "ATG" + "GCT" * 300 + "TAA"
            (source_schema_path / "locus-a.fasta").write_text(
                f">locus-a_1\n{coding_sequence}\n",
                encoding="utf-8",
            )
            archive_path = root / "scheme.tar.gz"
            with tarfile.open(archive_path, "w:gz") as archive:
                archive.add(source_schema_path, arcname="schema")
            archive_sha256 = hashlib.sha256(archive_path.read_bytes()).hexdigest()
            registered_scheme = RegisteredCgMLSTScheme(
                scheme_id="cgmlst-smoke",
                organism_label="Smoke fixture",
                archive_path=archive_path,
                inventory_record=(),
                placeholder_fields=(),
            )
            resolved_scheme = ResolvedCgMLSTScheme(
                registered_scheme=registered_scheme,
                content_fingerprint=SchemeContentFingerprint(
                    scheme_path=archive_path,
                    content_sha256=archive_sha256,
                    file_count=1,
                    checksum_cache_hit_count=0,
                    checksum_cache_miss_count=1,
                    checksum_forced_recompute_count=0,
                    checksum_cache_write_error=None,
                ),
            )
            assembly_directory = root / "assemblies"
            assembly_directory.mkdir()
            assembly_path = assembly_directory / "sample.fa"
            background_codons = (
                "GAA",
                "AAC",
                "CGT",
                "TTC",
                "CCA",
                "ATC",
                "CAG",
                "GGT",
                "TAT",
                "GAC",
            )
            background_genes = tuple(
                "ATG"
                + "".join(
                    background_codons[(gene_index + codon_index) % 10]
                    for codon_index in range(300)
                )
                + "TAA"
                for gene_index in range(50)
            )
            assembly_sequence = "".join(
                (*background_genes[:25], coding_sequence, *background_genes[25:])
            )
            assembly_path.write_text(
                f">contig\n{assembly_sequence}\n",
                encoding="utf-8",
            )
            assembly_sha256 = hashlib.sha256(assembly_path.read_bytes()).hexdigest()
            sample = ResolvedAssemblySample(
                sample_id="sample",
                assembly_path=assembly_path,
                assembly_sha256=assembly_sha256,
                metadata=AssemblySampleMetadata(),
            )
            dataset = ResolvedAssemblyDataset(
                dataset_id="smoke-dataset",
                content_sha256=create_dataset_content_fingerprint((sample,)),
                samples=(sample,),
                scheme_id="cgmlst-smoke",
            )
            cache_path = root / "functional-cache"

            prepared = prepare_chewbbaca_schema(
                resolved_scheme,
                cache_root_directory_path=cache_path,
                chewbbaca_executable=CHEWBBACA_EXECUTABLE,
                blastp_executable=BLASTP_EXECUTABLE,
                cpu_count=1,
            )
            result = run_chewbbaca_dataset(
                dataset,
                prepared,
                cache_root_directory_path=cache_path,
                chewbbaca_executable=CHEWBBACA_EXECUTABLE,
                cpu_count=1,
            )
            reused_prepared = prepare_chewbbaca_schema(
                resolved_scheme,
                cache_root_directory_path=cache_path,
                chewbbaca_executable=CHEWBBACA_EXECUTABLE,
                blastp_executable=BLASTP_EXECUTABLE,
                cpu_count=1,
            )
            native_directories = tuple(
                (cache_path / "native-results" / "chewbbaca").iterdir()
            )
            self.assertEqual(len(native_directories), 1)
            native_result_filenames = {
                path.name for path in native_directories[0].iterdir()
            }

            metadata = root / "metadata"
            metadata.mkdir()
            (metadata / "scheme_sources.toml").write_text(
                'schema_version = 1\n[[schemes]]\nscheme_id = "cgmlst-smoke"\n'
                'scheme_type = "cgMLST"\norganism_label = "Synthetic"\n'
                'archive_path = "scheme.tar.gz"\n',
                encoding="utf-8",
            )
            output = root / "analysis.zip"
            completed = subprocess.run(
                [
                    sys.executable,
                    "-m",
                    "functional",
                    "run",
                    "--caller",
                    "chewbbaca",
                    "--workers",
                    "1",
                    "--repository-root",
                    str(root),
                    "--scheme",
                    "cgmlst-smoke",
                    "--assembly-dir",
                    str(assembly_directory),
                    "--cache-dir",
                    str(cache_path),
                    "--output",
                    str(output),
                ],
                cwd=Path(__file__).resolve().parents[1],
                capture_output=True,
                check=False,
                text=True,
                timeout=60,
            )
            self.assertEqual(completed.returncode, 0, completed.stderr)
            (cli_result,) = load_functional_analysis_runs(output.read_bytes()).values()
            self.assertEqual(cli_result.sample_statuses[0].state, "success")

        self.assertEqual(prepared.callable_locus_ids, ("locus-a",))
        self.assertEqual(reused_prepared.cache_status, "hit")
        self.assertIn("results_alleles.tsv", native_result_filenames)
        self.assertEqual(len(result.calls), 1)
        self.assertIn(result.calls[0].state, {"exact", "absent"})
        self.assertEqual(result.sample_statuses[0].state, "success")


if __name__ == "__main__":
    unittest.main()
