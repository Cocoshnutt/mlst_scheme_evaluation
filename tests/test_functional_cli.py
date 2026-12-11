"""Exercise headless functional dispatch and saved outputs without external callers."""

import hashlib
import subprocess
import sys
import tarfile
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from io import BytesIO, StringIO
from pathlib import Path
from unittest.mock import patch

from functional.analysis_bundle import load_functional_analysis_runs
from functional.cache import create_scheme_content_fingerprint
from functional.calls import (
    FunctionalTypingResult,
    NormalizedAlleleCall,
    SampleTypingStatus,
)
from functional.chewbbaca import (
    ChewBBACAToolVersions,
    PreparedChewBBACASchema,
    import_chewbbaca_results,
)
from functional.cli import main
from functional.dataset import ResolvedAssemblyDataset
from functional.schemes import ResolvedTypingScheme


def _typing_result(
    dataset: ResolvedAssemblyDataset,
    scheme: ResolvedTypingScheme,
    *,
    tool_id: str,
    failed_sample: str | None = None,
) -> FunctionalTypingResult:
    """Produce one synthetic call and execution status per resolved sample."""
    identity = {
        "dataset_id": dataset.dataset_id,
        "dataset_content_sha256": dataset.content_sha256,
        "scheme_id": scheme.scheme_id,
        "scheme_content_sha256": scheme.content_sha256,
        "tool_id": tool_id,
        "tool_version": "test",
        "method_identifier": f"{tool_id}-test",
    }
    calls = []
    statuses = []
    for sample in dataset.samples:
        failed = sample.sample_id == failed_sample
        calls.append(
            NormalizedAlleleCall(
                **identity,
                sample_id=sample.sample_id,
                assembly_sha256=sample.assembly_sha256,
                locus_id="locus",
                state="tool_failure" if failed else "exact",
                raw_value=None if failed else "1",
                raw_classification=None,
                allele_id=None if failed else "1",
            )
        )
        statuses.append(
            SampleTypingStatus(
                sample.sample_id, "tool_failure" if failed else "success", "miss", ""
            )
        )
    return FunctionalTypingResult(
        **identity,
        scientific_parameters_json="{}",
        operational_parameters_json="{}",
        calls=tuple(calls),
        sample_statuses=tuple(statuses),
        source_locus_ids=("locus",),
    )


class FunctionalCliTest(unittest.TestCase):
    """Run the CLI against an isolated repository, dataset, and cache."""

    def setUp(self) -> None:
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.assembly_dir = self.root / "assemblies"
        self.assembly_dir.mkdir()
        assembly = b">contig\nATGAAATAA\n"
        (self.assembly_dir / "sample-a.fa").write_bytes(assembly)
        (self.assembly_dir / "sample-b.fa").write_bytes(b">contig\nATGCCCTAA\n")
        self.assembly_digest = hashlib.sha256(assembly).hexdigest()
        self.cache_dir = self.root / "cache"
        self.output = self.root / "functional.zip"
        archive_path = self.root / "archive" / "scheme.tar.gz"
        archive_path.parent.mkdir()
        fasta = b">locus_1\nATGAAATAA\n"
        member = tarfile.TarInfo("locus.fa")
        member.size = len(fasta)
        with tarfile.open(archive_path, "w:gz") as archive:
            archive.addfile(member, BytesIO(fasta))
        self.scheme_digest = create_scheme_content_fingerprint(
            archive_path
        ).content_sha256
        inventory = self.root / "metadata" / "scheme_sources.toml"
        inventory.parent.mkdir()
        inventory.write_text(
            'schema_version = 1\n\n[[schemes]]\nscheme_id = "test-scheme"\n'
            'scheme_type = "cgMLST"\norganism_label = "Synthetic"\n'
            'archive_path = "archive/scheme.tar.gz"\n',
            encoding="utf-8",
        )
        self.enterContext(redirect_stdout(StringIO()))
        self.enterContext(redirect_stderr(StringIO()))

    def _common_args(self, scheme: str = "test-scheme") -> list[str]:
        return [
            "--repository-root",
            str(self.root),
            "--scheme",
            scheme,
            "--cache-dir",
            str(self.cache_dir),
            "--output",
            str(self.output),
        ]

    def _run_args(
        self, caller: str = "mist", *, scheme: str = "test-scheme"
    ) -> list[str]:
        return [
            "run",
            *self._common_args(scheme),
            "--assembly-dir",
            str(self.assembly_dir),
            "--caller",
            caller,
            "--workers",
            "2",
            "--force-recompute",
        ]

    def _load_run(self) -> FunctionalTypingResult:
        (result,) = load_functional_analysis_runs(self.output.read_bytes()).values()
        self.assertEqual(result.scheme_id, "test-scheme")
        self.assertEqual(result.scheme_content_sha256, self.scheme_digest)
        return result

    def test_module_entry_point_exposes_run_and_import(self) -> None:
        completed = subprocess.run(
            [sys.executable, "-m", "functional", "--help"],
            cwd=Path(__file__).resolve().parents[1],
            capture_output=True,
            text=True,
            timeout=15,
            check=True,
        )
        self.assertIn("run", completed.stdout)
        self.assertIn("import-chewbbaca", completed.stdout)

    def test_mist_run_saves_loadable_complete_result(self) -> None:
        with patch(
            "functional.cli.run_mist_dataset",
            autospec=True,
            side_effect=lambda dataset, resolved_scheme, **kwargs: _typing_result(
                dataset, resolved_scheme, tool_id="mist"
            ),
        ) as run:
            self.assertEqual(main(self._run_args()), 0)
        run.assert_called_once()
        self.assertEqual(
            Path(run.call_args.kwargs["cache_root_directory_path"]), self.cache_dir
        )
        self.assertEqual(run.call_args.kwargs["worker_count"], 2)
        self.assertTrue(run.call_args.kwargs["force_recompute"])
        result = self._load_run()
        self.assertEqual(result.tool_id, "mist")
        self.assertEqual(
            {call.sample_id: call.state for call in result.calls},
            {"sample-a": "exact", "sample-b": "exact"},
        )
        self.assertEqual(
            {call.sample_id: call.assembly_sha256 for call in result.calls}["sample-a"],
            self.assembly_digest,
        )

    def test_chewbbaca_run_saves_partial_result_with_exit_three(self) -> None:
        prepared = PreparedChewBBACASchema(
            scheme_id="test-scheme",
            source_scheme_sha256=self.scheme_digest,
            preparation_identity="a" * 64,
            prepared_schema_directory_path=self.root / "prepared",
            source_locus_ids=("locus",),
            callable_locus_ids=("locus",),
            excluded_locus_ids=(),
            scientific_parameters_json="{}",
            tool_versions=ChewBBACAToolVersions("test", "test", "test"),
            cache_status="miss",
            warnings=(),
        )

        def run_dataset(
            dataset: ResolvedAssemblyDataset,
            prepared_schema: PreparedChewBBACASchema,
            **kwargs: object,
        ) -> FunctionalTypingResult:
            self.assertIs(prepared_schema, prepared)
            scheme = prepare.call_args.args[0]
            return _typing_result(
                dataset, scheme, tool_id="chewbbaca", failed_sample="sample-b"
            )

        with (
            patch(
                "functional.cli.prepare_chewbbaca_schema",
                autospec=True,
                return_value=prepared,
            ) as prepare,
            patch(
                "functional.cli.run_chewbbaca_dataset",
                autospec=True,
                side_effect=run_dataset,
            ) as run,
        ):
            self.assertEqual(main(self._run_args("chewbbaca")), 3)
        prepare.assert_called_once()
        run.assert_called_once()
        for call in (prepare.call_args, run.call_args):
            self.assertEqual(call.kwargs["cpu_count"], 2)
            self.assertEqual(
                Path(call.kwargs["cache_root_directory_path"]), self.cache_dir
            )
            self.assertTrue(call.kwargs["force_recompute"])
        result = self._load_run()
        self.assertEqual(result.tool_id, "chewbbaca")
        self.assertEqual(
            {status.sample_id: status.state for status in result.sample_statuses},
            {"sample-a": "success", "sample-b": "tool_failure"},
        )
        self.assertEqual(
            {call.sample_id: call.state for call in result.calls},
            {"sample-a": "exact", "sample-b": "tool_failure"},
        )

    def test_import_chewbbaca_from_manifest_saves_native_calls(self) -> None:
        manifest = self.root / "dataset.toml"
        manifest.write_text(
            f'''schema_version = 1
dataset_id = "test-manifest"
title = "Synthetic assemblies"
description = "CLI test fixture"
scheme_id = "test-scheme"
created_date = "2026-01-01"
dataset_version = "1"
provenance_status = "complete"

[[genomes]]
genome_id = "sample-a"
scientific_name = "Synthetic"
assembly_accession = "synthetic-1"
source_url = "https://example.invalid/assembly"
retrieved_date = "2026-01-01"
local_path = "assemblies/sample-a.fa"
sha256 = "{self.assembly_digest}"
inclusion_rationale = "CLI test fixture"
''',
            encoding="utf-8",
        )
        results_dir = self.root / "native"
        results_dir.mkdir()
        (results_dir / "results_alleles.tsv").write_text(
            "FILE\tlocus.fa\nsample-a\t1\n", encoding="utf-8"
        )
        with patch(
            "functional.cli.import_chewbbaca_results",
            autospec=True,
            side_effect=import_chewbbaca_results,
        ) as import_results:
            self.assertEqual(
                main(
                    [
                        "import-chewbbaca",
                        *self._common_args(),
                        "--manifest",
                        str(manifest),
                        "--results-dir",
                        str(results_dir),
                        "--force-reparse",
                    ]
                ),
                0,
            )
        import_results.assert_called_once()
        self.assertTrue(import_results.call_args.kwargs["force_reparse"])
        result = self._load_run()
        self.assertEqual(result.dataset_id, "test-manifest")
        self.assertIsNotNone(result.native_input_sha256)
        (call,) = result.calls
        self.assertEqual(
            (call.sample_id, call.locus_id, call.state, call.allele_id),
            ("sample-a", "locus", "exact", "1"),
        )

    def test_invalid_inputs_never_call_the_tool_or_create_output(self) -> None:
        with patch("functional.cli.run_mist_dataset", autospec=True) as run:
            self.assertEqual(main(self._run_args(scheme="unknown")), 2)
            self.assembly_dir.rename(self.root / "elsewhere")
            self.assertEqual(main(self._run_args()), 2)
            for options in (
                ["--manifest", str(self.root / "dataset.toml")],
                ["--workers", "0"],
            ):
                with self.subTest(options=options):
                    with self.assertRaises(SystemExit) as error:
                        main([*self._run_args(), *options])
                    self.assertEqual(error.exception.code, 2)
        run.assert_not_called()
        self.assertFalse(self.output.exists())

    def test_independent_archives_have_distinct_run_ids(self) -> None:
        with patch(
            "functional.cli.run_mist_dataset",
            side_effect=lambda dataset, resolved_scheme, **kwargs: _typing_result(
                dataset, resolved_scheme, tool_id="mist"
            ),
        ):
            self.assertEqual(main(self._run_args()), 0)
            first = load_functional_analysis_runs(self.output.read_bytes())
            self.output = self.root / "second.zip"
            self.assertEqual(main(self._run_args()), 0)
            second = load_functional_analysis_runs(self.output.read_bytes())
        self.assertTrue(first.keys().isdisjoint(second))

    def test_missing_caller_inputs_do_not_create_output(self) -> None:
        missing = str(self.root / "missing")
        with (
            patch("functional.cli.prepare_chewbbaca_schema") as prepare,
            patch("functional.cli.inspect_chewbbaca_source_scheme") as inspect,
        ):
            self.assertEqual(
                main([*self._run_args("chewbbaca"), "--training-file", missing]), 2
            )
            self.assertEqual(
                main(
                    [
                        "import-chewbbaca",
                        *self._common_args(),
                        "--assembly-dir",
                        str(self.assembly_dir),
                        "--results-dir",
                        missing,
                    ]
                ),
                2,
            )
        prepare.assert_not_called()
        inspect.assert_not_called()
        self.assertFalse(self.output.exists())

    def test_existing_output_prevents_typing(self) -> None:
        self.output.write_bytes(b"keep this")
        with patch("functional.cli.run_mist_dataset", autospec=True) as run:
            self.assertEqual(main(self._run_args()), 2)
        run.assert_not_called()
        self.assertEqual(self.output.read_bytes(), b"keep this")

    def test_concurrent_output_is_not_replaced(self) -> None:
        def publish_elsewhere(source: str, target: Path) -> None:
            target.write_bytes(b"other job")
            raise FileExistsError(target)

        with (
            patch(
                "functional.cli.run_mist_dataset",
                side_effect=RuntimeError("tool failed"),
            ),
            patch("functional.cli.os.link", side_effect=publish_elsewhere) as link,
        ):
            self.assertEqual(main(self._run_args()), 2)
        self.assertEqual(self.output.read_bytes(), b"other job")
        self.assertFalse(Path(link.call_args.args[0]).exists())

    def test_operational_failure_saves_no_typing_run(self) -> None:
        with patch(
            "functional.cli.run_mist_dataset", side_effect=RuntimeError("tool failed")
        ):
            self.assertEqual(main(self._run_args()), 1)
        self.assertEqual(load_functional_analysis_runs(self.output.read_bytes()), {})


if __name__ == "__main__":
    unittest.main()
