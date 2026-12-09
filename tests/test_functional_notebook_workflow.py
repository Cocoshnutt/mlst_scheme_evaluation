"""Exercise the functional notebook with synthetic assemblies and runs."""

import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import marimo as mo
from test_functional_saved_runs import _fixture

from functional.analysis_bundle import (
    create_functional_analysis_bundle,
    load_functional_analysis_bundle,
)
from functional.cache import FileChecksumCache
from functional.dataset import DatasetResolution
from functional.export import create_functional_evaluation_bundle
from functional.schemes import RegisteredTypingScheme
from notebooks.functional import app


def _notebook_state(**values):
    state = {
        "recent_typing_results": {},
        "resumed_analyses": {},
        "run_failures": {},
        "assessments": {},
        "active_dataset_submission": None,
        "active_typing_submission": None,
        "functional_cache_revision": 0,
        **values,
    }

    def setter(key):
        def set_value(value):
            state[key] = value(state[key]) if callable(value) else value

        return set_value

    return {
        **{f"get_{key}": lambda key=key: state[key] for key in state},
        **{f"set_{key}": setter(key) for key in state},
    }


class FunctionalNotebookWorkflowTest(unittest.TestCase):
    def setUp(self) -> None:
        # Do not replace dataclass objects imported by other tests.
        self.enterContext(patch("importlib.reload", side_effect=lambda module: module))

    def test_opening_notebook_does_not_resolve_or_type_a_dataset(self) -> None:
        names = (
            "functional.provision.prepare_example_dataset",
            "functional.dataset.resolve_assembly_directory",
            "functional.dataset.resolve_genome_set_manifest",
            "functional.mist.run_mist_dataset",
            "functional.chewbbaca.run_chewbbaca_dataset",
            "functional.chewbbaca.import_chewbbaca_results",
        )
        operations = [self.enterContext(patch(name)) for name in names]
        download = self.enterContext(patch.object(mo, "download", wraps=mo.download))

        outputs, definitions = app.run()

        rendered = "\n".join(getattr(output, "text", "") for output in outputs)
        headings = ("1. Set up", "2. Run typing", "3. Review", "4. Download")
        positions = [rendered.index(heading) for heading in headings]
        self.assertEqual(positions, sorted(positions))
        self.assertNotIn("functional_dataset", definitions)
        for operation in operations:
            operation.assert_not_called()
        download.assert_not_called()

    def test_confirmed_assembly_directory_is_previewed_before_typing(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        directory = root / "assemblies"
        directory.mkdir()
        (directory / "sample_a.fasta").write_text(
            ">contig\nATGAAATAA\n", encoding="utf-8"
        )
        with (
            patch(
                "functional.cache.FileChecksumCache",
                return_value=FileChecksumCache(root / "checksums.json"),
            ),
            patch(
                "functional.schemes.resolve_registered_typing_scheme"
            ) as resolve_scheme,
            patch.object(mo, "download", wraps=mo.download) as download,
        ):
            outputs, definitions = app.run(
                defs=_notebook_state(
                    active_dataset_submission={
                        "input_mode": "directory",
                        "configuration": {
                            "assembly_directory": str(directory),
                            "force_rehash": False,
                        },
                    }
                )
            )

        self.assertEqual(
            [sample.sample_id for sample in definitions["functional_dataset"].samples],
            ["sample_a"],
        )
        rendered = "\n".join(getattr(output, "text", "") for output in outputs)
        self.assertIn("Assembly preview", rendered)
        self.assertRegex(
            rendered, r"(?i)<marimo-accordion[^>]*provenance[^>]*data-expanded='\[\]'"
        )
        resolve_scheme.assert_not_called()
        download.assert_not_called()

    def test_typing_result_leads_with_metrics_not_execution_provenance(self) -> None:
        result, dataset = _fixture()
        scheme = RegisteredTypingScheme(
            result.scheme_id, "Synthetic scheme", Path("unused.tar"), (), ()
        )
        result = replace(
            result,
            tool_id="mist",
            calls=tuple(replace(call, tool_id="mist") for call in result.calls),
            operational_parameters_json='{"dependency_versions":{},"index_cache_status":"hit"}',
        )
        state = _notebook_state(
            active_dataset_submission={
                "input_mode": "directory",
                "configuration": {
                    "assembly_directory": "unused",
                    "force_rehash": False,
                },
            },
            active_typing_submission={
                "run_id": "fixture-run",
                "tool_id": "mist",
                "scheme_id": scheme.scheme_id,
                "configuration": {"cpu_count": 1, "force_recompute": False},
            },
        )
        with (
            patch(
                "functional.dataset.resolve_assembly_directory",
                return_value=DatasetResolution(
                    "directory",
                    Path("unused"),
                    dataset.dataset_id,
                    dataset.samples,
                    (),
                    dataset,
                ),
            ),
            patch(
                "functional.schemes.load_registered_typing_schemes",
                return_value=(scheme,),
            ),
            patch(
                "functional.schemes.resolve_registered_typing_scheme",
                return_value=SimpleNamespace(
                    content_sha256=result.scheme_content_sha256
                ),
            ),
            patch(
                "functional.mist.run_mist_dataset", return_value=result
            ) as type_dataset,
        ):
            outputs, _ = app.run(defs=state)

        type_dataset.assert_called_once()
        rendered = "\n".join(getattr(output, "text", "") for output in outputs)
        self.assertIn("Completeness", rendered)
        self.assertIn("Prevalence", rendered)
        self.assertIn("Partial", rendered)
        self.assertRegex(
            rendered,
            r"(?i)<marimo-accordion[^>]*(execution details|provenance)[^>]*data-expanded='\[\]'",
        )
        self.assertIn("fixture-run", state["get_recent_typing_results"]())

    def test_compare_schemes_without_a_map_shows_distances_not_agreement(self) -> None:
        first, dataset = _fixture()
        identity = {"scheme_id": "second-scheme", "scheme_content_sha256": "9" * 64}
        second = replace(
            first,
            **identity,
            calls=tuple(replace(call, **identity) for call in first.calls),
        )
        runs = {
            name: (run, create_functional_evaluation_bundle(run, dataset=dataset))
            for name, run in (("first", first), ("second", second))
        }
        state = _notebook_state(recent_typing_results=runs)
        _, definitions = app.run(defs=state)
        self.assertEqual(definitions["comparison_mode_input"].value, "schemes")
        selection = definitions["saved_comparison_form"].element.value
        outputs, _ = app.run(
            defs={
                **state,
                "saved_comparison_form": SimpleNamespace(value=selection),
            }
        )

        rendered = "\n".join(getattr(output, "text", "") for output in outputs)
        self.assertIn("Distances in both schemes", rendered)
        self.assertIn("First distance (%)", rendered)
        self.assertIn("verified locus map", rendered)
        self.assertNotIn("State agreement (%)", rendered)

    def test_compare_validate_and_export_without_uploading_current_runs(self) -> None:
        result, dataset = _fixture()
        runs = {}
        for caller in ("mist", "chewbbaca"):
            run = replace(
                result,
                tool_id=caller,
                calls=tuple(replace(call, tool_id=caller) for call in result.calls),
            )
            runs[caller] = (
                run,
                create_functional_evaluation_bundle(run, dataset=dataset),
            )

        overrides = _notebook_state(recent_typing_results=runs)
        _, definitions = app.run(defs=overrides)
        self.assertEqual(definitions["comparison_mode_input"].value, "callers")
        selection = definitions["saved_comparison_form"].element.value
        self.assertEqual((selection["left"], selection["right"]), ("mist", "chewbbaca"))

        with (
            patch.object(mo, "download", wraps=mo.download) as download,
            patch(
                "functional.analysis_bundle.create_functional_analysis_bundle",
                wraps=create_functional_analysis_bundle,
            ) as build,
        ):
            app.run(
                defs={
                    **overrides,
                    "saved_comparison_form": SimpleNamespace(value=selection),
                    "saved_validation_form": SimpleNamespace(
                        value={
                            **definitions["saved_validation_form"].element.value,
                            "run": "mist",
                        }
                    ),
                }
            )
            download.assert_called_once()
            build.assert_not_called()
            archive = load_functional_analysis_bundle(
                download.call_args.kwargs["data"]()
            )
            build.assert_called_once()

        self.assertEqual(set(archive.runs), {"mist", "chewbbaca"})
        self.assertEqual(len(archive.comparisons), 1)
        self.assertEqual(len(archive.validations), 1)
        self.assertEqual(archive.stages["not_run"], [])
        self.assertEqual(archive.stages["runs"]["mist"]["status"], "partial")
