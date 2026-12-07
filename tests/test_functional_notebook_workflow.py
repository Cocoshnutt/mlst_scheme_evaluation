"""Exercise the functional notebook review and export with synthetic runs."""

import unittest
from dataclasses import replace
from types import SimpleNamespace
from unittest.mock import patch

import marimo as mo
from test_functional_saved_runs import _fixture

from functional.analysis_bundle import load_functional_analysis_bundle
from functional.export import create_functional_evaluation_bundle
from notebooks.functional import app


class FunctionalNotebookWorkflowTest(unittest.TestCase):
    def test_compare_validate_and_export_without_uploading_current_runs(self) -> None:
        # Notebook file watching replaces dataclass objects imported by other tests.
        self.enterContext(patch("importlib.reload", side_effect=lambda module: module))
        result, dataset = _fixture()
        runs = {}
        for caller in ("mist", "chewbbaca"):
            run = replace(
                result,
                tool_id=caller,
                calls=tuple(replace(call, tool_id=caller) for call in result.calls),
            )
            runs[caller] = (run, create_functional_evaluation_bundle(run, dataset=dataset))

        state = {
            "recent_typing_results": runs,
            "resumed_analyses": {},
            "run_failures": {},
            "assessments": {},
            "active_dataset_submission": None,
            "active_typing_submission": None,
            "functional_cache_revision": 0,
        }

        def setter(key):
            def set_value(value):
                state[key] = value(state[key]) if callable(value) else value
            return set_value

        overrides = {f"get_{key}": lambda key=key: state[key] for key in state}
        overrides.update({f"set_{key}": setter(key) for key in state})
        _, definitions = app.run(defs=overrides)
        self.assertEqual(definitions["comparison_mode_input"].value, "callers")
        selection = definitions["saved_comparison_form"].element.value
        self.assertEqual((selection["left"], selection["right"]), ("mist", "chewbbaca"))

        with patch.object(mo, "download", wraps=mo.download) as download:
            app.run(defs={
                **overrides,
                "saved_comparison_form": SimpleNamespace(value=selection),
                "saved_validation_form": SimpleNamespace(value={
                    **definitions["saved_validation_form"].element.value,
                    "run": "mist",
                }),
            })
            download.assert_called_once()
            archive = load_functional_analysis_bundle(download.call_args.kwargs["data"]())

        self.assertEqual(set(archive.runs), {"mist", "chewbbaca"})
        self.assertEqual(len(archive.comparisons), 1)
        self.assertEqual(len(archive.validations), 1)
        self.assertEqual(archive.stages["not_run"], [])
        self.assertEqual(archive.stages["runs"]["mist"]["status"], "partial")
