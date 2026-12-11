"""Exercise review command registration and reports without running typing tools."""

import argparse
import io
import json
import tempfile
import unittest
from dataclasses import replace
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch
from zipfile import ZipFile

from test_functional_saved_runs import _fixture

from functional.analysis_bundle import create_functional_analysis_bundle
from functional.cli_review import add_review_commands
from functional.export import create_functional_evaluation_bundle


class FunctionalCliReviewTest(unittest.TestCase):
    def setUp(self) -> None:
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.directory = Path(temporary.name)
        self.output = str(self.directory / "report")
        self.parser = argparse.ArgumentParser()
        add_review_commands(self.parser.add_subparsers(required=True))
        result, dataset = _fixture()
        self.run_zip = create_functional_evaluation_bundle(result, dataset=dataset)
        self.legacy_id = f"run-{sha256(self.run_zip).hexdigest()}"
        self.legacy = self._file("legacy.zip", self.run_zip)

    def _file(self, name: str, payload: bytes) -> str:
        path = self.directory / name
        path.write_bytes(payload)
        return str(path)

    def _bundle(self, *run_ids: str) -> str:
        return self._file(
            "analysis.zip",
            create_functional_analysis_bundle(
                run_bundles=dict.fromkeys(run_ids, self.run_zip),
                comparisons={},
                validations={},
                stages={},
            ),
        )

    def _report(self, *arguments: str) -> bytes:
        args = self.parser.parse_args([*arguments, "--output", self.output])
        report = args.build_report(args)
        self.assertFalse(Path(self.output).exists())
        return report

    def test_compare_exports_existing_zip_with_selected_run_provenance(self) -> None:
        analysis = self._bundle("first", "second")
        with ZipFile(
            io.BytesIO(
                self._report(
                    "compare",
                    "--mode",
                    "repeat",
                    "--left",
                    self.legacy,
                    "--right",
                    analysis,
                    "--right-run",
                    "second",
                )
            )
        ) as archive:
            manifest = json.loads(archive.read("manifest.json"))
            provenance = json.loads(archive.read("provenance.json"))
            self.assertEqual(manifest["mode"], "repeat")
            self.assertEqual(provenance["left_run_id"], self.legacy_id)
            self.assertEqual(provenance["right_run_id"], "second")
            self.assertEqual(provenance["minimum_shared_loci"], 1)
            self.assertEqual(
                provenance["input_sha256"]["left"], sha256(self.run_zip).hexdigest()
            )
            for name, digest in manifest["members"].items():
                self.assertEqual(sha256(archive.read(name)).hexdigest(), digest)

    def test_depth_comparison_passes_pairing_to_existing_algorithm(self) -> None:
        pairing = b"left_sample_id\tright_sample_id\tleft_depth\tright_depth\ng1\tg1\t10\t20\n"
        flags = (
            "compare",
            "--mode",
            "depth",
            "--left",
            self.legacy,
            "--right",
            self.legacy,
        )
        with self.assertRaisesRegex(
            ValueError, "requires an explicit sample pairing TSV"
        ):
            self._report(*flags)
        payload = self._report(
            *flags, "--pairing-tsv", self._file("pairs.tsv", pairing)
        )
        with ZipFile(io.BytesIO(payload)) as archive:
            provenance = json.loads(archive.read("provenance.json"))
            self.assertEqual(
                provenance["pairing_tsv_sha256"], sha256(pairing).hexdigest()
            )

    def test_scheme_comparison_passes_locus_mapping(self) -> None:
        result, dataset = _fixture()
        identity = {"scheme_id": "other-scheme", "scheme_content_sha256": "0" * 64}
        other = replace(
            result,
            **identity,
            calls=tuple(replace(call, **identity) for call in result.calls),
        )
        right = self._file(
            "right.zip", create_functional_evaluation_bundle(other, dataset=dataset)
        )
        mapping = b"left_locus_id\tright_locus_id\nb-exact\tb-exact\n"
        payload = self._report(
            "compare",
            "--mode",
            "schemes",
            "--left",
            self.legacy,
            "--right",
            right,
            "--locus-mapping-tsv",
            self._file("loci.tsv", mapping),
        )
        with ZipFile(io.BytesIO(payload)) as archive:
            self.assertEqual(
                json.loads(archive.read("locus_mapping_rows.json")),
                [
                    {"left_locus_id": "b-exact", "right_locus_id": "b-exact"},
                ],
            )

    def test_validate_saved_run_with_groups(self) -> None:
        groups = b"\xef\xbb\xbfsample_id\tgroup_id\r\ng1\tcase\r\ng2\tunknown\r\ng3\tcase\r\n"
        report = json.loads(
            self._report(
                "validate",
                "--bundle",
                self.legacy,
                "--minimum-shared-loci",
                "2",
                "--groups-tsv",
                self._file("groups.tsv", groups),
                "--maximum-distance-percentage",
                "0",
            )
        )
        self.assertEqual(report["validation_version"], 1)
        self.assertEqual(
            report["input_sha256"],
            {
                "bundle": sha256(self.run_zip).hexdigest(),
                "groups": sha256(groups).hexdigest(),
            },
        )
        self.assertEqual(report["run"]["run_id"], self.legacy_id)
        self.assertEqual(report["run"]["caller"], "test-caller")
        self.assertEqual(report["run"]["minimum_shared_loci"], 2)
        self.assertEqual(len(report["distances"]), 3)
        self.assertIsNone(report["distances"][0]["distance_percentage"])
        self.assertEqual(report["unavailable_distance_count"], 3)
        self.assertEqual(len(report["distance_distribution"]), 10)
        self.assertEqual(report["known_group_maximum_distance_percentage"], 0)
        self.assertEqual(
            report["known_group_concordance"]["unknown_group_pair_count"], 2
        )

    def test_tree_only_validation(self) -> None:
        scheme = b"\xef\xbb\xbf((a,b),(c,d));\n"
        reference = b"((a,c),(b,d));\n"
        report = json.loads(
            self._report(
                "validate",
                "--scheme-tree",
                self._file("scheme.nwk", scheme),
                "--reference-tree",
                self._file("ref.nwk", reference),
            )
        )
        self.assertNotIn("run", report)
        self.assertEqual(report["distances"], [])
        self.assertEqual(
            report["input_sha256"],
            {
                "scheme_tree": sha256(scheme).hexdigest(),
                "reference_tree": sha256(reference).hexdigest(),
            },
        )
        self.assertEqual(report["tree_congruence"]["robinson_foulds_distance"], 2)

    def test_selection_rejects_ambiguous_unknown_and_empty_bundles(self) -> None:
        analysis = self._bundle("first", "second")
        with self.assertRaisesRegex(ValueError, "specify --left-run"):
            self._report(
                "compare",
                "--mode",
                "repeat",
                "--left",
                analysis,
                "--right",
                self.legacy,
            )
        with self.assertRaisesRegex(ValueError, "specify --run-id"):
            self._report("validate", "--bundle", analysis)
        with self.assertRaisesRegex(ValueError, "unknown run ID"):
            self._report("validate", "--bundle", analysis, "--run-id", "other")
        with self.assertRaisesRegex(ValueError, "no typing runs"):
            self._report("validate", "--bundle", self._bundle())

    def test_rejects_oversized_bundle_before_loader(self) -> None:
        with (
            patch("functional.analysis_bundle._MAX_ZIP_BYTES", 8),
            patch("functional.analysis_bundle.load_functional_analysis_runs") as loader,
            self.assertRaisesRegex(ValueError, "ZIP size limit"),
        ):
            self._report("validate", "--bundle", self._file("oversized.zip", b"x" * 9))
        loader.assert_not_called()

    def test_invalid_validation_flag_combinations(self) -> None:
        for flags, message in (
            ((), "Supply --bundle"),
            (("--scheme-tree", "tree"), "requires both"),
            (("--run-id", "only"), "require --bundle"),
            (("--groups-tsv", "groups"), "require --bundle"),
            (
                ("--bundle", self.legacy, "--groups-tsv", "groups"),
                "must be supplied together",
            ),
            (
                ("--bundle", self.legacy, "--maximum-distance-percentage", "1"),
                "must be supplied together",
            ),
        ):
            with self.subTest(flags=flags), self.assertRaisesRegex(ValueError, message):
                self._report("validate", *flags)

    def test_required_output_and_positive_minimum(self) -> None:
        for arguments in (
            [
                "compare",
                "--mode",
                "repeat",
                "--left",
                self.legacy,
                "--right",
                self.legacy,
            ],
            ["validate", "--bundle", self.legacy],
        ):
            for extra in ([], ["--output", self.output, "--minimum-shared-loci", "0"]):
                with (
                    self.subTest(arguments=arguments, extra=extra),
                    patch("sys.stderr", new_callable=io.StringIO),
                    self.assertRaises(SystemExit) as error,
                ):
                    self.parser.parse_args([*arguments, *extra])
                self.assertEqual(error.exception.code, 2)
