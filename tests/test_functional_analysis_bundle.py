"""Exercise functional analysis ZIP round-trips and bounded, verified imports."""

import hashlib
import io
import json
import struct
import unittest
import zipfile
from dataclasses import replace
from unittest.mock import patch

from test_functional_saved_runs import _fixture

from functional.analysis_bundle import (
    create_functional_analysis_bundle,
    load_functional_analysis_bundle,
    load_functional_analysis_runs,
)
from functional.export import create_functional_evaluation_bundle
from functional.saved_runs import load_functional_run_bundle


def _zip_members(
    members: dict[str, bytes], *, compression: int = zipfile.ZIP_STORED
) -> bytes:
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", compression=compression) as archive:
        for name, payload in members.items():
            archive.writestr(name, payload)
    return buffer.getvalue()


class FunctionalAnalysisBundleTest(unittest.TestCase):
    """Use current single-run exports without reading local assemblies."""

    def setUp(self) -> None:
        result, dataset = _fixture()
        self.run = create_functional_evaluation_bundle(result, dataset=dataset)
        repeat = replace(result, operational_parameters_json='{"workers":3}')
        self.run_bundles = {
            "first": self.run,
            "repeat": create_functional_evaluation_bundle(repeat, dataset=dataset),
        }
        self.comparisons = {"repeat.zip": _zip_members({"report.tsv": b"sample\n"})}
        self.validations = {"groups.json": b'{"known_group_count": 2}\n'}
        self.stages = {"typing": {"state": "complete"}, "tree": "not-run"}
        self.bundle = create_functional_analysis_bundle(
            run_bundles=self.run_bundles,
            comparisons=self.comparisons,
            validations=self.validations,
            stages=self.stages,
        )
        with zipfile.ZipFile(io.BytesIO(self.bundle)) as archive:
            self.members = {name: archive.read(name) for name in archive.namelist()}

    def test_round_trip_and_reexport_preserve_original_artifacts(self) -> None:
        restored = load_functional_analysis_bundle(self.bundle)
        self.assertEqual(
            restored.runs,
            {
                name: load_functional_run_bundle(data)
                for name, data in self.run_bundles.items()
            },
        )
        self.assertEqual(load_functional_analysis_runs(self.bundle), restored.runs)
        self.assertEqual(restored.run_bundles, self.run_bundles)
        self.assertEqual(restored.comparisons, self.comparisons)
        self.assertEqual(restored.validations, self.validations)
        self.assertEqual(restored.stages, self.stages)
        self.assertEqual(
            self.bundle,
            create_functional_analysis_bundle(
                run_bundles=restored.run_bundles,
                comparisons=restored.comparisons,
                validations=restored.validations,
                stages=restored.stages,
            ),
        )
        self.assertEqual(
            set(self.members),
            {
                "manifest.json",
                "stages.json",
                "runs/first.zip",
                "runs/repeat.zip",
                "comparisons/repeat.zip",
                "validations/groups.json",
            },
        )

    def test_legacy_run_import_has_stable_id_and_can_be_reexported(self) -> None:
        restored = load_functional_analysis_bundle(self.run)
        run_id = f"run-{hashlib.sha256(self.run).hexdigest()}"
        self.assertEqual(restored.runs, {run_id: load_functional_run_bundle(self.run)})
        self.assertEqual(restored.run_bundles, {run_id: self.run})
        self.assertEqual(restored.comparisons, {})
        self.assertEqual(restored.validations, {})
        self.assertEqual(restored.stages, {})
        reexport = create_functional_analysis_bundle(
            run_bundles=restored.run_bundles, comparisons={}, validations={}, stages={}
        )
        self.assertEqual(load_functional_analysis_runs(reexport), restored.runs)
        self.assertEqual(load_functional_analysis_runs(self.run), restored.runs)

    def test_stage_only_export_does_not_restore_runs(self) -> None:
        with patch("functional.analysis_bundle.load_functional_run_bundle") as loader:
            bundle = create_functional_analysis_bundle(
                run_bundles={}, comparisons={}, validations={}, stages=self.stages
            )
            restored = load_functional_analysis_bundle(bundle)
            self.assertEqual(restored.runs, {})
            self.assertEqual(restored.stages, self.stages)
            create_functional_analysis_bundle(
                run_bundles=self.run_bundles, comparisons={}, validations={}, stages={}
            )
            loader.assert_not_called()

    def test_checksums_and_exact_inventory_required_for_all_artifacts(self) -> None:
        for name in self.members.keys() - {"manifest.json"}:
            with (
                self.subTest(name=name),
                self.assertRaisesRegex(ValueError, "SHA-256 digest mismatch"),
            ):
                load_functional_analysis_bundle(
                    _zip_members({**self.members, name: b"tampered"})
                )
        with self.assertRaisesRegex(ValueError, "members do not match manifest"):
            load_functional_analysis_bundle(
                _zip_members({**self.members, "validations/unlisted.json": b"{}"})
            )
        with self.assertRaisesRegex(ValueError, "members do not match manifest"):
            load_functional_analysis_bundle(
                _zip_members(
                    {
                        name: data
                        for name, data in self.members.items()
                        if name != "runs/first.zip"
                    }
                )
            )

    def test_rejects_bad_names_on_write_and_even_when_checksummed_on_read(self) -> None:
        for name in (
            "",
            "..",
            "../escape",
            "a/b",
            "a\\b",
            "C:drive",
            "nul.json",
            "a\x00b",
        ):
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, "name"):
                create_functional_analysis_bundle(
                    run_bundles={}, comparisons={name: b""}, validations={}, stages={}
                )
        for path in ("/root", "other/test.zip", "runs/inner", "validations/../escape"):
            with (
                self.subTest(path=path),
                self.assertRaisesRegex(ValueError, "artifact"),
            ):
                load_functional_analysis_bundle(self._rehashed(path, b"ignored"))
        with self.assertRaisesRegex(ValueError, "duplicate artifact path"):
            load_functional_analysis_bundle(self._rehashed("runs/FIRST.zip", self.run))

    def test_rejects_duplicate_members_and_metadata_keys(self) -> None:
        buffer = io.BytesIO(self.bundle)
        with zipfile.ZipFile(buffer, "a") as archive, self.assertWarns(UserWarning):
            archive.writestr("stages.json", self.members["stages.json"])
        with self.assertRaisesRegex(ValueError, "duplicate ZIP member"):
            load_functional_analysis_bundle(buffer.getvalue())
        with self.assertRaisesRegex(ValueError, "duplicate key in JSON object"):
            load_functional_analysis_bundle(
                self._rehashed("stages.json", b'{"x":0,"x":1}')
            )

    def test_rejects_unsupported_stage_json(self) -> None:
        for payload in (b'{"value":1e309}', rb'{"value":"\ud800"}'):
            with self.subTest(payload=payload), self.assertRaises(ValueError):
                load_functional_analysis_bundle(self._rehashed("stages.json", payload))

    def test_new_outer_members_must_be_stored_and_have_consistent_sizes(self) -> None:
        with self.assertRaisesRegex(ValueError, "must be stored"):
            load_functional_analysis_bundle(
                _zip_members(self.members, compression=zipfile.ZIP_DEFLATED)
            )
        altered = bytearray(self.bundle)
        with zipfile.ZipFile(io.BytesIO(self.bundle)) as archive:
            position = archive.start_dir
            for member in archive.infolist():
                if member.filename == "stages.json":
                    # The ZIP central directory stores the uncompressed size at byte 24.
                    struct.pack_into("<I", altered, position + 24, member.file_size - 1)
                    break
                position += (
                    46 + len(member.filename) + len(member.extra) + len(member.comment)
                )
        with self.assertRaisesRegex(ValueError, "incorrect stored member size"):
            load_functional_analysis_bundle(bytes(altered))

    def test_rejects_invalid_versions_and_invalid_nested_runs(self) -> None:
        for version in (2, True, "1"):
            manifest = json.loads(self.members["manifest.json"])
            manifest["bundle_version"] = version
            with (
                self.subTest(version=version),
                self.assertRaisesRegex(ValueError, "version"),
            ):
                load_functional_analysis_bundle(
                    _zip_members(
                        {**self.members, "manifest.json": json.dumps(manifest).encode()}
                    )
                )
        with self.assertRaisesRegex(ValueError, "invalid functional run bundle"):
            load_functional_analysis_runs(
                self._rehashed("runs/first.zip", _zip_members({}))
            )

    def test_bounds_outer_and_aggregate_nested_reads(self) -> None:
        with zipfile.ZipFile(io.BytesIO(self.run)) as archive:
            single_inflated = sum(member.file_size for member in archive.infolist())
        for setting, limit, message in (
            ("_MAX_ZIP_BYTES", 1, "input size limit"),
            ("_MAX_INFLATED_BYTES", 1, "uncompressed size limit"),
            ("_MAX_MEMBERS", 1, "member count limit"),
            ("_MAX_DIRECTORY_BYTES", 1, "central directory exceeds"),
            ("_MAX_METADATA_BYTES", 1, "manifest.json exceeds"),
            (
                "_MAX_NESTED_INFLATED_BYTES",
                single_inflated,
                "combined uncompressed size limit",
            ),
        ):
            with (
                self.subTest(setting=setting),
                patch(f"functional.analysis_bundle.{setting}", limit),
                self.assertRaisesRegex(ValueError, message),
            ):
                load_functional_analysis_bundle(self.bundle)

    def _rehashed(self, path: str, payload: bytes) -> bytes:
        manifest = json.loads(self.members["manifest.json"])
        manifest["members"][path] = hashlib.sha256(payload).hexdigest()
        return _zip_members(
            {
                **self.members,
                path: payload,
                "manifest.json": json.dumps(manifest).encode(),
            }
        )
