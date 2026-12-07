"""Tests for optional, example-only AllTheBacteria provisioning."""

import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from functional.cache import FileChecksumCache
from functional.dataset import (
    AssemblySampleMetadata,
    DatasetIssue,
    DatasetResolution,
    ExampleDatasetDefinition,
    ResolvedAssemblyDataset,
    ResolvedAssemblySample,
)
from functional.provision import (
    ExampleProvisioningResult,
    get_atb_cli_version,
    prepare_example_dataset,
    provision_example_dataset,
)


class FunctionalProvisionTest(unittest.TestCase):
    """Protect optional dependency handling and explicit ATB commands."""

    @mock.patch("functional.provision.subprocess.run", side_effect=FileNotFoundError)
    def test_missing_atb_is_nonfatal(self, run_mock: mock.Mock) -> None:
        """Do not make atb-cli a dependency for custom user datasets."""
        self.assertIsNone(get_atb_cli_version())
        run_mock.assert_called_once()

    def test_completed_download_is_verified_before_success(self) -> None:
        """Capture the tool version, command, and normalized verification."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            base_path = Path(temporary_directory)
            definition = ExampleDatasetDefinition(
                example_id="yersinia",
                title="Yersinia example",
                manifest_path=base_path / "genome-set.toml",
                atb_source_path=base_path / "atb-source.tsv",
                assembly_directory_path=base_path / "assemblies",
            )
            sample = ResolvedAssemblySample(
                sample_id="sample-1",
                assembly_path=base_path / "assemblies" / "sample-1.fa.gz",
                assembly_sha256="a" * 64,
                metadata=AssemblySampleMetadata(),
            )
            dataset = ResolvedAssemblyDataset(
                dataset_id="test-dataset",
                content_sha256="b" * 64,
                samples=(sample,),
            )
            resolution = DatasetResolution(
                input_mode="example",
                source_path=definition.manifest_path,
                dataset_id=dataset.dataset_id,
                resolved_samples=dataset.samples,
                issues=(),
                dataset=dataset,
            )
            version_result = subprocess.CompletedProcess(
                args=("atb", "version"),
                returncode=0,
                stdout="atb version v0.22.1\n",
                stderr="",
            )
            download_result = subprocess.CompletedProcess(
                args=("atb", "download"),
                returncode=0,
                stdout="Downloaded 1 assembly\n",
                stderr="",
            )

            with (
                mock.patch(
                    "functional.provision.get_example_dataset_definition",
                    return_value=definition,
                ),
                mock.patch(
                    "functional.provision.resolve_example_dataset",
                    return_value=resolution,
                ) as resolve_mock,
                mock.patch(
                    "functional.provision.subprocess.run",
                    side_effect=(version_result, download_result),
                ) as run_mock,
            ):
                checksum_cache = FileChecksumCache(
                    base_path / "file-checksums.json"
                )
                result = provision_example_dataset(
                    "yersinia",
                    force=True,
                    checksum_cache=checksum_cache,
                )

        self.assertTrue(result.succeeded)
        self.assertEqual(result.status, "completed")
        self.assertEqual(result.atb_version, "atb version v0.22.1")
        self.assertIn("--force", result.command)
        self.assertEqual(run_mock.call_count, 2)
        resolve_mock.assert_called_once_with(
            "yersinia",
            checksum_cache=checksum_cache,
            force_rehash=True,
        )

    def test_successful_transfer_with_invalid_dataset_fails_verification(self) -> None:
        """Do not expose an example when required files still fail validation."""
        invalid_resolution = DatasetResolution(
            input_mode="example",
            source_path=Path("genome-set.toml"),
            dataset_id="test-dataset",
            resolved_samples=(),
            issues=(),
            dataset=None,
        )
        completed_result = subprocess.CompletedProcess(
            args=("atb",),
            returncode=0,
            stdout="ok\n",
            stderr="",
        )
        with (
            mock.patch(
                "functional.provision.get_atb_cli_version",
                return_value="atb version test",
            ),
            mock.patch(
                "functional.provision.resolve_example_dataset",
                return_value=invalid_resolution,
            ),
            mock.patch(
                "functional.provision.subprocess.run",
                return_value=completed_result,
            ),
            mock.patch("pathlib.Path.mkdir"),
        ):
            result = provision_example_dataset("yersinia")

        self.assertEqual(result.status, "verification_failed")
        self.assertFalse(result.succeeded)

    def test_prepare_reuses_valid_example_without_invoking_atb(self) -> None:
        """Avoid external work when the content-addressed example is ready."""
        valid_resolution = mock.create_autospec(
            DatasetResolution,
            instance=True,
        )
        valid_resolution.is_valid = True
        with (
            mock.patch(
                "functional.provision.resolve_example_dataset",
                return_value=valid_resolution,
            ),
            mock.patch(
                "functional.provision.provision_example_dataset"
            ) as provision_mock,
        ):
            result = prepare_example_dataset("yersinia")

        self.assertTrue(result.reused_existing_data)
        self.assertIs(result.dataset_resolution, valid_resolution)
        provision_mock.assert_not_called()

    def test_prepare_downloads_missing_and_force_repairs_invalid_data(self) -> None:
        """Use normal missing-file downloads and forced corruption repair."""
        missing_resolution = DatasetResolution(
            input_mode="example",
            source_path=Path("genome-set.toml"),
            dataset_id="test",
            resolved_samples=(),
            issues=(
                DatasetIssue(
                    severity="error",
                    code="missing_assembly",
                    location="genomes[0].assembly_path",
                    message="missing",
                ),
            ),
            dataset=None,
        )
        invalid_resolution = DatasetResolution(
            input_mode="example",
            source_path=Path("genome-set.toml"),
            dataset_id="test",
            resolved_samples=(),
            issues=(
                DatasetIssue(
                    severity="error",
                    code="assembly_checksum_mismatch",
                    location="genomes[0].assembly_sha256",
                    message="mismatch",
                ),
            ),
            dataset=None,
        )
        completed_result = ExampleProvisioningResult(
            example_id="yersinia",
            status="completed",
            command=("atb", "download"),
            atb_version="atb test",
            return_code=0,
            stdout="",
            stderr="",
            dataset_resolution=missing_resolution,
        )

        for initial_resolution, expected_force in (
            (missing_resolution, False),
            (invalid_resolution, True),
        ):
            with (
                self.subTest(expected_force=expected_force),
                mock.patch(
                    "functional.provision.resolve_example_dataset",
                    return_value=initial_resolution,
                ),
                mock.patch(
                    "functional.provision.provision_example_dataset",
                    return_value=completed_result,
                ) as provision_mock,
            ):
                result = prepare_example_dataset("yersinia")

            self.assertFalse(result.reused_existing_data)
            provision_mock.assert_called_once()
            self.assertEqual(
                provision_mock.call_args.kwargs["force"],
                expected_force,
            )


if __name__ == "__main__":
    unittest.main()
