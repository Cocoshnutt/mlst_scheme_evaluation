"""Optionally provision documented example assemblies with ``atb-cli``.

This adapter is deliberately limited to repository examples.  User-provided
directories and manifests never require AllTheBacteria tooling, and this
project neither installs ``atb-cli`` nor downloads its metadata index.
"""

import argparse
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

from functional.cache import FileChecksumCache
from functional.dataset import (
    DEFAULT_EXAMPLE_DATASET_ID,
    DatasetResolution,
    get_example_dataset_definition,
    resolve_example_dataset,
)

type ProvisioningStatus = Literal[
    "completed",
    "dry_run",
    "unavailable",
    "failed",
    "verification_failed",
]

__all__ = [
    "ExampleDatasetPreparationResult",
    "ExampleProvisioningResult",
    "ProvisioningStatus",
    "get_atb_cli_version",
    "main",
    "prepare_example_dataset",
    "provision_example_dataset",
]


@dataclass(frozen=True)
class ExampleProvisioningResult:
    """Operational ATB outcome plus post-download dataset verification."""

    example_id: str
    status: ProvisioningStatus
    command: tuple[str, ...]
    atb_version: str | None
    return_code: int | None
    stdout: str
    stderr: str
    dataset_resolution: DatasetResolution | None

    @property
    def succeeded(self) -> bool:
        """Return whether the operation completed and verified its dataset."""
        return self.status == "completed"


@dataclass(frozen=True)
class ExampleDatasetPreparationResult:
    """Resolved example plus the optional ATB operation used to prepare it."""

    dataset_resolution: DatasetResolution
    provisioning_result: ExampleProvisioningResult | None

    @property
    def reused_existing_data(self) -> bool:
        """Return whether a valid cached example avoided external execution."""
        return self.provisioning_result is None


def _run_command(
    command: tuple[str, ...],
    *,
    timeout_seconds: float | None,
) -> subprocess.CompletedProcess[str]:
    """Run one ATB command without a shell."""
    return subprocess.run(
        command,
        check=False,
        capture_output=True,
        text=True,
        timeout=timeout_seconds,
    )


def get_atb_cli_version(
    atb_executable: str | Path = "atb",
    *,
    timeout_seconds: float = 30.0,
) -> str | None:
    """Return ``atb version`` output, or ``None`` when it is unavailable."""
    try:
        completed_process = _run_command(
            (str(atb_executable), "version"),
            timeout_seconds=timeout_seconds,
        )
    except (OSError, subprocess.TimeoutExpired):
        return None
    if completed_process.returncode != 0:
        return None
    version_output = completed_process.stdout.strip()
    return version_output or completed_process.stderr.strip() or None


def provision_example_dataset(
    example_id: str = DEFAULT_EXAMPLE_DATASET_ID,
    *,
    atb_executable: str | Path = "atb",
    force: bool = False,
    dry_run: bool = False,
    timeout_seconds: float | None = None,
    checksum_cache: FileChecksumCache | None = None,
) -> ExampleProvisioningResult:
    """Download one fixed example and verify it against its TOML manifest.

    ``--from`` consumes the committed source TSV containing exact assembly
    URLs.  No ``atb fetch`` metadata/index preparation is needed.  A successful
    transfer is reported as ``verification_failed`` unless every downloaded
    assembly passes normal dataset validation and checksum comparison.
    """
    definition = get_example_dataset_definition(example_id)
    command_parts = [
        str(atb_executable),
        "download",
        "--from",
        str(definition.atb_source_path),
        "--output-dir",
        str(definition.assembly_directory_path),
    ]
    if force:
        command_parts.append("--force")
    if dry_run:
        command_parts.append("--dry-run")
    command = tuple(command_parts)

    atb_version = get_atb_cli_version(atb_executable)
    if atb_version is None:
        return ExampleProvisioningResult(
            example_id=definition.example_id,
            status="unavailable",
            command=command,
            atb_version=None,
            return_code=None,
            stdout="",
            stderr=(
                "atb-cli is not available. Install it using the optional "
                "example-data instructions."
            ),
            dataset_resolution=None,
        )

    if not dry_run:
        definition.assembly_directory_path.mkdir(parents=True, exist_ok=True)
    try:
        completed_process = _run_command(
            command,
            timeout_seconds=timeout_seconds,
        )
    except (OSError, subprocess.TimeoutExpired) as error:
        return ExampleProvisioningResult(
            example_id=definition.example_id,
            status="failed",
            command=command,
            atb_version=atb_version,
            return_code=None,
            stdout="",
            stderr=str(error),
            dataset_resolution=None,
        )

    if completed_process.returncode != 0:
        return ExampleProvisioningResult(
            example_id=definition.example_id,
            status="failed",
            command=command,
            atb_version=atb_version,
            return_code=completed_process.returncode,
            stdout=completed_process.stdout,
            stderr=completed_process.stderr,
            dataset_resolution=None,
        )

    if dry_run:
        return ExampleProvisioningResult(
            example_id=definition.example_id,
            status="dry_run",
            command=command,
            atb_version=atb_version,
            return_code=completed_process.returncode,
            stdout=completed_process.stdout,
            stderr=completed_process.stderr,
            dataset_resolution=None,
        )

    active_checksum_cache = (
        checksum_cache if checksum_cache is not None else FileChecksumCache()
    )
    dataset_resolution = resolve_example_dataset(
        definition.example_id,
        checksum_cache=active_checksum_cache,
        force_rehash=force,
    )
    if dataset_resolution.is_valid:
        status: ProvisioningStatus = "completed"
    else:
        status = "verification_failed"
    return ExampleProvisioningResult(
        example_id=definition.example_id,
        status=status,
        command=command,
        atb_version=atb_version,
        return_code=completed_process.returncode,
        stdout=completed_process.stdout,
        stderr=completed_process.stderr,
        dataset_resolution=dataset_resolution,
    )


def prepare_example_dataset(
    example_id: str = DEFAULT_EXAMPLE_DATASET_ID,
    *,
    atb_executable: str | Path = "atb",
    timeout_seconds: float | None = None,
    checksum_cache: FileChecksumCache | None = None,
) -> ExampleDatasetPreparationResult:
    """Reuse or automatically provision and verify one documented example.

    A complete valid cache never invokes ``atb-cli``. Missing assemblies use
    a normal download, while other blocking validation failures request a
    forced download so corrupt or checksum-mismatched cached files can be
    repaired. The final dataset resolution is always returned, including when
    the external program is unavailable or fails.
    """
    active_checksum_cache = (
        checksum_cache if checksum_cache is not None else FileChecksumCache()
    )
    initial_resolution = resolve_example_dataset(
        example_id,
        checksum_cache=active_checksum_cache,
    )
    if initial_resolution.is_valid:
        return ExampleDatasetPreparationResult(
            dataset_resolution=initial_resolution,
            provisioning_result=None,
        )

    repair_existing_files = any(
        issue.severity == "error" and issue.code != "missing_assembly"
        for issue in initial_resolution.issues
    )
    provisioning_result = provision_example_dataset(
        example_id,
        atb_executable=atb_executable,
        force=repair_existing_files,
        timeout_seconds=timeout_seconds,
        checksum_cache=active_checksum_cache,
    )
    final_resolution = provisioning_result.dataset_resolution
    if final_resolution is None:
        final_resolution = resolve_example_dataset(
            example_id,
            checksum_cache=active_checksum_cache,
            force_rehash=repair_existing_files,
        )
    return ExampleDatasetPreparationResult(
        dataset_resolution=final_resolution,
        provisioning_result=provisioning_result,
    )


def main() -> None:
    """Provision and verify an example dataset from the command line."""
    parser = argparse.ArgumentParser(
        description="Provision a documented functional example with atb-cli."
    )
    parser.add_argument(
        "example_id",
        nargs="?",
        default=DEFAULT_EXAMPLE_DATASET_ID,
        choices=("yersinia", "corynebacterium"),
    )
    parser.add_argument("--atb-executable", default="atb")
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    arguments = parser.parse_args()

    result = provision_example_dataset(
        arguments.example_id,
        atb_executable=arguments.atb_executable,
        force=arguments.force,
        dry_run=arguments.dry_run,
    )
    print(f"status: {result.status}")
    if result.atb_version is not None:
        print(result.atb_version)
    if result.stdout.strip():
        print(result.stdout.rstrip())
    if result.stderr.strip():
        print(result.stderr.rstrip())
    if result.dataset_resolution is not None:
        for issue in result.dataset_resolution.issues:
            print(f"{issue.severity}: {issue.location}: {issue.message}")
    if result.status not in {"completed", "dry_run"}:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
