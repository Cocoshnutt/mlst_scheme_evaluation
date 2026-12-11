"""Headless functional evaluation for local runs and scheduler jobs."""

import argparse
import json
import os
import sys
import tempfile
from collections.abc import Sequence
from pathlib import Path
from uuid import uuid4

from functional.analysis_bundle import (
    create_functional_analysis_bundle,
    load_functional_analysis_bundle,
)
from functional.cache import FileChecksumCache, FunctionalResultCache
from functional.calls import FunctionalTypingResult
from functional.chewbbaca import (
    ChewBBACAPreparationSettings,
    create_source_allele_sequence_hashes,
    import_chewbbaca_results,
    inspect_chewbbaca_source_scheme,
    locate_chewbbaca_result_directory,
    prepare_chewbbaca_schema,
    run_chewbbaca_dataset,
)
from functional.cli_review import add_review_commands
from functional.dataset import (
    ResolvedAssemblyDataset,
    resolve_assembly_directory,
    resolve_genome_set_manifest,
)
from functional.export import create_functional_evaluation_bundle
from functional.mist import run_mist_dataset
from functional.progress import print_typing_progress
from functional.schemes import (
    ResolvedTypingScheme,
    load_registered_typing_schemes,
    resolve_registered_typing_scheme,
)

_REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
_ERRORS = (OSError, RuntimeError, TypeError, ValueError)


def _positive_integer(value: str) -> int:
    count = int(value)
    if count < 1:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return count


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.set_defaults(build_report=None)
    commands = parser.add_subparsers(dest="command", required=True)
    run = commands.add_parser("run", help="call alleles using MiST or chewBBACA")
    native = commands.add_parser(
        "import-chewbbaca", help="import existing native results"
    )
    for command in (run, native):
        dataset = command.add_mutually_exclusive_group(required=True)
        dataset.add_argument("--assembly-dir", type=Path)
        dataset.add_argument("--manifest", type=Path)
        command.add_argument("--scheme", required=True, help="registered scheme ID")
        command.add_argument("--repository-root", type=Path, default=_REPOSITORY_ROOT)
        command.add_argument(
            "--cache-dir",
            type=Path,
            help="defaults to .cache/functional under the repository root",
        )
        command.add_argument(
            "--output", type=Path, required=True, help="new analysis ZIP path"
        )
        command.add_argument(
            "--force-rehash", action="store_true", help="recalculate input checksums"
        )
    run.add_argument("--caller", choices=("mist", "chewbbaca"), required=True)
    run.add_argument(
        "--workers", type=_positive_integer, help="positive CPU budget for the caller"
    )
    run.add_argument(
        "--training-file", type=Path, help="optional chewBBACA Prodigal training file"
    )
    run.add_argument(
        "--force-recompute",
        action="store_true",
        help="bypass compatible caller cache entries",
    )
    native.add_argument("--results-dir", type=Path, required=True)
    native.add_argument(
        "--force-reparse",
        action="store_true",
        help="bypass compatible native import cache entries",
    )
    add_review_commands(commands)
    return parser


def _diagnostic(message: str) -> None:
    print(message, file=sys.stderr, flush=True)


def _progress(completed: int, total: int, message: str) -> None:
    print_typing_progress(completed, total, message, stream=sys.stderr)


def _publish(output: Path, payload: bytes) -> None:
    """Publish on the destination filesystem, without replacing an existing path."""
    with tempfile.NamedTemporaryFile(
        dir=output.parent, delete_on_close=False
    ) as pending:
        pending.write(payload)
        pending.flush()
        os.fsync(pending.fileno())
        os.link(pending.name, output)


def _obtain_calls(
    args: argparse.Namespace,
    dataset: ResolvedAssemblyDataset,
    scheme: ResolvedTypingScheme,
    cache_root: Path,
) -> tuple[FunctionalTypingResult, tuple[str, ...], dict[str, str], str]:
    if args.command == "import-chewbbaca":
        _progress(0, 1, "chewBBACA: validating or reusing native results")
        source = inspect_chewbbaca_source_scheme(
            scheme, cache_root_directory_path=cache_root
        )
        imported = import_chewbbaca_results(
            args.results_dir,
            dataset=dataset,
            scheme_id=scheme.scheme_id,
            scheme_content_sha256=scheme.content_sha256,
            source_locus_ids=source.source_locus_ids,
            exact_allele_sequence_hashes=create_source_allele_sequence_hashes(source),
            result_cache=FunctionalResultCache(cache_root),
            force_reparse=args.force_reparse,
        )
        _progress(1, 1, f"chewBBACA: native results ready ({imported.cache_status})")
        return imported.result, (), {}, imported.cache_status
    if args.caller == "mist":
        result = run_mist_dataset(
            dataset,
            scheme,
            cache_root_directory_path=cache_root,
            worker_count=args.workers,
            force_recompute=args.force_recompute,
            on_progress=_progress,
        )
        operation = json.loads(result.operational_parameters_json)
        return (
            result,
            (),
            operation.get("dependency_versions", {}),
            operation.get("index_cache_status", "unknown"),
        )

    total = len(dataset.samples)
    _progress(0, total, "chewBBACA: preparing or reusing the schema")
    prepared = prepare_chewbbaca_schema(
        scheme,
        cache_root_directory_path=cache_root,
        settings=ChewBBACAPreparationSettings(
            training_file_path=args.training_file,
        ),
        cpu_count=args.workers,
        force_recompute=args.force_recompute,
    )
    _progress(0, total, f"chewBBACA: schema ready ({prepared.cache_status})")
    result = run_chewbbaca_dataset(
        dataset,
        prepared,
        cache_root_directory_path=cache_root,
        cpu_count=args.workers,
        force_recompute=args.force_recompute,
        on_progress=_progress,
    )
    return (
        result,
        prepared.warnings,
        {
            "pyrodigal": prepared.tool_versions.pyrodigal,
            "blastp": prepared.tool_versions.blastp,
        },
        prepared.cache_status,
    )


def _run_status(result: FunctionalTypingResult) -> str:
    states = {sample.state for sample in result.sample_statuses}
    if states == {"success"}:
        return "complete"
    if "success" in states:
        return "partial"
    return "failed" if "tool_failure" in states else "unevaluated"


def _typing(args: argparse.Namespace, output: Path) -> int:
    repository = args.repository_root.expanduser().resolve()
    cache_root = (
        (args.cache_dir or repository / ".cache/functional").expanduser().resolve()
    )
    caller = args.caller if args.command == "run" else "chewbbaca"
    if args.command == "import-chewbbaca":
        args.results_dir = locate_chewbbaca_result_directory(args.results_dir)
    elif args.training_file is not None:
        if caller == "mist":
            raise ValueError("--training-file requires --caller chewbbaca")
        args.training_file = args.training_file.expanduser().resolve()
        if not args.training_file.is_file():
            raise ValueError(
                f"Prodigal training file does not exist: {args.training_file}"
            )
    checksums = FileChecksumCache(cache_root / "file-checksums.json")
    resolve_dataset = (
        resolve_genome_set_manifest if args.manifest else resolve_assembly_directory
    )
    resolution = resolve_dataset(
        args.manifest or args.assembly_dir,
        checksum_cache=checksums,
        force_rehash=args.force_rehash,
    )
    for issue in resolution.issues:
        _diagnostic(f"{issue.severity}: {issue.location}: {issue.message}")
    dataset = resolution.dataset
    if dataset is None or not resolution.is_valid:
        return 2

    registry = load_registered_typing_schemes(
        repository / "metadata/scheme_sources.toml", repository
    )
    registered = next(
        (record for record in registry if record.scheme_id == args.scheme), None
    )
    if registered is None:
        raise ValueError(
            f"unknown registered scheme {args.scheme!r}; choices: {', '.join(record.scheme_id for record in registry)}"
        )
    if caller == "chewbbaca" and registered.scheme_type != "cgMLST":
        raise ValueError("chewBBACA requires a registered cgMLST scheme")
    scheme = resolve_registered_typing_scheme(
        registered, checksum_cache=checksums, force_rehash=args.force_rehash
    )
    mismatch = dataset.scheme_id is not None and dataset.scheme_id != scheme.scheme_id
    if mismatch:
        _diagnostic(
            f"warning: manifest declares scheme {dataset.scheme_id!r}; using {scheme.scheme_id!r}"
        )

    stage = {
        "dataset": dataset.dataset_id,
        "scheme": scheme.scheme_id,
        "caller": caller,
        "status": "failed",
    }
    run_id = uuid4().hex
    run_bundles = {}
    try:
        result, findings, versions, cache_status = _obtain_calls(
            args, dataset, scheme, cache_root
        )
        status = _run_status(result)
        for sample in result.sample_statuses:
            if sample.state != "success":
                _diagnostic(f"{sample.state}: {sample.sample_id!r}: {sample.message}")
        scheme_metadata = dict(registered.inventory_record)
        is_mist = caller == "mist"
        run_bundles[run_id] = create_functional_evaluation_bundle(
            result,
            dataset=dataset,
            registered_scheme=registered,
            preparation_findings=findings,
            dependency_versions=versions,
            citations=dict.fromkeys(
                filter(
                    None,
                    (
                        *(
                            sample.metadata.source_citation
                            for sample in dataset.samples
                        ),
                        scheme_metadata.get("source_citation"),
                        "Bogaerts et al. (2025), doi:10.1186/s12864-025-12324-z"
                        if is_mist
                        else "Silva et al. (2018), doi:10.1099/mgen.0.000166",
                    ),
                )
            ),
            licensing_information=dict.fromkeys(
                filter(
                    None,
                    (
                        *(sample.metadata.source_license for sample in dataset.samples),
                        scheme_metadata.get("source_license"),
                        "MiST: GPL-3.0-or-later" if is_mist else "chewBBACA: GPL-3.0",
                    ),
                )
            ),
            extra_provenance={
                "dataset_declared_scheme_id": dataset.scheme_id,
                "scheme_manifest_mismatch": mismatch,
                "operation_cache_status": cache_status,
            },
        )
        stage.update(status=status, artifact=f"runs/{run_id}.zip")
    except _ERRORS as error:
        _diagnostic(f"error: {error}")

    try:
        bundle = create_functional_analysis_bundle(
            run_bundles=run_bundles,
            comparisons={},
            validations={},
            stages={
                "runs": {run_id: stage},
                "assessments": {},
                "not_run": ["comparison", "validation"],
            },
        )
        # The nested run has its own resume limits, separate from the writer's outer ZIP limits.
        load_functional_analysis_bundle(bundle)
        _publish(output, bundle)
    except FileExistsError:
        _diagnostic(f"error: output already exists: {output}")
        return 2
    except _ERRORS as error:
        _diagnostic(f"error: could not publish a resumable analysis ZIP: {error}")
        return 1
    _diagnostic(f"{stage['status']}: {output}")
    return {"complete": 0, "partial": 3}.get(stage["status"], 1)


def main(argv: Sequence[str] | None = None) -> int:
    """Run a command and return its scheduler-visible exit status."""
    args = _parser().parse_args(argv)
    try:
        output = args.output.expanduser().absolute()
        if output.exists() or output.is_symlink():
            raise ValueError(f"output already exists: {output}")
        if not output.parent.is_dir():
            raise ValueError(f"output parent directory does not exist: {output.parent}")
        if args.build_report is None:
            return _typing(args, output)
        report = args.build_report(args)
    except _ERRORS as error:
        _diagnostic(f"error: {error}")
        return 2
    try:
        _publish(output, report)
    except FileExistsError:
        _diagnostic(f"error: output already exists: {output}")
        return 2
    except OSError as error:
        _diagnostic(f"error: could not publish report: {error}")
        return 1
    _diagnostic(f"complete: {output}")
    return 0
