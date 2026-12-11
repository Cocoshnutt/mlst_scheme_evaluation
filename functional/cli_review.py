"""Build headless review artifacts from saved runs and external evidence."""

import argparse
import csv
import io
import json
from dataclasses import asdict, replace
from hashlib import sha256
from pathlib import Path

from functional import analysis_bundle, run_comparison, validation
from functional.calls import FunctionalTypingResult


def _positive_integer(value: str) -> int:
    count = int(value)
    if count < 1:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return count


def add_review_commands(commands: argparse._SubParsersAction) -> None:
    """Register comparison and validation parsers with byte-report builders."""
    compare = commands.add_parser("compare", help="compare two saved typing runs")
    compare.set_defaults(build_report=_build_comparison_report)
    for side in ("left", "right"):
        compare.add_argument(f"--{side}", type=Path, required=True, metavar="ZIP")
        compare.add_argument(f"--{side}-run", metavar="ID")
    compare.add_argument(
        "--mode", choices=("callers", "schemes", "repeat", "depth"), required=True
    )
    compare.add_argument(
        "--pairing-tsv", type=Path, help="required for depth comparisons"
    )
    compare.add_argument(
        "--locus-mapping-tsv", type=Path, help="optional for scheme comparisons"
    )

    validate = commands.add_parser(
        "validate", help="validate saved calls or compare Newick trees"
    )
    validate.set_defaults(build_report=_build_validation_report)
    validate.add_argument(
        "--bundle",
        type=Path,
        metavar="ZIP",
        help="required except for tree-only validation",
    )
    validate.add_argument("--run-id", metavar="ID")
    validate.add_argument("--groups-tsv", type=Path)
    validate.add_argument(
        "--maximum-distance-percentage", type=float, help="required with --groups-tsv"
    )
    validate.add_argument("--scheme-tree", type=Path)
    validate.add_argument("--reference-tree", type=Path)

    compare.add_argument(
        "--output", type=Path, required=True, help="new comparison ZIP path"
    )
    validate.add_argument(
        "--output", type=Path, required=True, help="new validation JSON path"
    )
    for command in (compare, validate):
        command.add_argument(
            "--minimum-shared-loci",
            type=_positive_integer,
            default=1,
            help="minimum comparable loci per sample pair (default: %(default)s)",
        )


def _load_run(
    path: Path, run_id: str | None, *, selector: str
) -> tuple[str, FunctionalTypingResult, str]:
    limit = analysis_bundle._MAX_ZIP_BYTES
    with path.open("rb") as source:
        payload = source.read(limit + 1)
    if len(payload) > limit:
        raise ValueError(f"{path}: bundle exceeds the ZIP size limit of {limit} bytes")
    runs = analysis_bundle.load_functional_analysis_runs(payload)
    if not runs:
        raise ValueError(f"{path}: bundle contains no typing runs")
    if run_id is None:
        if len(runs) != 1:
            raise ValueError(
                f"{path}: bundle contains multiple typing runs; specify {selector}"
            )
        run_id = next(iter(runs))
    if run_id not in runs:
        raise ValueError(f"{path}: unknown run ID {run_id!r} for {selector}")
    return run_id, runs[run_id], sha256(payload).hexdigest()


def _build_comparison_report(args: argparse.Namespace) -> bytes:
    left_id, left, left_digest = _load_run(
        args.left, args.left_run, selector="--left-run"
    )
    right_id, right, right_digest = _load_run(
        args.right, args.right_run, selector="--right-run"
    )
    report = run_comparison.compare_saved_runs(
        left,
        right,
        mode=args.mode,
        minimum_shared_loci=args.minimum_shared_loci,
        pairing_tsv=args.pairing_tsv.read_bytes().decode("utf-8")
        if args.pairing_tsv
        else None,
        locus_mapping_tsv=(
            args.locus_mapping_tsv.read_bytes().decode("utf-8")
            if args.locus_mapping_tsv
            else None
        ),
    )
    provenance = {
        **report.provenance,
        "left_run_id": left_id,
        "right_run_id": right_id,
        "input_sha256": {"left": left_digest, "right": right_digest},
    }
    return run_comparison.create_saved_comparison_bundle(
        replace(report, provenance=provenance)
    )


def _read_groups(payload: bytes, run: FunctionalTypingResult) -> dict[str, str]:
    reader = csv.reader(
        io.StringIO(payload.decode("utf-8-sig"), newline=""),
        dialect="excel-tab",
        strict=True,
    )
    groups: dict[str, str] = {}
    try:
        if next(reader, None) != ["sample_id", "group_id"]:
            raise ValueError("Group TSV must have columns sample_id and group_id")
        for row in reader:
            if (
                len(row) != 2
                or not (sample_id := row[0].strip())
                or sample_id in groups
            ):
                raise ValueError("Expected one group row per sample ID")
            group = row[1].strip()
            groups[sample_id] = "" if group.casefold() == "unknown" else group
    except csv.Error as error:
        raise ValueError(f"Invalid group TSV: {error}") from error
    unknown_ids = groups.keys() - {status.sample_id for status in run.sample_statuses}
    if unknown_ids:
        raise ValueError(
            f"Group TSV has {len(unknown_ids)} sample IDs not present in the typing run"
        )
    return groups


def _build_validation_report(args: argparse.Namespace) -> bytes:
    if (args.scheme_tree is None) != (args.reference_tree is None):
        raise ValueError(
            "Tree congruence requires both --scheme-tree and --reference-tree"
        )
    if args.bundle is None and (args.run_id is not None or args.groups_tsv is not None):
        raise ValueError("--run-id and --groups-tsv require --bundle")
    if args.bundle is None and args.scheme_tree is None:
        raise ValueError("Supply --bundle or both Newick files")
    if (args.groups_tsv is None) != (args.maximum_distance_percentage is None):
        raise ValueError(
            "--groups-tsv and --maximum-distance-percentage must be supplied together"
        )

    digests: dict[str, str] = {}
    result: dict[str, object] = {"validation_version": 1, "input_sha256": digests}
    distances: tuple[validation.AllelicDistance, ...] = ()
    if args.bundle is not None:
        run_id, run, digests["bundle"] = _load_run(
            args.bundle, args.run_id, selector="--run-id"
        )
        minimum = args.minimum_shared_loci
        distances = validation.calculate_allelic_distances(
            run, minimum_shared_loci=minimum
        )
        result["run"] = {
            "run_id": run_id,
            "dataset_id": run.dataset_id,
            "dataset_content_sha256": run.dataset_content_sha256,
            "scheme_id": run.scheme_id,
            "scheme_content_sha256": run.scheme_content_sha256,
            "caller": run.tool_id,
            "caller_version": run.tool_version,
            "minimum_shared_loci": minimum,
        }
        bins = [0] * 10
        unavailable = 0
        for row in distances:
            if row.distance_percentage is None:
                unavailable += 1
            else:
                bins[min(int(row.distance_percentage // 10), 9)] += 1
        result["distance_distribution"] = [
            {
                "Distance range (%)": f"{i * 10}–<{(i + 1) * 10}"
                if i < 9
                else "90–100",
                "Sample pairs": count,
            }
            for i, count in enumerate(bins)
        ]
        result["unavailable_distance_count"] = unavailable
        if args.groups_tsv is not None:
            payload = args.groups_tsv.read_bytes()
            digests["groups"] = sha256(payload).hexdigest()
            threshold = args.maximum_distance_percentage
            result["known_group_maximum_distance_percentage"] = threshold
            concordance = validation.evaluate_epidemiological_concordance(
                distances,
                _read_groups(payload, run),
                maximum_distance_percentage=threshold,
            )
            result["known_group_concordance"] = asdict(concordance)
    if args.scheme_tree is not None:
        scheme_tree = args.scheme_tree.read_bytes()
        reference_tree = args.reference_tree.read_bytes()
        digests["scheme_tree"] = sha256(scheme_tree).hexdigest()
        digests["reference_tree"] = sha256(reference_tree).hexdigest()
        tree_comparison = validation.compare_reference_trees(
            scheme_tree.decode("utf-8-sig"), reference_tree.decode("utf-8-sig")
        )
        result["tree_congruence"] = asdict(tree_comparison)
    result["distances"] = [asdict(row) for row in distances]
    return json.dumps(result, indent=2, allow_nan=False).encode("utf-8")
