"""Create portable, open bundles from completed functional typing results.

The exporter is deliberately a pure projection of already available typed
objects.  It never reads assemblies, prepares a scheme, imports native tool
output, or accesses an internal cache.
"""

from __future__ import annotations

import csv
import hashlib
import io
import json
import zipfile
from dataclasses import asdict
from datetime import UTC, datetime
from typing import TYPE_CHECKING

from functional.calls import (
    FunctionalSummaries,
    FunctionalTypingResult,
    GenomeFunctionalSummary,
    LocusFunctionalSummary,
    LocusLineageSummary,
    NormalizedAlleleCall,
    calculate_functional_summaries,
    calculate_lineage_summary,
)
from scheme.bundle_io import dataclass_rows_to_tsv as _dataclass_rows_to_tsv
from scheme.bundle_io import json_bytes as _json_bytes

if TYPE_CHECKING:
    from collections.abc import Iterable, Mapping

    from functional.dataset import ResolvedAssemblyDataset
    from functional.schemes import RegisteredTypingScheme

FUNCTIONAL_EVALUATION_BUNDLE_VERSION = 1

__all__ = [
    "FUNCTIONAL_EVALUATION_BUNDLE_VERSION",
    "create_functional_evaluation_bundle",
    "functional_evaluation_bundle_filename",
]


def _mapping_from_items(items: tuple[tuple[str, object], ...]) -> dict[str, object]:
    return {key: value for key, value in items}


def _stage_status(typing_result: FunctionalTypingResult) -> str:
    sample_states = {status.state for status in typing_result.sample_statuses}
    if sample_states == {"success"}:
        return "complete"
    if "success" in sample_states:
        return "partial"
    if "tool_failure" in sample_states:
        return "failed"
    return "partial"


def _safe_filename_component(value: str) -> str:
    safe_value = "".join(
        character if character.isalnum() or character in "-_" else "-"
        for character in value
    ).strip("-")
    return safe_value or "functional-evaluation"


def functional_evaluation_bundle_filename(
    typing_result: FunctionalTypingResult,
) -> str:
    """Return a stable filename derived only from public result identifiers."""
    dataset_name = _safe_filename_component(typing_result.dataset_id)
    scheme_name = _safe_filename_component(typing_result.scheme_id)
    tool_name = _safe_filename_component(typing_result.tool_id)
    return f"{dataset_name}-{scheme_name}-{tool_name}-functional-evaluation.zip"


def _dataset_provenance(dataset: ResolvedAssemblyDataset) -> dict[str, object]:
    samples = []
    for sample in dataset.samples:
        samples.append(
            {
                "sample_id": sample.sample_id,
                "assembly_sha256": sample.assembly_sha256,
                "metadata": asdict(sample.metadata),
            }
        )
    return {
        "dataset_id": dataset.dataset_id,
        "content_sha256": dataset.content_sha256,
        "title": dataset.title,
        "description": dataset.description,
        "declared_scheme_id": dataset.scheme_id,
        "dataset_version": dataset.dataset_version,
        "provenance_status": dataset.provenance_status,
        "manifest_sha256": dataset.manifest_sha256,
        "samples": samples,
    }


def _scheme_provenance(
    registered_scheme: RegisteredTypingScheme | None,
    typing_result: FunctionalTypingResult,
) -> dict[str, object]:
    if registered_scheme is None:
        return {
            "scheme_id": typing_result.scheme_id,
            "content_sha256": typing_result.scheme_content_sha256,
            "registered_metadata": None,
            "metadata_gaps": ["registered_metadata"],
        }
    return {
        "scheme_id": registered_scheme.scheme_id,
        "organism_label": registered_scheme.organism_label,
        "content_sha256": typing_result.scheme_content_sha256,
        "registered_metadata": _mapping_from_items(
            registered_scheme.inventory_record
        ),
        "metadata_gaps": list(registered_scheme.placeholder_fields),
    }


def create_functional_evaluation_bundle(
    typing_result: FunctionalTypingResult,
    *,
    dataset: ResolvedAssemblyDataset,
    summaries: FunctionalSummaries | None = None,
    registered_scheme: RegisteredTypingScheme | None = None,
    preparation_findings: Iterable[str] = (),
    citations: Iterable[str] = (),
    licensing_information: Iterable[str] = (),
    dependency_versions: Mapping[str, str] | None = None,
    created_at: datetime | None = None,
    extra_provenance: Mapping[str, object] | None = None,
) -> bytes:
    """Serialize normalized calls, summaries, and provenance into one ZIP.

    ``dataset`` is used only for the already resolved identifiers and metadata
    held in memory.  Absolute assembly and manifest paths are intentionally
    omitted.
    """
    if (
        dataset.dataset_id != typing_result.dataset_id
        or dataset.content_sha256 != typing_result.dataset_content_sha256
    ):
        raise ValueError("dataset identity does not match the typing result")
    if (
        registered_scheme is not None
        and registered_scheme.scheme_id != typing_result.scheme_id
    ):
        raise ValueError("registered scheme identity does not match the typing result")
    calculated_summaries = calculate_functional_summaries(typing_result)
    if summaries is not None and summaries != calculated_summaries:
        raise ValueError("functional summaries do not match the typing result")
    resolved_summaries = summaries or calculated_summaries
    lineage_summary = calculate_lineage_summary(typing_result, dataset)
    resolved_dependency_versions = {
        typing_result.tool_id: typing_result.tool_version,
        **dict(dependency_versions or {}),
    }
    if (
        resolved_dependency_versions[typing_result.tool_id] != typing_result.tool_version
        or any(
            not isinstance(tool_name, str)
            or not tool_name.strip()
            or not isinstance(tool_version, str)
            or not tool_version.strip()
            for tool_name, tool_version in resolved_dependency_versions.items()
        )
    ):
        raise ValueError("dependency versions contain incomplete or conflicting data")
    raw_created_timestamp = created_at or datetime.now(UTC)
    if raw_created_timestamp.tzinfo is None:
        raise ValueError("created_at must be timezone-aware")
    created_timestamp = raw_created_timestamp.astimezone(UTC)

    excluded_loci_rows = (
        {
            "locus_id": locus_id,
            "state": "excluded",
            "reason": "excluded during typing-scheme preparation",
        }
        for locus_id in typing_result.excluded_locus_ids
    )
    excluded_output = io.StringIO(newline="")
    excluded_writer = csv.DictWriter(
        excluded_output,
        fieldnames=("locus_id", "state", "reason"),
        dialect="excel-tab",
        lineterminator="\n",
    )
    excluded_writer.writeheader()
    excluded_writer.writerows(excluded_loci_rows)

    artifacts: dict[str, bytes] = {
        "normalized_calls.tsv": _dataclass_rows_to_tsv(
            NormalizedAlleleCall, typing_result.calls
        ),
        "genome_summary.tsv": _dataclass_rows_to_tsv(
            GenomeFunctionalSummary, resolved_summaries.genomes
        ),
        "locus_summary.tsv": _dataclass_rows_to_tsv(
            LocusFunctionalSummary, resolved_summaries.loci
        ),
        "lineage_locus_summary.tsv": _dataclass_rows_to_tsv(
            LocusLineageSummary, lineage_summary.loci
        ),
        "excluded_loci.tsv": excluded_output.getvalue().encode("utf-8"),
        "dataset.json": _json_bytes(_dataset_provenance(dataset)),
        "scheme.json": _json_bytes(
            _scheme_provenance(registered_scheme, typing_result)
        ),
        "run_provenance.json": _json_bytes(
            {
                "tool": {
                    "id": typing_result.tool_id,
                    "version": typing_result.tool_version,
                    "method_identifier": typing_result.method_identifier,
                },
                "tool_versions": resolved_dependency_versions,
                "scientific_parameters": json.loads(
                    typing_result.scientific_parameters_json
                ),
                "operational_parameters": json.loads(
                    typing_result.operational_parameters_json
                ),
                "prepared_scheme_identity": typing_result.prepared_scheme_identity,
                "native_input_sha256": typing_result.native_input_sha256,
                "sample_statuses": [
                    {
                        "sample_id": status.sample_id,
                        "state": status.state,
                        "cache_status": status.cache_status,
                    }
                    for status in typing_result.sample_statuses
                ],
                "preparation_findings": list(preparation_findings),
                "warnings": list(typing_result.warnings),
                "citations": list(citations),
                "licensing_information": list(licensing_information),
                "extra": dict(extra_provenance or {}),
            }
        ),
        "summary.json": _json_bytes(asdict(resolved_summaries.dataset)),
    }
    member_checksums = {
        member_name: hashlib.sha256(member_bytes).hexdigest()
        for member_name, member_bytes in sorted(artifacts.items())
    }
    manifest = {
        "bundle_version": FUNCTIONAL_EVALUATION_BUNDLE_VERSION,
        "created_at": created_timestamp.isoformat().replace("+00:00", "Z"),
        "stage_status": _stage_status(typing_result),
        "dataset_id": typing_result.dataset_id,
        "dataset_content_sha256": typing_result.dataset_content_sha256,
        "scheme_id": typing_result.scheme_id,
        "scheme_content_sha256": typing_result.scheme_content_sha256,
        "members": member_checksums,
    }

    output = io.BytesIO()
    with zipfile.ZipFile(output, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for member_name, member_bytes in (
            ("manifest.json", _json_bytes(manifest)),
            *sorted(artifacts.items()),
        ):
            member = zipfile.ZipInfo(member_name, date_time=(1980, 1, 1, 0, 0, 0))
            member.compress_type = zipfile.ZIP_DEFLATED
            member.external_attr = 0o644 << 16
            archive.writestr(member, member_bytes)
    return output.getvalue()
