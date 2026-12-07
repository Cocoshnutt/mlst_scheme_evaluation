"""Round-trip and validation tests for saved functional run bundles."""

import hashlib
import io
import json
import unittest
import zipfile
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

from functional.calls import (
    FunctionalTypingResult,
    NormalizedAlleleCall,
    SampleTypingStatus,
)
from functional.dataset import (
    AssemblySampleMetadata,
    ResolvedAssemblyDataset,
    ResolvedAssemblySample,
)
from functional.export import create_functional_evaluation_bundle
from functional.saved_runs import load_functional_run_bundle


def _fixture() -> tuple[FunctionalTypingResult, ResolvedAssemblyDataset]:
    identity = {
        "dataset_id": "test-set",
        "dataset_content_sha256": "a" * 64,
        "scheme_id": "test-scheme",
        "scheme_content_sha256": "b" * 64,
        "tool_id": "test-caller",
        "tool_version": "1.0",
        "method_identifier": "test-call-v1",
    }
    statuses = (
        SampleTypingStatus("g1", "success", "hit", "reused from cache"),
        SampleTypingStatus("g2", "tool_failure", "miss", "failed locally"),
        SampleTypingStatus("g3", "unevaluated", "not-run", "not evaluated"),
    )
    samples = tuple(
        ResolvedAssemblySample(
            sample_id=status.sample_id,
            assembly_path=Path(f"/not-needed/{status.sample_id}.fa"),
            assembly_sha256=digit * 64,
            metadata=AssemblySampleMetadata(),
        )
        for status, digit in zip(statuses, "cde", strict=True)
    )
    dataset = ResolvedAssemblyDataset(
        dataset_id=identity["dataset_id"],
        content_sha256=identity["dataset_content_sha256"],
        samples=samples,
        scheme_id="advisory-scheme-label",
    )
    loci = ("z-excluded", "b-exact", "a-novel")
    calls = []
    for status, sample in zip(statuses, samples, strict=True):
        for locus_id, success_state in zip(
            loci, ("excluded", "exact", "novel"), strict=True
        ):
            state = success_state if status.state == "success" else status.state
            if locus_id == loci[0]:
                state = "excluded"
            calls.append(
                NormalizedAlleleCall(
                    **identity,
                    sample_id=sample.sample_id,
                    assembly_sha256=sample.assembly_sha256,
                    locus_id=locus_id,
                    state=state,
                    raw_value='\t"quoted"\ntext' if state == "exact" else None,
                    raw_classification="" if state == "exact" else None,
                    allele_id={"exact": "0007", "novel": "unavailable"}.get(state),
                    allele_sequence_sha256="f" * 64 if state == "exact" else None,
                    coordinate_evidence="contig:20-30" if state == "exact" else None,
                )
            )
    return FunctionalTypingResult(
        **identity,
        scientific_parameters_json='{"mode":4,"name":"caf\\u00e9"}',
        operational_parameters_json='{"workers":2}',
        calls=tuple(reversed(calls)),
        sample_statuses=statuses,
        source_locus_ids=loci,
        excluded_locus_ids=(loci[0],),
        warnings=("example warning",),
        native_input_sha256="1" * 64,
        prepared_scheme_identity="2" * 64,
    ), dataset


def _zip_members(members: dict[str, bytes]) -> bytes:
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for name, data in members.items():
            archive.writestr(name, data)
    return buffer.getvalue()


class FunctionalSavedRunsTest(unittest.TestCase):
    """Exercise the loader against current exports and altered ZIP members."""

    def setUp(self) -> None:
        self.result, dataset = _fixture()
        self.bundle = create_functional_evaluation_bundle(self.result, dataset=dataset)
        with zipfile.ZipFile(io.BytesIO(self.bundle)) as archive:
            self.members = {name: archive.read(name) for name in archive.namelist()}

    def _replace_member(self, name: str, data: bytes) -> bytes:
        manifest = json.loads(self.members["manifest.json"])
        manifest["members"][name] = hashlib.sha256(data).hexdigest()
        return _zip_members(
            {**self.members, name: data, "manifest.json": json.dumps(manifest).encode()}
        )

    def test_round_trip_preserves_exported_result(self) -> None:
        expected = replace(
            self.result,
            sample_statuses=tuple(
                replace(status, message="") for status in self.result.sample_statuses
            ),
        )
        self.assertEqual(load_functional_run_bundle(self.bundle), expected)

    def test_rejects_bad_zip_and_duplicate_member(self) -> None:
        with self.assertRaisesRegex(ValueError, "invalid functional run bundle"):
            load_functional_run_bundle(b"not a ZIP")
        buffer = io.BytesIO(self.bundle)
        with zipfile.ZipFile(buffer, "a") as archive, self.assertWarns(UserWarning):
            archive.writestr("dataset.json", self.members["dataset.json"])
        with self.assertRaisesRegex(ValueError, "duplicate ZIP member"):
            load_functional_run_bundle(buffer.getvalue())

    def test_rejects_unsupported_versions(self) -> None:
        for version in (2, True, "1"):
            with self.subTest(version=version):
                manifest = json.loads(self.members["manifest.json"])
                manifest["bundle_version"] = version
                bundle = _zip_members(
                    {**self.members, "manifest.json": json.dumps(manifest).encode()}
                )
                with self.assertRaisesRegex(
                    ValueError, "unsupported functional bundle version"
                ):
                    load_functional_run_bundle(bundle)

    def test_rejects_missing_unlisted_or_corrupt_members(self) -> None:
        manifest = json.loads(self.members["manifest.json"])
        del manifest["members"]["normalized_calls.tsv"]
        missing_required = {
            **self.members,
            "manifest.json": json.dumps(manifest).encode(),
        }
        del missing_required["normalized_calls.tsv"]
        with self.assertRaisesRegex(
            ValueError, "missing required manifest members.*normalized_calls"
        ):
            load_functional_run_bundle(_zip_members(missing_required))
        with self.assertRaisesRegex(ValueError, "do not match manifest"):
            load_functional_run_bundle(
                _zip_members({**self.members, "extra": b"unlisted"})
            )
        with self.assertRaisesRegex(
            ValueError, "SHA-256 digest mismatch for genome_summary.tsv"
        ):
            load_functional_run_bundle(
                _zip_members({**self.members, "genome_summary.tsv": b"changed"})
            )

    def test_rejects_oversized_bundle_before_reading_members(self) -> None:
        with (
            patch("functional.saved_runs._MAX_ZIP_BYTES", 1),
            self.assertRaisesRegex(ValueError, "input size limit"),
        ):
            load_functional_run_bundle(self.bundle)
        with (
            patch("functional.saved_runs._MAX_INFLATED_BYTES", 1),
            self.assertRaisesRegex(ValueError, "uncompressed size limit"),
        ):
            load_functional_run_bundle(self.bundle)

    def test_rejects_incomplete_or_duplicate_call_matrix(self) -> None:
        member = "normalized_calls.tsv"
        # The first two data records have no embedded newlines.
        header, first, second, rest = self.members[member].split(b"\n", 3)
        for rows, reason in (
            ((header, first, rest), "complete sample-by-locus matrix"),
            ((header, first, first, rest), "duplicate normalized call"),
            ((header, first + b"\t", second, rest), "invalid TSV row"),
        ):
            with (
                self.subTest(reason=reason),
                self.assertRaisesRegex(ValueError, reason),
            ):
                load_functional_run_bundle(
                    self._replace_member(member, b"\n".join(rows))
                )

    def test_rejects_inconsistent_provenance_after_rehashing(self) -> None:
        member = "dataset.json"
        dataset = json.loads(self.members[member])
        dataset["samples"][0]["assembly_sha256"] = "0" * 64
        with self.assertRaisesRegex(ValueError, "assembly SHA-256 does not match"):
            load_functional_run_bundle(
                self._replace_member(member, json.dumps(dataset).encode())
            )
        dataset["dataset_id"] = "different-dataset"
        with self.assertRaisesRegex(ValueError, "manifest dataset_id does not match"):
            load_functional_run_bundle(
                self._replace_member(member, json.dumps(dataset).encode())
            )

        member = "run_provenance.json"
        run = json.loads(self.members[member])
        run["sample_statuses"][0]["state"] = "unevaluated"
        with self.assertRaisesRegex(ValueError, "unevaluated sample status requires"):
            load_functional_run_bundle(
                self._replace_member(member, json.dumps(run).encode())
            )
