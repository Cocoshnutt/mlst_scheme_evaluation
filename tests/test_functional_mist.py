"""Offline MiST adapter tests and an opt-in synthetic CLI smoke test."""

from __future__ import annotations

import gzip
import hashlib
import io
import json
import os
import random
import re
import tarfile
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from unittest.mock import Mock, patch

from functional import mist
from functional.cache import calculate_file_sha256
from functional.dataset import (
    AssemblySampleMetadata,
    ResolvedAssemblyDataset,
    ResolvedAssemblySample,
    create_dataset_content_fingerprint,
)
from functional.schemes import (
    RegisteredTypingScheme,
    ResolvedTypingScheme,
    resolve_registered_typing_scheme,
)

ASSEMBLY = b">contig;metadata original header\nAACCGGTTAACCGGTT\n"
REFERENCE = "AACCGGTT"
NOVEL = "AACCGGTA"


def _scheme(
    root: Path, references: dict[str, tuple[tuple[str, str], ...]], *,
    scheme_type: str = "cgMLST",
) -> ResolvedTypingScheme:
    archive_path = root / "source scheme;$(not-a-command).tar.gz"
    with tarfile.open(archive_path, "w:gz") as archive:
        for name, alleles in references.items():
            data = "".join(
                f">{identifier}\n{sequence}\n" for identifier, sequence in alleles
            ).encode()
            if name.endswith(".gz"):
                data = gzip.compress(data)
            item = tarfile.TarInfo(f"wrapper;unsafe/{name}")
            item.size = len(data)
            archive.addfile(item, io.BytesIO(data))
    return resolve_registered_typing_scheme(
        RegisteredTypingScheme("scheme", "Synthetic", archive_path, (), (), scheme_type),
    )


def _dataset(
    root: Path, *, assembly: bytes = ASSEMBLY, compressed: bool = True
) -> ResolvedAssemblyDataset:
    path = root / (
        "sample with space;$(not-a-command).fasta" + (".gz" if compressed else "")
    )
    path.write_bytes(gzip.compress(assembly) if compressed else assembly)
    sample = ResolvedAssemblySample(
        "sample;$(not-a-command)",
        path,
        calculate_file_sha256(path),
        AssemblySampleMetadata(),
    )
    return ResolvedAssemblyDataset(
        "dataset", create_dataset_content_fingerprint((sample,)), (sample,)
    )


def _hit(allele: str, *, start: int = 1, sequence: str | None = None) -> dict:
    return {
        "allele": allele,
        "alignment": {
            "seq_id": "contig;metadata",
            "start": start,
            "end": start + 7,
            "strand": "-",
        },
        "length": 8,
        "sequence": sequence,
        "closest_alleles": ["locus2_1"] if sequence is not None else None,
    }


def _row(tag: str | None, value: str = "-", *hits: dict) -> dict:
    return {
        "allele_str": value,
        "allele_results": list(hits),
        "tags": [tag] if tag else [],
    }


def _native_output() -> dict:
    label = "*" + hashlib.sha1(NOVEL.lower().encode()).hexdigest()[:4]
    return {
        "alleles": dict(
            zip(
                (f"locus{i}" for i in range(1, 8)),
                (
                    _row("EXACT", "1", _hit("1")),
                    _row("NOVEL", label, _hit(label, sequence=NOVEL.lower())),
                    _row("MULTI", "1", _hit("1"), _hit("1", start=9)),
                    _row("ABSENT"),
                    _row("EDGE"),
                    _row("INDEL"),
                    _row(None),
                ),
                strict=True,
            )
        ),
        "profiles": None,
        "metadata": {
            "tool_version": "1.5.0",
            "timestamp": "2026-01-01T00:00:00",
            "db": "n/a",
            "input": {"path": "assembly.fasta", "sample_id": "assembly"},
        },
    }


class MistAdapterTests(unittest.TestCase):
    def setUp(self) -> None:
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.cache = self.root / "cache path;$(not-a-command)"
        self.references = {
            f"gene {number};$(not-a-command).fasta.gz": (
                ("ref;$(not-a-command)", REFERENCE.lower()),
            )
            for number in range(1, 8)
        }
        self.references["short/ignored.fasta"] = (("short", REFERENCE),)
        self.scheme = _scheme(self.root, self.references)
        self.dataset = _dataset(self.root)
        self.native = _native_output()
        self.dependency_version = "2.28-r1209"
        self.nucmer_help = "--threads=NUM"
        self.drop_allele_hash = False
        self.changes: list[str] = []
        mock = patch.object(mist, "_run", side_effect=self._fake_cli)
        self.addCleanup(mock.stop)
        self.command = mock.start()
        probe = self.root / "show-coords"
        probe.write_bytes(b"mock executable")
        mock = patch.object(mist.shutil, "which", return_value=str(probe))
        self.addCleanup(mock.stop)
        mock.start()

    def _fake_cli(
        self, cwd: Path, executable: str, *args: str, **kwargs: object
    ) -> str:
        self.assertRegex(str(cwd.resolve()), r"^(?:/[a-zA-Z0-9._-]+)+$")
        self.assertEqual(cwd.stat().st_mode & 0o777, 0o700)
        if executable == "nucmer" and args == ("--help",):
            return self.nucmer_help
        if executable != "mist" or args[0] == "--version":
            return {
                "mist": "MiST 1.5.0",
                "minimap2": self.dependency_version,
                "nucmer": "NUCmer version 4.0.1",
                "cd-hit": "CD-HIT version 4.8.1",
                "cd-hit-est": "CD-HIT version 4.8.1",
                "show-coords": "USAGE: show-coords",
            }[Path(executable).name]
        self.changes.append(args[0])
        self.assertTrue(all(re.fullmatch(r"[a-zA-Z0-9/._-]+", arg) for arg in args))
        if args[0] == "index":
            self.assertEqual(
                args[1:7], ("-l", "loci-list.txt", "-o", "index", "-c", "95")
            )
            paths = (cwd / "loci-list.txt").read_text().splitlines()
            self.assertEqual(paths, [f"reference/locus{i}.fasta" for i in range(1, 8)])
            index = cwd / "index"
            for path in paths:
                alias = Path(path).stem
                source = (cwd / path).read_text()
                self.assertEqual(source, f">{alias}_1\n{REFERENCE}\n")
                locus = index / alias
                locus.mkdir(parents=True)
                (locus / f"{alias}.fasta").write_text(source)
                (locus / f"{alias}-clustered.fasta").write_text(source)
                (locus / f"{alias}-clustered.fasta.clstr").write_text(">Cluster 0\n")
                (locus / "mist_db.json").write_text(
                    json.dumps(
                        {
                            "name": alias,
                            "cutoff": 95,
                            "fasta_full": f"{alias}.fasta",
                            "fasta_clustered": f"{alias}-clustered.fasta",
                            "alleles": {"1": {"length": 8, "idx": 0}},
                            "hashes": {} if self.drop_allele_hash else {"digest": "1"},
                        }
                    )
                )
            aliases = [Path(path).stem for path in paths]
            (index / "loci.txt").write_text("\n".join(aliases) + "\n")
            (index / "loci_repr.json").write_text(
                json.dumps({"nb_repr_by_locus": dict.fromkeys(aliases, 1)})
            )
            (index / "loci_repr.fasta").write_text(f">locus1_1\n{REFERENCE}\n")
            (index / "loci_repr.fasta.mni").write_bytes(b"minimap2-index")
        else:
            self.assertEqual(
                args[1:7],
                ("-f", "assembly.fasta", "-d", "../index", "--sample-id", "assembly"),
            )
            self.assertEqual(args[-4:], ("-m", "all", "--min-id-novel", "99"))
            self.assertEqual((cwd / "assembly.fasta").read_bytes(), ASSEMBLY)
            self.assertTrue((cwd / "../index/loci_repr.fasta.mni").is_file())
            (cwd / "mist.json").write_text(json.dumps(self.native))
        return ""

    def _run(self, **kwargs: object):
        return mist.run_mist_dataset(
            self.dataset, self.scheme, cache_root_directory_path=self.cache, **kwargs
        )

    def test_reports_index_and_assembly_progress(self) -> None:
        progress = Mock()
        for expected in ("success (miss)", "success (hit)", "tool_failure (not_cached)"):
            with self.subTest(expected=expected):
                if expected.startswith("tool_failure"):
                    self.native["alleles"] = {}
                progress.reset_mock()
                self._run(
                    on_progress=progress, force_recompute=expected.startswith("tool_failure")
                )
                events = [event.args for event in progress.call_args_list]
                self.assertEqual([(n, total) for n, total, _ in events], [(0, 1)] * 3 + [(1, 1)])
                self.assertIn("index ready", events[1][2])
                self.assertIn(repr(self.dataset.samples[0].sample_id), events[-1][2])
                self.assertTrue(events[-1][2].endswith(expected))

    def test_normalizes_every_native_state_and_preserves_evidence(self) -> None:
        result = self._run(worker_count=1)
        self.assertEqual(self.changes, ["index", "call"])
        self.assertEqual(
            result.source_locus_ids,
            tuple(f"gene {i};$(not-a-command)" for i in range(1, 8)),
        )
        self.assertEqual(
            [call.state for call in result.calls],
            [
                "exact",
                "novel",
                "multicopy",
                "absent",
                "partial",
                "partial",
                "missing",
            ],
        )
        self.assertEqual(
            [call.raw_classification for call in result.calls],
            [
                "EXACT",
                "NOVEL",
                "MULTI",
                "ABSENT",
                "EDGE",
                "INDEL",
                None,
            ],
        )
        exact, novel, multi = result.calls[:3]
        self.assertEqual(exact.allele_id, "ref;$(not-a-command)")
        self.assertEqual(exact.raw_value, "1")
        self.assertEqual(
            exact.allele_sequence_sha256, hashlib.sha256(REFERENCE.encode()).hexdigest()
        )
        novel_hash = hashlib.sha256(NOVEL.encode()).hexdigest()
        self.assertEqual(novel.allele_id, f"sha256:{novel_hash}")
        self.assertEqual(novel.allele_sequence_sha256, novel_hash)
        self.assertTrue(novel.raw_value.startswith("*"))
        self.assertEqual(
            json.loads(novel.coordinate_evidence)[0]["alignment"]["strand"], "-"
        )
        self.assertIsNone(multi.allele_id)
        self.assertEqual(len(json.loads(multi.coordinate_evidence)), 2)
        parameters = json.loads(result.operational_parameters_json)
        self.assertEqual(parameters["index_cache_status"], "miss")
        self.assertEqual(parameters["dependency_versions"]["cd-hit-est"], "4.8.1")
        self.assertIn("sha256:", parameters["dependency_versions"]["show-coords"])

    def test_content_cache_reuses_calls_after_sample_rename_and_rebuilds_invalid_index(
        self,
    ) -> None:
        original = self._run(worker_count=1)
        sample = replace(
            self.dataset.samples[0],
            sample_id="renamed",
            metadata=AssemblySampleMetadata(notes="edited"),
        )
        self.dataset = ResolvedAssemblyDataset(
            "renamed-dataset", create_dataset_content_fingerprint((sample,)), (sample,)
        )
        reused = self._run(worker_count=2)
        self.assertEqual(self.changes, ["index", "call"])
        self.assertEqual(reused.calls[0].sample_id, "renamed")
        self.assertEqual(reused.calls[0].dataset_id, "renamed-dataset")
        self.assertEqual(reused.sample_statuses[0].cache_status, "hit")
        self.assertEqual(
            json.loads(reused.operational_parameters_json)["index_cache_status"], "hit"
        )
        self.assertEqual(
            original.prepared_scheme_identity, reused.prepared_scheme_identity
        )
        (index_path,) = (self.cache / "mist-indexes").glob("*.zip")
        index_path.write_bytes(b"partial cache write")
        rebuilt = self._run()
        self.assertEqual(self.changes, ["index", "call", "index"])
        self.assertEqual(
            json.loads(rebuilt.operational_parameters_json)["index_cache_status"],
            "invalid_recompute",
        )
        forced = self._run(force_recompute=True)
        self.assertEqual(self.changes[-2:], ["index", "call"])
        self.assertEqual(forced.sample_statuses[0].cache_status, "forced_recompute")
        self.assertEqual(
            json.loads(forced.operational_parameters_json)["index_cache_status"],
            "forced_recompute",
        )
        self.dependency_version = "2.30-r1287"
        different_deps = self._run()
        self.assertEqual(self.changes[-2:], ["index", "call"])
        self.assertNotEqual(
            forced.prepared_scheme_identity, different_deps.prepared_scheme_identity
        )

    def test_requires_mummer_threads_support_and_complete_index(self) -> None:
        self.nucmer_help = "USAGE: nucmer"
        with self.assertRaisesRegex(RuntimeError, "MUMmer 4"):
            self._run()
        self.assertEqual(self.changes, [])
        self.nucmer_help = "--threads=NUM"
        self.drop_allele_hash = True
        with self.assertRaisesRegex(ValueError, "did not index every allele"):
            self._run()
        self.assertEqual(self.changes, ["index"])
        self.assertFalse(list((self.cache / "mist-indexes").glob("*.zip")))

    def test_does_not_restore_an_untrusted_index(self) -> None:
        self._run()
        (index_path,) = (self.cache / "mist-indexes").glob("*.zip")
        index_path.chmod(0o666)
        result = self._run()
        self.assertEqual(self.changes, ["index", "call", "index"])
        self.assertEqual(
            json.loads(result.operational_parameters_json)["index_cache_status"],
            "invalid_recompute",
        )
        self.assertEqual(index_path.stat().st_mode & 0o777, 0o600)

    def test_preserves_projected_coordinates_and_native_novel_evidence(self) -> None:
        self.native["alleles"]["locus1"]["allele_results"][0]["alignment"]["end"] = 10
        result = self._run()
        self.assertEqual(result.calls[0].state, "exact")
        exact = json.loads(result.calls[0].coordinate_evidence)[0]
        self.assertEqual((exact["length"], exact["alignment"]["end"]), (8, 10))
        novel = json.loads(result.calls[1].coordinate_evidence)[0]
        self.assertEqual(novel["closest_alleles"], ["locus2_1"])
        self.assertEqual(novel["sequence"], NOVEL.lower())

    def test_rejects_bad_native_matrices_and_retries_without_caching(self) -> None:
        for case in (
            "missing",
            "extra",
            "tag",
            "allele",
            "malformed",
            "metadata",
            "novel",
            "coordinates",
            "duplicate_hit",
        ):
            with self.subTest(case=case):
                self.native = _native_output()
                rows = self.native["alleles"]
                match case:
                    case "missing":
                        rows.pop("locus1")
                    case "extra":
                        rows["unknown"] = _row("ABSENT")
                    case "tag":
                        rows["locus1"]["tags"] = ["UNKNOWN"]
                    case "allele":
                        rows["locus1"] = _row("EXACT", "999", _hit("999"))
                    case "malformed":
                        rows["locus1"]["allele_results"] = [None]
                    case "metadata":
                        self.native["metadata"]["input"]["sample_id"] = "foreign"
                    case "novel":
                        rows["locus2"]["allele_results"][0]["sequence"] = None
                    case "coordinates":
                        rows["locus1"]["allele_results"][0]["alignment"]["end"] = 0
                    case "duplicate_hit":
                        rows["locus3"] = _row("MULTI", "1", _hit("1"), _hit("1"))
                result = self._run()
                self.assertEqual(
                    {call.state for call in result.calls}, {"tool_failure"}
                )
                self.assertEqual(result.sample_statuses[0].cache_status, "not_cached")
                self.assertIn("MiST output", result.sample_statuses[0].message)
                self.assertFalse(list((self.cache / "results").rglob("*.json")))
        self.native = _native_output()
        self.assertEqual(self._run().sample_statuses[0].cache_status, "miss")
        self.assertEqual(self.changes.count("call"), 10)

    def test_stages_plain_fasta_and_rejects_changed_assembly(self) -> None:
        self.dataset = _dataset(self.root, compressed=False)
        self.assertEqual(self._run().sample_statuses[0].state, "success")
        self.dataset.samples[0].assembly_path.write_bytes(b"changed")
        forced = self._run(force_recompute=True)
        self.assertEqual(self.changes, ["index", "call", "index"])
        self.assertIn(
            "changed since dataset resolution", forced.sample_statuses[0].message
        )

    def test_rejects_duplicate_contig_ids_before_calling(self) -> None:
        self.dataset = _dataset(
            self.root,
            assembly=ASSEMBLY + b">contig;metadata different description\nACGT\n",
        )
        result = self._run()
        self.assertEqual(self.changes, ["index"])
        self.assertEqual(result.sample_statuses[0].cache_status, "not_cached")
        self.assertIn("duplicate contig ID", result.sample_statuses[0].message)

    def test_rejects_unsupported_version_and_unsafe_resolved_scratch(self) -> None:
        self.command.side_effect = None
        self.command.return_value = "MiST 1.5.1"
        with self.assertRaisesRegex(RuntimeError, r"mist_typing==1\.5\.0"):
            self._run()
        self.command.reset_mock()
        actual_resolve = Path.resolve
        unsafe = self.root / "unsafe parent;" / "otherwise-safe"

        def resolve(path: Path, **kwargs: object) -> Path:
            return unsafe if path == Path("/tmp") else actual_resolve(path, **kwargs)

        with (
            patch.object(Path, "resolve", resolve),
            self.assertRaisesRegex(RuntimeError, "shell-safe"),
        ):
            self._run()
        self.command.assert_not_called()


@unittest.skipUnless(
    os.environ.get("RUN_MIST_SMOKE") == "1",
    "set RUN_MIST_SMOKE=1 to run MiST 1.5.0 CLI",
)
class MistCLISmokeTest(unittest.TestCase):
    def test_synthetic_mlst_exact_call_and_relocated_index(self) -> None:
        rng = random.Random(901)
        allele = "".join(rng.choices("ACGT", k=600))
        alternate = allele[:243] + ("C" if allele[243] == "A" else "A") + allele[244:]
        flanks = tuple("".join(rng.choices("ACGT", k=200)) for _ in range(2))
        with tempfile.TemporaryDirectory(prefix="mist input ; ") as directory:
            root = Path(directory)
            scheme = _scheme(
                root,
                {
                    "test locus.fasta.gz": (
                        ("allele_100", allele),
                        ("allele_200", alternate),
                    )
                },
                scheme_type="MLST",
            )
            for header, sequence, index_status, expected in (
                ("contig1", allele, "miss", "allele_100"),
                ("contig2", alternate, "hit", "allele_200"),
            ):
                dataset = _dataset(
                    root,
                    assembly=f">{header}\n{flanks[0]}{sequence}{flanks[1]}\n".encode(),
                )
                result = mist.run_mist_dataset(
                    dataset,
                    scheme,
                    cache_root_directory_path=root / "cache space",
                    worker_count=1,
                )
                self.assertEqual(
                    result.sample_statuses[0].state,
                    "success",
                    result.sample_statuses[0].message,
                )
                self.assertEqual(
                    json.loads(result.operational_parameters_json)[
                        "index_cache_status"
                    ],
                    index_status,
                )
                (call,) = result.calls
                self.assertEqual((call.state, call.allele_id), ("exact", expected))
                self.assertEqual(
                    call.allele_sequence_sha256,
                    hashlib.sha256(sequence.encode()).hexdigest(),
                )
