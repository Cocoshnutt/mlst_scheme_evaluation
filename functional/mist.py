"""Run the MiST 1.5.0 CLI against registered MLST and cgMLST allele schemes."""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import re
import shutil
import stat
import subprocess
import tarfile
import tempfile
import zipfile
import zlib
from dataclasses import dataclass
from pathlib import Path

from functional.cache import (
    FunctionalOperationIdentity,
    FunctionalResultCache,
    calculate_file_sha256,
    create_scheme_content_fingerprint,
    run_cached_operation,
)
from functional.calls import (
    FunctionalCallState,
    FunctionalTypingResult,
    NormalizedAlleleCall,
    SampleTypingStatus,
)
from functional.dataset import ResolvedAssemblyDataset, ResolvedAssemblySample
from functional.progress import TypingProgressCallback
from functional.schemes import ResolvedTypingScheme
from scheme.cache import cache_archive
from scheme.fasta import (
    find_locus_fasta_paths,
    read_fasta_records,
    remove_fasta_filename_suffix,
)
from scheme.resources import resolve_worker_count
from scheme.sequence import (
    is_eligible_iupac_dna_sequence,
    normalize_nucleotide_sequence,
)

MIST_TOOL_ID = "mist"
MIST_VERSION = "1.5.0"
MIST_METHOD_IDENTIFIER = "mist-allele-call-v1"
_INDEX_METHOD = "mist-source-index-v1"
_CUTOFF = 95
_MIN_NOVEL_IDENTITY = 99
_SAMPLE_ALIAS = "assembly"
_ASSEMBLY_FILENAME = "assembly.fasta"
_SAFE_ABSOLUTE_PATH = re.compile(r"(?:/[a-zA-Z0-9._-]+)+")
_SHA256 = re.compile(r"[0-9a-f]{64}")
_STATE_BY_TAG: dict[str, FunctionalCallState] = {
    "EXACT": "exact",
    "NOVEL": "novel",
    "MULTI": "multicopy",
    "ABSENT": "absent",
    "EDGE": "partial",
    "INDEL": "partial",
    "": "missing",
}

__all__ = ["run_mist_dataset"]


@dataclass(frozen=True)
class _Allele:
    source_id: str
    sha256: str
    length: int


@dataclass(frozen=True)
class _Locus:
    source_id: str
    alleles: dict[str, _Allele]


def _json(value: object) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def _object(pairs: list[tuple[str, object]]) -> dict[str, object]:
    value = dict(pairs)
    if len(value) != len(pairs):
        raise ValueError("Duplicate object key in MiST JSON")
    return value


def _safe_scratch_root() -> Path:
    # MiST resolves index paths to absolute paths before joining them into Bash commands.
    root = Path("/tmp").resolve(strict=True)
    if not _SAFE_ABSOLUTE_PATH.fullmatch(str(root)):
        raise RuntimeError("MiST needs a shell-safe resolved /tmp path")
    for directory in (root, *root.parents):
        info = directory.stat()
        if info.st_uid not in (0, os.geteuid()) or (
            info.st_mode & 0o022 and not info.st_mode & stat.S_ISVTX
        ):
            raise RuntimeError("MiST needs trusted scratch parent directories")
    return root


def _run(
    cwd: Path, executable: str, *args: str, allowed_codes: tuple[int, ...] = (0,)
) -> str:
    with tempfile.TemporaryFile(dir=cwd) as log:
        try:
            result = subprocess.run(
                [executable, *args],
                cwd=cwd,
                stdin=subprocess.DEVNULL,
                stdout=log,
                stderr=subprocess.STDOUT,
                check=False,
            )
        except OSError as error:
            raise RuntimeError(
                f"Cannot start {executable} for MiST: {error}"
            ) from error
        if result.returncode not in allowed_codes:
            log.seek(max(0, os.fstat(log.fileno()).st_size - 2000))
            detail = log.read(2000).decode(errors="replace").strip()
            raise RuntimeError(
                f"{executable} {args[0]} exited {result.returncode}: {detail}"
            )
        log.seek(0)
        return log.read(4096).decode(errors="replace").strip()


def _dependency_versions(workspace: Path) -> dict[str, str]:
    version = _run(workspace, "mist", "--version")
    if version != f"MiST {MIST_VERSION}":
        raise RuntimeError(
            f"MiST requires mist_typing=={MIST_VERSION}; reported {version[:160]!r}"
        )
    versions = {MIST_TOOL_ID: MIST_VERSION}
    for name in ("minimap2", "nucmer"):
        lines = _run(workspace, name, "--version").splitlines()
        if not lines:
            raise RuntimeError(f"{name} reported no version")
        versions[name] = " ".join(lines)[:256]
    if "--threads" not in _run(workspace, "nucmer", "--help", allowed_codes=(0, 1)):
        raise RuntimeError("MiST needs nucmer with --threads support (MUMmer 4)")
    for name in ("cd-hit", "cd-hit-est"):
        text = _run(workspace, name, "-h", allowed_codes=(0, 1))
        match = re.search(r"\bversion\s+([^\s,()]+)", text, re.IGNORECASE)
        if match is None:
            raise RuntimeError(f"Could not determine {name} version from its help")
        versions[name] = match[1]
    show_coords = shutil.which("show-coords")
    if show_coords is None:
        raise RuntimeError("Cannot find show-coords for MiST (install MUMmer 4)")
    show_coords_path = Path(show_coords).resolve(strict=True)
    _run(workspace, str(show_coords_path), "-h")
    # show-coords has no standalone version flag; include the executable digest.
    versions["show-coords"] = (
        f"{versions['nucmer']}; sha256:{calculate_file_sha256(show_coords_path)}"
    )
    return versions


def _stage_source(workspace: Path, scheme: ResolvedTypingScheme) -> dict[str, _Locus]:
    archive_path = workspace / "source.tar"
    shutil.copyfile(scheme.archive_path, archive_path)
    if (
        create_scheme_content_fingerprint(archive_path).content_sha256
        != scheme.content_sha256
    ):
        raise ValueError("MiST source archive changed since scheme resolution")
    try:
        extracted = cache_archive(archive_path, workspace / "extracted")
    except tarfile.TarError as error:
        raise ValueError(
            f"Cannot extract MiST source archive: {str(error)[:500]}"
        ) from error
    paths = [
        path
        for path in find_locus_fasta_paths(extracted)
        if "short" not in path.relative_to(extracted).parts[:-1]
    ]
    if not paths:
        raise ValueError("MiST source archive contains no locus FASTAs")
    # Omit archive wrapper directories from source identifiers.
    source_root = Path(os.path.commonpath([path.parent for path in paths]))
    source_ids: set[str] = set()
    staged = workspace / "reference"
    staged.mkdir()
    loci: dict[str, _Locus] = {}
    with (workspace / "loci-list.txt").open("w", encoding="ascii") as paths_file:
        for number, path in enumerate(paths, 1):
            source_id = remove_fasta_filename_suffix(
                path.relative_to(source_root).as_posix()
            )
            if not source_id.strip() or source_id in source_ids:
                raise ValueError(
                    f"Empty or duplicate MiST source locus ID: {source_id[:160]!r}"
                )
            source_ids.add(source_id)
            alias = f"locus{number}"
            staged_path = staged / f"{alias}.fasta"
            alleles: dict[str, _Allele] = {}
            source_allele_ids: set[str] = set()
            with staged_path.open("w", encoding="ascii") as output:
                for allele_number, record in enumerate(read_fasta_records(path), 1):
                    sequence = normalize_nucleotide_sequence(record.sequence)
                    if not is_eligible_iupac_dna_sequence(sequence):
                        raise ValueError(
                            f"MiST source locus {source_id[:160]!r} has an invalid DNA allele"
                        )
                    if not record.identifier or record.identifier in source_allele_ids:
                        raise ValueError(
                            f"MiST source locus {source_id[:160]!r} has a duplicate or empty allele ID"
                        )
                    source_allele_ids.add(record.identifier)
                    allele_alias = str(allele_number)
                    alleles[allele_alias] = _Allele(
                        record.identifier,
                        hashlib.sha256(sequence.encode("ascii")).hexdigest(),
                        len(sequence),
                    )
                    output.write(f">{alias}_{allele_alias}\n{sequence}\n")
            if not alleles:
                raise ValueError(
                    f"MiST source locus {source_id[:160]!r} has no alleles"
                )
            loci[alias] = _Locus(source_id, alleles)
            paths_file.write(f"reference/{alias}.fasta\n")
    return loci


def _index_files(loci: dict[str, _Locus]) -> set[str]:
    return {"loci.txt", "loci_repr.fasta", "loci_repr.fasta.mni", "loci_repr.json"} | {
        f"{alias}/{name}"
        for alias in loci
        for name in (
            f"{alias}.fasta",
            f"{alias}-clustered.fasta",
            f"{alias}-clustered.fasta.clstr",
            "mist_db.json",
        )
    }


def _validate_index(index: Path, loci: dict[str, _Locus]) -> None:
    # Never allow optional profile/pickle or DB metadata in a source-only index.
    for name in ("profile_index", "profiles.tsv", "db_info.json"):
        if (index / name).exists() or (index / name).is_symlink():
            raise ValueError(f"Unexpected MiST index artifact: {name}")
    for name in sorted(_index_files(loci)):
        path = index / name
        if path.resolve() != path or not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f"Missing or invalid MiST index artifact: {name}")
    if (index / "loci.txt").read_text(encoding="ascii").splitlines() != list(loci):
        raise ValueError("MiST index locus aliases do not match the source loci")
    counts = json.loads(
        (index / "loci_repr.json").read_bytes(), object_pairs_hook=_object
    )["nb_repr_by_locus"]
    if (
        not isinstance(counts, dict)
        or counts.keys() != loci.keys()
        or any(type(count) is not int or count < 1 for count in counts.values())
    ):
        raise ValueError(
            "MiST index representative counts do not match the source loci"
        )
    for alias, locus in loci.items():
        db = json.loads(
            (index / alias / "mist_db.json").read_bytes(), object_pairs_hook=_object
        )
        if (
            db["name"] != alias
            or db["fasta_full"] != f"{alias}.fasta"
            or db["fasta_clustered"] != f"{alias}-clustered.fasta"
            or db["cutoff"] != _CUTOFF
            or db["alleles"].keys() != locus.alleles.keys()
            or any(
                db["alleles"][key]["length"] != allele.length
                for key, allele in locus.alleles.items()
            )
        ):
            raise ValueError(f"MiST index allele aliases do not match {alias}")
        if set(db["hashes"].values()) != locus.alleles.keys():
            raise ValueError(
                f"MiST did not index every allele of {locus.source_id[:160]!r}; "
                "check for duplicate sequences or alleles dropped during clustering"
            )


def _check_index_cache_parent(parent: Path) -> None:
    # Native binary indexes are trusted only if other local users cannot replace them.
    for directory in (*reversed(parent.parents), parent):
        try:
            info = directory.lstat()
        except FileNotFoundError:
            break
        if (
            not stat.S_ISDIR(info.st_mode)
            or info.st_uid not in (0, os.geteuid())
            or (
                info.st_mode & 0o022
                and not (directory != parent and info.st_mode & stat.S_ISVTX)
            )
        ):
            raise PermissionError(f"Untrusted MiST index cache directory: {directory}")


def _restore_index(cache_path: Path, index: Path, key: str) -> dict[str, _Locus]:
    _check_index_cache_parent(cache_path.parent)
    info = cache_path.lstat()
    if (
        not stat.S_ISREG(info.st_mode)
        or info.st_uid != os.geteuid()
        or info.st_mode & 0o022
    ):
        raise PermissionError("Untrusted MiST index cache file")
    with zipfile.ZipFile(cache_path) as bundle:
        manifest = json.loads(bundle.read("manifest.json"), object_pairs_hook=_object)
        if manifest["key"] != key:
            raise ValueError("MiST index cache identity mismatch")
        loci: dict[str, _Locus] = {}
        source_ids: set[str] = set()
        # The manifest is ordered; only generated aliases ever become paths.
        for number, (source_id, rows) in enumerate(manifest["loci"], 1):
            if (
                not isinstance(source_id, str)
                or not source_id.strip()
                or source_id in source_ids
            ):
                raise ValueError("Invalid source locus mapping in MiST index cache")
            source_ids.add(source_id)
            alleles: dict[str, _Allele] = {}
            allele_ids: set[str] = set()
            for allele_number, (allele_id, digest, length) in enumerate(rows, 1):
                if (
                    not isinstance(allele_id, str)
                    or not allele_id
                    or allele_id in allele_ids
                    or not _SHA256.fullmatch(digest)
                    or type(length) is not int
                    or length < 1
                ):
                    raise ValueError(
                        "Invalid source allele mapping in MiST index cache"
                    )
                allele_ids.add(allele_id)
                alleles[str(allele_number)] = _Allele(allele_id, digest, length)
            if not alleles:
                raise ValueError("Empty MiST index cache locus")
            loci[f"locus{number}"] = _Locus(source_id, alleles)
        names = bundle.namelist()
        expected = _index_files(loci)
        if (
            not loci
            or len(names) != len(expected) + 1
            or set(names) != expected | {"manifest.json"}
        ):
            raise ValueError("Unexpected MiST index cache contents")
        for name in sorted(expected):
            output = index / name
            output.parent.mkdir(parents=True, exist_ok=True)
            # Read through ZipFile for CRC validation; never extract supplied paths or links.
            with bundle.open(name) as source, output.open("wb") as destination:
                shutil.copyfileobj(source, destination)
    _validate_index(index, loci)
    return loci


def _store_index(
    cache_path: Path, index: Path, key: str, loci: dict[str, _Locus]
) -> None:
    _check_index_cache_parent(cache_path.parent)
    cache_path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    _check_index_cache_parent(cache_path.parent)
    with tempfile.NamedTemporaryFile(dir=cache_path.parent, delete=False) as temporary:
        temporary_path = Path(temporary.name)
    try:
        with zipfile.ZipFile(
            temporary_path, "w", compression=zipfile.ZIP_DEFLATED
        ) as bundle:
            bundle.writestr(
                "manifest.json",
                _json(
                    {
                        "key": key,
                        "loci": [
                            (
                                locus.source_id,
                                [
                                    (a.source_id, a.sha256, a.length)
                                    for a in locus.alleles.values()
                                ],
                            )
                            for locus in loci.values()
                        ],
                    }
                ),
            )
            for name in sorted(_index_files(loci)):
                bundle.write(index / name, name)
        temporary_path.replace(cache_path)
    finally:
        temporary_path.unlink(missing_ok=True)


def _prepare_index(
    workspace: Path,
    cache_path: Path,
    key: str,
    scheme: ResolvedTypingScheme,
    workers: int,
    force: bool,
) -> tuple[dict[str, _Locus], str, tuple[str, ...]]:
    index = workspace / "index"
    status = "forced_recompute" if force else "miss"
    if not force:
        try:
            return _restore_index(cache_path, index, key), "hit", ()
        except FileNotFoundError:
            if index.exists():
                shutil.rmtree(index)
        except (
            OSError,
            ValueError,
            KeyError,
            TypeError,
            AttributeError,
            RuntimeError,
            zipfile.BadZipFile,
            zlib.error,
        ):
            status = "invalid_recompute"
            if index.exists():
                shutil.rmtree(index)
    loci = _stage_source(workspace, scheme)
    _run(
        workspace,
        "mist",
        "index",
        "-l",
        "loci-list.txt",
        "-o",
        "index",
        "-c",
        str(_CUTOFF),
        "-t",
        str(workers),
    )
    try:
        _validate_index(index, loci)
    except (OSError, KeyError, TypeError, ValueError, AttributeError) as error:
        raise ValueError(
            f"MiST produced an invalid index: {str(error)[:500]}"
        ) from error
    warnings: tuple[str, ...] = ()
    try:
        _store_index(cache_path, index, key, loci)
    except OSError as error:
        warnings = (f"MiST index cache persistence failed: {str(error)[:500]}",)
    return loci, status, warnings


@dataclass(frozen=True)
class _Call:
    state: FunctionalCallState
    raw_value: str | None
    raw_classification: str | None
    allele_id: str | None = None
    allele_hash: str | None = None
    evidence: str | None = None


def _parse_calls(payload: object, loci: dict[str, _Locus]) -> tuple[_Call, ...]:
    if not isinstance(payload, dict) or payload.get("profiles", False) is not None:
        raise ValueError("MiST output must be an unprofiled native JSON object")
    metadata = payload.get("metadata")
    if (
        not isinstance(metadata, dict)
        or metadata.get("tool_version") != MIST_VERSION
        or metadata.get("input")
        != {"path": _ASSEMBLY_FILENAME, "sample_id": _SAMPLE_ALIAS}
    ):
        raise ValueError(
            "MiST output metadata does not match the staged assembly and tool"
        )
    rows = payload.get("alleles")
    if not isinstance(rows, dict) or rows.keys() != loci.keys():
        raise ValueError(
            "MiST output must contain exactly one row for every indexed locus"
        )
    calls: list[_Call] = []
    for alias, locus in loci.items():
        try:
            calls.append(_parse_locus(rows[alias], alias, locus))
        except (KeyError, TypeError, ValueError) as error:
            raise ValueError(
                f"Invalid MiST output for locus {locus.source_id[:160]!r}: {error}"
            ) from error
    return tuple(calls)


def _parse_locus(row: object, alias: str, locus: _Locus) -> _Call:
    if not isinstance(row, dict):
        raise TypeError("expected a locus object")
    value, hits, tags = row["allele_str"], row["allele_results"], row["tags"]
    if (
        not isinstance(value, str)
        or not isinstance(hits, list)
        or not isinstance(tags, list)
        or len(tags) > 1
        or any(not isinstance(tag, str) or not tag for tag in tags)
    ):
        raise ValueError("invalid allele value, hits or tags")
    tag = tags[0] if tags else ""
    if tag not in _STATE_BY_TAG:
        raise ValueError("unknown native tag")
    state = _STATE_BY_TAG[tag]
    if tag not in {"EXACT", "NOVEL", "MULTI"}:
        if value != "-" or hits:
            raise ValueError("a no-call must have '-' and no hits")
        return _Call(state, value, tag or None)
    if (tag == "MULTI" and len(hits) < 2) or (tag != "MULTI" and len(hits) != 1):
        raise ValueError("hit count does not match the native tag")
    intervals: set[tuple[str, int, int]] = set()
    for hit in hits:
        if not isinstance(hit, dict) or not isinstance(hit.get("allele"), str):
            raise TypeError("invalid hit allele")
        alignment = hit.get("alignment")
        if (
            not isinstance(alignment, dict)
            or not isinstance(alignment.get("seq_id"), str)
            or not alignment["seq_id"]
            or alignment.get("strand") not in ("+", "-")
            or type(alignment.get("start")) is not int
            or type(alignment.get("end")) is not int
            or alignment["end"] < alignment["start"]
            or type(hit.get("length")) is not int
            or hit["length"] < 1
        ):
            raise ValueError("invalid hit coordinates or length")
        interval = (alignment["seq_id"], alignment["start"], alignment["end"])
        if interval in intervals:
            raise ValueError("duplicate hit interval")
        intervals.add(interval)
    evidence = _json(hits)
    if tag == "NOVEL":
        hit = hits[0]
        sequence, closest = hit["sequence"], hit["closest_alleles"]
        if (
            not isinstance(sequence, str)
            or not isinstance(closest, list)
            or not closest
        ):
            raise ValueError("novel hit lacks sequence or closest-allele evidence")
        sequence = normalize_nucleotide_sequence(sequence)
        if (
            not is_eligible_iupac_dna_sequence(sequence)
            or len(sequence) != hit["length"]
        ):
            raise ValueError("invalid novel sequence or length")
        for closest_id in closest:
            prefix = f"{alias}_"
            if not isinstance(closest_id, str) or not closest_id.startswith(prefix):
                raise ValueError("invalid closest allele alias")
            if locus.alleles[closest_id.removeprefix(prefix)].length != len(sequence):
                raise ValueError("closest allele length does not match novel sequence")
        label = "*" + hashlib.sha1(sequence.lower().encode("ascii")).hexdigest()[:4]
        if value != label or hit["allele"] != value:
            raise ValueError("novel sequence does not match the native label")
        # MiST already orients novel JSON sequences to the index representative.
        digest = hashlib.sha256(sequence.encode("ascii")).hexdigest()
        return _Call(state, value, tag, f"sha256:{digest}", digest, evidence)
    if value != "__".join(dict.fromkeys(hit["allele"] for hit in hits)):
        raise ValueError("exact-hit aliases do not match the native value")
    for hit in hits:
        if (
            locus.alleles[hit["allele"]].length != hit["length"]
            or hit["sequence"] is not None
            or hit["closest_alleles"] is not None
        ):
            raise ValueError("invalid exact-hit evidence")
    if tag == "EXACT":
        allele = locus.alleles[value]
        return _Call(state, value, tag, allele.source_id, allele.sha256, evidence)
    return _Call(state, value, tag, evidence=evidence)


def _execute_sample(
    workspace: Path, sample: ResolvedAssemblySample, workers: int
) -> object:
    with tempfile.TemporaryDirectory(prefix="sample-", dir=workspace) as directory:
        stage = Path(directory)
        assembly = stage / _ASSEMBLY_FILENAME
        compressed = sample.assembly_path.name.lower().endswith(".gz")
        stored = assembly.with_suffix(".fasta.gz") if compressed else assembly
        shutil.copyfile(sample.assembly_path, stored)
        if calculate_file_sha256(stored) != sample.assembly_sha256:
            raise ValueError("MiST assembly changed since dataset resolution")
        if compressed:
            with gzip.open(stored, "rb") as source, assembly.open("wb") as destination:
                shutil.copyfileobj(source, destination)
        seen: set[str] = set()
        with assembly.open(encoding="utf-8") as fasta:
            for line in fasta:
                if line.startswith(">"):
                    header = line[1:].split(maxsplit=1)
                    if not header or header[0] in seen:
                        raise ValueError(
                            "MiST assembly has an empty or duplicate contig ID"
                        )
                    seen.add(header[0])
        if not seen:
            raise ValueError("MiST assembly contains no FASTA records")
        _run(
            stage,
            "mist",
            "call",
            "-f",
            _ASSEMBLY_FILENAME,
            "-d",
            "../index",
            "--sample-id",
            _SAMPLE_ALIAS,
            "-t",
            str(workers),
            "-m",
            "all",
            "--min-id-novel",
            str(_MIN_NOVEL_IDENTITY),
        )
        # The tagged CLI writes its default mist.json even with an explicit -o.
        return json.loads((stage / "mist.json").read_bytes(), object_pairs_hook=_object)


def run_mist_dataset(
    dataset: ResolvedAssemblyDataset,
    resolved_scheme: ResolvedTypingScheme,
    *,
    cache_root_directory_path: str | Path,
    worker_count: int | None = None,
    force_recompute: bool = False,
    on_progress: TypingProgressCallback | None = None,
) -> FunctionalTypingResult:
    """Index the scheme and type each assembly, optionally reporting progress."""
    total = len(dataset.samples)
    if on_progress is not None:
        on_progress(0, total, "MiST: checking dependencies and preparing the index")
    workers = resolve_worker_count(worker_count)
    cache_root = Path(cache_root_directory_path).expanduser().resolve()
    scheme_digest = resolved_scheme.content_sha256
    index_parameters = {"clustering_cutoff": _CUTOFF}
    calls: list[NormalizedAlleleCall] = []
    statuses: list[SampleTypingStatus] = []
    with tempfile.TemporaryDirectory(
        prefix="mlst-mist-", dir=_safe_scratch_root()
    ) as directory:
        workspace = Path(directory)
        versions = _dependency_versions(workspace)
        index_key = hashlib.sha256(
            _json(
                {
                    "method": _INDEX_METHOD,
                    "source_sha256": scheme_digest,
                    "parameters": index_parameters,
                    "dependency_versions": versions,
                }
            ).encode("ascii")
        ).hexdigest()
        loci, index_status, warnings = _prepare_index(
            workspace,
            cache_root / "mist-indexes" / f"{index_key}.zip",
            index_key,
            resolved_scheme,
            workers,
            force_recompute,
        )
        if on_progress is not None:
            on_progress(0, total, f"MiST: index ready ({index_status})")
        scientific_parameters = {
            **index_parameters,
            "index_identity": index_key,
            "min_id_novel": _MIN_NOVEL_IDENTITY,
            "multi": "all",
        }
        result_cache = FunctionalResultCache(cache_root)

        def decode(payload: object) -> tuple[object, tuple[_Call, ...]]:
            return payload, _parse_calls(payload, loci)

        for sample_number, sample in enumerate(dataset.samples, 1):
            if on_progress is not None:
                on_progress(
                    sample_number - 1, total,
                    f"MiST: running or reusing calls for {sample.sample_id!r}",
                )
            identity = FunctionalOperationIdentity.create(
                operation_namespace="mist-allele-call",
                operation_cache_version=1,
                method_identifier=MIST_METHOD_IDENTIFIER,
                input_scope="assembly",
                input_content_sha256=sample.assembly_sha256,
                scheme_content_sha256=scheme_digest,
                tool_versions=versions,
                scientific_parameters=scientific_parameters,
            )

            try:
                cached = run_cached_operation(
                    identity=identity,
                    result_cache=result_cache,
                    force_recompute=force_recompute,
                    calculate_result=lambda sample=sample: decode(
                        _execute_sample(workspace, sample, workers)
                    ),
                    serialize_result=lambda result: result[0],
                    deserialize_result=decode,
                )
            except (OSError, EOFError, RuntimeError, ValueError, zlib.error) as error:
                statuses.append(
                    SampleTypingStatus(
                        sample.sample_id,
                        "tool_failure",
                        "not_cached",
                        str(error)[:2200],
                    )
                )
                sample_calls = (_Call("tool_failure", None, "TOOL_FAILURE"),) * len(
                    loci
                )
            else:
                statuses.append(
                    SampleTypingStatus(
                        sample.sample_id,
                        "success",
                        cached.cache_status,
                        cached.message[:2200],
                    )
                )
                sample_calls = cached.result[1]
            for locus, call in zip(loci.values(), sample_calls, strict=True):
                calls.append(
                    NormalizedAlleleCall(
                        dataset_id=dataset.dataset_id,
                        dataset_content_sha256=dataset.content_sha256,
                        sample_id=sample.sample_id,
                        assembly_sha256=sample.assembly_sha256,
                        scheme_id=resolved_scheme.scheme_id,
                        scheme_content_sha256=scheme_digest,
                        locus_id=locus.source_id,
                        state=call.state,
                        raw_value=call.raw_value,
                        raw_classification=call.raw_classification,
                        allele_id=call.allele_id,
                        allele_sequence_sha256=call.allele_hash,
                        coordinate_evidence=call.evidence,
                        tool_id=MIST_TOOL_ID,
                        tool_version=MIST_VERSION,
                        method_identifier=MIST_METHOD_IDENTIFIER,
                    )
                )
            if on_progress is not None:
                status = statuses[-1]
                on_progress(
                    sample_number, total,
                    f"MiST: {sample.sample_id!r}: {status.state} ({status.cache_status})",
                )
    return FunctionalTypingResult(
        dataset_id=dataset.dataset_id,
        dataset_content_sha256=dataset.content_sha256,
        scheme_id=resolved_scheme.scheme_id,
        scheme_content_sha256=scheme_digest,
        tool_id=MIST_TOOL_ID,
        tool_version=MIST_VERSION,
        method_identifier=MIST_METHOD_IDENTIFIER,
        scientific_parameters_json=_json(scientific_parameters),
        operational_parameters_json=_json(
            {
                "dependency_versions": versions,
                "index_cache_status": index_status,
                "worker_count": workers,
            }
        ),
        calls=tuple(calls),
        sample_statuses=tuple(statuses),
        source_locus_ids=tuple(locus.source_id for locus in loci.values()),
        warnings=warnings,
        prepared_scheme_identity=index_key,
    )
