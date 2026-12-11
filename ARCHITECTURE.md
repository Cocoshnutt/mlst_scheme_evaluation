# Architecture

## Scope and design boundary

This repository contains two related but independently executable evaluation
workflows:

- `notebooks/intrinsic.py` evaluates properties measurable directly from an
  MLST or cgMLST allele scheme.
- `notebooks/functional.py` runs the genome-dependent Phase 2 workflow. It
  validates assembly datasets, runs chewBBACA or MiST or imports chewBBACA results,
  displays normalized functional measurements, and exports an open bundle.
  `python -m functional` runs the same library workflow from the command line
  and can assess saved runs without starting Marimo.

The notebooks share small library modules and stable identifiers, but they do
not import or execute one another. Their caches remain independent. A future
combined report should join their versioned result artifacts by scheme and
locus identifiers rather than reaching into either notebook or cache.

## Repository data flow

```text
Intrinsic workflow                             Functional workflow
==================                             ===================

archive/**/*.tar.*                             examples / directory / manifest
        |                                                  |
        v                                                  v
scheme.cache                                      functional.dataset
atomic extraction                                resolution + validation
        |                                                  |
        v                                                  v
.cache/schemes/<fingerprint>/                  ResolvedAssemblyDataset
        |                                                  |
        +--> shared FASTA/sequence rules                    +--> functional.schemes
        |    scheme.fasta                                   |    registered MLST / cgMLST
        |    scheme.sequence                                +--> functional.mist / chewbbaca
        |    scheme.selection                               |    index/prepare/run/import
        |                                                   |
        +--> static intrinsic measurements                  +--> functional.calls
        |    info / stats / allele_info                     |    prevalence
        |                                                   |    completeness
        +--> requested expensive measurements               |    multicopy
        |    alignment / similarity / bsr                   |    lineage summaries
        v                                                   v
scheme.overview                                  typed functional results
scheme.charts                                    normalized calls + summaries
        |                                                   |
        v                                                   v
notebooks/intrinsic.py                           notebooks/functional.py
        |                                                   |
        |                                        retained runs → Review
        |                                        comparisons + validation
        v                                                   v
versioned intrinsic ZIP                         full functional analysis ZIP
JSON + TSV + provenance                         runs + assessments + stage records
        \                                                   /
         +------ future artifact-based combined report ----+
```

`.cache/` accelerates computation but is never a research-output interface.
Both ZIPs are portable result boundaries. They remain independent so Phase 2
does not become coupled to Phase 1 internals.

## Intrinsic workflow

### Input and extraction

The selected repository archive is extracted by `scheme.cache` into
`.cache/schemes/` using an archive fingerprint and an atomic completion marker.
The extracted directory is treated as immutable for the evaluation session.
Input source metadata is matched by repository-relative archive path in
`metadata/scheme_sources.toml`.

### Shared scientific primitives

- `scheme.fasta` owns recognized FASTA suffixes, recursive locus discovery,
  plain/gzip reading, and record boundaries.
- `scheme.sequence` owns normalization, nucleotide composition, CDS validity,
  and translation.
- `scheme.selection` owns deterministic modal-length-proximal representative
  selection.

Scientific analyses consume these modules rather than importing private
helpers from one another.

### Measurements and classification

- `scheme.static_analysis` performs the shared one-pass static FASTA scan.
  `scheme.info`, `scheme.stats`, and `scheme.allele_info` project its typed
  measurements into their established public APIs.
- `scheme.alignment` performs requested per-locus MAFFT nucleotide and protein
  alignments. Its cache is per strategy and per locus, so one request may mix
  reused and newly calculated loci.
- `scheme.similarity` performs requested selected-allele BLASTn/BLASTp
  measurements. Candidate-paralog thresholds classify the cached raw results
  without rerunning BLAST.
- `scheme.bsr` performs requested representative-to-allele BLASTp
  measurements. Its threshold-dependent coverage and high-BSR groups are also
  derived without rerunning BLAST.
- `scheme.blast` owns checked BLAST process and temporary database mechanics;
  each analysis retains its own command arguments, parser, cache, and
  scientific interpretation.

### Notebook dependency model

Static analyses run automatically after scheme selection and populate
**Review the basics**. MAFFT and BLAST cells are gated by individual controls
and one **Run all optional checks** control. `scheme.overview` aggregates
available typed results for the notebook and export. Optional results appear
as their checks finish; rendering cells do not act as execution barriers.

Reactive classification thresholds are separate from expensive raw analyses.
Changing a threshold updates overview and detail presentation while reusing
the same threshold-independent cached measurements.

### Result artifact and operational provenance

`scheme.export` creates the intrinsic ZIP lazily when the download is
requested. `manifest.json` records:

- stage completion;
- the submitted worker budget and selected MAFFT strategy;
- active static, alignment, similarity, and BSR thresholds;
- scheme/archive and scheme-source-inventory identities;
- method identifiers and external-tool versions; and
- whole-analysis BLAST cache reuse or per-locus MAFFT reuse counts.

Worker budget affects scheduling only. It is intentionally present in
operational provenance and absent from scientific cache keys. Tool method,
version, input identity, and scientifically meaningful parameters continue to
control cache compatibility where applicable.

## Functional workflow

### Current implementation

`functional.manifest` loads a versioned genome-set TOML document, calculates
its SHA-256 identity, and returns typed genome and dataset metadata. Validation
separates blocking input errors from non-blocking provenance warnings.
`functional.dataset` recursively discovers assembly directories or resolves
manifest and example records, verifies readable FASTA inputs and manifest
checksums, and returns a common immutable `ResolvedAssemblyDataset`. Its
content fingerprint identifies the canonical sample-to-checksum mapping rather
than filesystem locations or display metadata. `DatasetResolution` keeps
issues and partial records for previews but withholds the downstream dataset
when errors exist.

`functional.provision` is an optional adapter limited to documented examples.
It invokes an already installed `atb-cli`, captures its version and process
status, and requires dataset verification after download. Custom directories
and manifests do not require an ATB workflow. `notebooks/functional.py`
switches between explicitly submitted mode-specific forms. Confirming an
unprovisioned example invokes the adapter automatically; directory and
manifest confirmation never does. The notebook displays bounded sample and
issue previews and withholds its normalized downstream value when validation
fails.

`functional.schemes` exposes registered MLST and cgMLST records and calculates a
strong archive-content identity. MiST calls alleles for both scheme types;
chewBBACA remains limited to cgMLST in this workflow. `functional.chewbbaca` inspects source loci,
prepares immutable content-addressed schemas, stages compressed assemblies,
runs one sample at a time, or imports native result matrices. It maps native
classifications into the validated call model in `functional.calls`.
Successful sample calls are assembly-scoped cache entries; failures are not
cached and are retried. Pure call projections calculate completeness,
prevalence, multicopy frequency, and every excluded-state count without
rerunning the tool. `functional.export` serializes each retained run as an
open ZIP. `functional.analysis_bundle` packages retained runs, assessments, and
stage records into one checksummed ZIP on download. Its resume loader accepts
both the full archive and older single-run files; `functional.saved_runs`
restores normalized calls without extracting files or reading assemblies.
`functional.run_comparison` joins retained runs for caller, scheme, repeat and
explicit depth-pair comparisons and uses `functional.comparison` for caller agreement.
`functional.validation` computes pairwise allelic distances, unrooted tree
congruence, and thresholded known-group concordance independently of typing.

`functional.cache` persists strong assembly and scheme-file digests behind
conservative filesystem signatures, derives content-based scheme identities,
and defines complete functional-operation cache keys. Raw typing keys use
assembly content so unchanged samples survive a dataset edit; native chewBBACA
import keys use dataset content and consumed native evidence. Summaries,
comparisons and validations are computed on demand, not stored as result-cache
entries. Every envelope also includes scheme content, method and
cache versions, all relevant tool versions, and scientific parameters. Atomic
persistence, explicit hit/miss, forced and invalid-cache recomputation states,
and scoped invalidation are used by versioned operation-owned payloads.

`examples/functional_datasets/` now documents lightweight Yersinia and
Corynebacterium assembly-set manifests and their preserved AllTheBacteria
source metadata. Yersinia is the submitted selector's default. Assemblies are
provisioned outside Git below `.cache/functional/datasets/` and resolve through
the same library path as custom inputs.

The manifest supplies the future join to the intrinsic workflow through its
stable `scheme_id`. Versioned assembly accessions, checksums, and genome IDs
will identify functional inputs.

### Calculation boundary

The chewBBACA and MiST adapters produce exact, novel, missing, absent,
partial, multicopy, failed, excluded, and unevaluated calls before metrics
calculate:

1. per-locus recovery/prevalence;
2. per-genome completeness and missing-call patterns;
3. genome-level multicopy evidence;
4. reproducibility comparisons matched by sample ID and assembly digest, or
   depth comparisons using explicit sample pairs; and
5. typing-tool concordance and discordance.

All five are implemented. The notebook keeps completed or partially successful
results in session history, including runs across different schemes and repeated
submissions. Comparisons and validation use that history directly; a saved
archive is optional for resuming across sessions.

Phase 2 uses `.cache/functional/` with assembly- or dataset-content scope,
scheme content, method and cache versions, tool versions, and scientific
parameters. Worker budgets and display settings remain outside cache keys. Its
publishable output is an independent open bundle with manifest, provenance,
typed tables, and checksums.

The functional notebook can remove that entire root, including provisioned
examples, without touching `.cache/schemes/`. Conversely, the intrinsic
notebook's scheme-cache clear action does not touch `.cache/functional/`.
Functional clearing also invalidates the active submitted dataset, typing
history and assessments, preventing a cleared example from being reactively
downloaded again before explicit reconfirmation.

## Shared versus phase-specific code

| Concern | Location | Boundary |
| --- | --- | --- |
| FASTA parsing, CDS rules, representative selection | `scheme/fasta.py`, `sequence.py`, `selection.py` | Shared foundational sequence behavior. |
| Intrinsic measurements and caches | `scheme/info.py`, `stats.py`, `allele_info.py`, `alignment.py`, `similarity.py`, `bsr.py` | Scheme-archive inputs only. |
| Intrinsic aggregation and presentation projections | `scheme/overview.py`, `charts.py`, `export.py` | No external-tool execution. |
| Genome-set input contract | `functional/manifest.py` | Phase 2 manifest loading and validation. |
| Assembly dataset resolution | `functional/dataset.py` | Shared example, directory, and manifest normalization plus content identity. |
| Functional cache identity and persistence | `functional/cache.py` | File-digest reuse, scheme fingerprints, complete operation keys, atomic result envelopes, and scoped invalidation. |
| Example preparation/provisioning | `functional/provision.py` | Cached-example reuse or explicit `atb-cli` invocation plus post-download verification; never required for custom data. |
| Documented functional examples | `examples/functional_datasets/` | Lightweight TOML and source metadata only; no committed assemblies. |
| Functional call model and metrics | `functional/calls.py` | Tool-neutral states, validation, serialization, and pure summaries. |
| chewBBACA adapter | `functional/chewbbaca.py` | Source inspection, preparation, staging, execution, native import, and operation payloads. |
| MiST adapter | `functional/mist.py` | Optional registered scheme indexing and independent assembly calling. |
| Paired caller agreement | `functional/comparison.py` | Identity checks, state and sequence agreement, and a lazy comparison ZIP. |
| Functional result export | `functional/export.py`, `functional/analysis_bundle.py` | Per-run artifacts and one lazy analysis archive; no tool execution or cache reads. |
| Saved bundle input | `functional/analysis_bundle.py`, `functional/saved_runs.py` | In-memory, versioned and checksummed restoration of normalized typing results. |
| Saved-run comparisons | `functional/run_comparison.py` | Assembly-content matching, scheme and depth mappings, repeat checks, and open comparison ZIPs. |
| Extended functional validation | `functional/validation.py` | Allelic distances, external Newick tree comparison, and known-group pair concordance. |
| User interfaces | `notebooks/intrinsic.py`, `notebooks/functional.py`, `functional/cli.py`, `functional/cli_review.py` | Interactive and headless orchestration, not scientific parsing. |

## Cache and artifact rules

1. Cache raw, threshold-independent measurements when classification settings
   can change.
2. Include scientifically meaningful method and input identities in cache
   compatibility; exclude worker counts and presentation settings.
3. Keep writes atomic and tolerate persistence failure when readable inputs can
   still be analyzed.
4. Treat failed external-tool work as retryable, not as a reusable biological
   result.
5. Export typed open results and explicit missing states; never publish cache
   JSON as the result contract.
6. Join phases through stable identifiers and versioned artifacts, not shared
   mutable state.

## Related documentation

- User setup, implemented analyses, and roadmap: `README.md`
- Intrinsic output bundle and FAIR publication checklist:
  `docs/fair-outputs.md`
- Phase 2 inputs, chewBBACA calls, missingness, caches, and artifacts:
  `docs/functional-workflow.md`
- Functional content identity, persistence, and invalidation:
  `docs/functional-cache.md`
- Adding a typed analysis: `docs/adding-an-analysis.md`
- Shared static-cache decision and benchmark: `docs/static-analysis-cache.md`
