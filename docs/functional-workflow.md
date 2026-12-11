# Phase 2 functional-performance workflow

## Boundary

Phase 1 measures intrinsic properties of scheme allele FASTA files. Phase 2
measures functional performance against representative genomes and typing-tool
outputs. They use separate Marimo notebooks and independent caches because
their inputs, failure modes, runtimes, and provenance differ. Stable scheme and
locus identifiers provide the join for a later combined report.

`functional.dataset` now resolves and validates all three assembly input modes
into a shared typed representation. `notebooks/functional.py` exposes those
modes through separate explicitly submitted forms, shows validation and
bounded assembly previews, and blocks its downstream dataset value on errors.
Only controls relevant to the selected mode are rendered. After validation it
can run MiST or upstream chewBBACA, import native chewBBACA results, and
summarize normalized calls with explicit denominators. Retained runs can be
compared or validated without retyping or exporting them first. See the
[roadmap](../CHECKLIST.md#possible-additional-integrations) for candidates that
are not currently supported.

## Inputs for a reproducible evaluation

A quick run can use an example or a directory of assemblies without a genome
manifest. For a reproducible research evaluation, retain:

- a completed scheme record in `metadata/scheme_sources.toml`;
- a versioned genome-set TOML manifest conforming to
  `metadata/genome_manifest.schema.json`;
- accessible assembly files whose SHA-256 digests match the manifest;
- a documented selection rationale and relevant lineage representation;
- assembly-quality metadata, with unavailable fields identified explicitly;
- one run manifest per typing tool and configuration;
- normalized allele-call tables with a documented missing/call-state
  vocabulary; and
- an explicit sample pairing TSV for sequencing-depth comparisons. Repeat-run
  comparisons match sample IDs and assembly digests.

The template at `metadata/genome_sets/template.toml` is a place to record the
genome provenance requested during the refactor. It must be copied to a stable
dataset-specific filename and completed with verified values. Unknown optional
information should be written as `unknown` and explained rather than inferred.

## Dataset input contract

The reusable dataset layer and functional notebook support three input modes
without changing the downstream analysis contract:

1. **Example dataset** selects a documented repository example. Yersinia is
   the default and Corynebacterium is the alternative.
2. **Assembly directory** recursively discovers recognized FASTA files below
   a user-supplied directory.
3. **Sample manifest** loads an explicit version-one TOML genome-set manifest.

Absolute paths are used as written. Relative user-entered directory and
manifest paths are resolved from the repository root so notebook startup
location cannot change their meaning. Assembly `local_path` values inside a
TOML manifest remain relative to the manifest file, as implemented by
`functional.manifest`.

Directory discovery accepts `.fa`, `.fas`, `.fna`, `.fasta`, and their
gzip-compressed variants. `.fas` follows the existing shared repository FASTA
contract. The sample identifier is the filename with the complete recognized
suffix removed. Discovery is recursive and deterministic; duplicate sample
identifiers or resolved assembly paths are blocking errors.
Identical content under different identifiers is retained as a warning because
it may represent either accidental duplication or an intentional replicate.
Use manifest mode whenever filenames do not provide suitable identifiers.

All modes normalize into an immutable `ResolvedAssemblyDataset` containing:

- a stable dataset identifier;
- a content fingerprint separate from source paths and display metadata;
- one stable sample identifier per assembly;
- each resolved absolute assembly path and SHA-256; and
- the available typed sample metadata.

`DatasetResolution` retains partial samples and ordered issues for previews,
but exposes an executable dataset only when there are no blocking errors.
Fingerprints hash a canonical sample-identifier-to-assembly-checksum mapping;
filesystem paths, dataset display labels, manifest ordering, and descriptive
metadata do not change scientific input identity. Stored assembly bytes are
hashed directly, while only a bounded FASTA prefix is decompressed to verify
gzip readability. Downstream typing and metric code must consume the resolved
dataset rather than branching on the original input mode. Live widget changes
will not replace the active dataset until the configuration form is submitted.

## Notebook usage

Start the independent application from the repository root:

```console
uv run --locked marimo run notebooks/functional.py
```

Follow **Set up → Run typing → Review results → Download**. Confirm the dataset
in **Set up**, then choose the scheme and how to obtain calls in **Run typing**.
**Review results** explains what was measured and how to interpret it. You can compare
or validate retained runs without calling alleles again, or resume a saved ZIP.
Changing the input mode updates the form but does not resolve or hash data
until confirmation. **Download** builds a single ZIP on request; it includes
complete available results and provenance, not just the notebook previews.

| Mode | Displayed inputs | Confirmation behavior |
| --- | --- | --- |
| Example dataset | One Yersinia/Corynebacterium selector; Yersinia is the default | Reuse a valid cached copy or invoke installed `atb-cli`, write assemblies below `.cache/functional/datasets/`, and verify the committed manifest. |
| Assembly directory | Directory path and optional checksum recalculation | Recursively discover assemblies; use each complete filename stem as its sample ID and the directory name as the dataset ID. |
| Sample manifest | TOML manifest path and optional checksum recalculation | Load sample IDs, relative assembly paths, expected checksums, and available metadata from the manifest. |

Use directory mode for a quick collection whose filenames are already stable
sample identifiers. Use manifest mode when identifiers differ from filenames,
checksums must be declared in advance, or provenance and assembly-quality
metadata should be retained.

After confirmation, check the dataset status and sample preview. Blocking
errors prevent typing; a warning need not prevent it. Expand the technical
details for paths, content identity, checksum-cache counts, and provenance.
The sample preview is limited to 25 assemblies.

The preview is not an exported result table and does not truncate the internal
dataset. A configuration with blocking errors never publishes a downstream
`ResolvedAssemblyDataset`. Changing modes clears the active summary, not the
retained runs. Clearing the functional cache resets both the active submission
and session history; download an archive first if needed. An example is not
provisioned again until explicitly reconfirmed.

## Functional typing and import

After submitting a valid dataset, choose a typing tool and a registered
scheme. MiST is selected by default and supports both MLST and cgMLST allele
calling. Switching to chewBBACA removes MLST schemes from the selector and
keeps the selected scheme if it is cgMLST. Otherwise, the selector falls back
to the manifest's scheme if eligible, or to the first registered cgMLST
scheme. Selecting a scheme other than the manifest's is allowed but displayed
and exported as a mismatch. Typing starts only after the form is submitted.

MiST and chewBBACA runs show a Marimo progress bar and write live progress
lines to stdout (`marimo run`: the launch terminal; `marimo edit` may capture
stdout in the notebook console). Progress reports schema or index preparation
and advances once per processed assembly, including cache hits and recorded
tool failures. It does not show progress within a single tool invocation or
stream the tool's raw output. Native chewBBACA import shows a spinner and
logs its start and completion. Python callers can opt in to stdout progress
by passing `on_progress=print_typing_progress` from `functional.progress`
to either run function.

**Run chewBBACA** accepts an optional Prodigal training file, CPU budget, and
force-recompute setting. The notebook prepares the external schema with the
documented defaults (BSR 0.6, translation table 11, minimum length 0, size
threshold 0.2, size filtering off), then calls each assembly independently in
mode 4 with inferred alleles disabled and novel/missing outputs enabled.
Compressed assemblies are decompressed once into a content-addressed staging
area. CPU count affects scheduling but not scientific cache identity.
Prepared artifacts retain chewBBACA's configuration, gene list, invalid-
allele and invalid-locus reports, and per-locus preparation summary. Missing
or corrupt required files invalidate that preparation cache entry.

**Import existing results** accepts a native result directory and optional
force-reparse setting. The directory must directly contain
`results_alleles.tsv` or have one unambiguous result child. Import does not run
schema preparation or allele calling. Relative training and result paths are
repository-root relative.
When present, native per-sample and per-locus statistics, coordinate evidence,
paralogy tables, missing-call TSV/FASTA evidence, novel-allele FASTA records,
and logging metadata are checked against the authoritative allele matrix.
Contradictory identifiers or counts are blocking import errors.

Both routes produce exact, novel, missing, absent, partial, multicopy,
tool-failure, excluded, and unevaluated states. Exact/novel calls are successful.
The notebook labels `missing` as **Unclassified**, distinct from **Absent**
(an explicit not-found result). Open artifacts retain the canonical states.
Known exact alleles receive a sequence hash only when the normalized locus and
allele identifier resolves unambiguously; conflicting source identifiers are
left without a sequence hash rather than selecting one arbitrarily.
The evaluated denominator also includes missing, absent, partial, and
multicopy; it excludes tool failures, preparation exclusions, and unevaluated
cells. Tables are bounded previews of complete typed results.

chewBBACA is GPL-3.0 software and should be cited as Silva et al. (2018),
`doi:10.1099/mgen.0.000166`. Its license applies to the tool, not to input
assemblies, scheme data, or this repository's exported scientific tables.

### MiST setup

MiST is selected by default; its installation is optional. With devenv, the shell installs MiST 1.5.0 and its native tools:

```console
devenv shell
marimo run notebooks/functional.py
```

Without devenv, install minimap2, CD-HIT (`cd-hit` and `cd-hit-est`), and
MUMmer 4 (`nucmer` and `show-coords`) and put them on `PATH` before launching
Marimo. The optional `mist` extra supplies the Python CLI:

```console
uv run --locked --extra mist marimo run notebooks/functional.py
```

Alternatively, Bioconda can supply the complete MiST toolchain in a separate
`conda create -n mlst-mist -c conda-forge -c bioconda --strict-channel-priority python=3.12 mist_typing=1.5.0`
environment. Add that environment's `bin` directory to `PATH` before starting
Marimo; do not activate it in place of the project's Python environment.
The generated project `environment.yml` does not install optional MiST.

Select **MiST** and submit **Run or reuse MiST**. It indexes the registered source allele files directly, not the
chewBBACA-prepared schema. The CPU budget controls scheduling, not cache
identity. Force recompute rebuilds the index and reruns the assembly calls.
For MLST schemes, evaluation reports per-locus allele calls and their
summaries, not sequence types (STs). Native MiST import is not supported.

MiST's exact and novel calls carry the SHA-256 of their normalized nucleotide
sequence where available. Novel labels are not sequence identities. The
functional bundle retains MiST's native hit evidence, including novel allele
sequences, but never includes the assembly FASTA. Multiple hits report
multicopy; edge or indel tags report partial. Malformed tool output is a tool
failure, not biological absence. MiST rejects duplicate contig IDs and
indexes that omit any source allele. MiST is GPL-3.0-or-later;
cite Bogaerts et al. (2025), `doi:10.1186/s12864-025-12324-z`.

To smoke-test the installed CLI with synthetic inputs, run:

```console
RUN_MIST_SMOKE=1 uv run --locked --extra mist python -m unittest discover -s tests -p test_functional_mist.py
```

### Paired caller agreement

Run or restore MiST and chewBBACA results for the same dataset and registered
cgMLST scheme. In **Review**, choose **MiST vs chewBBACA** and submit the
comparison from retained runs. A paired report requires matching source scheme
content and loci, dataset content, sample IDs, and assembly digests. Native
chewBBACA imports are associated with the submitted assemblies by sample ID;
the native results do not independently verify which assembly bytes were used.

State agreement counts pairs evaluated by both tools. Sequence agreement
counts pairs with two successful calls and two sequence hashes, regardless
of allele label or whether one caller reports exact and the other novel.
The report names missing hashes, exclusions, failed and unevaluated calls
rather than counting them as disagreements. Neither caller is ground truth.
The full analysis ZIP includes both run identities, the state matrix, and
discordant or unavailable pair evidence.

## Documented example datasets

The lightweight examples live under `examples/functional_datasets/`. Each
contains a version-one `genome-set.toml` and the original 23-column
AllTheBacteria TSV used for assembly download. No assembly is committed.

The TOML file is the evaluation input contract. `atb-source.tsv` is retained
only as source provenance and as optional input to `atb download --from`; the
small `manifest.json` produced by the original `atb download` invocation was a
transfer summary and is not another supported manifest format.

The example manifests point to ignored paths below:

```text
.cache/functional/datasets/<example-name>/assemblies/
```

They deliberately retain `provenance_status = "incomplete"`. The original
local collection did not identify a verified per-sample selection rationale,
taxonomy identifier, assembly level, or lineage. Source scientific names,
sylph species calls, and MLST annotations are preserved without silently
reconciling disagreements.

### Optional provisioning with atb-cli

`atb-cli` is an optional external convenience for the examples only. It is not
a project dependency, must not be required for user-provided directories or
manifests, and will not be installed automatically by Marimo. Install it using
the upstream instructions at
<https://allthebacteria.github.io/atb-cli/getting-started/installation/>.

The fixed examples already record exact AWS URLs, so they do not require
`atb fetch` or a local ATB metadata/index database. Provision them from the
repository root with:

```console
atb download \
  --from examples/functional_datasets/yersinia/atb-source.tsv \
  --output-dir .cache/functional/datasets/yersinia/assemblies

atb download \
  --from examples/functional_datasets/corynebacterium/atb-source.tsv \
  --output-dir .cache/functional/datasets/corynebacterium/assemblies
```

`functional.provision` makes example provisioning explicit, captures the CLI
version and status, and verifies downloaded SHA-256 values before reporting
success. It supports dry runs and intentional `--force` re-downloads. The ATB
download summary remains operational provenance, not the evaluation contract.

In the notebook, confirming Yersinia or Corynebacterium first reuses a valid
cached copy. If assemblies are absent, it automatically invokes
`functional.provision`; invalid cached files request a forced repair. Missing
or failed `atb-cli` execution is reported as an actionable dataset-preparation
failure. No external software is installed by the notebook.

The project wrapper is available from the repository root:

```console
uv run --locked python -m functional.provision yersinia
```

The command-line wrapper is an alternative to notebook provisioning.
Directory and custom-manifest users never need `atb-cli`.

### Source rights and attribution

The AWS Registry of Open Data designates AllTheBacteria as MIT-licensed. The
MIT wording is software-oriented, however, and the underlying reads and
sequence records originated with INSDC contributors. EMBL-EBI imposes no
additional restriction but notes that original contributors remain data
owners and downstream users remain responsible for applicable third-party or
access-and-benefit-sharing rights.

Consequently this project downloads but does not redistribute or relicense the
assemblies. Its EUPL-1.2 license does not apply to them. Example provenance
records the ATB release label, sample and assembly accessions, source URL,
retrieval date, the AWS license designation, EMBL-EBI caveat, and the
AllTheBacteria citation `doi:10.1101/2024.03.08.584059`.

## What still needs real validation data

Repeat and depth comparisons are implemented, but real measurements need
independent executions and documented sample pairs. Lineage, tree and known-group
validation need verified cohort metadata and external evidence. Any additional
caller or workflow needs representative native outputs before normalizing its
states or deciding what can be redistributed.

## Cache design

Phase 2 caches live separately under `.cache/functional/`. The implemented
cache foundation identifies each operation by:

- assembly-content SHA-256 for raw per-sample typing, or resolved
  dataset-content SHA-256 plus consumed native evidence for chewBBACA imports,
  with the manifest SHA-256 retained as separate provenance;
- scheme/archive identity;
- analysis cache version;
- typing tool and version where measurements depend on it; and
- scientifically meaningful parameters.

Threshold-independent measurements must be cached separately from screening or
display classifications. Worker counts and presentation settings must not be
cache keys. The identity builder rejects common worker and thread settings from
its scientific parameter map.

`functional.cache.FileChecksumCache` persists strong file digests behind
conservative path, size, modification-time, change-time, device, and inode
evidence. Paths accelerate reuse but never become dataset identity. Dataset
resolution can report per-assembly hit, miss, and forced-recomputation counts.
Scheme archives are identified from stored bytes; extracted schemes use their
scheme-relative FASTA-to-checksum mapping and exclude analysis caches.

`FunctionalResultCache` stores complete identity envelopes atomically below
`results/<operation-namespace>/<cache-key>.json`. `run_cached_operation`
returns explicit hit, miss, forced-recompute, or invalid-cache-recompute status,
does not persist failed calculations, and makes cache-write failure non-fatal.
Exact entries and operation namespaces can be invalidated intentionally. See
[`functional-cache.md`](functional-cache.md) for the full contract.

MiST and chewBBACA create assembly-scoped allele-call results. MiST also
caches reusable indexes. Summaries, comparisons, and validation are computed
on demand rather than stored in this result cache. Dataset submission creates
or reuses the shared file-checksum index. Operation-specific modules own typed
payload schemas.

The notebook's clear action removes `.cache/functional/` only. This includes
the checksum index, prepared schemas, MiST indexes, staging files,
typing/native-import results, and provisioned examples. Custom inputs outside
that root and the independent intrinsic cache are preserved. Clearing also
resets active submissions, run history (including resumed runs), comparisons,
validations, and failed attempts. Download the full analysis first. An example
is not provisioned again until explicitly reconfirmed.

## Missingness and denominators

Phase 2 result types must distinguish at least:

- measured present or called;
- measured absent;
- partial or below the tool's callable criteria;
- multiple hits or calls;
- tool failure;
- input unavailable;
- excluded by an explicit rule; and
- not evaluated.

Percentages must name their numerator, denominator, and excluded states. Locus
prevalence across genomes must not be conflated with scheme completeness within
one genome.

## Troubleshooting dataset preparation

| Symptom | Meaning and action |
| --- | --- |
| `atb-cli` is unavailable | Example mode cannot fetch missing data. Install `atb-cli`, verify `atb version`, and confirm the example again. Custom directory and manifest modes remain available. |
| ATB reports a transfer failure | Check network access and the error displayed by the notebook, then reconfirm. Already valid cached files are retained. |
| Example verification fails | A file is absent, unreadable, or differs from the committed checksum. Reconfirming requests a forced repair for invalid cached files; clearing the functional cache provides a clean retry. |
| No assemblies found | Check the selected directory and supported suffixes: `.fa`, `.fas`, `.fna`, `.fasta`, and their `.gz` forms. Discovery is recursive. |
| Duplicate sample identifier | Two directory files have the same complete filename stem, or a manifest repeats a sample ID. Rename files or use a corrected manifest. |
| Duplicate assembly path | A manifest points more than one sample at the same resolved file. Correct the manifest unless separate physical files are intended. |
| Checksum mismatch | The stored compressed or uncompressed bytes do not match the manifest. Replace the file or update a deliberately versioned manifest after verifying provenance. |
| Relative path resolves unexpectedly | User-entered directory and manifest paths are repository-root relative; assembly paths inside TOML are manifest-relative. The summary displays the resolved source and assembly paths. |
| First submission hashes every assembly | This is an expected cold-cache miss. A later session reports hits while conservative file metadata remains unchanged. Select checksum recalculation only when intentional rehashing is required. |
| Summary disappeared after clearing | This is intentional. The cached inputs and active submission were invalidated together; confirm a dataset again. |

For an example-only command-line diagnosis without downloading, run:

```console
uv run --locked python -m functional.provision yersinia --dry-run
```

The normal unit/integration validation does not require network access or
committed assemblies. A release or human-validation run should additionally
confirm at least one real example through the notebook or provisioning CLI.

## Lineage-stratified call summaries

The notebook joins normalized calls to manifest `lineage` labels by sample ID.
Labels are used as declared, not inferred or independently verified. Blank or
placeholder labels (`unknown`, `unassigned`, `NA`, `N/A`, or `TODO`-prefixed)
are left out of the lineage table but remain in the overall summaries. The
bundled examples have no declared lineages, so the lineage table is unavailable
for those examples. Tests exercise it with synthetic labels.

Each lineage–locus pair reports absent, unclassified (`missing` in normalized
exports), partial, and multicopy counts. The unsuccessful percentage is their
sum divided by evaluated calls (exact, novel, and those four states). Tool
failures, exclusions, and unevaluated calls do not enter the denominator. With a
zero denominator, the percentage is unavailable. This is descriptive and does not
establish lineage effects or cohort representativeness.

## FAIR result artifacts

Use **Download full functional analysis** to save one versioned ZIP. It
contains a checksummed manifest, stage records (including unsuccessful and
not-run stages), and the completed artifacts:

```text
functional-analysis.zip
├── manifest.json
├── stages.json
├── runs/<run-id>.zip
├── comparisons/<comparison-id>.zip
└── validations/<validation-id>.json
```

Each retained typing run uses the existing versioned run format:

```text
functional-evaluation.zip
├── manifest.json
├── dataset.json
├── scheme.json
├── run_provenance.json
├── summary.json
├── normalized_calls.tsv
├── genome_summary.tsv
├── locus_summary.tsv
├── lineage_locus_summary.tsv
└── excluded_loci.tsv
```

The lineage TSV contains every lineage–locus row, or just its header when no
samples have declared labels. The manifest records stage status and member
checksums. Tables retain numerator,
denominator, and unavailable states. Dataset, scheme, native input, tool,
parameter, cache/execution, warning, licensing, and citation provenance is
included. Executed runs record the selected caller and its dependency
versions; chewBBACA imports retain explicit `unknown` dependency versions
when their logs cannot supply them. Assemblies, prepared schemas, native caches, and absolute
paths are excluded. A combined report may consume this artifact without cache
access.

## Compare saved typing runs

Under **Review**, select a comparison and two runs from typing history.
The notebook retains multiple runs across caller, scheme and dataset changes
in the same session. A unique compatible pair is filled in automatically.
No download, upload, assembly access, or rerun is needed. To continue from
an earlier session, use **Resume from a saved analysis**. It accepts both the
full analysis ZIP and an older single-run evaluation ZIP.

| Mode | Inputs and interpretation |
| --- | --- |
| MiST vs chewBBACA | Same scheme snapshot and identical sample-to-assembly content. Match normalized call states on jointly evaluated pairs, and compare allele sequences only when both hashes exist. |
| Same caller, different schemes | Match sample IDs and assembly checksums; report the overlap and compare per-sample completeness and pairwise distances on matched samples. Each scheme keeps its own locus denominator. Without a verified map, do not interpret matching locus names or numeric allele IDs as the same locus or sequence. |
| Repeat runs | Same caller, scheme and dataset. Match the tool version and scientific settings for a controlled repeat. Enable **Force scheme preparation and call recomputation** under advanced typing options for an independent repeat rather than reusing cached calls. A saved run does not by itself prove independent execution. |
| Sequencing depth | Same caller and scheme. Provide one-to-one pairs in a UTF-8 TSV with `left_sample_id`, `right_sample_id`, `left_depth`, and `right_depth` columns. Use distinct positive depths in the same units. The sample IDs must refer to the same biological sample in each row; the corresponding assembly bytes may differ. |

An optional cross-scheme TSV with `left_locus_id` and `right_locus_id` columns
can define a verified one-to-one map for direct comparisons. Record its origin
with the experiment. No automatic mapping is inferred. Test pairings can use
synthetic sample identifiers and depths; they do not measure real depth effects.

For nested or overlapping schemes, report the verified number of shared loci
and each scheme's denominator. Full-scheme completeness and distances are
useful, but not independent evidence: they can reuse many of the same loci.
Use the verified map to compare calls on shared loci, and report a
non-overlapping-locus sensitivity analysis separately if the question is what
the additional loci contribute. Do not remove shared loci from the default
full-scheme summaries.

## Extended validation of saved results

Select a retained typing run under **Extended validation** for the pairwise
allelic-distance distribution. Full row-level results go in the analysis ZIP. A pair's
distance is the fraction of jointly comparable loci with different alleles;
missing, failed, and other unsuccessful calls are not matches. Set a minimum
shared-locus count appropriate to the scheme. Pairs below that minimum are
unavailable, not zero-distance. Distributions are descriptive, not passing
criteria, and distances from different schemes need not have the same meaning.

- **Tree congruence:** Supply a scheme-derived tree and an external reference
  as Newick files using stable sample IDs as tips. Compare unrooted topology
  on shared tips and report tips omitted from either input. No tree is inferred
  by the notebook.
- **Known-group concordance:** Supply a UTF-8 TSV with
  `sample_id` and `group_id` columns and a deliberately chosen maximum allelic
  distance percentage. Use group assignments that support both within-group
  comparisons and between-group negatives. Unassigned samples and unavailable
  distances are not negative evidence. Pairwise concordance is not a
  clustering algorithm or evidence of transmission.

These features can be exercised with synthetic fixtures; real assessment
still needs suitable reference trees, verified group labels, and curated
cohorts. Do not assign arbitrary lineage or group labels to bundled examples.

## Schema Refinery handoff (prepared, not integrated)

Before adding an importer, obtain a compatible native result together with the
exact Schema Refinery workflow/version, scientific parameters, the source
scheme identity, the dataset identity, and checksums for the required call
inputs and native output. Confirm that native result identifiers can be joined
to the original scheme loci, including any renamed or absent identifiers.

The [synthetic report fixture](../tests/fixtures/schema_refinery/synthetic_report.json)
illustrates a proposed normalized handoff: versioned provenance, source
locus identifiers, the original classification string, and a reference to
its supporting evidence. `fixture_only` marks it as intentionally non-native;
its invented class is not a Schema Refinery category. Before implementing
classification display or summaries, verify the upstream classes and their
semantics against a real compatible tool fixture. Do not substitute absence,
multicopy calls, or intrinsic similarity for a Schema Refinery finding.

## Phase 3

Cross-organism validation remains open. Reuse the current result artifacts
with curated cohorts on additional taxa and report any scheme-specific
limitations. See the [roadmap](../CHECKLIST.md) for the remaining work.
