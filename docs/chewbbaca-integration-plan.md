# Historical chewBBACA functional-typing integration plan

This records the original upstream chewBBACA integration, not the current
notebook workflow or plans for other callers. See the [functional workflow](functional-workflow.md)
for current usage and the [roadmap](../CHECKLIST.md) for what remains open.
The SSI DK fork is not part of this implementation.

Status of the original integration: library integration, caching, Marimo orchestration,
open export, dependency locking, and network-independent tests are implemented.
Cold/warm Yersinia typing, forced recomputation, native import comparison, and
bundle checksum validation have been exercised manually. Alternate-scheme and
cache-clear isolation are covered by temporary-directory integration tests;
their interactive notebook release checks were not repeated after the local
functional cache was intentionally removed.

## Goal and accepted scope

Integrate chewBBACA as the first selectable functional typing tool. The
functional notebook will be able to run chewBBACA or import an existing
chewBBACA result directory, normalize both routes into one typed call model,
calculate the first genome-dependent scheme metrics, and export an open result
bundle.

The first implementation will:

- support every `scheme_type = "cgMLST"` archive registered in
  `metadata/scheme_sources.toml` and automatically include future registered
  cgMLST archives;
- prepare external schemes through `PrepExternalSchema` without modifying the
  source archives;
- execute `AlleleCall` and import pre-existing `AlleleCall` outputs;
- calculate per-locus prevalence, per-genome completeness and missing-call
  patterns, and per-locus multicopy frequency;
- preserve all tool classifications and explicit non-result states;
- reuse the existing independent functional cache; and
- produce a versioned JSON/TSV ZIP result artifact.

MLST schemes, arbitrary unregistered scheme paths, cross-tool concordance,
reproducibility comparisons, phylogenetic congruence, and epidemiological
validation were outside this original increment. The current workflow adds
MiST allele calling and comparison/validation methods separately.

## Dependencies and environment

Pin `chewBBACA==3.5.4` as a required Python dependency in `pyproject.toml`.
This release declares Python 3.14 support and uses Pyrodigal for gene
prediction. BLAST+ remains the existing system/Conda dependency. Update
`uv.lock`, then regenerate `environment.yml` through
`scripts/sync_conda_environment.py`; do not edit the generated Conda file
directly.

Capture the exact chewBBACA, Pyrodigal, and BLAST versions for every prepared
schema and typing operation. Record chewBBACA's GPL-3.0 license and citation as
third-party provenance; do not describe it as EUPL-1.2 software. Follow the
official contracts for
[installation](https://chewbbaca.readthedocs.io/en/latest/user/getting_started/installation.html),
[PrepExternalSchema](https://chewbbaca.readthedocs.io/en/latest/user/modules/PrepExternalSchema.html),
and
[AlleleCall](https://chewbbaca.readthedocs.io/en/latest/user/modules/AlleleCall.html).

## Library architecture and public contracts

Keep reusable execution, parsing, metrics, and export logic outside Marimo.
The intended module split is:

- `functional/schemes.py`: load registered cgMLST records, resolve their
  archives, and expose typed scheme choices;
- `functional/calls.py`: own tool-independent normalized calls and functional
  summary calculations;
- `functional/chewbbaca.py`: own schema preparation, command execution,
  native-output parsing, and chewBBACA-specific cache serialization; and
- `functional/export.py`: create the portable functional result bundle without
  invoking typing or schema preparation.

Expose immutable, validated types equivalent to the following contracts:

### Registered functional scheme

- stable `scheme_id`;
- scheme type and organism label;
- resolved archive path;
- archive content SHA-256; and
- source-inventory metadata and outstanding provenance fields.

### Normalized allele call

- dataset, sample, scheme, and locus identifiers;
- assembly and scheme content SHA-256 values;
- normalized state;
- raw chewBBACA value and classification;
- allele identifier when available;
- allele-sequence SHA-256 when resolvable;
- optional contig or coordinate evidence; and
- tool, method, version, and parameter provenance.

The normalized state vocabulary is:

- `exact`: an exact known allele call;
- `novel`: an inferred allele call;
- `missing`: a tool-reported generic missing call that cannot be classified
  more specifically;
- `absent`: evidence that the locus was not found;
- `partial`: a truncated or size-invalid locus match;
- `multicopy`: multiple or paralogous matches prevent one unambiguous call;
- `tool_failure`: the tool failed for the sample or locus;
- `excluded`: the locus or sample was deliberately excluded by a recorded
  preparation or execution rule; and
- `unevaluated`: no attempt or sufficient evidence exists.

Never convert these states to a shared zero or null internally. Optional
fields use `None`, while the state always explains why no allele identifier is
available.

### Typing result and summaries

The normalized typing result contains the complete tuple of calls, source and
prepared scheme identities, dataset identity, tool provenance, preparation
findings, per-sample execution/cache statuses, and warnings. Separate immutable
summary types describe:

- per-locus call-state counts and prevalence;
- per-genome call-state counts and completeness;
- per-locus multicopy frequency; and
- dataset-wide source, callable, excluded, evaluated, and failed totals.

All result payloads require versioned serializers and strict deserializers.
Unknown enum values, missing identifiers, duplicate sample/locus records, or
inconsistent totals invalidate a cache entry or imported result.

## Scheme discovery and preparation

Read `metadata/scheme_sources.toml` through a reusable typed loader rather than
duplicating TOML parsing in the notebook. The chewBBACA scheme selector lists
only registered cgMLST records. The dataset manifest's `scheme_id` is the
default when it names an eligible scheme. Users may deliberately select a
different registered cgMLST scheme, but the mismatch is displayed and exported
as a provenance warning.

Extract selected archives below `.cache/functional/source-schemes/` using the
existing safe atomic archive-extraction utility with an explicit functional
cache root. Do not use or modify `.cache/schemes/`. Locate and validate exactly
one external allele directory before invoking chewBBACA.

Prepare the scheme under
`.cache/functional/prepared-schemes/chewbbaca/<preparation-key>/`. The key is a
SHA-256 over canonical preparation identity containing:

- source scheme content SHA-256;
- preparation cache/method version;
- chewBBACA, BLAST, and Pyrodigal versions;
- optional Prodigal training-file SHA-256;
- BSR, translation table, minimum length, and size threshold; and
- whether size filtering is enabled.

Default to BSR `0.6`, translation table `11`, minimum length `0`, size
threshold `0.2`, and no size filtering. Accept an optional training-file path;
its absence is valid but produces a reproducibility warning. Never invent or
silently select organism-specific training data.

Run `PrepExternalSchema` in a same-parent temporary directory. Validate the
resulting locus FASTA files, `short/` directory, configuration, reports, and
source-locus mapping before atomically publishing the prepared directory with
a completion manifest. Failed or incomplete preparation directories are not
reusable. Preserve invalid-allele, invalid-gene, and summary reports. A source
locus rejected during preparation becomes `excluded`, not `absent`.

Prepared schemas are functional-cache artifacts, not research outputs. Schema
initialization and any operational precomputed files must be serialized with a
cache-local lock so concurrent notebook sessions cannot corrupt the prepared
schema. Source FASTA content and preparation reports remain immutable.

## Assembly staging and chewBBACA execution

Materialize gzip-compressed assemblies once into a content-addressed staging
area below `.cache/functional/assemblies/`. Validate the decompressed FASTA and
publish it atomically. Plain FASTA inputs may be used directly when safe.
Create a run-local input path named from the validated sample identifier so
chewBBACA output maps deterministically back to the dataset.

Execute one sample at a time with:

- mode 4;
- normal genome input so Pyrodigal gene prediction remains enabled;
- `--no-inferred` so inferred alleles do not change the prepared schema;
- `--output-novel` so novel calls can receive content identities; and
- `--output-missing` so partial and ambiguous evidence remains inspectable.

Do not pass `--force-continue` to suppress schema-parameter conflicts. Use the
prepared schema's stored scientific parameters. The submitted CPU count is
passed through `--cpu`, recorded as operational provenance, and excluded from
scientific cache identity.

Use the established checked-subprocess style: argument arrays without a
shell, captured standard output and error, actionable missing-executable and
non-zero-exit errors, and bounded notebook error display. A failed sample is
reported as `tool_failure`, is never persisted as a successful biological
result, and is retried on the next run. Successful samples from the same run
remain cacheable and reusable.

Executed calls use assembly-scoped `FunctionalOperationIdentity` values with:

- namespace and result-cache version;
- assembly content SHA-256;
- source scheme content SHA-256 and prepared-schema identity;
- chewBBACA, Pyrodigal, and BLAST versions; and
- all scientifically meaningful AlleleCall and gene-prediction parameters.

Changing one assembly recomputes only that sample. Changing the source scheme,
prepared-schema identity, tool versions, training file, or scientific
parameters invalidates affected calls. CPU count and display settings do not.

## Native result import and classification mapping

The importer accepts either a directory containing `results_alleles.tsv` or a
parent containing exactly one unambiguous immediate chewBBACA result
directory. `results_alleles.tsv` is authoritative. When present, cross-check
`results_statistics.tsv`, `loci_summary_stats.tsv`,
`results_contigsInfo.tsv`, paralogy tables, novel-allele FASTA, and
`logging_info.txt`.

Map native values as follows:

| chewBBACA value | Normalized state |
| --- | --- |
| Numeric allele identifier | `exact` |
| `INF-<identifier>` | `novel` |
| `LNF` | `absent` |
| `PLOT3`, `PLOT5`, `LOTSC`, `ASM`, `ALM` | `partial` |
| `NIPH`, `NIPHEM`, `PAMA` | `multicopy` |
| `PLNF` | `unevaluated` |

Preserve the exact native subtype even when several subtypes map to one
normalized state. Hash novel allele sequences rather than treating run-local
`INF` numbers as stable identities. Resolve known exact allele identifiers to
scheme sequence hashes when unambiguous.

Match result rows to exact dataset sample IDs first, then to unique recognized
assembly basename prefixes. Reject duplicate or unknown result samples and
unknown loci. Dataset samples absent from an imported matrix become
`unevaluated`. Source loci absent from result columns become `unevaluated`
unless an accompanying preparation report proves they were `excluded`.
Unknown non-empty chewBBACA classifications are blocking parser errors, not
generic missing calls.

Extract tool versions and parameters from native logs where possible. If an
existing result lacks them, preserve explicit `unknown` provenance and issue a
warning. Fingerprint every native file used for normalization and include that
fingerprint in a dataset-scoped import cache identity, preventing unrelated
or changed result directories from sharing normalized calls.

## Functional measurements

Calculate summaries as pure, inexpensive projections from normalized calls so
display or interpretation changes never rerun chewBBACA.

Define a successful call as `exact` or `novel`.

- **Per-locus prevalence:** successful calls divided by genomes evaluated for
  that locus.
- **Per-genome completeness:** successful calls divided by callable loci
  evaluated for that genome.
- **Per-locus multicopy frequency:** `multicopy` calls divided by genomes
  evaluated for that locus.
- **Missing-call patterns:** report `missing`, `absent`, `partial`,
  `multicopy`, `tool_failure`, `excluded`, and `unevaluated` separately by
  genome and locus.

The evaluated denominator contains successful, `missing`, `absent`, `partial`,
and `multicopy` calls. It excludes `tool_failure`, `excluded`, and
`unevaluated`. Every percentage type and exported table records its numerator,
denominator, excluded-state counts, and unavailable result when the denominator
is zero. Report source-locus, chewBBACA-callable, and preparation-excluded
counts separately so adaptation losses are never hidden.

## Marimo integration

Keep the existing explicitly submitted dataset flow unchanged. After a valid
dataset is published, add these submitted controls:

1. **Typing tool:** initially only chewBBACA, structured so later adapters can
   add options without changing dataset resolution.
2. **cgMLST scheme:** searchable registered-scheme selector, defaulting from
   the manifest when possible.
3. **Call source:** `Run chewBBACA` or `Import existing results`.
4. **Run settings:** optional training-file path, CPU count using the shared
   resource default, and force-recompute checkbox.
5. **Import settings:** result-directory path and force-reparse checkbox.

Configuration edits do nothing until their form is submitted. Implement and
test the real typed importer before adding the run control, satisfying the
notebook invariant. The run/import computation cell depends only on submitted
scientific configuration and its explicit action; preview filters, tables,
and export controls cannot trigger execution.

Display:

- scheme identity and manifest mismatch warnings;
- schema preparation status and excluded-locus summary;
- tool/dependency versions and submitted scientific parameters;
- per-sample execution and cache status;
- cache hits, misses, forced recomputations, invalid-cache recomputations, and
  decompression/preparation reuse;
- bounded normalized-call previews;
- per-genome completeness and missing-state tables; and
- per-locus prevalence and multicopy tables.

Provide clear pending, running, partial, failed, and complete states. Large
call matrices stay in typed library results; notebook tables use bounded
projections. Do not raise Marimo's output-size limit.

The existing **Clear functional cache and example data** action also clears
prepared schemes, decompressed staging files, chewBBACA results, and active
typing summaries. It resets submitted dataset and typing state and still
leaves `.cache/schemes/` untouched. Force recomputation bypasses only the
selected operation without clearing unrelated functional entries.

## Open functional result bundle

Create the bundle lazily from already available results. Rendering the
download control must not prepare a scheme, hash new inputs, import results,
or run chewBBACA.

Use a versioned ZIP containing at minimum:

- `manifest.json` with stage status and member checksums;
- `normalized_calls.tsv`;
- `genome_summary.tsv`;
- `locus_summary.tsv`;
- `excluded_loci.tsv` and preparation findings;
- dataset, scheme, and native-input identities;
- tool versions and scientific/operational parameters;
- per-sample cache and execution provenance; and
- warnings, licensing information, and citations.

Do not include assemblies, prepared schemas, native internal caches, or
absolute local paths. A bundle with failed or unevaluated samples remains a
valid partial artifact, with explicit stage status and retained missing-state
rows.

## Implementation sequence

1. Add and lock the dependency; implement registered cgMLST discovery and
   content identities.
2. Implement the tool-neutral call model, serializers, validation, and metric
   projections.
3. Implement and test native chewBBACA result import before exposing any run
   control.
4. Implement cached atomic schema preparation and decompressed assembly
   staging.
5. Implement per-sample AlleleCall execution and assembly-scoped caching.
6. Integrate submitted notebook controls, cache feedback, previews, and metric
   tables.
7. Implement the lazy functional result bundle.
8. Update README, architecture, functional workflow/cache documentation, and
   roadmap checkboxes only for behavior actually delivered.

## Test and acceptance plan

### Unit and integration tests

- Parse every documented chewBBACA classification and reject malformed,
  duplicate, inconsistent, or unknown values.
- Test exact sample mapping, basename mapping, ambiguity, missing dataset
  samples, unknown samples, missing loci, and excluded loci.
- Test novel-sequence hashing and exact-allele resolution.
- Test all metric numerators and denominators, including zero denominators and
  every unavailable state.
- Mock process execution to verify arguments, safe path handling, version
  capture, non-zero exits, missing outputs, bounded diagnostics, and retries.
- Verify plain and gzip staging, atomic completion, and reuse without repeated
  decompression.
- Verify preparation identity, atomic publication, source immutability,
  invalid-locus reports, corrupt artifacts, and changed parameters or tool
  versions.
- Verify that one changed assembly recomputes only that sample; scheme,
  training-file, tool-version, or scientific-parameter changes invalidate
  calls; CPU changes do not.
- Verify cache hits across sessions, forced recomputation, invalid-cache
  recovery, non-fatal persistence failure, and non-caching of failed tool
  execution.
- Add network-independent functional integration coverage using small
  temporary plain/gzip FASTA inputs, never real scheme archives or downloaded
  example data.
- Add a small real-command smoke test for `PrepExternalSchema` and
  `AlleleCall`, skipped with an explicit reason only when required executables
  are unavailable.
- Test bundle member schemas, deterministic checksums, partial-stage behavior,
  missing-state preservation, and absence of assembly bytes, cache files, and
  absolute paths.
- Extend notebook AST/interface tests to protect explicit submission, run
  gating, result dependencies, and functional/intrinsic cache isolation.

### Final validation

Run the environment export freshness check, focused tests, full unit suite,
Python compilation, Ruff, and `marimo check` for the functional notebook. Run
the intrinsic notebook check as a regression check because shared dependencies
change. Report `marimo check` as passed only when it exits successfully.

Perform one manual release validation with the provisioned Yersinia example
and its default registered cgMLST scheme:

1. cold schema preparation and typing;
2. warm rerun with preparation and per-sample cache hits;
3. force one recomputation;
4. switch to another registered cgMLST scheme and confirm isolation;
5. import the native result directory and compare normalized calls;
6. export and inspect the open bundle; and
7. clear the functional cache and confirm that the dataset and typing summaries
   disappear while intrinsic cache data remains.

Acceptance requires correct state preservation and denominators, deterministic
content identities, no source-schema mutation, reusable results across notebook
sessions, no cache mixing between datasets/schemes/tools/parameters, explicit
partial failure handling, and no reactive typing caused solely by display
changes.
