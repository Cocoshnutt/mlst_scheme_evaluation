# Functional cache contract

## Boundary

Functional evaluation has an independent cache root at `.cache/functional/`.
Nothing under this directory is a publishable result or an interface between
the intrinsic and functional notebooks. Functional result bundles are
versioned, open artifacts outside this internal acceleration layer.

The MiST and chewBBACA adapters use the same shared identity,
persistence, and invalidation rules. Each operation owns its typed result
schema, serialization, and validation, as intrinsic analysis modules do.

## Layout

```text
.cache/functional/
├── assemblies/                       # content-addressed decompressed FASTA
├── datasets/                         # provisioned example assemblies
├── file-checksums.json               # path-local digest accelerator
├── mist-indexes/<key>.zip            # reusable MiST index artifacts
├── native-results/chewbbaca/         # successful per-sample native output
├── prepared-schemes/chewbbaca/       # immutable prepared schema artifacts
├── source-schemes/                   # safely extracted source archives
└── results/
    └── <operation-namespace>/
        └── <64-character-cache-key>.json
```

Writes use `scheme.cache_io.write_json_atomically`: a temporary file is written
beside the destination and atomically replaces it. An unavailable cache must
not prevent analysis of readable inputs.

## Content identities

### Assemblies and datasets

The scientific assembly identity is the SHA-256 of the stored file bytes. A
dataset fingerprint is the SHA-256 of a canonical, sorted mapping from sample
identifier to assembly SHA-256. Dataset labels, filesystem paths, manifest
order, and descriptive metadata are excluded. Changing either a sample
identifier or assembly bytes changes the dataset identity.

`file-checksums.json` avoids rereading unchanged files. Its path-indexed entries
contain size, modification time, change time, device, and inode plus the
previously calculated digest. Those filesystem values are reuse evidence only;
they are never used as the scientific dataset identity. Changed evidence
causes the strong digest to be recalculated.

Dataset resolution reports checksum-cache hits, ordinary misses, and forced
recomputations. A corrupt or incompatible checksum index is treated as empty,
rebuilt atomically, and surfaced as a non-blocking warning. Persistence failure
is also a warning rather than a dataset-validation error.

### Schemes

`create_scheme_content_fingerprint` handles an archive or extracted directory.
An archive is identified by its stored bytes, independent of its filename. A
directory is identified by the canonical mapping from scheme-relative FASTA
path to file SHA-256. Extraction markers and intrinsic analysis caches are
excluded, while relative paths remain significant because they define locus
identifiers.

Functional source extraction is additionally nested below the archive-content
SHA-256 in `source-schemes/`. The shared safe extractor may use path/stat
evidence internally, but restored timestamps or equal-sized replacement
archives therefore cannot attach a new functional scheme identity to stale
extracted FASTA content.

## Functional operation identity

Every reusable typing or analysis result must use a
`FunctionalOperationIdentity` containing:

- operation namespace and operation-specific cache version;
- method identifier;
- input scope plus either assembly-content or dataset-content SHA-256;
- scheme-content SHA-256;
- all relevant typing tool and dependency versions; and
- canonical JSON scientific parameters.

Raw typing operations use assembly scope, allowing an unchanged assembly to be
reused when another member of the dataset changes. Native chewBBACA imports
use dataset scope and include the digest of consumed native evidence in their
identity. Summaries, comparisons, and validation are computed on demand and do
not create result-cache entries. Sample display labels must not be embedded in
reusable assembly-scoped payloads.

The final cache key is the SHA-256 of that complete canonical identity. Results
from different datasets, schemes, method versions, tools, tool versions, or
scientific parameters therefore have different paths rather than competing for
one mutable cache file.

Scheduling controls such as worker or thread counts are rejected from the
scientific-parameter map. Visualization, table, filtering, and downstream
classification settings are not accepted by the cache API and must remain
outside operation identity. Changing those settings can reuse raw typing
results.

## Lookup and recomputation states

`run_cached_operation` reports one of four states:

- `hit`: a compatible payload passed the owning operation's deserializer;
- `miss`: no exact identity existed and the operation was calculated;
- `forced_recompute`: the caller intentionally bypassed a compatible entry;
- `invalid_recompute`: an unreadable envelope or invalid typed payload was
  recalculated.

Calculation exceptions propagate and are never written as biological results.
Atomic persistence failures return the calculated result with `persisted =
False` and an actionable message. Compatible caches remain reusable across
notebook sessions because each identity-addressed envelope is stored on disk.

## Invalidation

Three scopes are explicit:

- `force_rehash=True` recalculates assembly or scheme file digests;
- `force_recompute=True` bypasses one compatible functional operation result;
- exact result, checksum entry, or operation-namespace invalidation removes
  only the requested cache material.

`clear_functional_cache` intentionally removes the complete functional root,
including provisioned example assemblies. It rejects filesystem-root and
current-working-directory targets. It never clears `.cache/schemes/`, whose
separate intrinsic clear operation likewise leaves functional data untouched.
The notebook also clears active submissions, summaries, typing history,
resumed analyses, and assessments. Download the analysis archive first to
keep those results. Example data is downloaded again only after a new
explicit confirmation.

Changing relevant assembly or dataset content, a method/cache version, tool
versions, or scientific parameters invalidates by producing a different
identity. No functional cache operation clears intrinsic caches.

## chewBBACA operation scopes

`PrepExternalSchema` artifacts are keyed by source scheme bytes, preparation
cache/method version, chewBBACA/Pyrodigal/BLAST versions, optional training-file
digest, and scientific preparation settings. Allele-call envelopes use one
assembly digest, the source and prepared scheme identities, tool versions, and
scientific call settings. CPU count remains operational provenance. Imported
native results use dataset scope plus a digest of every consumed native file.
Preparation cache version 3 retains and validates chewBBACA's invalid-allele,
invalid-locus, and summary reports together with `.schema_config` and
`.genes_list`. It records strong content hashes for those files, all prepared
locus FASTAs, and representative FASTAs; older, incomplete, or altered
preparation artifacts are not reused. Runtime indexes remain outside this
immutable subset. Preparation replacement, exact-allele hash reads, and
schema-backed AlleleCall execution share one cache-local schema lock, so a
forced preparation cannot race with active typing.
Native-import cache version 4 includes the dataset and scheme identifiers in
its key because the cached normalized result embeds both identifiers. The
import cross-checks the profile against available
per-sample, per-locus, coordinate, paralogy, missing-call, and novel-allele
evidence before publishing normalized calls and only assigns an exact-allele
sequence hash when a normalized locus/allele identifier is unambiguous.
The canonical exact-allele hash mapping has its own import-identity digest, so
hash-resolving and hashless projections of the same native matrix cannot share
a cached normalized payload.
Allele-call cache version 3 applies the same unambiguous exact-allele identity
rule to newly executed calls.
Failed tool execution is represented in the live normalized result but is
never stored as a reusable biological result.

## MiST operation scopes

MiST indexes registered source alleles independently of chewBBACA preparation.
Its index and assembly-call caches include source scheme content, method/cache
versions, external tool versions, and scientific settings. Assembly calls also
key on the stored assembly digest so unchanged inputs can be reused across
datasets. Worker count stays outside the cache key. Failed assembly calls are
not cached. Treat the MiST cache as trusted local state: do not copy indexes or
call envelopes from an untrusted source, or place the cache in a directory
writable by untrusted users. Paired comparison works from the two normalized
matrices in memory and does not run either tool or create another persistent
cache.
