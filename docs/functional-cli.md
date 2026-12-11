# Functional CLI

Run MiST or chewBBACA on local assemblies, or import existing native chewBBACA
results, without starting Marimo. Typing writes the same functional analysis ZIP
that the notebook can resume. Saved ZIPs can also be compared or validated
without retyping.

## Run or import

From the repository root, install the locked environment with
`uv sync --locked` (add `--extra mist` for MiST). Put the caller's native dependencies
on `PATH`: MiST needs minimap2, CD-HIT (`cd-hit`, `cd-hit-est`), and MUMmer 4
(`nucmer`, `show-coords`); chewBBACA runs need `blastp` from BLAST+.

Run allele calling on a directory of assemblies:

```console
uv run --locked --extra mist python -m functional run \
  --assembly-dir /data/assemblies \
  --scheme cgmlst-yersinia-enterocolitica --caller mist --workers 4 \
  --cache-dir .cache/functional --output /data/results/mist.zip
```

Import an existing native chewBBACA result directory without running the caller:

```console
uv run --locked python -m functional import-chewbbaca \
  --manifest /data/genome-set.toml \
  --scheme cgmlst-yersinia-enterocolitica --results-dir /data/chewbbaca-results \
  --cache-dir .cache/functional --output /data/results/chewbbaca-import.zip
```

- Both commands take exactly one of `--assembly-dir` or `--manifest`, plus
  `--scheme` and `--output`. `--cache-dir` defaults to `.cache/functional`
  under the checkout. Use a registered `scheme_id` from
  [`metadata/scheme_sources.toml`](../metadata/scheme_sources.toml). MiST accepts
  MLST and cgMLST; chewBBACA run and import accept cgMLST only. Both commands
  accept `--repository-root` to select the checkout and `--force-rehash` to
  recalculate input checksums. Assembly paths inside a TOML manifest remain
  relative to that manifest.
- `run` takes `--caller mist|chewbbaca`. Set `--workers COUNT` explicitly in
  batch jobs instead of relying on the process-visible CPU default. Use
  `--force-recompute` to bypass compatible cached computation, and
  `--training-file PATH` only for a chewBBACA run with a Prodigal training file.
- `import-chewbbaca` takes `--results-dir PATH` instead of caller, worker, or
  training options. The directory must contain `results_alleles.tsv` directly
  or have one unambiguous result child. Use `--force-reparse` to bypass the
  compatible import cache.

See the [functional workflow guide](functional-workflow.md) for assembly and
manifest formats and native result requirements.

## Exit status and results

| Exit code | Meaning |
| --- | --- |
| `0` | Complete result saved. |
| `1` | Operational failure or unevaluated result. |
| `2` | Invalid input or output path collision. |
| `3` | Partial result saved. Keep the ZIP and review what could not be evaluated. |

Choose a new `--output` path for every attempt. The CLI does not overwrite an
existing file. The parent directory must already exist and support hard links
for atomic publication, which does not guarantee persistence through a storage
crash. Large cohorts may exceed the current notebook ZIP resume limits; the CLI
reports this rather than publishing an unreadable ZIP. In
`notebooks/functional.py`, open **Resume from a saved analysis** and submit the
ZIP with **Resume analysis** to review calls or use retained runs for comparison
and validation without retyping.

The CLI uses the [same functional cache](functional-cache.md) as the notebook.
Use the checkout's `.cache/functional` to share compatible entries with that
notebook, or point `--cache-dir` at a persistent directory for batch work.
The cache is not a result archive. On retry, keep the same cache and omit
force flags so compatible successful work is reused and failed calls can be
retried. Give the retry a fresh output name even if the previous ZIP was partial.

## Compare or validate saved results

These commands do not call either typing tool. A ZIP containing exactly one
run selects it automatically. For a multi-run archive, pass `--left-run` or
`--right-run` to `compare`, or `--run-id` to `validate`.

```console
uv run --locked python -m functional compare \
  --left /data/results/mist.zip --right /data/results/chewbbaca-import.zip \
  --mode callers --output /data/results/caller-comparison.zip

uv run --locked python -m functional validate \
  --bundle /data/results/mist.zip --minimum-shared-loci 100 \
  --output /data/results/validation.json
```

`compare` writes the existing comparison ZIP format. Use `--mode repeat` for
repeat runs, `--mode schemes` for different schemes (optionally with
`--locus-mapping-tsv`), or `--mode depth` with an explicit `--pairing-tsv`.
`validate` writes allelic distances as JSON. Add `--groups-tsv` (columns
`sample_id` and `group_id`) and `--maximum-distance-percentage` for known-group
evaluation. Use both `--scheme-tree` and `--reference-tree` for Newick tree
comparison; for tree-only validation, omit `--bundle`.

## Run on LSF

Stage the checkout, inputs, Python 3.14, `uv`, and native tools on
compute-node-visible storage. Keep the archives named by the checkout's scheme
inventory available; the registry checks all entries, not just the selected ID.
On a connected, compatible host, run `uv sync --locked --extra mist` in that
staged checkout
(omit `--extra mist` for chewBBACA). Make sure the resulting `.venv` and its
Python interpreter are accessible at the same paths on compute nodes. The job
uses `uv run --offline --no-sync` so it neither downloads nor installs
packages. Put `uv` and the selected caller's native tools on `PATH` in the job
script; do not rely on an interactive shell setup.

Save this template as `functional.lsf`. Replace the paths and scheme ID, create
the durable results and log directories before submitting, and adjust `-n` to
the CPU allocation you need. Use site defaults or add site-specific queue and
memory requests as needed.

```bash
#!/bin/bash
#BSUB -J functional-mist
#BSUB -n 8
#BSUB -R "span[hosts=1]"
#BSUB -W 04:00
#BSUB -oo /shared/project/logs/functional.%J.out
#BSUB -eo /shared/project/logs/functional.%J.err

set -eu
export PATH="/shared/project/tools/bin:$PATH"
repo=/shared/project/mlst_scheme_evaluation
cd "$repo"

uv run --offline --no-sync python -m functional run \
  --repository-root "$repo" \
  --assembly-dir /shared/project/assemblies \
  --scheme cgmlst-yersinia-enterocolitica --caller mist \
  --workers "${LSB_DJOB_NUMPROC:?missing LSF CPU allocation}" \
  --cache-dir /shared/project/functional-cache \
  --output "/shared/project/results/functional.${LSB_JOBID:?missing LSF job ID}.zip"
```

Submit from the login host:

```console
bsub < functional.lsf
```

`span[hosts=1]` keeps all allocated CPUs on the host running the caller. The
script preserves the CLI exit status and uses the job ID to keep each attempt's
ZIP separate. Resubmit with the same persistent cache after fixing the failure.
Before sharing a cache across concurrent jobs, verify that the filesystem
supports the advisory file locks used by chewBBACA and atomic replacement.
Uncached chewBBACA calls sharing the same prepared schema and cache serialize
on the schema lock. Use separate cache roots if those jobs must type in parallel
or if the filesystem does not support the required locks. Do not clear the
cache while jobs use it, or put it somewhere untrusted users can write.

MiST uses `/tmp` for its working directory. Ensure `/tmp` on the execution host
is writable, has a shell-safe resolved path, and has enough free space. Keep
the cache and output ZIP on durable storage, not in `/tmp`.
