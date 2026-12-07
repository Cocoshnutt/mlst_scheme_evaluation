[![AI:W WRITE](https://img.shields.io/badge/AI-WRITE-grey?style=flat&logoSize=auto&labelColor=13171f)](https://0rwx.com)
# mlst_scheme_evaluation

## Project overview

This project develops a standardized, reproducible framework and checklist for
evaluating publicly available MLST and cgMLST schemes. It initially focuses on
schemes for *Yersinia* and *Corynebacterium*. Evaluation criteria derived from
the literature review are implemented incrementally to measure intrinsic scheme
quality, including allelic diversity, sequence integrity, length variation,
polymorphic sites, alignment characteristics, and inter-locus sequence
similarity.

The functional notebook already evaluates allele calls against genome
assemblies and compares retained runs. The bundled *Yersinia* and
*Corynebacterium* datasets demonstrate the workflow; they are not curated
validation cohorts. Real-cohort and cross-organism validation and the final
reports remain open. See the [evaluation roadmap](CHECKLIST.md) for completed
work, outstanding validation, and possible future integrations.

### Implemented so far

- Archive extraction and versioned caching for the included MLST and cgMLST
  scheme collection.
- Shared, tested FASTA parsing, CDS validation and translation, and
  deterministic representative-selection primitives across intrinsic analyses.
- Scheme-wide and per-locus allele counts, length distributions, modal-length
  outliers and coding-sequence integrity checks.
- A progressive scheme-wide overview, interactive summary statistics, charts,
  and a searchable per-locus table in the Marimo application.
- A lazy, versioned intrinsic-evaluation download bundle with open JSON/TSV
  results, explicit partial-stage status, input, tool, submitted operational,
  and cache-reuse provenance, and SHA-256 checksums.
- Centralized, tested Altair chart projections with bounded embedded datasets,
  separate from scientific measurement and classification modules.
- Cached nucleotide and protein MAFFT analyses for alignment-gap statistics and
  nucleotide polymorphic-site measurements.
- Cached inter-locus BLAST analyses reporting nucleotide and protein identity,
  coverage, and BLAST Score Ratio measurements.
- Cached representative-to-allele protein BSR coverage and inter-locus
  high-BSR similarity groups.
- A separate functional-performance notebook with a typed, machine-readable
  genome-set manifest and explicit input validation.
- Documented ten-assembly Yersinia and Corynebacterium examples with preserved
  AllTheBacteria metadata, checksums, and optional `atb-cli` provisioning
  commands; assembly files remain outside the repository.
- A reusable functional dataset layer that recursively discovers assemblies,
  resolves manifest-relative paths, verifies FASTA inputs and checksums,
  preserves sample metadata, and creates path-independent content identities.
- An example-only `atb-cli` adapter that captures tool status and verifies
  downloaded assemblies before reporting successful provisioning; the tool is
  never required for user-provided directories or manifests.
- Persistent functional checksum and operation-cache infrastructure with
  content-complete dataset and scheme identities, atomic writes, explicit
  hit/miss/force feedback, and scoped invalidation.
- A submitted three-mode functional dataset selector with Yersinia as the
  default, mode-specific inputs, automatic example provisioning, validation
  findings, bounded assembly previews, checksum-cache feedback, execution
  gating, and an independent functional cache-clear action that also resets
  the active summary.
- MiST 1.5.0 (the default selection, installed via the optional `mist` extra)
  for allele calling on registered MLST and cgMLST schemes. It does not assign
  MLST sequence types.
- Upstream chewBBACA 3.5.4 for registered cgMLST schemes, with
  automatic cached `PrepExternalSchema`, content-addressed gzip staging,
  per-assembly allele-call caching, and native-result import.
- Tool-neutral exact, novel, absent, missing, partial, multicopy, failure,
  excluded, and unevaluated call states with per-genome completeness,
  per-locus prevalence, multicopy frequency, and explicit denominators.
- Session history for caller, scheme, repeat-run and explicitly paired
  sequencing-depth comparisons; lineage summaries when labels are available.
- Allelic-distance, external-tree and known-group validation methods, exercised
  with synthetic inputs rather than real validation cohorts.
- One downloadable functional ZIP containing retained runs, comparisons,
  validations, stage records and checksums, with optional resume from a saved
  archive.

## Setup without Nix

The evaluation runs on Linux and macOS, and on Windows through
[WSL](https://learn.microsoft.com/windows/wsl/install). Native Windows is not
currently supported because the analysis calls MAFFT and NCBI BLAST+ command-line
tools.

Install these prerequisites:

- [uv](https://docs.astral.sh/uv/getting-started/installation/) for Python and
  Python package management
- [MAFFT](https://mafft.cbrc.jp/alignment/software/) for within-locus alignments
- [NCBI BLAST+](https://www.ncbi.nlm.nih.gov/books/NBK279690/) for cross-locus
  nucleotide and protein similarity

On Ubuntu, Debian, or an Ubuntu-based WSL distribution, install the system tools
with:

```console
sudo apt update
sudo apt install mafft ncbi-blast+
```

On macOS with Homebrew, install them with:

```console
brew install mafft blast
```

For another Linux distribution, install packages providing the `mafft`,
`blastn`, `blastp`, and `makeblastdb` executables. Confirm that all prerequisites
are available on `PATH`:

```console
uv --version
mafft --version
blastn -version
blastp -version
makeblastdb -version
```

From the repository root, create the project environment from the committed
lock file and run the evaluation application:

```console
uv sync --locked
uv run --locked marimo run notebooks/intrinsic.py
```

`marimo run` serves the evaluation as an application without exposing the
notebook editor.

The genome-dependent Phase 2 dataset notebook is a separate application:

```console
uv run --locked marimo run notebooks/functional.py
```

It submits, validates, and previews example, recursive assembly-directory, and
TOML-manifest inputs through one normalized dataset contract. Yersinia is the
default example and its assemblies remain outside Git. Confirming an
unprovisioned example automatically runs the example-only adapter when
`atb-cli` is installed; it never installs the external program. Invalid
configurations do not publish a dataset to downstream cells. Once a dataset is
valid, the notebook defaults to MiST for allele calling on registered MLST
and cgMLST schemes. MLST sequence types are not assigned. Switch to chewBBACA
to run or import cgMLST calls only. The notebook normalizes calls, reports
completeness, prevalence, and multicopy evidence. Run both callers on the same
cgMLST inputs, then compare them directly from typing history under **Review**.
Use **Download** for one open, checksummed ZIP of the runs and assessments.
For MiST setup and reporting details, see
[`docs/functional-workflow.md`](docs/functional-workflow.md). Developer steps
for extending either phase are in
[`docs/adding-an-analysis.md`](docs/adding-an-analysis.md).
The repository-level component boundaries and both notebook data flows are in
[`ARCHITECTURE.md`](ARCHITECTURE.md).

The selected mode displays only its applicable inputs. Example mode has one
Yersinia/Corynebacterium selector; directory and manifest modes each have one
path plus an optional checksum-recalculation control. The resulting summary
explains dataset identity, validation findings, checksum-cache activity, and a
bounded assembly preview. Clearing the functional cache also resets the active
submission, session history and assessments; download first to retain them.

## Intrinsic evaluation usage

After selecting a scheme, static summary, locus-statistics, and allele-table
results load automatically. MAFFT and BLAST analyses run only when requested
with their section controls. A single **Run complete intrinsic evaluation**
control requests all currently implemented expensive intrinsic analyses, and
compatible cached results are reused. The overview at the beginning updates
progressively as requested stages finish; pending overview sections do not
trigger computation.

The overview also offers **Download current evaluation bundle**. It exports
only results already available in the notebook and never starts an expensive
analysis. A static-only download is valid and explicitly marked as partial;
run the complete intrinsic evaluation first when MAFFT and BLAST outputs are
required. Open `INDEX.md` in the ZIP to see which results are included and
where to find them. Internal cache files are not research outputs and are
never included. See [`docs/fair-outputs.md`](docs/fair-outputs.md) for the file contract, FAIR
principles, missing-value conventions, and the pre-publication provenance
checklist.

The expensive-analysis panel also provides one shared worker budget for MAFFT,
BLASTn, and BLASTp. Its default is 80% of the logical CPUs available to the
Marimo process, rounded down to an even number when possible and never below
one. This leaves some capacity for the operating system and behaves safely on
small or CPU-constrained machines. The control can be reduced for shared or
memory-limited systems, or increased to all process-visible CPUs when maximum
throughput is appropriate.

The command-line interfaces use the same default. Pass `--workers COUNT` to
`scheme.alignment` or `--threads COUNT` to `scheme.similarity` and `scheme.bsr`
for an explicit positive override. Explicit CLI and library values are not
silently capped. Worker counts affect scheduling only, so they are deliberately
excluded from scientific cache keys and changing them reuses compatible
results.

uv automatically obtains a compatible Python 3.14 interpreter when one is not
already installed. `uv sync --locked` creates `.venv` and installs the exact
Python dependencies recorded in `uv.lock`; it fails instead of changing the
lock file when `pyproject.toml` and `uv.lock` disagree.

If an analysis reports that MAFFT or a BLAST executable was not found, rerun the
version commands above in the same shell used to start Marimo. The system-tool
installation directory must be on `PATH` before Marimo starts.

## Conda setup

Conda users can create a complete environment from the committed generated
specification. Python and pip come from conda-forge, MAFFT comes from
conda-forge, BLAST+ comes from Bioconda, and the remaining Python packages use
the exact versions exported from `uv.lock`:

```console
conda env create --file environment.yml
conda activate mlst-scheme-evaluation
marimo run notebooks/intrinsic.py
```

After pulling dependency changes, update an existing environment with:

```console
conda env update \
  --name mlst-scheme-evaluation \
  --file environment.yml \
  --prune
```

`environment.yml` is generated; do not edit it directly. Entering
`devenv shell` synchronizes it after uv validates the lock file, but generation
does not require Nix. Run the shared command manually after changing
`pyproject.toml` or `uv.lock`:

```console
uv run --locked python scripts/sync_conda_environment.py
```

To check freshness without changing the file, add `--check`. Commit an updated
`environment.yml` together with its dependency-source changes. The generator
does not create, update, activate, or remove anyone's installed Conda
environment.

## Optional Nix setup

The devenv shell provides Python, uv, MAFFT, BLAST+, and MiST with its native
dependencies. It synchronizes and activates the Python environment:

```console
devenv shell
marimo run notebooks/functional.py
# Or: marimo run notebooks/intrinsic.py
```

Nix is not required. Without devenv, use the [MiST setup instructions](docs/functional-workflow.md#mist-setup).

## Dependency maintenance

Python dependencies are declared in `pyproject.toml` and locked in `uv.lock`.
Use `uv add <package>` to add a dependency, or
`uv lock --upgrade-package <package>` to update one. MAFFT and BLAST+ are system
dependencies; keep the non-Nix installation instructions and `devenv.nix` in
sync if those requirements change. Regenerate `environment.yml` after changing
`pyproject.toml` or `uv.lock`; devenv performs this step automatically.

On a machine without a usable NVIDIA or AMD GPU, marimo 0.25.x may emit a
warning that it cannot collect GPU statistics. It is harmless. To suppress
that upstream warning when desired, start marimo with:

```console
uv run --locked marimo --log-level error run notebooks/intrinsic.py
```

Cache and extract a scheme archive from a notebook cell with:

```python
from scheme.cache import cache_archive, clear_cache
from scheme.info import get_scheme_information

scheme_directory = cache_archive("archive/mlst/corynebacterium.tar.zst")
scheme_information = get_scheme_information(
    scheme_directory,
    minimum_sequence_length=300,
)
```

Calling `cache_archive` again reuses the extracted directory. Call
`clear_cache()` to remove all cached schemes. Scheme statistics and allele
lengths are cached inside each extracted scheme, so repeated evaluations and
new minimum-length thresholds do not reread the FASTA files. Clearing the
scheme cache also clears these calculated results.

On a cold evaluation, scheme information, locus statistics, and per-locus
allele information now come from one source-signature-aware static analysis.
The existing APIs and compatibility cache formats remain available, while the
shared traversal avoids validating and summarizing every FASTA record three
times. The measurement and migration rationale are documented in
[`docs/static-analysis-cache.md`](docs/static-analysis-cache.md).

Analysis cache filenames now use the official `scheme` terminology. Existing
`.schema-*-cache.json` files remain readable, while newly calculated results
are written as `.scheme-*-cache.json` files.

All JSON analysis caches use one same-directory temporary-file and atomic
replacement operation. Cache schemas, versions, compatibility checks, and
scientific validation remain owned by their respective analysis modules.

The scheme information module can also be used from the command line:

```console
uv run --locked python -m scheme.info PATH_TO_EXTRACTED_SCHEME
uv run --locked python -m scheme.info PATH_TO_EXTRACTED_SCHEME --ml 300 --json
```

The standard output includes scheme-wide counts and percentages for alleles
below 80% and above 120% of their respective locus's modal length.

Selecting a scheme in `notebooks/intrinsic.py` displays four locus-statistics
panels in a clearly separated section beneath the scheme summary.
`scheme/stats.py` provides the reusable calculations and Altair chart
construction. Its results are cached inside the extracted scheme.

The notebook also displays a searchable, paginated allele-analysis table built
by `scheme/allele_info.py`. The table follows the chewBBACA per-locus fields and
reuses cached static metrics when the minimum allele length changes. The module
can also emit the table data as JSON:

```console
uv run --locked python -m scheme.allele_info PATH_TO_EXTRACTED_SCHEME --ml 201
```

The remaining command-line modules retain their interfaces through the
package entry points:

```console
uv run --locked python -m scheme.cache --help
uv run --locked python -m scheme.alignment --help
uv run --locked python -m scheme.bsr --help
uv run --locked python -m scheme.similarity --help
```

`scheme.stats` remains a library-only scientific statistics module; reusable
Altair specifications are provided separately by `scheme.charts`.


## Literature-derived screening criteria

> These criteria are study-specific criteria, not universal acceptance thresholds.

| Criterion | Literature screening value | Project use | Reference |
| --- | --- | --- | --- |
| Potential paralogy | Greater than 70% amino-acid identity between loci | Flag candidate locus pairs | Guglielmini et al. (2021) |
| Repeated homologous regions | At least 90% nucleotide identity across more than 100 bp | Flag repeated inter-locus regions | Pires et al. (2024) |
| Alignment gaps | More than 5% gaps in amino-acid alignments | Flag affected loci | Guglielmini et al. (2021) |
| Alignment gaps | Gaps longer than 6 nucleotides | Literature reference; no separate gap-length flag | Savin et al. (2019) |
| Minimum gene length | 50 bp | Literature reference; the notebook reports short alleles against the user-selected minimum | Pires et al. (2024) |
| Sequence similarity | BSR of at least 0.6 | Identify sequences that may belong to the same gene; do not treat this as a definitive paralogy threshold | Silva et al. (2018) |

## Citation

Please cite the software using the machine-readable metadata in
[`CITATION.cff`](CITATION.cff). Release-specific dates and persistent
identifiers should be added when a corresponding archived release is
published.

## License

The software and project documentation are licensed under the European Union
Public Licence, version 1.2 (`EUPL-1.2`). See [LICENSE](LICENSE).

The scheme archives under `archive/` originate from external data providers and
are not relicensed by this project. Their source, licensing, and transformation
details must be recorded separately in `metadata/scheme_sources.toml` before a
release or research output is published.
