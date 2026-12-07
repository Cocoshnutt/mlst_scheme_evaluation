# Functional-evaluation example datasets

This directory documents two small assembly collections for developing and
demonstrating the functional MLST/cgMLST evaluation. The Yersinia collection is
the default in `notebooks/functional.py`; Corynebacterium remains an
alternative example. Neither is a curated validation cohort or a source of
verified lineage labels. See the [functional workflow](../../docs/functional-workflow.md)
for notebook usage and the [cohort protocol](../../metadata/genome_sets/README.md)
for research datasets.

```text
functional_datasets/
├── README.md
├── yersinia/
│   ├── genome-set.toml
│   └── atb-source.tsv
└── corynebacterium/
    ├── genome-set.toml
    └── atb-source.tsv
```

`genome-set.toml` is the versioned functional-evaluation input contract. The
source TSV preserves the metadata used to select and download the local
example and is accepted directly by `atb download --from`; it is not a second
evaluation-manifest format. The small `manifest.json` files produced by the
original downloads were transfer summaries only and are deliberately not
included.

## Assembly provisioning

Assemblies are not committed. Most users are expected to select an existing
assembly directory or their own completed TOML manifest. `atb-cli` is an
optional convenience used only to provision these examples.

Install `atb-cli` using a method from its official installation guide. On
Linux or macOS, the upstream one-line installer is:

```console
curl -fsSL https://raw.githubusercontent.com/allthebacteria/atb-cli/main/install.sh | bash
atb version
```

Pre-built release archives and `go install` are documented at
<https://allthebacteria.github.io/atb-cli/getting-started/installation/>.
`atb-cli` is not a Python dependency of this project and the notebook will not
install it automatically.

From the repository root, fetch the fixed examples with:

```console
uv run --locked python -m functional.provision yersinia
uv run --locked python -m functional.provision corynebacterium
```

The project wrapper checks that `atb-cli` is installed, captures its version,
runs the fixed download, and verifies every assembly against the TOML
manifest. A completed transfer is not reported as successful when files are
missing or their checksums differ. Use `--dry-run` to inspect the URLs or
`--force` to intentionally re-download existing files.

The functional notebook calls this same preparation layer after example
confirmation. A valid cached example is reused without starting ATB; missing
files use a normal download, and invalid cached files request a forced repair.

The equivalent direct ATB commands are:

```console
atb download \
  --from examples/functional_datasets/yersinia/atb-source.tsv \
  --output-dir .cache/functional/datasets/yersinia/assemblies

atb download \
  --from examples/functional_datasets/corynebacterium/atb-source.tsv \
  --output-dir .cache/functional/datasets/corynebacterium/assemblies
```

These commands use the exact `aws_url` values already recorded in the TSVs.
They do not require `atb fetch` or the separate ATB metadata/index download.
`functional.provision` keeps this dependency restricted to example data;
assembly-directory and custom-manifest resolution never invokes ATB. The
notebook reports missing `atb-cli`, transfer errors, and checksum failures
without attempting to install the external program.

## Input and identifier contract

- `genome_id` is the canonical sample identifier used by downstream
  functional analyses.
- `local_path` is manifest-relative and points to the ignored functional cache.
- `sha256` identifies the exact compressed assembly bytes downloaded on
  2026-11-24.
- Metadata fields preserve source values rather than reconciling differences
  between submitted scientific names, ATB sylph calls, and source MLST calls.
- `provenance_status` remains `incomplete` because the original collection did
  not record a verified per-sample selection rationale, taxonomy identifier,
  assembly level, or lineage assignment.

In assembly-directory mode, recognized FASTA files are discovered recursively.
A sample identifier is the filename after removing `.fa`, `.fas`, `.fna`,
`.fasta`, or the corresponding `.gz` suffix. `.fas` is retained for
compatibility with the repository's shared FASTA rules. Duplicate identifiers
or resolved file paths block execution; identical content under different
identifiers produces a warning. Users needing explicit identifiers should use
the TOML manifest mode.

## Source, citation, and rights

The assemblies and source metadata are from AllTheBacteria. The AWS Registry
of Open Data designates the dataset as MIT-licensed, while the upstream
sequences originated in INSDC/ENA and remain subject to contributor rights and
EMBL-EBI terms. The repository does not redistribute or relicense the assembly
files, and its EUPL-1.2 license must not be interpreted as applying to them.

Record AllTheBacteria, its release label, the sample and assembly accessions,
the retrieval date, and this paper when using the examples:

> Hunt M, Lima L, Anderson D, et al. AllTheBacteria — all bacterial genomes
> assembled, available and searchable. doi:10.1101/2024.03.08.584059.

Relevant source pages:

- <https://registry.opendata.aws/allthebacteria/>
- <https://allthebacteria.org/docs/assemblies/>
- <https://www.ebi.ac.uk/about/terms-of-use/>
