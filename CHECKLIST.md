# Scheme evaluation roadmap

See the [README](README.md) to run the notebooks. Checked items describe
implemented methods, not completed scientific validation.

Keep intrinsic scheme quality separate from functional scheme performance.
The former can be calculated directly from allele FASTA files; the latter
requires representative genome assemblies and, for some analyses, reference
typing or epidemiological data. Report measured values, the threshold and
literature source used to flag them, and the affected loci. Do not turn
study-specific screening thresholds into a universal scheme pass/fail result.

### Phase 1 — intrinsic scheme quality (no genomes required)

- [x] Report scheme size as the total number of loci.
- [x] Report allelic diversity, including allele counts and their distribution
  across loci.
- [x] Check ambiguous bases, coding-sequence length, start and stop codons, and
  in-frame stop codons.
- [x] Report minimum, maximum, median, modal, and outlier allele lengths.
- [x] Align alleles within each locus and report nucleotide and amino-acid gap
  proportions.
- [x] Calculate the number and percentage of polymorphic nucleotide sites per
  locus.
- [x] Measure inter-locus nucleotide and amino-acid similarity, including
  identity, coverage, and BLAST Score Ratio (BSR).
- [x] Report highly similar inter-locus pairs as **candidate paralogous loci**.
  Sequence similarity alone must not be presented as proof of copy number or
  evolutionary paralogy.

#### Schema Refinery statistics integration

- [x] Add mean allele length, all tied modes, frequent length peaks, and clear
  single-mode/multimodal/outlier locus categories.
- [x] Add per-locus and scheme-wide GC content.
- [x] Report distinct nucleotide alleles and distinct translated proteins.
- [x] Add representative-versus-allele BSR coverage and inter-locus high-BSR
  groups.
- [x] Cache threshold-independent intermediates for implemented analyses by
  archive fingerprint and analysis version so changing display thresholds does
  not rescan FASTA files. Future analyses must preserve this behavior.

### Phase 2 — functional scheme performance (genomes required)

Implemented foundation:

- [x] Keep Phase 2 in `notebooks/functional.py`, separate from the intrinsic
  notebook while sharing stable repository conventions.
- [x] Define a typed representative-genome manifest, machine-readable JSON
  Schema, template, SHA-256 identity, and readiness validation.
- [x] Document independent cache boundaries, missing-value requirements, and
  FAIR result-artifact expectations.
- [x] Add lightweight Yersinia and Corynebacterium example manifests, preserve
  their source metadata, and document optional example-only provisioning with
  `atb-cli` without committing assemblies.
- [x] Normalize example, recursive assembly-directory, and TOML-manifest inputs
  into one validated typed dataset with content-based fingerprints.
- [x] Add optional example-only ATB provisioning with tool-version capture,
  dry-run and force controls, and post-download checksum verification.
- [x] Add an independent persistent functional cache boundary covering file
  digest reuse, scheme content fingerprints, complete typing-operation keys,
  atomic result envelopes, forced recomputation, and scoped invalidation.
- [x] Add the submitted three-mode Marimo selector with Yersinia as default,
  mode-specific controls, automatic example provisioning, dataset summaries
  and previews, checksum-cache feedback, invalid-input gating, and
  functional-only cache clearing.
- [x] Add cross-mode integration tests for plain/compressed FASTA discovery,
  path resolution, checksum persistence, dataset switching, example reuse,
  and cache isolation, plus notebook usage and troubleshooting documentation.
- [x] Integrate chewBBACA 3.5.4 for registered cgMLST schemes with cached
  external-schema preparation, gzip staging, per-assembly execution reuse,
  native-result import, explicit call states, and partial-failure handling.
- [x] Integrate MiST 1.5.0 for allele calling on registered MLST and cgMLST
  schemes. Make MiST the default selection; MLST sequence-type assignment is
  not implemented.
- [x] Add explicit run/import controls, progress feedback, bounded previews,
  and in-session typing history across callers, schemes and datasets.
- [x] Export one versioned, checksummed functional analysis archive with
  retained runs, comparisons, validations, and stage records. Allow resuming
  from that archive or a legacy single-run ZIP. Exclude assemblies and caches.

- [ ] Define representative genome manifests and record assembly quality and
  lineage metadata for the real evaluation collections. Follow the
  [cohort curation and versioning protocol](metadata/genome_sets/README.md).
- [x] Calculate per-locus prevalence, distinct from the fraction of target
  loci recovered in a single genome.
- [x] Calculate allele-call completeness, including target recovery/call rate
  per genome and missing-call patterns by genome and locus.
- [x] Add [lineage-stratified unsuccessful-call summaries](docs/functional-workflow.md#lineage-stratified-call-summaries)
  for manifests with lineage labels. Tested with synthetic labels; real cohort
  curation and assignment verification remain open.
- [x] Measure multicopy-hit frequency per locus to provide genome-level
  evidence for potential paralogy.
- [x] Implement [saved-run comparisons](docs/functional-workflow.md#compare-saved-typing-runs)
  for repeat and explicitly paired sequencing-depth analyses. Real depth and
  reproducibility measurements require suitable data and independent runs.
- [x] Compare MiST and chewBBACA on the same saved scheme snapshot and assembly
  content, and compare different schemes run with the same caller.
- [ ] Add Schema Refinery spurious-gene classifications when compatible native
  results are available. See the [handoff and synthetic fixture](docs/functional-workflow.md#schema-refinery-handoff-prepared-not-integrated).

#### Extended validation analyses

[Implemented and tested with synthetic inputs](docs/functional-workflow.md#extended-validation-of-saved-results);
real validation still requires curated cohorts and external evidence.

- [x] Compare unrooted topology against a supplied reference tree.
- [x] Summarize allelic-distance distributions with a shared-locus minimum.
- [x] Measure known-group pair concordance using supplied labels and an explicit
  threshold, including false grouping among known negatives.

#### Possible additional integrations

Currently supported: MiST and upstream chewBBACA. The following are candidates
only, not supported tools or committed roadmap items:

- [PulseNet 2.0 bioinformatics workflow](https://github.com/ncezid-biome/pulsenet2.0-bfx)
- [taranys](https://github.com/BU-ISCIII/taranys)
- [SSI DK chewBBACA fork vs upstream](https://github.com/B-UMMI/chewBBACA/compare/master...ssi-dk:chewBBACA:master)

Before adding any candidate, verify a pinned version, supported inputs and
outputs, and how its results map to normalized call states and comparisons.
Treat the SSI DK fork as distinct from the upstream chewBBACA version already
supported. Juno and SeqSphere are out of scope.

### Phase 3 — cross-organism and typing-pipeline validation

- [ ] Investigate allele-call and allelic-distance discrepancies.
- [ ] Evaluate recovery of epidemiologically supported clusters and document
  the limits of the available ground truth.
- [ ] Apply the framework to additional MLST and cgMLST schemes. See the
  [cross-taxon shortlist](CROSS-TAXON.md) for candidates, not validated datasets.
- [ ] Compare findings across organisms and document organism- or
  scheme-specific limitations in the evaluation criteria.

### Scheme documentation and compatibility

- [ ] Record taxonomic scope and intended application.
- [ ] Record the development dataset and its representation of genetic
  diversity.
- [ ] Record development-assembly quality criteria such as N50, contig count,
  and completeness.
- [ ] Record scheme source, version, retrieval date, and allele-database
  snapshot.
- [ ] Document scheme input compatibility separately for each supported caller,
  including scheme format and how locus and allele identifiers are preserved.

### Documentation and deliverables

- [x] Export current intrinsic results as a versioned open bundle with explicit
  stage status, provenance, and checksums.
- [ ] Produce a versioned, standardized evaluation checklist that records each
  criterion, its required inputs, calculation, literature basis, and intended
  interpretation.
- [ ] Complete every pending field in `metadata/scheme_sources.toml` after the
  refactor and before publishing a release or research output.
- [ ] Document the evaluation methodologies and findings in the final report.
- [ ] Prepare a draft validation report covering cross-organism and
  typing-pipeline validation.


