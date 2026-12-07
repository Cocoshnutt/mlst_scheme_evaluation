# Representative functional evaluation cohorts

Use this directory for versioned evaluation manifests, not assemblies. The
[two AllTheBacteria examples](../../examples/functional_datasets/README.md) are
workflow demonstrations. Their lineages are unverified, so they are not
reference cohorts for lineage-stratified analysis.

## Curate and freeze a cohort

1. **Define the population before selecting assemblies.** Record the target
   taxa, registered `scheme_id`, source release or query date, intended
   lineages, and selection and exclusion rules. State whether the cohort is
   balanced across lineages or intended to reflect population frequencies;
   a balanced cohort does not estimate population prevalence by itself.
2. **Freeze the candidate list and selection.** Record versioned assembly
   accessions where available, the source snapshot, and the inclusion or
   exclusion reason for each candidate. Document how duplicates and ties were
   resolved. Keep these records with the manifest, not in the analysis cache.
3. **Verify taxonomy, lineage, and quality.** Match lineage records to the
   exact assembly accession or an unambiguous linked sample ID. In each
   genome's `notes`, record the lineage definition, source or method version,
   and the record used to verify it. Use independent evidence rather than
   calls from the scheme being evaluated. Write `lineage = "unknown"` with an
   explanation if the assignment cannot be verified. Record source-reported or
   reproducibly measured assembly level, contig count, length, N50, and any
   available completeness and contamination estimates. Record the source or
   method; do not substitute zeros for unavailable measurements.
4. **Pin the inputs.** Fill in [the TOML template](template.toml). Record the
   download URL, retrieval date, licence, and SHA-256 of the exact on-disk
   bytes, including compression if present. Keep assemblies outside Git. Keep
   `dataset_id` stable for the cohort and publish a new `dataset_version` when
   membership, assembly bytes, or lineage assignments change; retain previous
   manifests so results can be reproduced.
5. **Validate before use.** Submit the manifest in the Functional notebook
   with **Recalculate assembly checksums** enabled. Resolve blocking errors
   and review provenance warnings. Manifest validation verifies the declared
   files and digests, not whether the cohort is representative or the lineage
   evidence is correct. Report unverified lineages and exclude them from
   comparisons between named lineages; keep those samples in overall results
   if they meet the cohort inclusion rules.
