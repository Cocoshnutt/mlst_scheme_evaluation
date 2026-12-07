# Candidate schemes for cross-taxon validation

This research shortlist is not the notebook's installed scheme list and does
not imply that any listed scheme has been evaluated. The current registered
inputs are listed in [`metadata/scheme_sources.toml`](metadata/scheme_sources.toml);
see the [roadmap](CHECKLIST.md) for validation status.

| Taxon | cgMLST loci | Schema source | Reason for selection |
|---|---:|---|---|
| **Campylobacter jejuni/coli** | 1,343 (v1), 1,142 (v2) | [PubMLST](https://pubmlst.org/organisms/campylobacter-jejunicoli) | Small genomes, low GC content, extensive homologous recombination and interspecies genetic exchange. Two schema versions enable evaluation of schema curation. |
| **Pseudomonas aeruginosa** | 3,867 | [cgMLST.org](https://www.cgmlst.org/ncs/1000/schema/Paeruginosa/) | Large genomes, high GC content, extensive accessory genome variation and a large schema. Suitable for evaluating scalability. |
| **Mycobacterium tuberculosis complex** | 2,891 | [cgMLST.org](https://www.cgmlst.org/ncs/1000/schema/Mtuberculosis_complex/) | Predominantly clonal evolution, slow evolutionary rate and relatively low genetic diversity. Suitable for evaluating discriminatory power. |
| *Listeria monocytogenes* | 1,748 | [BIGSdb-Pasteur](https://bigsdb.pasteur.fr/listeria/) | Low-GC Gram-positive bacterium with a species-specific schema. Provides a compositional contrast to Corynebacterium. |
| *Klebsiella pneumoniae* species complex | 629 and 2,358 | [BIGSdb-Pasteur](https://bigsdb.pasteur.fr/klebsiella/) / [cgMLST.org](https://www.cgmlst.org/ncs/1000/schema/Kpneumoniae_complex/) | Two independently developed schemas, enabling evaluation of schema-specific characteristics while controlling for the underlying genome dataset and accounting for taxonomic scope. |

## Direct schema and locus downloads

- **Campylobacter:** [PubMLST schema definitions](https://pubmlst.org/bigsdb?db=pubmlst_campylobacter_seqdef&page=schemes)
- **P. aeruginosa:** [3,867 locus definitions](https://www.cgmlst.org/ncs/1000/schema/Paeruginosa/locus/)
- **M. tuberculosis complex:** [2,891 locus definitions](https://www.cgmlst.org/ncs/1000/schema/Mtuberculosis_complex/locus/)
- **L. monocytogenes:** [1,748 locus definitions](https://bigsdb.pasteur.fr/cgi-bin/bigsdb/bigsdb.pl?db=pubmlst_listeria_seqdef&page=schemeInfo&scheme_id=3)
- **K. pneumoniae complex:**
  - [629-locus Pasteur schema](https://bigsdb.pasteur.fr/cgi-bin/bigsdb/bigsdb.pl?db=pubmlst_klebsiella_seqdef&page=schemeInfo&scheme_id=18)
  - [2,358-locus cgMLST.org schema](https://www.cgmlst.org/ncs/1000/schema/Kpneumoniae_complex/locus/)

## Prioritization

- **Campylobacter, Pseudomonas and Mycobacterium:** biological generalizability.
- **Listeria:** genomic composition and species-specific schema contrast.
- **Klebsiella:** cross-schema validation.
- **Campylobacter v1 versus v2:** evaluation of schema curation.

## Caveats

Complete allele database export and compatibility with chewBBACA
still need to be verified, particularly for the cgMLST.org schemas.