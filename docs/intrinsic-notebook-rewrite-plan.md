# Intrinsic notebook rewrite plan

**Goal:** A first-time reader should know what the scheme contains, what is worth checking, and what the results cannot show. Keep the existing measurements and exports; rewrite how readers find and interpret them.

## 1. Put the reader's task first

1. **Choose a scheme.** Say that a scheme lists DNA regions (*loci*) and their known sequence versions (*alleles*). This notebook checks those sequences. It does not test whether a caller finds them in new genomes.
2. **Review the basics.** Lead with loci, allele records, loci without a valid coding allele, and loci with unusual lengths. Group the evidence into **Length and composition** and **Coding quality and diversity**. Put complementary plots behind **More views** rather than making readers scroll past five figures.
3. **Run optional checks.** Show alignment, between-locus similarity, and representative coverage as three rows with status and individual run buttons, plus **Run all optional checks**. Show the main result next to its status. Put settings under **Advanced settings**. Keep the current explicit run gates; opening a section must not start work.
4. **Download.** Offer one ZIP for the available results. List included and not-run stages by name. Report failures or unavailable measurements separately from stage completion.

## 2. Make each analysis explain itself

Give each section a short question, one or two sentences covering **why it matters** and **how it was measured**, then a caption explaining **what to look for**. Define terms where they are first used. Put exact formulas, eligibility rules, and study citations under **How this is measured**. Keep applied cutoffs next to the results they explain.

| Section | What the reader should learn |
| --- | --- |
| Length and composition | Which loci contain unusually short or long sequence versions? Compare lengths with the most common length for that locus, and review unusual counts rather than assuming a defect. GC percentage describes the share of A/C/G/T bases that are G or C; it is not a quality score. |
| Coding quality and diversity | Which sequence versions can encode a protein, and how many different proteins do they encode? Different DNA versions may encode the same protein. One allele can trigger more than one coding problem. |
| Within-locus alignment | Where do versions of the same locus differ? Align them so corresponding positions can be compared. Read base substitutions and gaps separately; a missing measurement is not zero variation. |
| Between-locus similarity | Could sequences assigned to different loci be easily confused? Compare a selected sequence per locus at DNA and protein level. Read identity together with coverage: a short identical stretch is not a full-length match. A flag is not proof of gene duplication. |
| Representative coverage | How well does one selected allele stand in for the measurable proteins at its locus? Compare each protein match with the selected protein's self-match. Review low coverage and cross-locus matches separately. A linked group does not imply that every pair matches. |

## 3. Replace wide tables with focused views

Keep the locus or locus pair fixed on the left. Group neighboring columns by question and keep numeric values sortable. Default to the columns below; show supporting measurements only in named detail views or the full ZIP.

| View | Default columns, in reading order | Details or export only |
| --- | --- | --- |
| Length and composition | Locus, allele records, most common length (bp), below 80%, above 120%, GC % | Mean length, tied modes, frequent lengths, GC base counts |
| Coding quality and diversity | Locus, allele records, valid coding alleles, distinct proteins, coding problems counted | Problem categories; omit repeated length-outlier columns from this view |
| Alignment | Locus; **DNA:** variable sites, comparable sites, gap %; **Protein:** gap %, screening flag; status by sequence type | Sequence counts, alignment lengths, raw gap counts, error diagnostics |
| Flagged locus pairs | Locus pair, reason flagged; **DNA:** identity %, aligned bp; **Protein:** identity % | Match direction, supplementary score ratio, raw scores, allele IDs, and the broader list of all reported hits |
| Representative coverage | Locus, covered alleles, measurable alleles, coverage %, status | Invalid or unevaluable counts, no hit vs. below-cutoff hit, score evidence |
| Cross-locus protein links | Group and member preview, locus count, direct link count; a separate pair view shows the two loci and their highest score ratio | Full membership, match direction, supporting allele IDs and raw scores |

Use real result statuses where available. Distinguish zero, no reported match, unavailable, failed, and not run. Say “showing X of Y” for bounded previews and name where to get the full data. Avoid CSV downloads that silently contain only a preview.

## 4. Keep provenance out of the default reading path

Use one closed **Run provenance** panel for the source archive, provider and citation, tool versions, methods used, and cache reuse. Make missing source records explicit inside that panel and in the ZIP. Distinguish current settings from settings recorded for available results. Operational cache controls belong under **Advanced settings**; short warnings about wait time and clearing the cache still belong with the affected actions.

Keep the ZIP lazy: render its button without hashing files or starting tools. On download, include the existing `INDEX.md`, `manifest.json`, `input_provenance.json`, checksums, and available full result files. See [the bundle file contract](fair-outputs.md). No measurement, cache-key, or artifact format changes are needed for this rewrite.

## Acceptance checks

- A first-time reader can point to what each analysis checks, why it is useful, and what a flagged or blank result means. Default tables fit a laptop-width layout and work by keyboard.
- Test no selection, static-only, a single optional check, and all checks with failed or unavailable loci. Opening details and changing screening cutoffs must not start MAFFT or BLAST.
- Confirm run provenance starts closed, previews are labeled, and ZIP contents agree with the reported stages. Run Marimo checks plus the interface, chart, overview, and export tests on small synthetic fixtures.
