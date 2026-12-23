# Evidence for open decisions

Measured on the default presets for GENCODE v47. Script: `scripts/validation/decisions.py`. Nothing here changes a default.

## DisGeNET phenotypes beside HPO (C3)

[c3_phenotypes.tsv](c3_phenotypes.tsv). Of the 272 DisGeNET phenotype terms, 58 share a name with a kept HPO term, and
those pairs have a median Jaccard similarity of 0.06: HPO collects genes of Mendelian disorders with the sign, DisGeNET
genes studied for it. The phenotype terms hold 294 genes that no other term of the preset has, and the 207 group terms
96. The two sources do not replace each other; the data give no reason to drop either.

## Consensus sets (C6)

[c6_consensus.tsv](c6_consensus.tsv). 622 names are kept from at least two sources; for 317 of them, 10 or more genes
appear in two sources. These cover 43 of the 56 diseases of the acceptance list. Missing are, among others, type 1 and
type 2 diabetes, stroke and Crohn disease, at least partly because the sources name them differently (DisGeNET has "Diabetes Mellitus,
Non-Insulin-Dependent"). A
consensus collection would therefore need the identifiers of `term_labels.tsv`, not names, and would still leave out
common diseases. It is not built.

## Size limits (A4)

[a4_size_limits.tsv](a4_size_limits.tsv): terms within each pair of limits, before redundancy removal.

| Preset | 10–500 (now) | 15–500 | 10–600 | 10–1,000 | 10–2,000 |
|---|---|---|---|---|---|
| pathways | 7,758 | 6,212 | 7,810 | 7,936 | 8,042 |
| function_location | 1,852 | 1,393 | 1,870 | 1,915 | 1,953 |
| disease_phenotype | 8,171 | 6,411 | 8,257 | 8,387 | 8,494 |
| cancer_programs | 399 | 398 | 399 | 399 | 399 |

Among the 24,682 genes with a mean count of at least 10 in GTEx thyroid, 94% of kept terms still have 10 genes. Of the terms
with 10 to 14 genes, 74 to 78% do, so a minimum of 15 would mostly remove terms that remain testable: 20% of pathways
to avoid a loss of 6%. Raising the upper limit to 600 returns 52 pathway terms, among them mRNA processing and Cell Cycle
Mitotic. **Suggestion:** keep 10; `alien subset` and `qc/universe_summary.tsv` deal with fragile terms per data set. An
upper limit of 600 is defensible for pathways, at the price of new term lists.
