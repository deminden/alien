# G1: annotation-version sensitivity

The pathways preset built against plain GENCODE v29, v39 and v47 (no output-gene list), compared term by term with v47
by Jaccard of Ensembl IDs ([pathways.tsv](pathways.tsv)):

| Target | Terms | Memberships | Genes | Terms identical to v47 | Jaccard < 0.95 |
|---|---|---|---|---|---|
| GENCODE v29 | 7,688 | 474,563 | 17,320 | 7,238 | 57 |
| GENCODE v39 | 7,688 | 475,079 | 17,336 | 7,475 | 37 |
| GENCODE v47 | 7,688 | 474,185 | 17,345 | 7,688 | 0 |

Three terms differ between v29 and v47 and two between v39 and v47 (a size-limit crossing). Annotation matching moves
few genes for MSigDB collections, which carry their own Ensembl IDs; its value is that every written ID exists in the
annotation the expression data were quantified with. The recount3 v29 target with its output-gene list differs more,
because of the alternate-haplotype copies in that list (A3 addendum).

**Not done: the benefit study.** Ranking a known target pathway on a benchmark compendium (GSEABenchmarkeR) with ALIEN
GMTs, msigdbr as is and raw Enrichr libraries was not run: it needs the compendium's expression data and an R
analysis environment that this work did not set up. Whether ALIEN's GMTs improve target-term ranks is therefore not
shown.
