# B1d: same-named terms from different sources

**Method.** `term_manifest` gains `name_group`: a normalized name (source prefix such as `HP_` or `REACTOME_`
dropped, case and punctuation ignored, a short MeSH-style inversion such as "Cardiomyopathy, Dilated" read back)
filled in when terms from two or more source tags share it. `scripts/validation/b1d_name_groups.py` compares the
gene sets of every cross-source pair within a group among kept terms (GENCODE v47; [summary.tsv](summary.tsv),
[pairs.tsv](pairs.tsv)).

**Result.**

| Preset | Name groups | Terms in groups | Cross-source pairs | Median Jaccard | Pairs at Jaccard ≥ 0.5 / 0.7 / 0.9 (terms one rule would remove) |
|---|---|---|---|---|---|
| disease_phenotype | 2,218 | 3,768 | 1,790 | 0.18 | 171 / 24 / 0 |
| pathways | 100 | 182 | 89 | 0.14 | 4 / 1 / 0 |
| cell_line_signatures | 16 | 28 | 12 | 0.01 | 0 / 0 / 0 |

Same-named terms from different sources mostly disagree: "Abdominal pain" from HPO and DisGeNET, "Apoptosis" from
Reactome and WikiPathways and the same cell line in CCLE and NCI-60 are different gene sets built by different
methods. Keeping one per name would discard real information in most groups; the few near-copies (Jaccard ≥ 0.9:
none) are already handled by the redundancy step.

**Decision.** `name_group` links them for the reader; no option drops one of a pair.
