# Cluster levels and representatives

What the levels in `metadata/term_clusters.tsv.gz` do to the four default presets on GENCODE v47, and which term should
represent a cluster. Script: `scripts/validation/b2_clusters.py`; all rules and orders: [levels.tsv](levels.tsv).

A term joins the best-ranked representative it is similar to, so members are always similar to their own representative
and unrelated terms are not chained. Similar means:

| Level | Rule |
|---|---|
| `near_copy` | Jaccard ≥ 0.7 |
| `family` | Jaccard ≥ 0.5, or 90% of the smaller term inside a term up to five times larger |
| `theme` | Jaccard ≥ 0.5, or 90% of the smaller term inside any larger term |

Clusters, with ALIEN's representative order (source priority, then the larger term):

| Preset | Terms | near_copy | family | theme |
|---|---|---|---|---|
| pathways | 7,688 | 6,717 | 3,747 (49%) | 2,022 (26%) |
| function_location | 1,838 | 1,667 | 1,093 (59%) | 647 (35%) |
| disease_phenotype | 7,940 | 7,368 | 5,463 (69%) | 3,949 (50%) |
| cancer_programs | 399 | 396 | 380 (95%) | 378 (95%) |

Representatives alone:

| Preset | Level | Genes covered | Still nested in another representative | Median size |
|---|---|---|---|---|
| pathways | family | 99.9% | 48% | 29 |
| pathways | theme | 99.7% | 0% | 49 |
| disease_phenotype | family | 99.7% | 24% | 27 |
| disease_phenotype | theme | 98.9% | 0% | 34 |

**Representative order.** Preferring terms of 30 to 150 genes, or the smaller term, gives more specific representatives
but loses genes: at `theme` in pathways, 96.0% and 88.5% are covered against 99.7%, with 2,863 and 3,485 clusters
against 2,022. ALIEN's order is kept.

**Read by eye** (the largest clusters of pathways and disease_phenotype). `family` clusters hold what their name says: the
FGFR cascades under Signaling by FGFR, polydactylies under Polydactyly. `theme` clusters are often only gene overlap:
glioblastoma falls under "abnormal large intestine morphology", acidosis and ketonuria under one homeostasis term with
unrelated deficiencies. Use `family` to group results for reading; use `theme` to count, not to name findings.

**Consequence for a slim gene-set list.** The target was at most 40% of the terms, 99% of the genes and under 20% nested.
`theme` meets it for pathways and function_location and `family` for none of the presets, but `theme` representatives
are broad and mislabel their members. No slim list is written by default. `outputs.slim` writes the representatives of a
chosen level beside the full list.
