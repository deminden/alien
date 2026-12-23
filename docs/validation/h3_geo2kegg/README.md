# GEO2KEGG benchmark for NCBI Gene IDs and for cluster representatives

The design of [g1_benefit](../g1_benefit/README.md) repeated with two more libraries: `alien_ncbi`, an ALIEN build of
KEGG_LEGACY with an `ncbi_gene` target, tested on the datasets' own Entrez IDs with no conversion; and `alien_family`, the
`family` representatives of the default build, where a target that is not a representative takes its representative's rank.

| Comparison (38 datasets) | Better | Worse | Same | Median difference in relative rank | Wilcoxon p |
|---|---|---|---|---|---|
| rerun of the same sets (noise) | 16 | 12 | 10 | 0.0000 | 0.41 |
| alien_ncbi against msigdbr's Entrez sets | 14 | 24 | 0 | 0.0006 | 0.43 |
| alien_family against alien_legacy_default | 25 | 13 | 0 | −0.0048 | 0.058 |

**Reading.** The NCBI Gene ID namespace ranks targets like msigdbr's own Entrez sets. Testing representatives only (167 of
182 pathways) does not lose the target. It does not show a gain either: the difference is small, and a representative
can be a related pathway instead of the target itself. Only KEGG pathways are covered; GO and Reactome, where `family`
halves the list, have no such benchmark.

Tables: [summary.tsv](summary.tsv), [paired.tsv](paired.tsv), [per_dataset.tsv](per_dataset.tsv); script
`scripts/validation/g1_benefit.R`. fgsea p-values are permutation-based, so the older rows differ slightly from g1_benefit.
