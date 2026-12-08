# G1: does ALIEN improve the rank of a known target pathway?

**Answer: no measurable effect.** On the GEO2KEGG compendium, the target KEGG pathway ranks the same with ALIEN's
GMTs as with msigdbr as is or raw Enrichr; every difference is inside the spread of two fgsea runs on identical gene
sets. ALIEN does keep a few more of each target pathway's genes in the measured universe, but too few to move a rank.

## Design

- **Benchmark.** GSEABenchmarkeR 1.26.0 `geo2kegg`: 42 microarray datasets, each with a target KEGG disease pathway.
  Four targets are given as disease names and were mapped by hand (type 2 diabetes hsa04930, SLE hsa05322, Parkinson
  hsa05012, pancreatic cancer hsa05212); four datasets (ovarian neoplasms, COPD) have no KEGG disease pathway and are
  left out, leaving **38 datasets and 16 target pathways**. Probes were summarised to Entrez genes with `maPreproc` and
  tested with limma (`runDE`); genes are ranked by the limma t statistic.
- **Libraries**, all keyed by KEGG pathway ID so the target is found the same way in each:

  | Library | Source | Gene IDs |
  | --- | --- | --- |
  | `msigdbr_entrez` | msigdbr 26.1.1, MSigDB 2026.1 C2 CP:KEGG_LEGACY, as is | Entrez, the datasets' own IDs |
  | `msigdbr_symbol` | the same, `gene_symbol` column as is | symbols |
  | `alien_legacy` | ALIEN build of the same MSigDB release, size and redundancy filters off ([config](alien_kegg_mapping.yml)) | symbols |
  | `alien_legacy_default` | ALIEN with the default 10-500 size and Jaccard 0.85 filters ([config](alien_kegg_default.yml)) | symbols |
  | `enrichr_raw` | Enrichr KEGG_2021_Human as downloaded; names matched to KEGG IDs by the KEGG REST pathway list | symbols |
  | `alien_enrichr` | ALIEN build of the same Enrichr library | symbols |
  | `msigdbr_symbol_rerun` | `msigdbr_symbol` a second time | symbols |

  For symbol libraries, dataset Entrez IDs are converted with the HGNC complete set used by the ALIEN build, the same
  conversion for every library. The ALIEN builds drop four infection pathways through the curated exclusion list; none
  is a target.
- **Test.** fgsea (multilevel, `eps = 0`, size 10-500 within the universe). The outcome is the target's p-value rank
  divided by the number of tested pathways (0 = first, 1 = last). Libraries are compared pairwise on the same datasets
  with a Wilcoxon signed-rank test. The rerun pair measures run-to-run noise.

## Results

[summary.tsv](summary.tsv), [paired.tsv](paired.tsv), per dataset and library: [per_dataset.tsv](per_dataset.tsv).

| Library | Median relative rank | Mean | Target p < 0.05 |
| --- | --- | --- | --- |
| msigdbr_entrez | 0.317 | 0.346 | 20 / 38 |
| msigdbr_symbol | 0.320 | 0.345 | 20 / 38 |
| alien_legacy | 0.286 | 0.343 | 20 / 38 |
| alien_legacy_default | 0.310 | 0.342 | 19 / 38 |
| enrichr_raw | 0.450 | 0.386 | 17 / 38 |
| alien_enrichr | 0.440 | 0.384 | 18 / 38 |
| msigdbr_symbol_rerun | 0.304 | 0.341 | 21 / 38 |

| Comparison | Better | Worse | Same | Wilcoxon p |
| --- | --- | --- | --- | --- |
| rerun vs msigdbr_symbol (noise) | 18 | 7 | 13 | 0.082 |
| alien_legacy vs msigdbr_symbol | 20 | 18 | 0 | 0.25 |
| alien_legacy vs msigdbr_entrez | 15 | 23 | 0 | 0.92 |
| alien_legacy_default vs alien_legacy | 11 | 15 | 12 | 0.87 |
| alien_enrichr vs enrichr_raw | 18 | 16 | 4 | 0.56 |

**Gene retention.** For 12 of the 16 targets the three MSigDB variants put the same number of target genes in the
universe. For the other four (hsa05010, hsa05012, hsa05016, hsa05322), symbols as is lose 2 genes per pathway that
ALIEN recovers, matching the Entrez route, and ALIEN's Enrichr build recovers 2-8 more genes than raw Enrichr. These
are renamed symbols that the datasets measure but the upstream lists spell with an old name.

## Reading

- The KEGG pathway lists are old and well curated, so updated symbols touch few members; with 38 datasets the study
  can only detect large effects, and the noise pair is about as far apart as any other pair.
- MSigDB beats Enrichr's KEGG 2021 by about 0.04 in mean relative rank in both raw and ALIEN form. That is a property
  of the libraries (Enrichr's 2021 pathways are larger and more numerous), not of ALIEN.
- What ALIEN changes, measured elsewhere, is coverage and consistency: genes kept in non-symbol namespaces
  ([g1_equivalence](../g1_equivalence/README.md)), annotation matching ([g1_version_sensitivity](../g1_version_sensitivity/README.md))
  and the audit trail. This benchmark gives no evidence that those make a target pathway rank higher.

## Not covered

- Only KEGG targets; GSEABenchmarkeR's MalaCards relevance rankings for GO were not used.
- Microarray data with Entrez features. RNA-seq with Ensembl IDs, where annotation matching matters most, has no
  comparable benchmark with known targets here.

## Reproduce

```bash
alien fetch docs/validation/g1_benefit/alien_kegg_mapping.yml
alien build docs/validation/g1_benefit/alien_kegg_mapping.yml
alien build docs/validation/g1_benefit/alien_kegg_default.yml
curl -s https://rest.kegg.jp/list/pathway/hsa > kegg_hsa.tsv
Rscript scripts/validation/g1_benefit.R results/g1_benefit/mapping results/g1_benefit/default \
  data/alien_sources/enrichr/KEGG_2021_Human.gmt data/alien_sources/hgnc/hgnc_complete_set.txt kegg_hsa.tsv out
```

Versions: [versions.txt](versions.txt). The KEGG REST list was retrieved on 2026-12-08.
