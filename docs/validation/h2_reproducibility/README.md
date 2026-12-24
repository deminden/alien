# The same contrast in two cohorts

Female against male in GTEx thyroid (683 samples, GENCODE v47) and TCGA lung (930 patients, GENCODE v29), ranked by the
DESeq2 statistic of the bundled examples and tested with rsfgsea. The table compares the normalized enrichment scores of
the terms tested in both. "Measured in both" keeps the genes with a mean normalized count of at least 10 in each cohort.
Script: `scripts/validation/h2_reproducibility.py`; [agreement.tsv](agreement.tsv).

| Preset | Terms tested in one cohort only, all genes → measured in both | Spearman of NES, all genes → measured | Same direction |
|---|---|---|---|
| pathways | 41 → 2 | 0.464 → 0.454 | 64% → 64% |
| function_location | 13 → 1 | 0.409 → 0.375 | 65% → 62% |
| disease_phenotype | 13 → 1 | 0.347 → 0.368 | 60% → 61% |
| cancer_programs | 0 → 0 | 0.410 → 0.447 | 64% → 63% |

**Reading.** A shared universe makes the tested terms the same. It does not make two cohorts agree more on the scores,
and neither does testing only `family` representatives (differences up to 0.034). The tissues differ, one is tumour, and
the contrast is weak outside the sex chromosomes, so moderate agreement is expected.
