# Immune genes in female and male lung tumours

Is the immune signal in the TCGA lung example a sex difference, or smoking, stage and tumour content? 930 patients with
LUAD or LUSC, one sample each, all covariates recorded. Labels were shuffled 200 times within project and smoking group,
and rsdeseq2 refitted the model each time. Script: `scripts/validation/tcga_sex_models.py`; all scores:
[immune.tsv](immune.tsv); balance of the groups: [patients.tsv](patients.tsv).

The main test was fixed before these fits: the core immune score (454 genes that occur in at least 20 pathways named for
immune processes) in the full model, two-sided.

| Model | Patients | z against shuffles | p |
|---|---|---|---|
| project, age | 930 | 2.0 | 0.050 |
| + smoking, stage | 930 | 2.3 | 0.030 |
| **+ tumour nuclei (main test)** | 930 | 2.3 | **0.020** |
| full model, LUAD only | 461 | 1.8 | 0.060 |
| full model, LUSC only | 469 | 1.9 | 0.070 |

**Reading.** Core immune genes are higher in female tumours. Adjustment does not remove the difference, and it has the
same direction and a similar size in both cancer types, neither significant alone. Women in LUAD were more often never
smokers (19.5% against 8.1%) and in stage I (60% against 49%).

**Limits.** The question was asked after the signal had been seen in largely the same patients, so this is exploratory
and needs another cohort. The score over all 4,311 immune genes is weaker (p 0.065). Bulk expression cannot separate
more immune cells from more expression per cell. Immune cells lower the percentage of tumour nuclei, so adjusting for it
may remove part of an effect; the slide estimate is also coarse. Pack-years are missing for many patients and were not
used. No single pathway passes FDR 0.05 by label permutation.
