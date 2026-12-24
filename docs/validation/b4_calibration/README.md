# What the gene sets give when there is nothing to find

**Answer.** Preranked enrichment calls many terms significant for a random split of the samples. Testing each term
against its own scores under shuffled labels holds the error rate. The cause is that genes of a set move together; it
is a property of the test, not of ALIEN's sets, and collapsing similar terms does not help.

Sex labels were shuffled 200 times within centre (GTEx thyroid, 683 samples) or project (TCGA lung, 998 samples), the
contrast refitted with rsdeseq2 and its covariates, and all four default presets tested. Script:
`scripts/validation/b4_calibration.py`.

## Preranked enrichment (rsfgsea)

Share of terms at FDR 0.05, mean over shuffles, against the real contrast:

| Preset | GTEx shuffled | GTEx real | TCGA shuffled | TCGA real |
|---|---|---|---|---|
| pathways | 14.5% | 2.0% | 6.5% | 10.8% |
| disease_phenotype | 9.7% | 1.5% | 3.4% | 5.9% |
| function_location | 12.8% | 0.5% | 6.7% | 8.1% |
| cancer_programs | 36.9% | 7.5% | 22.2% | 45.1% |

- Every shuffle gave at least one term in every preset.
- The real thyroid contrast gives fewer terms than most shuffles. We do not know why.
- `family` representatives behave the same (pathways 14.1% and 6.1%).
- `--method decor` (30 shuffles) lowers the mean to 1.3% and 1.1% for pathways, but every shuffle still gave a term.
- The gene statistics are also too large under shuffling: 8.3% (GTEx) and 15.2% (TCGA) of genes have p < 0.05.

## Each term against shuffled labels

`examples/analysis/label_permutation.py` compares a term's mean rank score with the same term's scores under shuffled
labels. To check it, each shuffle was tested as if it were the real contrast ([held_out.tsv](held_out.tsv)):

| Preset | Shuffles with any term at FDR 0.05, GTEx / TCGA | Real contrast, GTEx / TCGA |
|---|---|---|
| pathways | 6.0% / 3.5% | 0 / 0 |
| disease_phenotype | 4.0% / 5.5% | 2 / 1 |
| function_location | 5.0% / 5.5% | 0 / 0 |
| cancer_programs | 6.5% / 3.5% | 0 / 0 |

About 5% is expected. A shuffle that does give terms can give many (98 of 399 at most), because related terms move
together. The term found in both cohorts, Jensen "autistic disorder", has 8 Y-linked genes among 15.

## Checks and limits

- rsdeseq2 0.10.1 against DESeq2 1.46.0 on the real contrasts ([rsdeseq2_agreement.tsv](rsdeseq2_agreement.tsv)): the
  same 5,128 significant genes in GTEx; 8,158 shared of 8,220 and 8,174 in TCGA.
- The TCGA samples here come from 971 patients: 16 patients have two or three samples. The example has since been changed
  to one sample per patient; this table was not rerun.
- Two contrasts of one kind (sex, large cohorts, weak effect). A strong contrast in a small experiment was not tested,
  and label permutation needs enough samples to shuffle.
- Two term scores were compared on interim data. NES was dropped because it is bounded and separates less.

Files: [summary.tsv](summary.tsv), [runs.tsv.gz](runs.tsv.gz) (every shuffle), [genes.tsv](genes.tsv).
