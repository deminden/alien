# Analysis examples

R code and report walkthroughs behind the figures in the documentation: a female-versus-male contrast in GTEx
thyroid and TCGA lung, scored with GMTs built from the study configs in [examples/](../). The scripts build any
missing GMT with the `alien` CLI. They are examples, not part of the `bioalien` package, and are excluded from the
source distribution.

```bash
Rscript examples/analysis/gtex_thyroid_sex_contrast.R --help
Rscript examples/analysis/tcga_lung_sex_contrast.R --help
```

The scripts also test every term against shuffled sex labels ([label_permutation.py](label_permutation.py), 200 refits
with [rsdeseq2](https://github.com/deminden/rsdeseq2)), and the reports lead with that result: preranked enrichment
treats genes as independent and calls many terms significant for a random split of the same samples. It needs `rsdeseq2`
on the PATH and Python with numpy, pandas, scipy and pyarrow (`--python`). Fits are kept in the results directory, so an
interrupted run continues. `--permutations 0` skips it, and the report then says that its p-values are not calibrated.

The disease collection includes DisGeNET v7.0 terms, licensed CC BY-NC-SA 4.0 (non-commercial, share alike); the
reports say so.

In TCGA lung no single pathway passes, but immune genes taken together are higher in female tumours after adjusting for
smoking, stage and tumour content (exploratory, p 0.02): [details](../../docs/validation/tcga_sex_immune/README.md).

Reports: [GTEx thyroid](sex_contrast/gtex_thyroid/analysis.md), [TCGA lung](sex_contrast/tcga_lung/analysis.md).
