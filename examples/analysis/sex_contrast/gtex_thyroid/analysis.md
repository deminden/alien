# GTEx Thyroid Sex Contrast

GTEx v11 thyroid samples were contrasted by sex using DESeq2 on raw counts, adjusting for age group, Hardy death class, RNA integrity, tissue ischemic time, and sequencing center. Genes were ranked by the Wald statistic for Female vs Male and tested against three ALIEN GTEx/Gencode GMT collections with multilevel rsfgsea: pathways, disease/phenotype, and function/location. The cancer-programme and cell-line collections are not used for normal tissue.

- Samples: 683 total (224 Female, 459 Male).
- Tested universe: the 65295 genes with at least 10 reads summed over all samples and a finite DESeq2 Wald statistic; gene sets are restricted to these genes before testing, and genes outside them are never in a leading edge.
- DESeq2 design: `~ AGE + DTHHRDY + SMRIN + SMTSISCH + SMCENTER + sex`.
- GMT files under `results/alien_outputs`: `pathways/gmt/gtex_v11_gencode47.gmt`, `disease_phenotype/gmt/gtex_v11_gencode47.gmt`, `function_location/gmt/gtex_v11_gencode47.gmt`.
- Licence of the DisGeNET terms: CC BY-NC-SA 4.0 (DisGeNET v7.0): non-commercial use, share alike, cite DisGeNET with its version.
- rsfgsea: `rsfgsea` in multilevel mode.
- Direction: positive NES means Female > Male; negative NES means Male > Female.

## Main Result

FDR-significant enrichment was present in 3 of 3 collections. The broadest signal was in `Disease/phenotype` (257 Female > Male terms, 13 Male > Female terms), with the larger directional count in Female > Male sets.

## Data Products

- DESeq2 table: [gtex_thyroid_female_vs_male_deseq2.tsv](../../../../results/sex_contrast/gtex_thyroid/tables/gtex_thyroid_female_vs_male_deseq2.tsv)
- Rank file: [gtex_thyroid_female_vs_male.ranks.tsv](../../../../results/sex_contrast/gtex_thyroid/ranks/gtex_thyroid_female_vs_male.ranks.tsv)

## Collection Summary

The figure below gives a collection-level view of significant enrichment. Detailed term-level results are shown in the tables; figures are limited to the clearest thyroid immune and autoimmune examples.

![collection_significance.png](collection_significance.png)

Collection | Tested terms | FDR <= 0.05 | Strongest Female > Male | Strongest Male > Female
--- | --- | --- | --- | ---
Pathways | 7623 | 247 | GOBP: IMMUNE RESPONSE REGULATING CELL SURFACE RECEPTOR SIGNALING PATHWAY (NES 2.21, FDR 5.76e-16) | GOBP: CELLULAR PROCESS INVOLVED IN REPRODUCTION IN MULTICELLULAR ORGANISM (NES -1.91, FDR 0.00562)
Disease/phenotype | 7929 | 270 | HPO: Abnormal lymphocyte morphology (NES 2.15, FDR 1.13e-09) | Jensen Diseases Experimental: AUTISTIC DISORDER (NES -2.33, FDR 2.95e-06)
Function/location | 1823 | 26 | GOCC: T CELL RECEPTOR COMPLEX (NES 2.5, FDR 2.04e-13) | GOCC: AXONEME (NES -2.23, FDR 0.00445)

Terms at FDR <= 0.05 within each collection, and after one Benjamini-Hochberg correction over all 17375 tests of all collections:

| Collection | Tests | FDR within collection | FDR across collections |
| --- | --- | --- | --- |
| Pathways | 7623 | 247 | 247 |
| Disease/phenotype | 7929 | 270 | 260 |
| Function/location | 1823 | 26 | 31 |

## Enrichment Results

### Pathways

- GMT: `results/alien_outputs/pathways/gmt/gtex_v11_gencode47.gmt`.
- rsfgsea table: [gtex_thyroid_pathways_female_vs_male_rsfgsea.tsv](../../../../results/sex_contrast/gtex_thyroid/tables/gtex_thyroid_pathways_female_vs_male_rsfgsea.tsv)
- Tested 7623 terms; 247 had FDR <= 0.05.
- Strongest Female > Male signal: GOBP: IMMUNE RESPONSE REGULATING CELL SURFACE RECEPTOR SIGNALING PATHWAY (NES 2.21, FDR 5.76e-16).
- Strongest Male > Female signal: GOBP: CELLULAR PROCESS INVOLVED IN REPRODUCTION IN MULTICELLULAR ORGANISM (NES -1.91, FDR 0.00562).

Top enrichment rows:

Source | Collection | Term | NES | P value | FDR | Genes
--- | --- | --- | --- | --- | --- | ---
MSigDB | GOBP | IMMUNE RESPONSE REGULATING CELL SURFACE RECEPTOR SIGNALING PATHWAY | 2.209 | 7.56e-20 | 5.763e-16 | 401
MSigDB | GOBP | ANTIGEN RECEPTOR MEDIATED SIGNALING PATHWAY | 2.33 | 3.899e-16 | 1.486e-12 | 220
MSigDB | GOBP | LEUKOCYTE MEDIATED CYTOTOXICITY | 2.305 | 6.244e-14 | 1.587e-10 | 154
MSigDB | GOBP | LEUKOCYTE CELL CELL ADHESION | 2.013 | 1.234e-13 | 2.352e-10 | 436
MSigDB | GOBP | T CELL RECEPTOR SIGNALING PATHWAY | 2.329 | 4.274e-13 | 6.516e-10 | 161
MSigDB | GOBP | LYMPHOCYTE DIFFERENTIATION | 1.968 | 5.214e-13 | 6.625e-10 | 454
MSigDB | GOBP | REGULATION OF T CELL ACTIVATION | 1.995 | 6.535e-13 | 7.116e-10 | 402
MSigDB | GOBP | REGULATION OF IMMUNE EFFECTOR PROCESS | 1.98 | 8.622e-13 | 8.215e-10 | 404

Selected figure:

![pathways_immune_and_antigen_presentation_running_score.png](pathways_immune_and_antigen_presentation_running_score.png)

### Disease/phenotype

- GMT: `results/alien_outputs/disease_phenotype/gmt/gtex_v11_gencode47.gmt`.
- rsfgsea table: [gtex_thyroid_disease_phenotype_female_vs_male_rsfgsea.tsv](../../../../results/sex_contrast/gtex_thyroid/tables/gtex_thyroid_disease_phenotype_female_vs_male_rsfgsea.tsv)
- Tested 7929 terms; 270 had FDR <= 0.05.
- Strongest Female > Male signal: HPO: Abnormal lymphocyte morphology (NES 2.15, FDR 1.13e-09).
- Strongest Male > Female signal: Jensen Diseases Experimental: AUTISTIC DISORDER (NES -2.33, FDR 2.95e-06).

Top enrichment rows:

Source | Collection | Term | NES | P value | FDR | Genes
--- | --- | --- | --- | --- | --- | ---
MSigDB | HPO | Abnormal lymphocyte morphology | 2.152 | 1.422e-13 | 1.127e-09 | 263
MSigDB | HPO | Abnormal T cell morphology | 2.255 | 4.718e-13 | 1.871e-09 | 133
DisGeNET | DisGeNET | Rheumatoid Arthritis | 2.003 | 2.148e-11 | 5.678e-08 | 298
MSigDB | HPO | Abnormal B cell morphology | 2.22 | 5.876e-11 | 7.789e-08 | 112
MSigDB | HPO | Abnormal lymphocyte count | 2.009 | 5.177e-11 | 7.789e-08 | 209
DisGeNET | DisGeNET | Autoimmune Diseases | 2.001 | 7.859e-11 | 7.789e-08 | 291
MSigDB | HPO | Abnormal leukocyte physiology | 1.934 | 7.099e-11 | 7.789e-08 | 353
MSigDB | HPO | Abnormality of humoral immunity | 1.9 | 7.761e-11 | 7.789e-08 | 359

Selected figure:

![disease_phenotype_thyroid_disease_and_autoimmunity_running_score.png](disease_phenotype_thyroid_disease_and_autoimmunity_running_score.png)

### Function/location

- GMT: `results/alien_outputs/function_location/gmt/gtex_v11_gencode47.gmt`.
- rsfgsea table: [gtex_thyroid_function_location_female_vs_male_rsfgsea.tsv](../../../../results/sex_contrast/gtex_thyroid/tables/gtex_thyroid_function_location_female_vs_male_rsfgsea.tsv)
- Tested 1823 terms; 26 had FDR <= 0.05.
- Strongest Female > Male signal: GOCC: T CELL RECEPTOR COMPLEX (NES 2.5, FDR 2.04e-13).
- Strongest Male > Female signal: GOCC: AXONEME (NES -2.23, FDR 0.00445).

Top enrichment rows:

Source | Collection | Term | NES | P value | FDR | Genes
--- | --- | --- | --- | --- | --- | ---
MSigDB | GOCC | T CELL RECEPTOR COMPLEX | 2.498 | 1.118e-16 | 2.038e-13 | 139
MSigDB | GOCC | PLASMA MEMBRANE SIGNALING RECEPTOR COMPLEX | 2.066 | 3.604e-13 | 3.285e-10 | 353
MSigDB | GOMF | IMMUNE RECEPTOR ACTIVITY | 2.314 | 1.896e-12 | 1.152e-09 | 166
MSigDB | GOCC | IMMUNOGLOBULIN COMPLEX | 2.185 | 5.502e-11 | 2.508e-08 | 170
MSigDB | GOCC | EXTERNAL SIDE OF PLASMA MEMBRANE | 1.832 | 2.193e-08 | 7.995e-06 | 376
MSigDB | GOMF | PATTERN RECOGNITION RECEPTOR ACTIVITY | 2.113 | 6.124e-08 | 1.595e-05 | 53
MSigDB | GOMF | ANTIGEN BINDING | 2.083 | 5.884e-08 | 1.595e-05 | 167
MSigDB | GOMF | PEPTIDE ANTIGEN BINDING | 2.103 | 7.545e-08 | 1.719e-05 | 44

