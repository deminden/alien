# GTEx Thyroid Sex Contrast

GTEx v11 thyroid samples were contrasted by sex using DESeq2 on raw counts, adjusting for age group, Hardy death class, RNA integrity, tissue ischemic time, and sequencing center. Genes were ranked by the Wald statistic for Female vs Male and tested against three ALIEN GTEx/Gencode GMT collections with multilevel rsfgsea: pathways, disease/phenotype, and function/location. The cancer-programme and cell-line collections are not used for normal tissue.

- Samples: 683 total (224 Female, 459 Male).
- Tested universe: the 65295 genes with at least 10 reads summed over all samples and a finite DESeq2 Wald statistic; gene sets are restricted to these genes before testing, and genes outside them are never in a leading edge.
- DESeq2 design: `~ AGE + DTHHRDY + SMRIN + SMTSISCH + SMCENTER + sex`; numeric covariates centred and scaled.
- GMT files under `results/alien_outputs`: `pathways/gmt/gtex_v11_gencode47.gmt`, `disease_phenotype/gmt/gtex_v11_gencode47.gmt`, `function_location/gmt/gtex_v11_gencode47.gmt`.
- Licence of the DisGeNET terms: CC BY-NC-SA 4.0 (DisGeNET v7.0): non-commercial use, share alike, cite DisGeNET with its version.
- rsfgsea: `rsfgsea` in multilevel mode.
- Direction: positive NES means Female > Male; negative NES means Male > Female.

## Main Result

FDR-significant enrichment was present in 3 of 3 collections. The broadest signal was in `Pathways` (173 Female > Male terms, 4 Male > Female terms), with the larger directional count in Female > Male sets.

## Data Products

- DESeq2 table: [gtex_thyroid_female_vs_male_deseq2.tsv](../../../../results/sex_contrast/gtex_thyroid/tables/gtex_thyroid_female_vs_male_deseq2.tsv)
- Rank file: [gtex_thyroid_female_vs_male.ranks.tsv](../../../../results/sex_contrast/gtex_thyroid/ranks/gtex_thyroid_female_vs_male.ranks.tsv)

## Collection Summary

The figure below gives a collection-level view of significant enrichment. Detailed term-level results are shown in the tables; figures are limited to the clearest thyroid immune and autoimmune examples.

![collection_significance.png](collection_significance.png)

Collection | Tested terms | FDR <= 0.05 | Strongest Female > Male | Strongest Male > Female
--- | --- | --- | --- | ---
Pathways | 7623 | 177 | Reactome: Immunoregulatory interactions between a Lymphoid and a non-Lymphoid... (NES 2.63, FDR 1.66e-16) | GOBP: CELLULAR PROCESS INVOLVED IN REPRODUCTION IN MULTICELLULAR ORGANISM (NES -1.94, FDR 0.00735)
Disease/phenotype | 7929 | 170 | HPO: Abnormal lymphocyte morphology (NES 2.18, FDR 6.2e-07) | Jensen Diseases Experimental: AUTISTIC DISORDER (NES -2.33, FDR 2.84e-06)
Function/location | 1823 | 18 | GOCC: IMMUNOGLOBULIN COMPLEX (NES 2.8, FDR 7.01e-27) | GOCC: AXONEME (NES -2.23, FDR 0.0104)

Terms at FDR <= 0.05 within each collection, and after one Benjamini-Hochberg correction over all 17375 tests of all collections:

| Collection | Tests | FDR within collection | FDR across collections |
| --- | --- | --- | --- |
| Pathways | 7623 | 177 | 173 |
| Disease/phenotype | 7929 | 170 | 169 |
| Function/location | 1823 | 18 | 24 |

## Enrichment Results

### Pathways

- GMT: `results/alien_outputs/pathways/gmt/gtex_v11_gencode47.gmt`.
- rsfgsea table: [gtex_thyroid_pathways_female_vs_male_rsfgsea.tsv](../../../../results/sex_contrast/gtex_thyroid/tables/gtex_thyroid_pathways_female_vs_male_rsfgsea.tsv)
- Tested 7623 terms; 177 had FDR <= 0.05.
- Strongest Female > Male signal: Reactome: Immunoregulatory interactions between a Lymphoid and a non-Lymphoid... (NES 2.63, FDR 1.66e-16).
- Strongest Male > Female signal: GOBP: CELLULAR PROCESS INVOLVED IN REPRODUCTION IN MULTICELLULAR ORGANISM (NES -1.94, FDR 0.00735).

Top enrichment rows:

Source | Collection | Term | NES | P value | FDR | Genes
--- | --- | --- | --- | --- | --- | ---
MSigDB | Reactome | Immunoregulatory interactions between a Lymphoid and a non-Lymphoid cell | 2.626 | 2.172e-20 | 1.656e-16 | 185
MSigDB | GOBP | IMMUNE RESPONSE REGULATING CELL SURFACE RECEPTOR SIGNALING PATHWAY | 2.269 | 4.091e-19 | 1.559e-15 | 401
MSigDB | GOBP | ANTIGEN RECEPTOR MEDIATED SIGNALING PATHWAY | 2.402 | 1.812e-13 | 4.605e-10 | 220
MSigDB | Reactome | CD22 mediated BCR regulation | 2.609 | 6.844e-13 | 1.304e-09 | 61
MSigDB | Reactome | Antigen activates B Cell Receptor (BCR) leading to generation of second messengers | 2.548 | 7.566e-12 | 1.154e-08 | 86
MSigDB | Reactome | FCGR activation | 2.523 | 3.13e-11 | 3.608e-08 | 69
MSigDB | Reactome | Scavenging of heme from plasma | 2.522 | 3.313e-11 | 3.608e-08 | 69
MSigDB | GOBP | LEUKOCYTE MEDIATED CYTOTOXICITY | 2.287 | 6.811e-11 | 6.49e-08 | 154

Selected figure:

![pathways_immune_and_antigen_presentation_running_score.png](pathways_immune_and_antigen_presentation_running_score.png)

### Disease/phenotype

- GMT: `results/alien_outputs/disease_phenotype/gmt/gtex_v11_gencode47.gmt`.
- rsfgsea table: [gtex_thyroid_disease_phenotype_female_vs_male_rsfgsea.tsv](../../../../results/sex_contrast/gtex_thyroid/tables/gtex_thyroid_disease_phenotype_female_vs_male_rsfgsea.tsv)
- Tested 7929 terms; 170 had FDR <= 0.05.
- Strongest Female > Male signal: HPO: Abnormal lymphocyte morphology (NES 2.18, FDR 6.2e-07).
- Strongest Male > Female signal: Jensen Diseases Experimental: AUTISTIC DISORDER (NES -2.33, FDR 2.84e-06).

Top enrichment rows:

Source | Collection | Term | NES | P value | FDR | Genes
--- | --- | --- | --- | --- | --- | ---
MSigDB | HPO | Abnormal lymphocyte morphology | 2.181 | 7.816e-11 | 6.197e-07 | 263
Enrichr | Jensen Diseases Experimental | AUTISTIC DISORDER | -2.329 | 7.153e-10 | 2.836e-06 | 15
MSigDB | HPO | Abnormal T cell morphology | 2.298 | 3.475e-09 | 6.889e-06 | 133
MSigDB | HPO | Abnormal leukocyte physiology | 1.982 | 2.716e-09 | 6.889e-06 | 353
DisGeNET | DisGeNET | Rheumatoid Arthritis | 1.97 | 1.857e-08 | 2.775e-05 | 298
MSigDB | HPO | Abnormality of humoral immunity | 1.96 | 2.1e-08 | 2.775e-05 | 359
DisGeNET | DisGeNET | Autoimmune Diseases | 2.026 | 3.434e-08 | 3.89e-05 | 291
Enrichr | Jensen Diseases Curated | PRIMARY IMMUNODEFICIENCY DISEASE | 2.072 | 5.635e-08 | 5.038e-05 | 215

Selected figure:

![disease_phenotype_thyroid_disease_and_autoimmunity_running_score.png](disease_phenotype_thyroid_disease_and_autoimmunity_running_score.png)

### Function/location

- GMT: `results/alien_outputs/function_location/gmt/gtex_v11_gencode47.gmt`.
- rsfgsea table: [gtex_thyroid_function_location_female_vs_male_rsfgsea.tsv](../../../../results/sex_contrast/gtex_thyroid/tables/gtex_thyroid_function_location_female_vs_male_rsfgsea.tsv)
- Tested 1823 terms; 18 had FDR <= 0.05.
- Strongest Female > Male signal: GOCC: IMMUNOGLOBULIN COMPLEX (NES 2.8, FDR 7.01e-27).
- Strongest Male > Female signal: GOCC: AXONEME (NES -2.23, FDR 0.0104).

Top enrichment rows:

Source | Collection | Term | NES | P value | FDR | Genes
--- | --- | --- | --- | --- | --- | ---
MSigDB | GOCC | IMMUNOGLOBULIN COMPLEX | 2.799 | 3.846e-30 | 7.011e-27 | 170
MSigDB | GOMF | ANTIGEN BINDING | 2.686 | 5.158e-22 | 4.701e-19 | 167
MSigDB | GOCC | T CELL RECEPTOR COMPLEX | 2.476 | 7.758e-14 | 4.714e-11 | 139
MSigDB | GOMF | IMMUNE RECEPTOR ACTIVITY | 2.301 | 6.296e-11 | 2.643e-08 | 166
MSigDB | GOCC | PLASMA MEMBRANE SIGNALING RECEPTOR COMPLEX | 2.068 | 7.25e-11 | 2.643e-08 | 353
MSigDB | GOCC | EXTERNAL SIDE OF PLASMA MEMBRANE | 1.881 | 1.073e-07 | 3.259e-05 | 376
MSigDB | GOCC | MHC CLASS II PROTEIN COMPLEX | 1.96 | 7.621e-06 | 0.001985 | 15
MSigDB | GOMF | PEPTIDE ANTIGEN BINDING | 2.089 | 2.009e-05 | 0.004579 | 44

