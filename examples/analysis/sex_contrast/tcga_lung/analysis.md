# TCGA Lung Cancer Sex Contrast

TCGA LUAD and LUSC primary tumors from recount3 were contrasted by sex using DESeq2 on raw counts, adjusting for cancer project and age at diagnosis. Genes were ranked by the Wald statistic for Female vs Male and tested against all four ALIEN TCGA GMT collections with multilevel rsfgsea.

- Projects: LUAD, LUSC.
- Sample type: Primary Tumor.
- Samples: 998 total (404 Female, 594 Male).
- Tested universe: the 53984 genes with at least 10 reads summed over all samples and a finite DESeq2 Wald statistic; gene sets are restricted to these genes before testing, and genes outside them are never in a leading edge.
- DESeq2 design: `~ project + age_at_diagnosis + sex`.
- GMT files under `results/alien_outputs`: `pathways/gmt/tcga_recount3_gencode29.gmt`, `disease_phenotype/gmt/tcga_recount3_gencode29.gmt`, `function_location/gmt/tcga_recount3_gencode29.gmt`, `cancer_programs/gmt/tcga_recount3_gencode29.gmt`.
- rsfgsea: `rsfgsea` in multilevel mode.
- Direction: positive NES means Female > Male; negative NES means Male > Female.

## Main Result

FDR-significant enrichment was present in 4 of 4 collections. The broadest signal was in `Pathways` (693 Female > Male terms, 491 Male > Female terms), with the larger directional count in Female > Male sets.

## Data Products

- DESeq2 table: [tcga_lung_female_vs_male_deseq2.tsv](../../../../results/sex_contrast/tcga_lung/tables/tcga_lung_female_vs_male_deseq2.tsv)
- Rank file: [tcga_lung_female_vs_male.ranks.tsv](../../../../results/sex_contrast/tcga_lung/ranks/tcga_lung_female_vs_male.ranks.tsv)

## Collection Summary

The figure below gives a collection-level view of significant enrichment. Detailed term-level results are shown in the tables; figures are limited to the clearest pathway and cancer-programme examples.

![collection_significance.png](collection_significance.png)

Collection | Tested terms | FDR <= 0.05 | Strongest Female > Male | Strongest Male > Female
--- | --- | --- | --- | ---
Pathways | 7672 | 1184 | GOBP: LEUKOCYTE PROLIFERATION (NES 2.19, FDR 1.87e-14) | Hallmark: E2F TARGETS (NES -2.58, FDR 1.03e-10)
Disease/phenotype | 11820 | 599 | Jensen Diseases Curated: PRIMARY IMMUNODEFICIENCY DISEASE (NES 2.19, FDR 9.38e-11) | DisGeNET: Spermatogenic Failure, Nonobstructive, Y-Linked (NES -2.4, FDR 8.56e-08)
Function/location | 1834 | 270 | GOCC: EXTERNAL SIDE OF PLASMA MEMBRANE (NES 2.32, FDR 4.38e-21) | GOMF: CATALYTIC ACTIVITY ACTING ON RNA (NES -2.16, FDR 2.38e-08)
Cancer programmes | 399 | 162 | C9: GENES CORRELATED WITH RHOA DELETION (NES 2.63, FDR 6.34e-30) | 3CA: GAVISH 3CA METAPROGRAM CD4 T CELLS CELL CYCLE (NES -2.39, FDR 1.45e-05)

Terms at FDR <= 0.05 within each collection, and after one Benjamini-Hochberg correction over all 21725 tests of all collections:

| Collection | Tests | FDR within collection | FDR across collections |
| --- | --- | --- | --- |
| Pathways | 7672 | 1184 | 1029 |
| Disease/phenotype | 11820 | 599 | 748 |
| Function/location | 1834 | 270 | 228 |
| Cancer programmes | 399 | 162 | 127 |

## Enrichment Results

### Pathways

- GMT: `results/alien_outputs/pathways/gmt/tcga_recount3_gencode29.gmt`.
- rsfgsea table: [tcga_lung_pathways_female_vs_male_rsfgsea.tsv](../../../../results/sex_contrast/tcga_lung/tables/tcga_lung_pathways_female_vs_male_rsfgsea.tsv)
- Tested 7672 terms; 1184 had FDR <= 0.05.
- Strongest Female > Male signal: GOBP: LEUKOCYTE PROLIFERATION (NES 2.19, FDR 1.87e-14).
- Strongest Male > Female signal: Hallmark: E2F TARGETS (NES -2.58, FDR 1.03e-10).

Top enrichment rows:

Source | Collection | Term | NES | P value | FDR | Genes
--- | --- | --- | --- | --- | --- | ---
MSigDB | GOBP | LEUKOCYTE PROLIFERATION | 2.194 | 2.431e-18 | 1.865e-14 | 347
MSigDB | Reactome | Immunoregulatory interactions between a Lymphoid and a non-Lymphoid cell | 2.409 | 5.136e-18 | 1.97e-14 | 187
MSigDB | GOBP | LEUKOCYTE CELL CELL ADHESION | 2.069 | 1.665e-17 | 4.259e-14 | 450
MSigDB | Hallmark | INTERFERON GAMMA RESPONSE | 2.358 | 2.271e-17 | 4.355e-14 | 199
MSigDB | GOBP | REGULATION OF LEUKOCYTE PROLIFERATION | 2.219 | 4.929e-17 | 7.563e-14 | 275
MSigDB | GOBP | IMMUNE RESPONSE REGULATING CELL SURFACE RECEPTOR SIGNALING PATHWAY | 2.081 | 9.602e-17 | 1.228e-13 | 411
MSigDB | GOBP | REGULATION OF T CELL ACTIVATION | 2.046 | 2.593e-15 | 2.842e-12 | 408
MSigDB | GOBP | POSITIVE REGULATION OF CELL ACTIVATION | 2.051 | 3.092e-15 | 2.965e-12 | 392

Selected figures:

![pathways_immune_and_antigen_presentation_running_score.png](pathways_immune_and_antigen_presentation_running_score.png)

![pathways_ribosomal_and_mitochondrial_programs_running_score.png](pathways_ribosomal_and_mitochondrial_programs_running_score.png)

### Disease/phenotype

- GMT: `results/alien_outputs/disease_phenotype/gmt/tcga_recount3_gencode29.gmt`.
- rsfgsea table: [tcga_lung_disease_phenotype_female_vs_male_rsfgsea.tsv](../../../../results/sex_contrast/tcga_lung/tables/tcga_lung_disease_phenotype_female_vs_male_rsfgsea.tsv)
- Tested 11820 terms; 599 had FDR <= 0.05.
- Strongest Female > Male signal: Jensen Diseases Curated: PRIMARY IMMUNODEFICIENCY DISEASE (NES 2.19, FDR 9.38e-11).
- Strongest Male > Female signal: DisGeNET: Spermatogenic Failure, Nonobstructive, Y-Linked (NES -2.4, FDR 8.56e-08).

Top enrichment rows:

Source | Collection | Term | NES | P value | FDR | Genes
--- | --- | --- | --- | --- | --- | ---
Enrichr | Jensen Diseases Curated | PRIMARY IMMUNODEFICIENCY DISEASE | 2.192 | 7.935e-15 | 9.379e-11 | 216
Enrichr | Jensen Diseases Curated | AUTOIMMUNE DISEASE | 2.222 | 9.882e-13 | 5.84e-09 | 170
Enrichr | DisGeNET | Common Variable Immunodeficiency | 2.21 | 3.006e-12 | 1.184e-08 | 150
MSigDB | HPO | Abnormal paranasal sinus morphology | 2.112 | 5.318e-12 | 1.571e-08 | 199
MSigDB | HPO | Abnormal pulmonary thoracic imaging finding | 2.146 | 1.187e-11 | 2.805e-08 | 166
Enrichr | Jensen Diseases Curated | AUTOIMMUNE DISEASE OF MUSCULOSKELETAL SYSTEM | 2.173 | 4.051e-11 | 7.981e-08 | 140
Enrichr | DisGeNET | Spermatogenic Failure, Nonobstructive, Y-Linked | -2.404 | 5.072e-11 | 8.565e-08 | 16
MSigDB | HPO | Abnormal nasopharynx morphology | 2.036 | 9.144e-11 | 1.351e-07 | 203

### Function/location

- GMT: `results/alien_outputs/function_location/gmt/tcga_recount3_gencode29.gmt`.
- rsfgsea table: [tcga_lung_function_location_female_vs_male_rsfgsea.tsv](../../../../results/sex_contrast/tcga_lung/tables/tcga_lung_function_location_female_vs_male_rsfgsea.tsv)
- Tested 1834 terms; 270 had FDR <= 0.05.
- Strongest Female > Male signal: GOCC: EXTERNAL SIDE OF PLASMA MEMBRANE (NES 2.32, FDR 4.38e-21).
- Strongest Male > Female signal: GOMF: CATALYTIC ACTIVITY ACTING ON RNA (NES -2.16, FDR 2.38e-08).

Top enrichment rows:

Source | Collection | Term | NES | P value | FDR | Genes
--- | --- | --- | --- | --- | --- | ---
MSigDB | GOCC | EXTERNAL SIDE OF PLASMA MEMBRANE | 2.322 | 2.391e-24 | 4.385e-21 | 380
MSigDB | GOCC | T CELL RECEPTOR COMPLEX | 2.597 | 2.923e-21 | 2.68e-18 | 142
MSigDB | GOMF | IMMUNE RECEPTOR ACTIVITY | 2.454 | 4.96e-18 | 2.274e-15 | 169
MSigDB | GOCC | PLASMA MEMBRANE SIGNALING RECEPTOR COMPLEX | 2.172 | 4.676e-18 | 2.274e-15 | 356
MSigDB | GOMF | ANTIGEN BINDING | 2.42 | 1.57e-17 | 5.758e-15 | 170
MSigDB | GOCC | IMMUNOGLOBULIN COMPLEX | 2.396 | 5.197e-17 | 1.589e-14 | 173
MSigDB | GOCC | AXONEME | 2.095 | 8.929e-13 | 2.339e-10 | 235
MSigDB | GOMF | CATALYTIC ACTIVITY ACTING ON RNA | -2.157 | 1.039e-10 | 2.381e-08 | 428

### Cancer programmes

- GMT: `results/alien_outputs/cancer_programs/gmt/tcga_recount3_gencode29.gmt`.
- rsfgsea table: [tcga_lung_cancer_programs_female_vs_male_rsfgsea.tsv](../../../../results/sex_contrast/tcga_lung/tables/tcga_lung_cancer_programs_female_vs_male_rsfgsea.tsv)
- Tested 399 terms; 162 had FDR <= 0.05.
- Strongest Female > Male signal: C9: GENES CORRELATED WITH RHOA DELETION (NES 2.63, FDR 6.34e-30).
- Strongest Male > Female signal: 3CA: GAVISH 3CA METAPROGRAM CD4 T CELLS CELL CYCLE (NES -2.39, FDR 1.45e-05).

Top enrichment rows:

Source | Collection | Term | NES | P value | FDR | Genes
--- | --- | --- | --- | --- | --- | ---
MSigDB | C9 | GENES CORRELATED WITH RHOA DELETION | 2.634 | 1.59e-32 | 6.343e-30 | 280
MSigDB | C9 | GENES CORRELATED WITH H3C2 DELETION | 2.342 | 3.65e-19 | 7.283e-17 | 249
MSigDB | C9 | GENES CORRELATED WITH MYB DELETION | 2.691 | 1.383e-17 | 1.84e-15 | 60
MSigDB | C9 | GENES CORRELATED WITH H3C3 DELETION | 2.447 | 1.59e-16 | 1.586e-14 | 159
MSigDB | C6 | RPS14 DN.V1 UP | 2.315 | 1.692e-15 | 1.35e-13 | 190
MSigDB | C9 | GENES CORRELATED WITH PIK3CD DELETION | 2.518 | 2.104e-12 | 1.399e-10 | 35
MSigDB | 3CA | GAVISH 3CA METAPROGRAM B CELLS MHC II | 2.475 | 4.607e-12 | 2.626e-10 | 50
MSigDB | 3CA | GAVISH 3CA METAPROGRAM ENDOTHELIAL INTERFERON | 2.439 | 2.159e-11 | 1.077e-09 | 50

Selected figures:

![cancer_programs_tumour_programmes_3ca_metaprograms_running_score.png](cancer_programs_tumour_programmes_3ca_metaprograms_running_score.png)

![cancer_programs_oncogenic_signatures_kras_egfr_myc_running_score.png](cancer_programs_oncogenic_signatures_kras_egfr_myc_running_score.png)

