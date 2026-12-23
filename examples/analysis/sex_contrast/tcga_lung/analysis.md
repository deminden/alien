# TCGA Lung Cancer Sex Contrast

TCGA LUAD and LUSC primary tumors from recount3 were contrasted by sex using DESeq2 on raw counts, adjusting for cancer project and age at diagnosis. Genes were ranked by the Wald statistic for Female vs Male and tested against all four ALIEN TCGA GMT collections with multilevel rsfgsea.

- Projects: LUAD, LUSC.
- Sample type: Primary Tumor.
- Samples: 998 total (404 Female, 594 Male).
- Tested universe: the 53984 genes with at least 10 reads summed over all samples and a finite DESeq2 Wald statistic; gene sets are restricted to these genes before testing, and genes outside them are never in a leading edge.
- DESeq2 design: `~ project + age_at_diagnosis + sex`; numeric covariates centred and scaled.
- GMT files under `results/alien_outputs`: `pathways/gmt/tcga_recount3_gencode29.gmt`, `disease_phenotype/gmt/tcga_recount3_gencode29.gmt`, `function_location/gmt/tcga_recount3_gencode29.gmt`, `cancer_programs/gmt/tcga_recount3_gencode29.gmt`.
- Licence of the DisGeNET terms: CC BY-NC-SA 4.0 (DisGeNET v7.0): non-commercial use, share alike, cite DisGeNET with its version.
- rsfgsea: `rsfgsea` in multilevel mode.
- Direction: positive NES means Female > Male; negative NES means Male > Female.

## Main Result

FDR-significant enrichment was present in 4 of 4 collections. The broadest signal was in `Pathways` (563 Female > Male terms, 496 Male > Female terms), with the larger directional count in Female > Male sets.

## Data Products

- DESeq2 table: [tcga_lung_female_vs_male_deseq2.tsv](../../../../results/sex_contrast/tcga_lung/tables/tcga_lung_female_vs_male_deseq2.tsv)
- Rank file: [tcga_lung_female_vs_male.ranks.tsv](../../../../results/sex_contrast/tcga_lung/ranks/tcga_lung_female_vs_male.ranks.tsv)

## Collection Summary

The figure below gives a collection-level view of significant enrichment. Detailed term-level results are shown in the tables; figures are limited to the clearest pathway and cancer-programme examples.

![collection_significance.png](collection_significance.png)

Collection | Tested terms | FDR <= 0.05 | Strongest Female > Male | Strongest Male > Female
--- | --- | --- | --- | ---
Pathways | 7672 | 1059 | Hallmark: INTERFERON GAMMA RESPONSE (NES 2.38, FDR 3.94e-14) | Reactome: Translation (NES -2.26, FDR 6.64e-10)
Disease/phenotype | 7936 | 385 | Jensen Diseases Curated: PRIMARY IMMUNODEFICIENCY DISEASE (NES 2.19, FDR 7.55e-10) | DisGeNET: Spermatogenic Failure, Nonobstructive, Y-Linked (NES -2.42, FDR 9.17e-08)
Function/location | 1834 | 235 | GOCC: T CELL RECEPTOR COMPLEX (NES 2.61, FDR 1.63e-18) | GOMF: CATALYTIC ACTIVITY ACTING ON RNA (NES -2.12, FDR 2.44e-08)
Cancer programmes | 399 | 183 | C9: GENES CORRELATED WITH RHOA DELETION (NES 2.67, FDR 8.82e-30) | C6: NFE2L2.V2 (NES -1.88, FDR 3.04e-06)

Terms at FDR <= 0.05 within each collection, and after one Benjamini-Hochberg correction over all 17841 tests of all collections:

| Collection | Tests | FDR within collection | FDR across collections |
| --- | --- | --- | --- |
| Pathways | 7672 | 1059 | 953 |
| Disease/phenotype | 7936 | 385 | 488 |
| Function/location | 1834 | 235 | 215 |
| Cancer programmes | 399 | 183 | 133 |

## Enrichment Results

### Pathways

- GMT: `results/alien_outputs/pathways/gmt/tcga_recount3_gencode29.gmt`.
- rsfgsea table: [tcga_lung_pathways_female_vs_male_rsfgsea.tsv](../../../../results/sex_contrast/tcga_lung/tables/tcga_lung_pathways_female_vs_male_rsfgsea.tsv)
- Tested 7672 terms; 1059 had FDR <= 0.05.
- Strongest Female > Male signal: Hallmark: INTERFERON GAMMA RESPONSE (NES 2.38, FDR 3.94e-14).
- Strongest Male > Female signal: Reactome: Translation (NES -2.26, FDR 6.64e-10).

Top enrichment rows:

Source | Collection | Term | NES | P value | FDR | Genes
--- | --- | --- | --- | --- | --- | ---
MSigDB | Hallmark | INTERFERON GAMMA RESPONSE | 2.381 | 5.129e-18 | 3.935e-14 | 199
MSigDB | Reactome | Immunoregulatory interactions between a Lymphoid and a non-Lymphoid cell | 2.377 | 1.037e-16 | 3.979e-13 | 187
MSigDB | GOBP | LEUKOCYTE PROLIFERATION | 2.172 | 3.634e-16 | 9.294e-13 | 347
MSigDB | GOBP | LEUKOCYTE CELL CELL ADHESION | 2.011 | 1.127e-15 | 2.162e-12 | 450
MSigDB | GOBP | REGULATION OF LEUKOCYTE PROLIFERATION | 2.179 | 1.585e-15 | 2.432e-12 | 275
MSigDB | GOBP | IMMUNE RESPONSE REGULATING CELL SURFACE RECEPTOR SIGNALING PATHWAY | 2.037 | 2.963e-15 | 3.789e-12 | 411
MSigDB | GOBP | REGULATION OF T CELL ACTIVATION | 2.021 | 2.51e-14 | 2.751e-11 | 408
MSigDB | GOBP | ANTIGEN RECEPTOR MEDIATED SIGNALING PATHWAY | 2.186 | 7.705e-14 | 7.389e-11 | 225

Selected figures:

![pathways_immune_and_antigen_presentation_running_score.png](pathways_immune_and_antigen_presentation_running_score.png)

![pathways_ribosomal_and_mitochondrial_programs_running_score.png](pathways_ribosomal_and_mitochondrial_programs_running_score.png)

### Disease/phenotype

- GMT: `results/alien_outputs/disease_phenotype/gmt/tcga_recount3_gencode29.gmt`.
- rsfgsea table: [tcga_lung_disease_phenotype_female_vs_male_rsfgsea.tsv](../../../../results/sex_contrast/tcga_lung/tables/tcga_lung_disease_phenotype_female_vs_male_rsfgsea.tsv)
- Tested 7936 terms; 385 had FDR <= 0.05.
- Strongest Female > Male signal: Jensen Diseases Curated: PRIMARY IMMUNODEFICIENCY DISEASE (NES 2.19, FDR 7.55e-10).
- Strongest Male > Female signal: DisGeNET: Spermatogenic Failure, Nonobstructive, Y-Linked (NES -2.42, FDR 9.17e-08).

Top enrichment rows:

Source | Collection | Term | NES | P value | FDR | Genes
--- | --- | --- | --- | --- | --- | ---
Enrichr | Jensen Diseases Curated | PRIMARY IMMUNODEFICIENCY DISEASE | 2.189 | 9.513e-14 | 7.55e-10 | 216
DisGeNET | DisGeNET | Multiple Sclerosis | 2.066 | 3.056e-13 | 1.213e-09 | 296
Enrichr | Jensen Diseases Curated | AUTOIMMUNE DISEASE | 2.211 | 5.951e-13 | 1.574e-09 | 170
DisGeNET | DisGeNET | Autoimmune Diseases | 2.039 | 1.345e-12 | 2.669e-09 | 296
MSigDB | HPO | Abnormal pulmonary thoracic imaging finding | 2.177 | 4.058e-11 | 5.367e-08 | 166
MSigDB | HPO | Abnormal paranasal sinus morphology | 2.098 | 3.511e-11 | 5.367e-08 | 199
DisGeNET | DisGeNET | Spermatogenic Failure, Nonobstructive, Y-Linked | -2.42 | 8.899e-11 | 9.174e-08 | 16
Enrichr | Jensen Diseases Experimental | AUTISTIC DISORDER | -2.363 | 9.248e-11 | 9.174e-08 | 15

### Function/location

- GMT: `results/alien_outputs/function_location/gmt/tcga_recount3_gencode29.gmt`.
- rsfgsea table: [tcga_lung_function_location_female_vs_male_rsfgsea.tsv](../../../../results/sex_contrast/tcga_lung/tables/tcga_lung_function_location_female_vs_male_rsfgsea.tsv)
- Tested 1834 terms; 235 had FDR <= 0.05.
- Strongest Female > Male signal: GOCC: T CELL RECEPTOR COMPLEX (NES 2.61, FDR 1.63e-18).
- Strongest Male > Female signal: GOMF: CATALYTIC ACTIVITY ACTING ON RNA (NES -2.12, FDR 2.44e-08).

Top enrichment rows:

Source | Collection | Term | NES | P value | FDR | Genes
--- | --- | --- | --- | --- | --- | ---
MSigDB | GOCC | T CELL RECEPTOR COMPLEX | 2.608 | 1.779e-21 | 1.631e-18 | 142
MSigDB | GOCC | EXTERNAL SIDE OF PLASMA MEMBRANE | 2.27 | 9.84e-22 | 1.631e-18 | 380
MSigDB | GOMF | ANTIGEN BINDING | 2.418 | 1.736e-17 | 7.958e-15 | 170
MSigDB | GOCC | IMMUNOGLOBULIN COMPLEX | 2.401 | 1.362e-17 | 7.958e-15 | 173
MSigDB | GOMF | IMMUNE RECEPTOR ACTIVITY | 2.42 | 7.686e-17 | 2.819e-14 | 169
MSigDB | GOCC | PLASMA MEMBRANE SIGNALING RECEPTOR COMPLEX | 2.106 | 7.902e-16 | 2.415e-13 | 356
MSigDB | GOCC | AXONEME | 2.108 | 2.61e-12 | 6.839e-10 | 235
MSigDB | GOMF | CATALYTIC ACTIVITY ACTING ON RNA | -2.12 | 1.062e-10 | 2.435e-08 | 428

### Cancer programmes

- GMT: `results/alien_outputs/cancer_programs/gmt/tcga_recount3_gencode29.gmt`.
- rsfgsea table: [tcga_lung_cancer_programs_female_vs_male_rsfgsea.tsv](../../../../results/sex_contrast/tcga_lung/tables/tcga_lung_cancer_programs_female_vs_male_rsfgsea.tsv)
- Tested 399 terms; 183 had FDR <= 0.05.
- Strongest Female > Male signal: C9: GENES CORRELATED WITH RHOA DELETION (NES 2.67, FDR 8.82e-30).
- Strongest Male > Female signal: C6: NFE2L2.V2 (NES -1.88, FDR 3.04e-06).

Top enrichment rows:

Source | Collection | Term | NES | P value | FDR | Genes
--- | --- | --- | --- | --- | --- | ---
MSigDB | C9 | GENES CORRELATED WITH RHOA DELETION | 2.666 | 2.211e-32 | 8.823e-30 | 280
MSigDB | C9 | GENES CORRELATED WITH H3C2 DELETION | 2.361 | 4.383e-19 | 8.745e-17 | 249
MSigDB | C9 | GENES CORRELATED WITH MYB DELETION | 2.705 | 9.297e-16 | 1.236e-13 | 60
MSigDB | C9 | GENES CORRELATED WITH H3C3 DELETION | 2.416 | 2.269e-15 | 2.263e-13 | 159
MSigDB | C9 | GENES CORRELATED WITH PIK3CD DELETION | 2.53 | 4.307e-13 | 3.428e-11 | 35
MSigDB | C6 | RPS14 DN.V1 UP | 2.2 | 5.155e-13 | 3.428e-11 | 190
MSigDB | 3CA | GAVISH 3CA METAPROGRAM B CELLS MHC II | 2.489 | 1.018e-11 | 5.804e-10 | 50
MSigDB | C9 | GENES CORRELATED WITH DNM2 DELETION | 2.406 | 1.415e-11 | 7.056e-10 | 80

Selected figures:

![cancer_programs_tumour_programmes_3ca_metaprograms_running_score.png](cancer_programs_tumour_programmes_3ca_metaprograms_running_score.png)

![cancer_programs_oncogenic_signatures_kras_egfr_myc_running_score.png](cancer_programs_oncogenic_signatures_kras_egfr_myc_running_score.png)

