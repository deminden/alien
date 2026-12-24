# TCGA Lung Cancer Sex Contrast

TCGA LUAD and LUSC primary tumors from recount3 were contrasted by sex using DESeq2 on raw counts, adjusting for cancer project, age at diagnosis, smoking history, stage and the percentage of tumour nuclei on the pathology slide. Genes were ranked by the Wald statistic for Female vs Male and tested against all four ALIEN TCGA GMT collections with multilevel rsfgsea.

- Projects: LUAD, LUSC.
- Sample type: Primary Tumor.
- Patients: 930 total (374 Female, 556 Male), one sample each, all covariates recorded.
- Tested universe: the 52793 genes with at least 10 reads summed over all samples and a finite DESeq2 Wald statistic; gene sets are restricted to these genes before testing, and genes outside them are never in a leading edge.
- DESeq2 design: `~ project + age_at_diagnosis + smoking + stage + tumor_nuclei + sex`; numeric covariates centred and scaled.
- GMT files under `results/alien_outputs`: `pathways/gmt/tcga_recount3_gencode29.gmt`, `disease_phenotype/gmt/tcga_recount3_gencode29.gmt`, `function_location/gmt/tcga_recount3_gencode29.gmt`, `cancer_programs/gmt/tcga_recount3_gencode29.gmt`.
- Licence of the DisGeNET terms: CC BY-NC-SA 4.0 (DisGeNET v7.0): non-commercial use, share alike, cite DisGeNET with its version.
- rsfgsea: `rsfgsea` in multilevel mode.
- Direction: positive NES means Female > Male; negative NES means Male > Female.

## Main Result

Each term was compared with itself under 200 shuffles of the sex labels (within cancer project and smoking group), refitting the whole model with rsdeseq2 each time. Preranked enrichment treats genes as independent, but the genes of a set move together, so its FDR is far too small here. The last two columns are the result to use.

| Collection | Terms | Preranked FDR <= 0.05 | Label-permutation FDR <= 0.05 | Strongest term by label permutation |
| --- | --- | --- | --- | --- |
| Pathways | 7377 | 1191 | 0 | GOBP: NEGATIVE REGULATION OF DOUBLE STRAND BREAK REPAIR VIA HOMOLOGOUS RECOMB... (z -3.5, FDR 0.32) |
| Disease/phenotype | 7630 | 482 | 1 | Jensen Diseases Experimental: AUTISTIC DISORDER (z -5.1, FDR 0.005) |
| Function/location | 1757 | 230 | 0 | GOCC: NUCLEOID (z -3.4, FDR 0.31) |
| Cancer programmes | 399 | 206 | 0 | C6: PRC2 SUZ12 UP.V1 UP (z 3.1, FDR 0.19) |

The smallest p-value 200 shuffles can give is 0.005. The score is the mean rank of a term's genes; genes with a mean normalized count below 10 are left out.

## Preranked enrichment

Preranked FDR <= 0.05 was reached in 4 of 4 collections. The broadest signal was in `Pathways` (729 Female > Male terms, 481 Male > Female terms), with the larger directional count in Female > Male sets.

## Data Products

- DESeq2 table: [tcga_lung_female_vs_male_deseq2.tsv](../../../../results/sex_contrast/tcga_lung/tables/tcga_lung_female_vs_male_deseq2.tsv)
- Rank file: [tcga_lung_female_vs_male.ranks.tsv](../../../../results/sex_contrast/tcga_lung/ranks/tcga_lung_female_vs_male.ranks.tsv)

## Collection Summary

The figure below gives a collection-level view of significant enrichment. Detailed term-level results are shown in the tables; the running-score figures show leading terms of the preranked analysis, which says nothing about whether shuffled labels support them.

![collection_significance.png](collection_significance.png)

Collection | Tested terms | Preranked FDR <= 0.05 | Strongest Female > Male | Strongest Male > Female
--- | --- | --- | --- | ---
Pathways | 7662 | 1210 | Reactome: Immunoregulatory interactions between a Lymphoid and a non-Lymphoid... (NES 2.74, FDR 2.73e-19) | GOBP: CHROMOSOME SEGREGATION (NES -2.22, FDR 6.87e-11)
Disease/phenotype | 7936 | 488 | Jensen Diseases Curated: PRIMARY IMMUNODEFICIENCY DISEASE (NES 2.41, FDR 1.68e-12) | DisGeNET: Spermatogenic Failure, Nonobstructive, Y-Linked (NES -2.32, FDR 2.14e-09)
Function/location | 1834 | 234 | GOCC: IMMUNOGLOBULIN COMPLEX (NES 3.09, FDR 9.32e-32) | GOCC: MITOCHONDRIAL PROTEIN CONTAINING COMPLEX (NES -2.32, FDR 1.39e-07)
Cancer programmes | 399 | 206 | C9: GENES CORRELATED WITH RHOA DELETION (NES 2.74, FDR 6.13e-28) | C6: NFE2L2.V2 (NES -1.99, FDR 7.12e-08)

Terms at FDR <= 0.05 within each collection, and after one Benjamini-Hochberg correction over all 17831 tests of all collections:

| Collection | Tests | FDR within collection | FDR across collections |
| --- | --- | --- | --- |
| Pathways | 7662 | 1210 | 1081 |
| Disease/phenotype | 7936 | 488 | 577 |
| Function/location | 1834 | 234 | 224 |
| Cancer programmes | 399 | 206 | 149 |

## Enrichment Results

### Pathways

- GMT: `results/alien_outputs/pathways/gmt/tcga_recount3_gencode29.gmt`.
- rsfgsea table: [tcga_lung_pathways_female_vs_male_rsfgsea.tsv](../../../../results/sex_contrast/tcga_lung/tables/tcga_lung_pathways_female_vs_male_rsfgsea.tsv)
- Tested 7662 terms; 1210 had preranked FDR <= 0.05.
- Strongest Female > Male signal: Reactome: Immunoregulatory interactions between a Lymphoid and a non-Lymphoid... (NES 2.74, FDR 2.73e-19).
- Strongest Male > Female signal: GOBP: CHROMOSOME SEGREGATION (NES -2.22, FDR 6.87e-11).

Strongest terms by label permutation:

Source | Collection | Term | z against shuffles | Permutation P | Permutation FDR | NES | Preranked FDR | Genes
--- | --- | --- | --- | --- | --- | --- | --- | ---
MSigDB | GOBP | NEGATIVE REGULATION OF DOUBLE STRAND BREAK REPAIR VIA HOMOLOGOUS RECOMBINATION | -3.506 | 0.00498 | 0.3204 | -1.877 | 0.0499 | 26
MSigDB | GOBP | MITOCHONDRIAL RNA METABOLIC PROCESS | -3.395 | 0.00498 | 0.3204 | -2.39 | 4.114e-05 | 63
MSigDB | WikiPathways | Cholestasis | -3.389 | 0.00498 | 0.3204 | -2.042 | 0.03373 | 19
MSigDB | WikiPathways | Interferon-mediated signaling | 3.278 | 0.00498 | 0.3204 | 2.064 | 0.0003223 | 37
MSigDB | GOBP | NEGATIVE REGULATION OF DNA REPAIR | -3.226 | 0.00498 | 0.3204 | -1.79 | 0.09614 | 41
MSigDB | GOBP | MONOSACCHARIDE BIOSYNTHETIC PROCESS | -3.225 | 0.00498 | 0.3204 | -1.83 | 0.01161 | 98
MSigDB | WikiPathways | Non-homologous end joining | -3.222 | 0.00995 | 0.3204 | -1.732 | 0.03111 | 10
MSigDB | KEGG Medicus | REFERENCE IFN RIPK1 3 SIGNALING PATHWAY | 3.219 | 0.00498 | 0.3204 | 2.218 | 4.743e-05 | 31

Selected figures:

![pathways_immune_and_antigen_presentation_running_score.png](pathways_immune_and_antigen_presentation_running_score.png)

![pathways_ribosomal_and_mitochondrial_programs_running_score.png](pathways_ribosomal_and_mitochondrial_programs_running_score.png)

### Disease/phenotype

- GMT: `results/alien_outputs/disease_phenotype/gmt/tcga_recount3_gencode29.gmt`.
- rsfgsea table: [tcga_lung_disease_phenotype_female_vs_male_rsfgsea.tsv](../../../../results/sex_contrast/tcga_lung/tables/tcga_lung_disease_phenotype_female_vs_male_rsfgsea.tsv)
- Tested 7936 terms; 488 had preranked FDR <= 0.05.
- Strongest Female > Male signal: Jensen Diseases Curated: PRIMARY IMMUNODEFICIENCY DISEASE (NES 2.41, FDR 1.68e-12).
- Strongest Male > Female signal: DisGeNET: Spermatogenic Failure, Nonobstructive, Y-Linked (NES -2.32, FDR 2.14e-09).

Strongest terms by label permutation:

Source | Collection | Term | z against shuffles | Permutation P | Permutation FDR | NES | Preranked FDR | Genes
--- | --- | --- | --- | --- | --- | --- | --- | ---
Enrichr | Jensen Diseases Experimental | AUTISTIC DISORDER | -5.112 | 0.00498 | 0.005 | -2.279 | 1.148e-06 | 15
Enrichr | Jensen Diseases Experimental | GRAVES' DISEASE | 3.817 | 0.00498 | 0.22 | 2.182 | 2.2e-05 | 98
MSigDB | HPO | Restrictive ventilatory defect | 3.633 | 0.00498 | 0.355 | 1.774 | 0.00754 | 103
DisGeNET | DisGeNET | Asthma, Aspirin-Induced | 3.538 | 0.00498 | 0.43 | 1.97 | 0.003011 | 13
Enrichr | Gwas Catalog | Hodgkins Lymphoma | 3.341 | 0.00498 | 0.4825 | 1.81 | 0.01288 | 54
Enrichr | Jensen Diseases Experimental | AUTOIMMUNE DISEASE OF THE NERVOUS SYSTEM | 3.271 | 0.00498 | 0.4825 | 2.107 | 0.0003543 | 33
MSigDB | HPO | Sideroblastic anemia | -3.266 | 0.00498 | 0.4825 | -1.981 | 0.03615 | 36
Enrichr | Jensen Diseases Experimental | PSORIATIC ARTHRITIS | 3.264 | 0.00498 | 0.4825 | 2.051 | 1.057e-05 | 131

### Function/location

- GMT: `results/alien_outputs/function_location/gmt/tcga_recount3_gencode29.gmt`.
- rsfgsea table: [tcga_lung_function_location_female_vs_male_rsfgsea.tsv](../../../../results/sex_contrast/tcga_lung/tables/tcga_lung_function_location_female_vs_male_rsfgsea.tsv)
- Tested 1834 terms; 234 had preranked FDR <= 0.05.
- Strongest Female > Male signal: GOCC: IMMUNOGLOBULIN COMPLEX (NES 3.09, FDR 9.32e-32).
- Strongest Male > Female signal: GOCC: MITOCHONDRIAL PROTEIN CONTAINING COMPLEX (NES -2.32, FDR 1.39e-07).

Strongest terms by label permutation:

Source | Collection | Term | z against shuffles | Permutation P | Permutation FDR | NES | Preranked FDR | Genes
--- | --- | --- | --- | --- | --- | --- | --- | ---
MSigDB | GOCC | NUCLEOID | -3.437 | 0.00498 | 0.3052 | -2.218 | 0.002553 | 48
MSigDB | GOMF | CARBON NITROGEN LIGASE ACTIVITY WITH GLUTAMINE AS AMIDO N DONOR | -3.263 | 0.00498 | 0.3052 | -1.723 | 0.04053 | 10
MSigDB | GOMF | OXIDOREDUCTASE ACTIVITY ACTING ON THE ALDEHYDE OR OXO GROUP OF DONORS | -3.149 | 0.00498 | 0.3052 | -1.966 | 0.04589 | 41
MSigDB | GOCC | EXTRINSIC COMPONENT OF CYTOPLASMIC SIDE OF PLASMA MEMBRANE | 3.05 | 0.01493 | 0.3052 | 1.702 | 0.02764 | 49
MSigDB | GOMF | TELOMERASE RNA BINDING | -2.923 | 0.00498 | 0.3052 | -1.775 | 0.02797 | 22
MSigDB | GOMF | OXIDOREDUCTASE ACTIVITY ACTING ON THE ALDEHYDE OR OXO GROUP OF DONORS NAD OR NADP AS ACCEPTOR | -2.909 | 0.00498 | 0.3052 | -1.869 | 0.05994 | 30
MSigDB | GOMF | CYTOKINE RECEPTOR ACTIVITY | 2.903 | 0.00498 | 0.3052 | 2.412 | 9.527e-10 | 98
MSigDB | GOMF | ACYL COA BINDING | -2.883 | 0.00995 | 0.3052 | -1.606 | 0.05449 | 20

### Cancer programmes

- GMT: `results/alien_outputs/cancer_programs/gmt/tcga_recount3_gencode29.gmt`.
- rsfgsea table: [tcga_lung_cancer_programs_female_vs_male_rsfgsea.tsv](../../../../results/sex_contrast/tcga_lung/tables/tcga_lung_cancer_programs_female_vs_male_rsfgsea.tsv)
- Tested 399 terms; 206 had preranked FDR <= 0.05.
- Strongest Female > Male signal: C9: GENES CORRELATED WITH RHOA DELETION (NES 2.74, FDR 6.13e-28).
- Strongest Male > Female signal: C6: NFE2L2.V2 (NES -1.99, FDR 7.12e-08).

Strongest terms by label permutation:

Source | Collection | Term | z against shuffles | Permutation P | Permutation FDR | NES | Preranked FDR | Genes
--- | --- | --- | --- | --- | --- | --- | --- | ---
MSigDB | C6 | PRC2 SUZ12 UP.V1 UP | 3.108 | 0.00498 | 0.1931 | 1.491 | 0.005413 | 184
MSigDB | C6 | NFE2L2.V2 | -2.908 | 0.00995 | 0.1931 | -1.991 | 7.121e-08 | 468
MSigDB | 3CA | GAVISH 3CA METAPROGRAM EPITHELIAL INTERFERON MHC | 2.805 | 0.00498 | 0.1931 | 2.196 | 9.41e-06 | 50
MSigDB | 3CA | GAVISH 3CA METAPROGRAM FIBROBLASTS MHC II | 2.801 | 0.00995 | 0.1931 | 2.011 | 0.0001832 | 50
MSigDB | 3CA | GAVISH 3CA METAPROGRAM CD8 T CELLS NAIVE 3 | 2.775 | 0.00995 | 0.1931 | 2.239 | 3.552e-06 | 50
MSigDB | C6 | GCNP SHH UP LATE.V1 UP | -2.744 | 0.00498 | 0.1931 | -1.78 | 0.00179 | 181
MSigDB | 3CA | GAVISH 3CA METAPROGRAM ENDOTHELIAL HEV 1 | 2.691 | 0.00995 | 0.1931 | 2.333 | 5.763e-07 | 49
MSigDB | 3CA | GAVISH 3CA METAPROGRAM CD8 T CELLS DYSFUNCTION | 2.657 | 0.01493 | 0.1931 | 1.977 | 0.0002862 | 50

Selected figures:

![cancer_programs_tumour_programmes_3ca_metaprograms_running_score.png](cancer_programs_tumour_programmes_3ca_metaprograms_running_score.png)

![cancer_programs_oncogenic_signatures_kras_egfr_myc_running_score.png](cancer_programs_oncogenic_signatures_kras_egfr_myc_running_score.png)

