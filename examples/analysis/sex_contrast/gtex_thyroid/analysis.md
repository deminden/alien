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

Each term was compared with itself under 200 shuffles of the sex labels (within sequencing centre), refitting the whole model with rsdeseq2 each time. Preranked enrichment treats genes as independent, but the genes of a set move together, so its FDR is far too small here. The last two columns are the result to use.

| Collection | Terms | Preranked FDR <= 0.05 | Label-permutation FDR <= 0.05 | Strongest term by label permutation |
| --- | --- | --- | --- | --- |
| Pathways | 7238 | 175 | 0 | GOBP: POSITIVE REGULATION OF MEIOTIC CELL CYCLE (z -3.4, FDR 1) |
| Disease/phenotype | 7477 | 167 | 3 | Jensen Diseases Experimental: AUTISTIC DISORDER (z -6.6, FDR 0.005) |
| Function/location | 1727 | 17 | 0 | GOMF: DYNEIN HEAVY CHAIN BINDING (z -3.5, FDR 0.33) |

The smallest p-value 200 shuffles can give is 0.005. The score is the mean rank of a term's genes; genes with a mean normalized count below 10 are left out.

## Preranked enrichment

Preranked FDR <= 0.05 was reached in 3 of 3 collections. The broadest signal was in `Pathways` (173 Female > Male terms, 4 Male > Female terms), with the larger directional count in Female > Male sets.

## Data Products

- DESeq2 table: [gtex_thyroid_female_vs_male_deseq2.tsv](../../../../results/sex_contrast/gtex_thyroid/tables/gtex_thyroid_female_vs_male_deseq2.tsv)
- Rank file: [gtex_thyroid_female_vs_male.ranks.tsv](../../../../results/sex_contrast/gtex_thyroid/ranks/gtex_thyroid_female_vs_male.ranks.tsv)

## Collection Summary

The figure below gives a collection-level view of significant enrichment. Detailed term-level results are shown in the tables; the running-score figures show the leading immune and autoimmune terms of the preranked analysis, which says nothing about whether shuffled labels support them.

![collection_significance.png](collection_significance.png)

Collection | Tested terms | Preranked FDR <= 0.05 | Strongest Female > Male | Strongest Male > Female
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
- Tested 7623 terms; 177 had preranked FDR <= 0.05.
- Strongest Female > Male signal: Reactome: Immunoregulatory interactions between a Lymphoid and a non-Lymphoid... (NES 2.63, FDR 1.66e-16).
- Strongest Male > Female signal: GOBP: CELLULAR PROCESS INVOLVED IN REPRODUCTION IN MULTICELLULAR ORGANISM (NES -1.94, FDR 0.00735).

Strongest terms by label permutation:

Source | Collection | Term | z against shuffles | Permutation P | Permutation FDR | NES | Preranked FDR | Genes
--- | --- | --- | --- | --- | --- | --- | --- | ---
MSigDB | GOBP | POSITIVE REGULATION OF MEIOTIC CELL CYCLE | -3.351 | 0.00498 | 0.9989 | -1.766 | 0.4232 | 27
MSigDB | GOBP | CEREBROSPINAL FLUID CIRCULATION | -3.141 | 0.00498 | 0.9989 | -2.053 | 0.3038 | 17
MSigDB | GOBP | REGULATION OF NUCLEOTIDE EXCISION REPAIR | -2.91 | 0.00498 | 0.9989 | -1.837 | 0.4232 | 29
MSigDB | Reactome | Formation of the polybromo-BAF (pBAF) complex | -2.895 | 0.00498 | 0.9989 | -1.887 | 0.3175 | 18
MSigDB | GOBP | CILIUM ORGANIZATION | -2.883 | 0.00995 | 0.9989 | -1.98 | 0.007766 | 478
MSigDB | GOBP | RESPIRATORY SYSTEM PROCESS | -2.88 | 0.00995 | 0.9989 | -1.793 | 0.4232 | 48
MSigDB | GOBP | FOLIC ACID METABOLIC PROCESS | -2.844 | 0.01493 | 0.9989 | -1.952 | 0.269 | 16
MSigDB | GOBP | NUCLEOSIDE SALVAGE | -2.841 | 0.00498 | 0.9989 | -1.991 | 0.1941 | 12

Selected figure:

![pathways_immune_and_antigen_presentation_running_score.png](pathways_immune_and_antigen_presentation_running_score.png)

### Disease/phenotype

- GMT: `results/alien_outputs/disease_phenotype/gmt/gtex_v11_gencode47.gmt`.
- rsfgsea table: [gtex_thyroid_disease_phenotype_female_vs_male_rsfgsea.tsv](../../../../results/sex_contrast/gtex_thyroid/tables/gtex_thyroid_disease_phenotype_female_vs_male_rsfgsea.tsv)
- Tested 7929 terms; 170 had preranked FDR <= 0.05.
- Strongest Female > Male signal: HPO: Abnormal lymphocyte morphology (NES 2.18, FDR 6.2e-07).
- Strongest Male > Female signal: Jensen Diseases Experimental: AUTISTIC DISORDER (NES -2.33, FDR 2.84e-06).

Strongest terms by label permutation:

Source | Collection | Term | z against shuffles | Permutation P | Permutation FDR | NES | Preranked FDR | Genes
--- | --- | --- | --- | --- | --- | --- | --- | ---
Enrichr | Jensen Diseases Experimental | AUTISTIC DISORDER | -6.598 | 0.00498 | 0.005 | -2.329 | 2.836e-06 | 15
MSigDB | HPO | Hyperautofluorescent retinal lesion | -4.099 | 0.00498 | 0.03 | -1.908 | 0.107 | 18
Enrichr | Gwas Catalog | Autism | -3.956 | 0.00498 | 0.04333 | -2.559 | 0.001889 | 26
MSigDB | HPO | Hyperautofluorescent macular lesion | -3.473 | 0.00498 | 0.295 | -1.739 | 0.1847 | 13
Enrichr | Gwas Catalog | Response To Alcohol Consumption (Flushing Response) | -3.351 | 0.00498 | 0.406 | -1.94 | 0.04143 | 11
Enrichr | Clinvar | PLATELET- DISORDER | 3.064 | 0.00498 | 0.9444 | 1.521 | 0.2359 | 11
Enrichr | Clinvar | JOUBERT SYNDROME AND RELATED DISORDERS | -3.003 | 0.00995 | 0.9444 | -1.961 | 0.1662 | 20
MSigDB | HPO | Abnormal fundus autofluorescence imaging | -2.995 | 0.00995 | 0.9444 | -1.66 | 0.2596 | 33

Selected figure:

![disease_phenotype_thyroid_disease_and_autoimmunity_running_score.png](disease_phenotype_thyroid_disease_and_autoimmunity_running_score.png)

### Function/location

- GMT: `results/alien_outputs/function_location/gmt/gtex_v11_gencode47.gmt`.
- rsfgsea table: [gtex_thyroid_function_location_female_vs_male_rsfgsea.tsv](../../../../results/sex_contrast/gtex_thyroid/tables/gtex_thyroid_function_location_female_vs_male_rsfgsea.tsv)
- Tested 1823 terms; 18 had preranked FDR <= 0.05.
- Strongest Female > Male signal: GOCC: IMMUNOGLOBULIN COMPLEX (NES 2.8, FDR 7.01e-27).
- Strongest Male > Female signal: GOCC: AXONEME (NES -2.23, FDR 0.0104).

Strongest terms by label permutation:

Source | Collection | Term | z against shuffles | Permutation P | Permutation FDR | NES | Preranked FDR | Genes
--- | --- | --- | --- | --- | --- | --- | --- | ---
MSigDB | GOMF | DYNEIN HEAVY CHAIN BINDING | -3.532 | 0.00498 | 0.33 | -2.038 | 0.05166 | 14
MSigDB | GOCC | CILIARY BASE | -3.003 | 0.00498 | 0.7078 | -1.883 | 0.3359 | 50
MSigDB | GOCC | AXONEME | -2.856 | 0.00995 | 0.7078 | -2.231 | 0.01043 | 235
MSigDB | GOCC | DYNEIN COMPLEX | -2.85 | 0.00498 | 0.7078 | -1.941 | 0.2728 | 54
MSigDB | GOCC | CYTOPLASMIC REGION | -2.807 | 0.00498 | 0.7078 | -2.024 | 0.01856 | 354
MSigDB | GOCC | NPBAF COMPLEX | -2.807 | 0.00498 | 0.7078 | -1.797 | 0.1554 | 14
MSigDB | GOCC | AXONEMAL NEXIN LINK | -2.803 | 0.00995 | 0.7078 | -1.895 | 0.1076 | 11
MSigDB | GOMF | AMINO ACID MONOATOMIC CATION SYMPORTER ACTIVITY | 2.784 | 0.00498 | 0.7078 | 1.643 | 0.2258 | 28

