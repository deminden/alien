# A1: annotation gene names against HGNC's Ensembl IDs

**Question.** When the target GTF names one gene `S` and HGNC's official Ensembl ID for `S` is a different gene,
and both are target IDs, which should a symbol `S` map to? 0.2.0 returned the GTF's gene (labelled
`hgnc_current_symbol`) because annotation candidates outrank the HGNC candidate.

**Method.** `scripts/validation/a1_annotation_hgnc.py` lists every current HGNC symbol whose official Ensembl ID is
a target ID while the target's GTF candidates of that name are all other genes
(`disagreement_symbols_<target>.tsv`), then resolves every membership key of every preset and counts the ones
whose resolved symbol is such a symbol (`affected_<target>.tsv`).

**Result.**

| Target | Symbols | Memberships (pathways / function_location / disease_phenotype / cancer_programs / cell_line_signatures) |
|---|---|---|
| GENCODE v47 (`gtex_v11_gencode47`) | 1 (MYH16) | 0 / 0 / 2 / 0 / 12 |
| GENCODE v29 (`tcga_recount3_gencode29`) | 25 | 10 / 8 / 80 / 0 / 99 |

Hand check of all 26 symbols (the `hgnc_symbol_of_gtf_ids` column is what HGNC now calls the GTF's gene):

- In 13 cases the GTF's gene now has another official symbol, so the 0.2.0 mapping put the token on a different
  gene: LRTOMT on LRRC51, CCL3L1 on CCL3L3 and CCL3L3 on CCL3L1 (the two names were swapped), DGCR5 on CELSR1P1,
  GOLGA8DP and GOLGA8EP on each other, ACTR3BP6 on ACTR3BP7, LINC00908 on LINC00683, OR11K1P on OR11K1BP,
  PKNOX2-AS1 on PKNOX2-DT, PMS2P10 on PMS2P13, RNVU1-2 on RNU1-155P, STRA6LP on the SUGT1P4-STRA6LP-CCDC180
  readthrough.
- In the other 13 (MYH16 on v47; AGAP11, BCRP3, CCDC92B, FAM27C, GUSBP11, LINC00904, LINC00951, LINC02149,
  NBPF13P, OR7E11P, RNA5-8SN4, ZNF32-AS2 on v29) the GTF's gene has no HGNC symbol any more: HGNC moved the symbol
  to a new Ensembl gene and the old one was left unnamed or retired. HGNC's ID is the gene the symbol now means.

No case favoured the GTF's gene. The memberships most affected are DGCR5 (40), GUSBP11 (37), CCL3L1 (31),
LRTOMT (24) and CCL3L3 (23), almost all in DisGeNET and CCLE.

**Decision.** When HGNC's official Ensembl ID for the resolved symbol is a target ID and no annotation gene of that
name has it, HGNC's ID wins, with the audited status `hgnc_ensembl_preferred` (listed in `symbol_rescues`). The
annotation's gene name remains the fallback when HGNC has no ID or its ID is not a target ID.
`gene_mapping.prefer_hgnc_ensembl_id: false` restores 0.2.0 behaviour.
