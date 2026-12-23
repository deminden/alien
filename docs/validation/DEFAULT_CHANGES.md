# Defaults that change GMT contents since 0.2.0

Every default changed after 0.2.0 that alters the genes or terms of a GMT, with its effect measured on the five
presets. "v47" is the preset target (GTEx v11 / GENCODE v47); "v29" is the TCGA recount3 GENCODE v29 target with
its output-gene list. Each row can be reverted by its option; the release notes and version number are the author's
decision.

| # | Item | Default now (option) | Effect on GMTs | Revert with |
|---|---|---|---|---|
| 1 | A1 | HGNC's Ensembl ID wins over a disagreeing annotation gene name | v47: 1 symbol, 14 memberships move; v29: 25 symbols, 197 memberships (pathways 10, function_location 8, disease_phenotype 80, cell_line_signatures 99). All 26 symbols hand-checked as right. | `gene_mapping.prefer_hgnc_ensembl_id: false` |
| 2 | A2b | Missing-value tokens are not genes | cell_line_signatures: `NA` no longer maps to XK; XK leaves 227 CCLE terms (−227 memberships). | `gene_mapping.missing_value_tokens: []` |
| 3 | A2c | Withdrawn phenotype and locus symbols are not alias-mapped | disease_phenotype: −99 DisGeNET memberships; kept terms unchanged. | `gene_mapping.withdrawn_symbol_guard: false` |
| 4 | A3 | HGNC's ID wins over a source Ensembl ID that HGNC gives to another gene | v47: pathways 7,690 → 7,688 terms, −456 memberships, −31 genes; function_location 1,839 → 1,838; disease_phenotype 11,831 → 11,829; cancer_programs 60 memberships move. **v29: pathways 7,723 → 7,690 terms and 18,595 → 17,365 genes** (Reactome's alternate-haplotype copies collapse onto the primary gene; see the A3 addendum). | `gene_mapping.prefer_hgnc_over_source_ensembl: false` |
| 5 | A4 | Short-alias minimum 4 → 5 characters for text-mined sources | disease_phenotype: −109 DisGeNET alias memberships (about 64 wrong, 43 right: ALL1, ZASP). | `gene_mapping.min_alias_length: 4` |
| 6 | A4 | `TRNA` removed from the legacy mitochondrial table | disease_phenotype: −15 DisGeNET memberships (the word tRNA, not MT-TA). | `manual_symbol_repairs: {TRNA: MT-TA}` |
| 7 | A4 | Protein-coding tie-break for ambiguous previous, alias and case-insensitive matches | cell_line_signatures: +455 DepMap (C18orf21 → RMP24), +23 CCLE; disease_phenotype: +7 DisGeNET. One DepMap line passes 500 genes and is removed (1,871 → 1,870 terms). | `gene_mapping.protein_coding_tiebreak: false` |
| 8 | B1c | DisGeNET's type field read as term metadata | disease_phenotype: GMT genes unchanged; 1,922 GMT description fields change their `aspect`. | `metadata_fields` removed from the preset |
| 9 | B1e | cell_line_signatures isolates DepMap genes found in ≥ 25% of lines | cell_line_signatures (opt-in preset): 1,870 → 2,122 terms (DepMap 829 → 1,081 lines kept plus `DEPMAP__COMMON_GENES`, 552 genes); memberships 478,525 → 410,400. | `filtering.isolate_common_genes: {}` |
| 10 | E6 | Default target for configs without `targets`: GENCODE v49 → v47 | Bundled presets unchanged; user configs that relied on the default now get v47 IDs (namespace `human_gencode47`). | `targets: [{name: human_gencode49, annotation: {source: GENCODE, version: "49"}}]` |
| 11 | C1 | The disease preset takes DisGeNET from the scored v7.0 release (score ≥ 0.05, at most 300 genes, group terms kept) instead of Enrichr's library | disease_phenotype v47: 11,829 → 7,940 terms, 18,357 → 17,383 genes, 740,244 → 517,935 memberships; DisGeNET 5,659 → 1,767 terms. **DisGeNET term IDs change** to `DISGENET__<UMLS CUI>` ([old to new](../../third_party/disgenet/enrichr_term_ids.tsv)). Acceptance list 53 → 56 of 56 ([c1_disgenet](c1_disgenet/README.md)). GMTs become CC BY-NC-SA 4.0. | preset `disease_phenotype_enrichr` |

**Cumulative, v47, before change 11, against the 0.2.0 baseline** ([current_vs_baseline/v47.txt](current_vs_baseline/v47.txt)):

| Preset | Terms | Unique genes | Memberships |
|---|---|---|---|
| pathways | 7,690 → 7,688 | 17,376 → 17,345 | 474,641 → 474,185 |
| function_location | 1,839 → 1,838 | 16,861 → 16,829 | 112,063 → 111,837 |
| disease_phenotype | 11,831 → 11,829 | 18,362 → 18,357 | 740,598 → 740,244 |
| cancer_programs | 399 → 399 | 12,663 → 12,632 | 43,573 → 43,516 |
| cell_line_signatures (opt-in) | 1,871 → 2,122 | 18,653 → 18,781 | 478,882 → 410,400 |

**Cumulative, v29** ([current_vs_baseline/v29.txt](current_vs_baseline/v29.txt)): pathways 7,723 → 7,690 terms and
18,595 → 17,365 genes; function_location 1,838 → 1,837; disease_phenotype 740,212 → 740,109 memberships;
cancer_programs 43,569 → 43,502; cell_line_signatures 1,871 → 2,122 terms.

**Defaults deliberately not changed, pending the author:** the disease size limit (B1b), the overlap-coefficient redundancy rule (B1), the GMT description format (C8), shorter term IDs (C9).

Changes that touch outputs other than GMT genes (new columns and files, schema version 4) are in `CHANGELOG.md`.
