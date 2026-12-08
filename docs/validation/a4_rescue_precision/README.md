# A4: precision of every rescue stage

**Method.** `scripts/validation/a4_rescue_precision.py` pools `symbol_rescues` of the five presets on GENCODE v47
(builds after A1 to C10; [status_totals.tsv](status_totals.tsv)) and draws 100 tokens per mapping status with
probability proportional to memberships (all tokens when fewer). Each sampled token is first checked against NCBI
Gene, a nomenclature source independent of HGNC's alias table: the token agrees when NCBI lists it as the symbol or
a synonym of the gene ALIEN chose and of no other gene, and conflicts when NCBI gives it as the official symbol of a
different gene. Every token NCBI could not settle (237 of 608) was then judged by hand from its term context or by
construction ([judged.tsv](judged.tsv), with a note per token). [sample.tsv](sample.tsv) holds the draw.

**Precision** (correct / (correct + wrong); Wilson 95% interval):

| Status | Tokens (memberships) in builds | Judged | Correct | Wrong | Undecidable | Precision | 95% CI |
|---|---|---|---|---|---|---|---|
| hgnc_previous_symbol | 2,388 (22,630) | 100 | 98 | 0 | 2 | 1.00 | 0.96–1.00 |
| hgnc_case_insensitive_symbol | 1,355 (13,035) | 100 | 100 | 0 | 0 | 1.00 | 0.96–1.00 |
| hgnc_ensembl_tiebreak | 357 (3,266) | 100 | 98 | 0 | 2 | 1.00 | 0.96–1.00 |
| ncbi_gene_id (`LOC<GeneID>`) | 963 (9,994) | 100 | 100 | 0 | 0 | 1.00 | 0.96–1.00 |
| hgnc_alias_symbol, all sources | 169 (1,577) | 100 | 93 | 4 | 3 | 0.96 | 0.90–0.98 |
| — CCLE and NCI-60 | | 93 | 90 | 0 | 3 | 1.00 | 0.96–1.00 |
| — DisGeNET | | 7 | 3 | 4 | 0 | 0.43 | 0.16–0.75 |
| mitochondrial_legacy_symbol | 29 (2,057) | 29 | 29 | 0 | 0 | 1.00 | 0.88–1.00 |
| excel_date_symbol | 44 (488) | 44 | 44 | 0 | 0 | 1.00 | 0.92–1.00 |
| ncbi_gene_info_synonym | 20 (192) | 20 | 20 | 0 | 0 | 1.00 | 0.84–1.00 |
| ncbi_gene_history | 11 (96) | 11 | 11 | 0 | 0 | 1.00 | 0.74–1.00 |
| hgnc_ensembl_preferred | 2 (14) | 2 | 2 | 0 | 0 | 1.00 | 0.34–1.00 |
| manual_symbol_repair | 2 (38) | 2 | 2 | 0 | 0 | 1.00 | 0.34–1.00 |

Per source tag: [precision_by_status_and_source.tsv](precision_by_status_and_source.tsv). Excel dates, `LOC<GeneID>`
and NCBI history were judged correct by construction (a spreadsheet date of a SEPTIN or MARCHF gene; an NCBI GeneID
or history record); FLJ, MGC, KIAA and LOC clone names that HGNC records as aliases of the gene they became were
judged correct.

**Alias precision by length (DisGeNET, the only text-mined source in the presets).** Every DisGeNET token that
reached a gene through an alias was judged (the 18 still mapped after A2c and the 17 withdrawn symbols of A2c). Of
19 decidable 4-character tokens 4 were right (ALL1, ZASP, IDS2, HPP1) and 15 wrong (AAA1, AAT1, ALRH, HCA1, HPC3,
PPR1, SMA4 and the withdrawn PCAP, IBD2, IHG1, CFM1, CNA1, ACLS, COD2, MRT4): precision 0.21. All 7 decidable
tokens of 5 or more characters were right (clone names such as KCCAT333 or DKFZP434K028, and MRX82). In CCLE and
NCI-60 aliases are array or clone names and were right 90 times in 90. ClinVar and GWAS Catalog have no alias
matches. Hence `min_alias_length` 5 for the text-mined tags; the tag list is unchanged.

**Specific checks.**
- *Mitochondrial legacy names.* The tokens are mostly in mitochondrial-disease terms (Leber optic atrophy, MELAS,
  MERRF, lactic acidosis), including COX3 and ND1, so the rule is right there. `TRNA` is the exception: 8 of its 15
  DisGeNET terms are not mitochondrial (xeroderma pigmentosum, ataxia telangiectasia, coronary disease), where it
  is the word tRNA. `TRNA` is removed from the table; restricting the rule by term context was not needed.
- *C18orf21.* `C18ORF21` (455 DepMap memberships) matched RMP24 and its pseudogene RMP24P1. A tie-break to the
  unique protein-coding candidate for ambiguous previous, alias and case-insensitive matches applies to 5 tokens in
  all presets (C18ORF21 and C18orf21 to RMP24; GGTA1P to GGTA1), 485 memberships, all judged right.
- *Other date forms.* `1-Dec`/`1-DEC` (41 memberships) would go through DEC1, a previous symbol of DELEC1, while in
  DisGeNET's tumour terms it means BHLHE40: adding December would map them wrongly. `1-Feb`/`2-Feb` (6) are febrile
  seizure loci and `15-SEP` (2) is SELENOF. No new date forms.
- *NCBI synonyms* are right 20 times in 20 and stay on for the cell-line sources.

**Changes and their effect (GENCODE v47, [effect_v47](effect_v47/)).**
- `min_alias_length` 4 → 5 for `short_alias_source_tags`: DisGeNET alias memberships 118 → 9 (−109: about 64 wrong
  and 43 right, the right ones being ALL1 and ZASP).
- `TRNA` leaves the mitochondrial table: −15 DisGeNET memberships.
- `gene_mapping.protein_coding_tiebreak` (default on), status `hgnc_protein_coding_tiebreak`: +455 DepMap, +23 CCLE,
  +7 DisGeNET memberships. One DepMap term crosses the 500-gene limit and is removed as too large, so
  cell_line_signatures keeps 1,870 terms instead of 1,871.

**Not measured.** `archive_ensembl_rescue` had no tokens in these builds. The hand judgements are one reviewer's
reading of term names, not a literature check; the notes say what each rests on.
