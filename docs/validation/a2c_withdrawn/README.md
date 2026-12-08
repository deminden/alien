# A2c: withdrawn phenotype and locus symbols reached through an alias

**Question.** DisGeNET carries many disease-locus symbols (`IBD2`, `COD2`, `PCAP`) that HGNC withdrew and that are
also aliases of unrelated genes. How many alias mappings in the bundled presets go through such a symbol, and how
many of them are right?

**Method.** `scripts/validation/a2c_withdrawn.py` reads HGNC `withdrawn.txt` (downloaded 2026-12-08; 1,802
"Entry Withdrawn" and 3,490 "Merged/Split" rows) and lists every token in `symbol_rescues` of the baseline builds with
status `hgnc_alias_symbol` or `hgnc_case_insensitive_symbol` whose name is an "Entry Withdrawn" symbol (ignoring
case). Merged and split entries are left out: their symbols live on in the gene they were merged into. Each hit was
judged from the names of all the DisGeNET terms that list it.

**Result.** Only DisGeNET is affected: 17 of its 35 alias-mapped tokens (99 of 217 memberships). No other source has
such a token ([summary.tsv](summary.tsv), [alias_rescues_withdrawn.tsv](alias_rescues_withdrawn.tsv)).

| Token | Mapped to | Memberships | Terms listing it | Judgement |
|---|---|---|---|---|
| THAS | TBXAS1 | 34 | Alzheimer's disease, anaemia, anencephaly, autism, colorectal cancer, ... | undecidable |
| HPP1 | TMEFF2 | 29 | colorectal cancer, adenoma, Barrett oesophagus | correct (TMEFF2 is TPEF/HPP1) |
| PCAP | CSAD | 6 | prostatic hyperplasia, prostate cancer | wrong (predisposing-for-prostate-cancer locus) |
| PKD3 | PRKD3 | 6 | polycystic kidney disease; prostate and liver cancer; pulmonary fibrosis | mixed |
| IBD2 | SEL1L | 5 | colitis | wrong (inflammatory bowel disease 2 locus) |
| IHG1 | FOXC1 | 5 | diabetic nephropathy, renal fibrosis, ureteral obstruction | wrong (IHG-1, induced in high glucose 1, is not FOXC1) |
| CFM1 | RFLNB | 2 | cystic fibrosis modifier 1 | wrong (locus) |
| CNA1 | PPP3CA | 2 | cornea plana, alkalemia | wrong (cornea plana 1 locus) |
| RCD1 | CNOT9 | 2 | non-Hodgkin lymphoma, teratocarcinoma | undecidable |
| ACLS | GLI3 | 1 | hypertensive disease | wrong (acrocallosal syndrome symbol in an unrelated term) |
| BCL5 | BCL6 | 1 | Burkitt lymphoma | undecidable |
| COD2 | COG6 | 1 | cone dystrophy | wrong (cone dystrophy 2 locus) |
| FCP1 | CTDP1 | 1 | type 2 diabetes | undecidable |
| MER5 | PRDX3 | 1 | acute erythroblastic leukaemia | undecidable |
| MRT4 | MRTO4 | 1 | intellectual disability | wrong (autosomal recessive intellectual disability 4 locus) |
| MRX82 | UPF3B | 1 | X-linked intellectual disability | correct (the MRX82 family maps to UPF3B) |
| SCAR3 | WASF3 | 1 | tuberculosis | undecidable |

Of the 10 decidable tokens, 2 are correct (precision 0.20, Wilson 95% interval 0.06 to 0.51), 8 wrong (23
memberships); PKD3 is right in some terms and wrong in others. Alias mapping of a withdrawn, unmerged symbol is
therefore worse than a coin flip, and dropping it costs 30 correct memberships (HPP1 29, MRX82 1) against 23 wrong
ones removed, plus 40 undecidable.

**Of the eight tokens named in the review (O6).** IBD2, COD2, PCAP and PKD3 are withdrawn entries and are caught.
AAA1 (abdominal aortic aneurysm 1 and the NPSR1 asthma locus, mapped to NPSR1-AS1 in 25 terms), AAT1 (familial
thoracic aortic aneurysm 1, to CFAP91), SMA4 (spinal muscular atrophy type 4, to GUSBP14) and HPC3 (hereditary
prostate cancer 3, to CBX8) are not in HGNC's withdrawn table, so this guard does not see them. Their term contexts
(aortic aneurysm, spinal muscular atrophy, familial prostate cancer) confirm the mappings are wrong; they are
handled by the alias-precision work of A4.

**Decision.** `gene_mapping.withdrawn_symbol_guard: true` (default): a member whose name is an unmerged withdrawn
HGNC symbol is not mapped through an alias (exact or ignoring case) and is listed in `ambiguous_gene_mappings` with
the stage `withdrawn_phenotype_symbol`. It applies to every source; only DisGeNET has such tokens today.

**Effect on disease_phenotype (v47).** DisGeNET loses 99 alias-mapped memberships (97 `hgnc_alias_symbol`, 2
`hgnc_case_insensitive_symbol`); 48 members previously rejected as short aliases are now reported as withdrawn
symbols instead. No term changes its kept status (5,659 DisGeNET terms kept before and after).
