# A3: source Ensembl IDs that disagree with HGNC

**Question.** `resolve` keeps a source Ensembl ID whenever it is a target ID, without looking at the member's
symbol. How often does MSigDB's ID differ from HGNC's ID for the same, exact current symbol, when both are target
IDs, and which is right?

**Method.** `scripts/validation/a3_source_ensembl.py` resolves every membership key of the MSigDB presets (GENCODE
v47) and compares the source ID of each directly mapped member with HGNC's ID for its symbol
([summary.tsv](summary.tsv), [disagreements.tsv](disagreements.tsv)).

**Result.** The rate is small: 0.04% (3CA) to 0.24% (GOCC) of directly mapped memberships, 78 distinct symbol and
source-ID pairs and about 1,600 memberships in all. The pairs with the most memberships were checked against the
GENCODE v47 annotation:

| Symbol | Memberships | MSigDB's ID | What it is in GENCODE v47 |
|---|---|---|---|
| CLN3 | 322 | ENSG00000261832 | an unnamed protein-coding gene upstream of CLN3 |
| VAMP7, SHOX, CSF2RA, CRLF2, SLC25A6, IL3RA | 663 | ENSG000002923… | the chrY pseudoautosomal copy (separate IDs since GENCODE v44) |
| PINX1 | 94 | ENSG00000258724 | a second gene named PINX1 (readthrough) |
| KCNMB2, CAST, ANXA8 | 165 | various | unnamed or alternative neighbouring genes |

In every case checked HGNC's ID is the gene an expression matrix would measure under that symbol; MSigDB's ID is
a copy, a readthrough or a neighbour. The review assumed MSigDB's own ID is usually the better authority; for these
pairs it is not.

**Decision.** `gene_mapping.prefer_hgnc_over_source_ensembl: true`: HGNC's ID is used (status
`hgnc_ensembl_preferred`) and every pair is listed in `metadata/source_ensembl_disagreements.tsv.gz`, whichever ID
is used. `false` keeps the source ID. Members whose symbol is not an exact current HGNC symbol keep their source
ID as before.

**Effect (GENCODE v47, [effect_v47](effect_v47/)).** pathways: 7,690 → 7,688 terms, 474,641 → 474,185 memberships
(terms that listed both pseudoautosomal copies now hold one), 31 fewer distinct genes; function_location 1,839 →
1,838 terms; disease_phenotype 11,831 → 11,829; cancer_programs 60 memberships move.
