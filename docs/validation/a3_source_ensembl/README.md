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

## Effect on the TCGA recount3 GENCODE v29 target (added after the full rebuild)

The first measurement above was taken on GENCODE v47, where the rule moves 1,617 memberships. On the v29 target it
does much more, because the recount3 gene list (added to the target through the metadata fallback) contains
alternate-haplotype and patch copies of genes (MHC scaffolds GL000250–GL000256, KZ208915 and others) and MSigDB's
Reactome lists those copies' Ensembl IDs (PSMB3 `ENSG00000275903`, HRAS `ENSG00000276536`, six CSNK2B haplotype
copies, ...). Before the rule, such a membership mapped to the alternate copy; now it maps to the primary-assembly
gene HGNC names.

- pathways v29: 1,243 alternate-locus IDs leave the GMT (1,205 of them came from the metadata fallback), unique
  genes 18,594 → 17,365, memberships 481,097 → 474,864; 9,705 Reactome memberships change status to
  `hgnc_ensembl_preferred`.
- Terms: pathways 7,723 → 7,690 (39 lost, 6 gained), function_location 1 lost. Of the 39, 28 drop below 10 genes once
  the copies collapse onto one gene (for example `REACTOME_ACTIVATION_OF_C3_AND_C5` 24 → 8: its complement genes
  had several MHC haplotype copies each) and 11 become Jaccard duplicates. [v29_term_changes.tsv](v29_term_changes.tsv)
  lists them.

*For the author.* Counting a gene once per haplotype copy inflated these sets, so the new sizes are the honest ones.
But whether recount3 assigns reads to the alternate copies was not checked: if it does, a user ranking those IDs
loses that signal, and `gene_mapping.prefer_hgnc_over_source_ensembl: false` restores the old behaviour.
