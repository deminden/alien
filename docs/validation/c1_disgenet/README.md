# C1: DisGeNET from the scored v7.0 release

**Question.** The disease preset read Enrichr's `DisGeNET` library: an old, unversioned snapshot without scores,
evidence or disease identifiers. DisGeNET v7.0 has all three. Which of its gene sets should the preset carry?
"Current" below is the preset at the time, now `disease_phenotype_enrichr`.

**Input.** `third_party/disgenet`: 1,125,165 gene-disease pairs derived from the SQLite release (sha256 `a20f1b40…`) by
`scripts/derive_disgenet.py`. Re-derived counts agree with the plan: 3,261,324 evidence rows, 1,135,045 pairs, one
score per pair, 9,880 pairs supported only by animal-model databases.

**Method.** `scripts/validation/c1_disgenet.py` builds the whole disease preset once per rule and target, replacing only
the Enrichr DisGeNET library. All other settings are the preset's (10 to 500 genes, Jaccard 0.85), so every count is
after size and redundancy filtering. Tables: [rules.tsv](rules.tsv), [acceptance.tsv](acceptance.tsv) (genes of the
DisGeNET term per acceptance-list disease; 0 when it has none of its own), [cap_rules.tsv](cap_rules.tsv),
[id_vs_symbol.tsv](id_vs_symbol.tsv).

## Which sets

GENCODE v47; v29 differs by at most 7 DisGeNET terms per rule. "Separate" databases are HPO, ClinVar and GWAS Catalog,
which the preset loads as sources of their own. Except in rules 1 and 3e, pairs that rest only on them are left out.

| Rule | DisGeNET terms | Preset terms | Memberships | Median size | Under 15 genes | Top gene | Nested | Acceptance, DisGeNET alone (of 56) | Current terms kept, by name |
|---|---|---|---|---|---|---|---|---|---|
| Enrichr (current) | 5,659 | 11,829 | 317,714 | 27 | 22% | TP53 21% | 23% | 17 | 5,659 |
| 1 score ≥ 0.3 | 762 | 6,931 | 32,897 | 22 | 27% | TNF 20% | 27% | 53 | 589 |
| 2 score ≥ 0.1 | 1,437 | 7,609 | 72,697 | 24 | 26% | TNF 28% | 33% | 55 | 1,161 |
| 3a score ≥ 0.06 | 1,648 | 7,821 | 87,512 | 24 | 27% | TNF 31% | 35% | 55 | 1,346 |
| **5 score ≥ 0.05 (chosen)** | 1,767 | 7,940 | 95,351 | 24 | 26% | TNF 34% | 35% | 55 | 1,447 |
| 3c score ≥ 0.02 | 3,009 | 9,182 | 181,490 | 26 | 24% | TNF 39% | 29% | 55 | 2,511 |
| 3d every score | 6,541 | 12,715 | 451,538 | 31 | 21% | TNF 34% | 17% | 55 | 4,110 |
| 3e every score, separate databases kept | 8,508 | 14,677 | 587,363 | 31 | 21% | TNF 26% | 21% | 55 | 5,119 |
| 4a 0.3, or the best 10 genes down to 0.1 | 1,312 | 7,481 | 45,715 | 16 | 43% | TNF 18% | 21% | 54 | 1,057 |
| 4b 0.3, or the best 10 genes down to 0.06 | 1,500 | 7,669 | 47,721 | 14 | 50% | TP53 18% | 21% | 54 | 1,218 |

All rules cap a disease at 300 genes. Rule 2 with a cap of 500 (3b) only enlarges the 58 diseases that have more than 300 genes.

- **The missing diseases are back under every rule.** 56 of 56 acceptance-list diseases have a term in the preset (53
  now): type 2 diabetes, Huntington disease and atherosclerosis return. The current library has its own term for only
  17 of the 56, because its sets for common diseases are over 500 genes and are removed.
- **Breadth is what a score threshold costs.** At 0.1 four of five current DisGeNET term names disappear. They rest on
  scores below 0.1 (text mining) or on HPO, ClinVar and GWAS Catalog, which the preset
  has anyway. Without a threshold breadth returns, and with it six times the memberships of rule 2.
- **Hub genes.** TNF is in 28% of the terms at 0.1 and 39% at 0.02. The adaptive rules have the lowest hub share and
  nesting, but 43 to 50% of their terms have fewer than 15 genes, so many would fall below the minimum in a measured
  universe.
- **Group terms.** Without them (rule 2c) DisGeNET alone covers 51 diseases instead of 55: it types dilated
  cardiomyopathy, stroke, migraine and anxiety disorders as `group`.
- **Same name, other source.** DisGeNET terms and same-named terms of other sources share little (median Jaccard 0.10
  under rule 2, 0.21 now): with the pairs from HPO, ClinVar and GWAS Catalog removed, DisGeNET adds other genes
  instead of repeating them.

## Tied scores at the cap

58 diseases have more than 300 genes at rule 2, and for 51 of them the cap falls inside a group of equal scores.
Dropping the whole group (`score_boundary`) leaves a median of 243 genes but fewer than 150 for 16 diseases, and fewer
than 10 for 5. `stable_rank` (publications, evidence index, NCBI Gene ID) fills the cap and is just as deterministic. It
is the default.

## Gene IDs

DisGeNET lists genes by NCBI Gene ID, and ALIEN looks the ID up instead of the symbol. Of 21,656 genes on v47, 20,678 reach
the same target gene by ID and by the database's 2020 symbol, 143 only by ID, 24 only by symbol, and 2 differ (LCA10
and MASCRNA). The 24 are mostly NCBI locus records, which the symbol rules put on a gene (COPD on ARCN1, ATD on ATM), and
genes newer than the annotation. HRX and ST2, which the preset repairs by hand for the Enrichr library, are also such
records here. A first version that used NCBI's symbols lost the mitochondrial genes (`ND1` for MT-ND1); HGNC's own
NCBI Gene ID column now names the gene.

## Hand check

30 common and rare diseases were read by their best-scored genes; each list starts with expected ones (HTT; APP, APOE,
MAPT, PSEN1, TREM2; NOD2, ATG16L1, IL23R for Crohn disease; SOD1, C9orf72, TARDBP, FUS for ALS; ABCG2, SLC2A9 for
gout; CFTR; FBN1). One weakness: older candidate genes rank high in complex traits (ACE in Alzheimer disease).

## Decision

The author chose **rule 5**: score at least 0.05, at most 300 genes with `stable_rank`, group terms kept, and term IDs
`DISGENET__<UMLS CUI>`.

- **The threshold has a meaning.** Below 0.1 every remaining pair is text-mined, and its score is 0.01 per publication.
  So 0.05 is "at least five publications, or stronger evidence".
- **Against 0.1** it adds 348 terms, among them neuromyelitis optica, giant cell arteritis, Addison disease and ataxia
  telangiectasia, and drops 18. A term kept by both grows by 8% in the median, and the share of terms under 15 genes
  stays at 26%. The cost is hub load: TNF goes from 28% to 34% of terms.
- **Below 0.05** two to four publications are enough. At 0.02 memberships nearly double again and TNF reaches 39%.

**Uncertain.** Whether scored sets give better enrichment results was not tested. DisGeNET v7.0 ends in early 2020.
