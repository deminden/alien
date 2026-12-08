# B1e and B4: hub genes, protein-coding share and common essentials

**Method.** `scripts/validation/b1e_gene_views.py` on the GENCODE v47 builds: [protein_coding.tsv](protein_coding.tsv)
(per source, the protein-coding share of kept terms), [hubs.tsv](hubs.tsv) (genes in at least 10% of a source's
kept terms), [depmap.tsv](depmap.tsv) and [depmap_lineages.tsv](depmap_lineages.tsv).

**Hub genes.** Every build now writes `qc/gene_frequency.tsv.gz`: for each gene and source, how many kept terms hold
it and their share of the source's terms. TP53 is in 1,201 DisGeNET terms (21%), TNF in 1,188, IL6 in 943; RPS27A,
UBA52 and UBB are each in 21% of Reactome terms (ubiquitin precursors); MAPK1 in 22% of WikiPathways terms; HLA-DQA1
in 35% of Jensen experimental terms. DepMap is in a class of its own: 1,112 genes are in at least 10% of the lines.

**Protein-coding share.** Median 1.0 for every source except CCLE (0.90; 503 of 962 lines below 0.9, from lncRNAs).
Below 0.5: 37 GO BP terms, 11 Reactome, 8 WikiPathways, 8 GO CC, 4 GO MF (miRNA-gene terms), 5 DisGeNET, one 3CA.
`term_manifest` reports `protein_coding_fraction` per term, and `filtering.gene_biotypes: [protein_coding]` projects
the target namespaces onto protein-coding genes before the size filters, for users who rank only those.

**Common essentials in DepMap.** 462 genes are in at least a quarter of the 829 DepMap lines kept by 0.2.0 and make up 44.7% of
DepMap memberships; with them the median line has 363 genes, without them 197. A per-line set that is half shared
with every other line does not describe the line, and 264 lines were removed as larger than 500 genes.

*Lineage-level sets (B4)* were evaluated with the lineage of each DepMap line taken from the CCLE name of the same
cell line (482 of 829 lines matched). Genes essential in at least half the lines of a lineage, after removing the
common genes, give unstable sets: 0 genes for lung (87 lines), 3 for CNS and ovary, but 347 for salivary gland (2
lines) and 103 for biliary tract (4 lines). Their size tracks the number of lines more than the biology, so they
do not replace per-line terms.

**Decision.**
- `filtering.isolate_common_genes` (per source tag, a share): genes in at least that share of the source's terms are
  moved into one term `<SOURCE>__COMMON_GENES`, exempt from the upper size limit. The opt-in cell_line_signatures
  preset sets `DEPMAP: 0.25`. Applied to all 1,093 DepMap lines before the size filter it isolates 552 genes:
  DepMap keeps 1,081 terms including `DEPMAP__COMMON_GENES` (was 829; 13 lines still exceed 500 genes), and the
  preset's memberships drop from 478,525 to 410,400 ([effect_isolation](effect_isolation/)).
- No lineage-level terms. The preset stays opt-in.
- `filtering.gene_biotypes` and `protein_coding_fraction`; `qc/gene_frequency.tsv.gz`.
