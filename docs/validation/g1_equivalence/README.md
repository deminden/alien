# G1: equivalence with the MSigDB source sets

**Method.** `scripts/validation/g1_equivalence.py` on builds of pathways, function_location and cancer_programs
(GENCODE v47, `outputs.include_symbols: true`), against the source sets of the same MSigDB release (2026.1, the
msigdbr tables ALIEN reads). For every kept term: Jaccard between ALIEN's symbols GMT and the source gene symbols,
and between ALIEN's Ensembl GMT and the source Ensembl IDs. [summary.tsv](summary.tsv), [terms.tsv.gz](terms.tsv.gz),
[below_095.tsv](below_095.tsv). The official MSigDB GMT downloads were not used: they need a registered login, and
the msigdbr tables are the same release's sets.

**Symbols.** Median Jaccard 1.0 in every collection; 182 of 9,927 kept terms are below 0.95 (59 of them have fewer
than 20 genes, where one gene moves Jaccard below 0.95). In all 182, the genes missing on one side equal those added on
the other: they are renames. Of the 81 distinct one-for-one swaps, all 81 replace a symbol MSigDB 2026.1 still uses
with its HGNC successor (NCL → NUCLEOLIN in 36 terms, IL1RL1 → IL33R in 34, TNKS1BP1 → CNOT12 in 29, ...). ALIEN
adds and drops no gene in the symbols namespace of these collections.

**Ensembl IDs.** Median Jaccard 1.0 except Reactome (0.949; 698 terms below 0.95). The source lists 1,620 Ensembl IDs
(pathways) that ALIEN does not write, and 1,588 of them are not in the GENCODE v47 primary-assembly annotation: they
are alternate-haplotype and patch copies (MHC, KIR, LRC), which MSigDB's Reactome lists next to the primary gene. The
remaining 32 (34 in function_location, 33 in cancer_programs) are the source IDs that HGNC assigns to another gene
(readthroughs, PAR-Y copies; A3), replaced by HGNC's ID (15, 3 and 2 IDs that only ALIEN writes).

**Conclusion.** For MSigDB collections ALIEN's GMTs equal the source sets up to symbol renames and the restriction
to genes of the target annotation; every difference has a recorded cause in `symbol_rescues`,
`source_ensembl_disagreements` or `unmapped_genes` (`not_in_primary_assembly`).
