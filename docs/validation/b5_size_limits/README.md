# B5: size limits per family, and family names

**Method.** `scripts/validation/b5_size_limits.py` on the five GENCODE v47 preset builds (36,187 distinct terms,
one target namespace each): per family and source tag, quantiles of the source size (symbols before mapping) and
how many terms each candidate upper limit removes after mapping ([sizes_by_source.tsv](sizes_by_source.tsv)).

**What the 10–500 defaults do.**
- Source sizes: median 20, 90th percentile 226, 95th 407, 99th 997 genes.
- Upper limit 500 removes 1,220 terms (3.4%). Most are broad terms of large hierarchies (GO BP 262, HPO 234,
  GO CC 54, GO MF 47, Reactome 21), text-mined disease sets (DisGeNET 184, Jensen experimental 86, GWAS 35) and
  cell-line signatures (DepMap 264 lines before common-gene isolation, NCI-60 14). Raising it to 1,000 would keep
  860 of them, mostly broad GO and HPO terms and DisGeNET sets dominated by hub genes (B1e).
- Lower limit 10 removes 9,892 terms (27%), mostly small GO terms (3,006), DisGeNET (3,199), HPO (1,409),
  GWAS (943). These are the usual GSEA lower bound: below 10 genes enrichment statistics are unstable.
- No source has a distribution that clearly calls for a different limit, except Jensen experimental (median 98,
  90th percentile 1,003) and DepMap, which is handled by isolating common genes (B1e).

**Decision.** Defaults kept at 10 and 500, now documented with these numbers. The two family-specific options become
one `filtering.max_size_by_family` mapping; `max_size_disease` and `max_size_cancer` are read with a deprecation
warning until 0.4. The family of MSigDB C4, C6 and C9 is renamed `cancer_program` (the old name
`cancer_dependency_state` described DepMap, which now has its own `cell_line_signature` family); the old name is
accepted in configs, `source_priority` and local inputs, with a deprecation warning, until 0.4. GMT contents of the
bundled presets do not change; `term_manifest.family` reads `cancer_program` in cancer_programs.
