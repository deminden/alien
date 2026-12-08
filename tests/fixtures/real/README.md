# Real-data slice

Small excerpts of real upstream resources, so unit tests exercise real names without the network.

- `hgnc_slice.tsv`: rows of the HGNC complete set of 2026-12-08 (columns `hgnc_id`, `symbol`, `name`,
  `locus_group`, `locus_type`, `status`, `prev_symbol`, `alias_symbol`, `entrez_id`, `ensembl_gene_id`) for the
  genes the regression tests name. HGNC data is freely available under CC0.
- `excluded_names.tsv`: names of the 512 terms removed by curated exclusion rules and broad-disease patterns from
  the five bundled presets (GENCODE v47 builds of 2026-12-08), with the rule that removed each; regenerated with
  `scripts/validation/b3_exclusions.py` (docs/validation/exclusions). Names only, from MSigDB (CC BY 4.0) and
  Enrichr libraries.
