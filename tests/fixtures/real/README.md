# Real-data slice

Small excerpts of real upstream resources, so unit tests exercise real names without the network.

- `hgnc_slice.tsv`: rows of the HGNC complete set of 2026-12-08 (columns `hgnc_id`, `symbol`, `name`,
  `locus_group`, `locus_type`, `status`, `prev_symbol`, `alias_symbol`, `entrez_id`, `ensembl_gene_id`) for the
  genes the regression tests name. HGNC data is freely available under CC0.
