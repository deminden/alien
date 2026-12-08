# C9: shorter term IDs and display names (evaluation only)

**Method.** `scripts/validation/c9_term_ids.py` on `metadata/term_labels.tsv` of the five GENCODE v47 preset builds
(23,876 distinct kept terms). Candidate rule: drop the upstream name prefix that repeats the source tag in MSigDB IDs
(`MSIGDB_GOBP__GOBP_X` → `MSIGDB_GOBP__X`; likewise `GOMF_`, `GOCC_`, `HP_`, `REACTOME_`, `WP_`, `KEGG_MEDICUS_`,
`HALLMARK_`). [term_ids.tsv.gz](term_ids.tsv.gz) lists every current ID with its candidate.

**Result.**
- 13,622 IDs would change; all candidates stay unique.
- Length: median 48 → 45 characters, 95th percentile 79 → 75, longest 201 → 196. The long IDs are long because of
  the upstream names, not the prefix.
- Display names arrive in three casings: 14,331 are MSigDB upper snake case (`GOBP_MYELOID_CELL_DIFFERENTIATION`);
  ClinVar, Jensen, HPO-as-ClinVar, CCLE and most DepMap names are upper case with spaces; DisGeNET and GWAS Catalog
  are mixed case.

**Recommendation (for the author).** Do not change term IDs: three characters at the median do not pay for breaking
every downstream join, and the schema bump plus an old-to-new mapping table it would need. Readable labels are better
served by what already exists: `term_labels.tsv` carries the upstream name, `external_id` (GO, Reactome,
WikiPathways, HPO, M-number) and `description`, and `outputs.gmt_description` can put either in the GMT. A
sentence-case `display_name` for MSigDB terms needs the ontology's own term names (GO, HPO, Reactome titles), which
are not in the MSigDB tables; generating them from upper snake case loses acronyms (`MRNA`, `2FE_2S`). Left open.

The family written for cancer programmes is renamed `cancer_program` (B5).
