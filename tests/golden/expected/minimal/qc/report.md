# ALIEN build report

ALIEN 0.3.0, output schema 5, cache mode {provenance.get('cache_mode', '')}. Versions, hashes and the configuration are in metadata/source_provenance.json and metadata/alien.lock.json. Every number below comes from a table in this output directory; the file is named in each heading.

## Sources (metadata/source_manifest.tsv)

| source | source_tag | library or collection | db_version | n_terms | n_memberships |
|---|---|---|---|---|---|
| DepMapFixture | DEPMAP | canonical |  | 2 | 10 |
| Local disease | LOCALDIS | local_disease |  | 3 | 11 |
| Local pathways | LOCAL | local_pathways |  | 3 | 19 |
| MSigDB | REACTOME | C2 |  | 7 | 37 |

## Terms through the filters (qc/collection_summary.tsv)

| target_namespace | family | source_tag | n_terms_before_filter | n_terms_after_size_filter | n_terms_after_redundancy | median_size | min_size | max_size | n_unique_genes |
|---|---|---|---|---|---|---|---|---|---|
| symbols | biology_process_pathway | LOCAL | 3 | 3 | 1 | 7 | 7 | 7 | 7 |
| symbols | biology_process_pathway | REACTOME | 7 | 5 | 4 | 4.5 | 3 | 6 | 15 |
| symbols | cancer_program | DEPMAP | 2 | 2 | 2 | 5 | 5 | 5 | 9 |
| symbols | disease_phenotype | LOCALDIS | 3 | 2 | 1 | 4 | 4 | 4 | 4 |
| fixture_annotation | biology_process_pathway | LOCAL | 3 | 3 | 1 | 4 | 4 | 4 | 4 |
| fixture_annotation | biology_process_pathway | REACTOME | 7 | 5 | 4 | 4 | 2 | 5 | 12 |
| fixture_annotation | cancer_program | DEPMAP | 2 | 2 | 2 | 4 | 3 | 5 | 7 |
| fixture_annotation | disease_phenotype | LOCALDIS | 3 | 2 | 1 | 4 | 4 | 4 | 4 |
| fixture_measured | biology_process_pathway | LOCAL | 3 | 3 | 1 | 3 | 3 | 3 | 3 |
| fixture_measured | biology_process_pathway | REACTOME | 7 | 5 | 4 | 4 | 2 | 4 | 11 |
| fixture_measured | cancer_program | DEPMAP | 2 | 2 | 2 | 3.5 | 3 | 4 | 6 |
| fixture_measured | disease_phenotype | LOCALDIS | 3 | 2 | 1 | 4 | 4 | 4 | 4 |

Removed terms by reason (metadata/removed_terms_size_filter.tsv.gz):

| target_namespace | reason | n_terms |
|---|---|---|
| fixture_annotation | broad_disease_term | 1 |
| fixture_annotation | too_large | 1 |
| fixture_annotation | too_small | 1 |
| fixture_measured | broad_disease_term | 1 |
| fixture_measured | too_large | 1 |
| fixture_measured | too_small | 1 |
| symbols | broad_disease_term | 1 |
| symbols | too_large | 1 |
| symbols | too_small | 1 |

## Terms within smaller gene universes (qc/universe_summary.tsv)

Terms below the minimum size there would drop out of a test on those genes; `alien subset` applies a gene list to this build.

| target_namespace | universe | universe_size | source_tag | n_terms | n_below_minimum | n_losing_over_20pct |
|---|---|---|---|---|---|---|
| fixture_annotation | protein_coding | 15 | DEPMAP | 2 | 0 | 0 |
| fixture_annotation | protein_coding | 15 | LOCAL | 1 | 0 | 0 |
| fixture_annotation | protein_coding | 15 | LOCALDIS | 1 | 0 | 0 |
| fixture_annotation | protein_coding | 15 | REACTOME | 4 | 0 | 0 |
| fixture_measured | protein_coding | 12 | DEPMAP | 2 | 0 | 0 |
| fixture_measured | protein_coding | 12 | LOCAL | 1 | 0 | 0 |
| fixture_measured | protein_coding | 12 | LOCALDIS | 1 | 0 | 0 |
| fixture_measured | protein_coding | 12 | REACTOME | 4 | 0 | 0 |

## Redundancy (qc/redundancy_summary.tsv)

| target_namespace | family | n_input | n_after_exact | n_after_jaccard | n_removed_exact | n_removed_jaccard | jaccard_cutoff |
|---|---|---|---|---|---|---|---|
| symbols | biology_process_pathway | 8 | 7 | 5 | 1 | 2 | 0.7 |
| symbols | cancer_program | 2 | 2 | 2 | 0 | 0 | 0.7 |
| symbols | disease_phenotype | 2 | 1 | 1 | 1 | 0 | 0.7 |
| fixture_annotation | biology_process_pathway | 8 | 7 | 5 | 1 | 2 | 0.7 |
| fixture_annotation | cancer_program | 2 | 2 | 2 | 0 | 0 | 0.7 |
| fixture_annotation | disease_phenotype | 2 | 1 | 1 | 1 | 0 | 0.7 |
| fixture_measured | biology_process_pathway | 8 | 7 | 5 | 1 | 2 | 0.7 |
| fixture_measured | cancer_program | 2 | 2 | 2 | 0 | 0 | 0.7 |
| fixture_measured | disease_phenotype | 2 | 1 | 1 | 1 | 0 | 0.7 |

## How many different terms are tested (qc/multiplicity.tsv)

Clusters are listed in metadata/term_clusters.tsv.gz; the participation ratio estimates the number of independent terms.

| target_namespace | source_tag | n_terms | n_near_copy | n_family | n_theme | participation_ratio |
|---|---|---|---|---|---|---|
| symbols | * | 8 | 8 | 8 | 8 | 7 |
| symbols | DEPMAP | 2 | 2 | 2 | 2 | 2 |
| symbols | LOCAL | 1 | 1 | 1 | 1 | 1 |
| symbols | LOCALDIS | 1 | 1 | 1 | 1 | 1 |
| symbols | REACTOME | 4 | 4 | 4 | 4 | 3.8 |
| fixture_annotation | * | 8 | 8 | 5 | 5 | 5.6 |
| fixture_annotation | DEPMAP | 2 | 2 | 2 | 2 | 2 |
| fixture_annotation | LOCAL | 1 | 1 | 1 | 1 | 1 |
| fixture_annotation | LOCALDIS | 1 | 1 | 1 | 1 | 1 |
| fixture_annotation | REACTOME | 4 | 4 | 3 | 3 | 3.5 |
| fixture_measured | * | 8 | 8 | 5 | 5 | 5.6 |
| fixture_measured | DEPMAP | 2 | 2 | 2 | 2 | 1.9 |
| fixture_measured | LOCAL | 1 | 1 | 1 | 1 | 1 |
| fixture_measured | LOCALDIS | 1 | 1 | 1 | 1 | 1 |
| fixture_measured | REACTOME | 4 | 4 | 3 | 3 | 3.5 |

## Mapping per source, over unique (term, gene) pairs (qc/mapping_summary.tsv)

| target_namespace | source_tag | n_unique_pairs_considered | mapping_rate_unique | n_gene_members_unmapped | n_ambiguous |
|---|---|---|---|---|---|
| symbols | LOCAL | 18 | 1 | 0 | 1 |
| symbols | REACTOME | 36 | 0.9167 | 1 | 2 |
| symbols | DEPMAP | 10 | 1 | 6 | 0 |
| symbols | LOCALDIS | 11 | 1 | 0 | 0 |
| fixture_annotation | LOCAL | 18 | 0.8333 | 2 | 1 |
| fixture_annotation | REACTOME | 36 | 0.8333 | 1 | 2 |
| fixture_annotation | DEPMAP | 10 | 0.8 | 1 | 1 |
| fixture_annotation | LOCALDIS | 11 | 1 | 0 | 0 |
| fixture_measured | LOCAL | 18 | 0.7778 | 3 | 1 |
| fixture_measured | REACTOME | 36 | 0.7778 | 3 | 2 |
| fixture_measured | DEPMAP | 10 | 0.7 | 2 | 1 |
| fixture_measured | LOCALDIS | 11 | 1 | 0 | 0 |

## Memberships mapped by a rescue rule (qc/mapping_status_summary.tsv)

| target_namespace | mapping_status | n_gene_members |
|---|---|---|
| fixture_annotation | hgnc_ensembl_tiebreak | 7 |
| fixture_annotation | ncbi_gene_history | 2 |
| fixture_annotation | archive_ensembl_rescue | 1 |
| fixture_annotation | hgnc_alias_symbol | 1 |
| fixture_annotation | hgnc_ensembl_preferred | 1 |
| fixture_annotation | hgnc_previous_symbol | 1 |
| fixture_annotation | manual_symbol_repair | 1 |
| fixture_annotation | ncbi_gene_info_synonym | 1 |
| fixture_measured | ncbi_gene_history | 2 |
| fixture_measured | archive_ensembl_rescue | 1 |
| fixture_measured | hgnc_alias_symbol | 1 |
| fixture_measured | hgnc_previous_symbol | 1 |
| fixture_measured | manual_symbol_repair | 1 |
| fixture_measured | ncbi_gene_info_synonym | 1 |

## Most frequent unmapped tokens (metadata/unmapped_genes.tsv.gz, top 10)

| input_gene | reason | memberships | terms |
|---|---|---|---|
| HHH8 | not_in_output_genes | 4 | 4 |
| NOTAGENE | unmapped_symbol | 3 | 1 |
| UNKNOWNDEP | unmapped_symbol | 3 | 1 |
| ALTL1 | not_in_primary_assembly | 2 | 1 |
| CLUS1 | locus_without_gene_id | 2 | 1 |
| NCBIOLD | unmapped_symbol | 2 | 2 |
| NCBIAMB | unmapped_symbol | 1 | 1 |
| NSYN7 | unmapped_symbol | 1 | 1 |
| RETIREDX | unmapped_symbol | 1 | 1 |

## Most frequent ambiguous tokens (metadata/ambiguous_gene_mappings.tsv.gz, top 10)

| input_gene | mapping_stage | memberships | terms |
|---|---|---|---|
| PREVDUP | hgnc_previous_symbol | 3 | 1 |
| SHARED | hgnc_alias_symbol | 3 | 1 |
| WRONGLOC | withdrawn_phenotype_symbol | 3 | 1 |
| NCBIAMB | ambiguous_ncbi_gene_history | 2 | 1 |

## Warnings (qc/warnings.txt)

- Target fixture_measured: 1 output_genes lack annotation-helper metadata; 1 have output_genes symbol metadata.
