"""Every table ALIEN reads or writes, declared once.

The output-file catalogue built from these columns is :data:`alien.output_files.OUTPUT_FILES`; ``docs/outputs.md``
is generated from it, so the documentation cannot drift from the code.
"""

from __future__ import annotations

from typing import Final

#: Bumped whenever an output file or column changes incompatibly.
OUTPUT_SCHEMA_VERSION: Final = 5

#: Bumped whenever a derived cache (normalized MSigDB parquet, NCBI maps, parsed GTF) changes layout.
CACHE_SCHEMA_VERSION: Final = 1

CANONICAL_COLUMNS: Final = (
    "term_id",
    "original_name",
    "display_name",
    "description",
    "external_id",
    "external_url",
    "pmid",
    "source",
    "source_tag",
    "collection",
    "subcollection",
    "family",
    "aspect",
    "db_version",
    "source_url",
    "source_license_note",
    "gene_symbol",
    "gene_ensembl_from_source",
    "metadata_json",
)
#: Columns that identify a term; two sources producing the same term_id with different values collide.
TERM_ID_IDENTITY_COLUMNS: Final = tuple(
    column for column in CANONICAL_COLUMNS if column not in {"term_id", "gene_symbol", "gene_ensembl_from_source"}
)
TERM_META_COLUMNS: Final = tuple(column for column in CANONICAL_COLUMNS if column not in {"gene_symbol"})

ROW_IDENTITY: Final = ("target_namespace", "family", "term_id", "source_tag")
UNMAPPED_COLUMNS: Final = (*ROW_IDENTITY, "input_gene", "attempted_current_symbol", "reason", "possible_matches")
NON_GENE_COLUMNS: Final = (*ROW_IDENTITY, "input_gene", "reason")
AMBIGUOUS_COLUMNS: Final = (
    *ROW_IDENTITY,
    "input_gene",
    "mapping_stage",
    "possible_symbols",
    "possible_ensembl_ids",
    "action",
)
ARCHIVE_AUDIT_COLUMNS: Final = (
    *ROW_IDENTITY,
    "input_symbol",
    "source_ensembl_id",
    "source_ensembl_stable",
    "archive_found",
    "archive_is_current",
    "archive_release",
    "archive_assembly",
    "archive_latest",
    "archive_possible_replacements",
    "archive_error",
    "rescued_ensembl_id",
    "rescue_status",
)
NCBI_AUDIT_COLUMNS: Final = (
    *ROW_IDENTITY,
    "input_gene",
    "ncbi_stage",
    "ncbi_status",
    "ncbi_current_symbol",
    "ncbi_gene_ids",
    "ncbi_ensembl_ids",
    "possible_symbols",
    "possible_ensembl_ids",
    "resolved_ensembl_id",
    "action",
)
MAPPING_STATUS_COLUMNS: Final = ("target_namespace", "family", "source_tag", "mapping_status", "n_gene_members")
SIZE_REMOVED_COLUMNS: Final = (
    "target_namespace",
    "family",
    "term_id",
    "original_name",
    "source_tag",
    "original_size_symbols",
    "mapped_size",
    "reason",
    "exclusion_rule",
)
SYMBOL_RESCUE_COLUMNS: Final = (
    "target_namespace",
    "source_tag",
    "input_gene",
    "source_ensembl_id",
    "mapping_status",
    "mapped_symbol",
    "ensembl_gene_id",
    "n_memberships",
    "n_terms",
    "example_term_id",
)
SOURCE_DISAGREEMENT_COLUMNS: Final = (
    "target_namespace",
    "source_tag",
    "input_gene",
    "source_ensembl_id",
    "hgnc_ensembl_id",
    "mapped_ensembl_id",
    "n_memberships",
    "n_terms",
    "example_term_id",
)
REDUNDANCY_REMOVED_COLUMNS: Final = (
    "target_namespace",
    "family",
    "term_id",
    "representative_term_id",
    "redundancy_cluster_id",
    "reason",
    "mapped_size",
    "jaccard_to_representative",
    "overlap_to_representative",
)
REDUNDANCY_SUMMARY_COLUMNS: Final = (
    "target_namespace",
    "family",
    "n_input",
    "n_after_exact",
    "n_after_jaccard",
    "n_removed_exact",
    "n_removed_jaccard",
    "jaccard_cutoff",
)
TERM_MANIFEST_COLUMNS: Final = (
    "term_id",
    "target_namespace",
    "original_name",
    "display_name",
    "name_group",
    "description",
    "external_id",
    "external_url",
    "pmid",
    "family",
    "aspect",
    "trait_category",
    "evidence_type",
    "source",
    "source_tag",
    "collection",
    "subcollection",
    "db_version",
    "source_url",
    "source_license_note",
    "original_size_symbols",
    "size_after_mapping",
    "mapped_fraction",
    "protein_coding_fraction",
    "size_protein_coding",
    "hub_fraction",
    "kept",
    "removed_reason",
    "representative_term_id",
    "redundancy_cluster_id",
)
SOURCE_MANIFEST_COLUMNS: Final = (
    "source",
    "source_tag",
    "collection",
    "subcollection",
    "family",
    "aspect",
    "db_version",
    "selected_library",
    "configured_name",
    "match",
    "match_method",
    "candidate_libraries",
    "n_terms",
    "n_memberships",
    "n_unique_symbols",
    "source_url",
    "source_license_note",
)
TERM_ID_COLLISION_COLUMNS: Final = (
    "term_id",
    "n_identities_for_term",
    "collision_identity_id",
    "n_rows",
    "n_gene_symbols",
    "sample_gene_symbols",
    *TERM_ID_IDENTITY_COLUMNS,
    "action",
    "resolved_term_id",
)
ANNOTATION_COLUMNS: Final = (
    "gencode_version",
    "ensembl_gene_id_versioned",
    "ensembl_gene_id",
    "gene_symbol",
    "gene_biotype",
    "seqname",
    "start",
    "end",
    "strand",
    "source_gtf",
    "target_id_metadata_source",
    "is_in_output_genes",
)
GENE_ID_LIST_COLUMNS: Final = ("input_gene_id", "ensembl_gene_id", "gene_symbol", "id_type")
TARGET_GENE_ID_COLUMNS: Final = (
    "target_namespace",
    "source_path",
    "source_id_column",
    "source_symbol_column",
    "input_gene_id",
    "ensembl_gene_id",
    "gene_symbol",
    "id_type",
    "has_annotation_metadata",
)
METADATA_FALLBACK_COLUMNS: Final = (
    "target_namespace",
    "fallback_index",
    "mode",
    "annotation",
    "annotation_path",
    "n_fallback_genes",
    "n_missing_before",
    "n_rows_added",
    "n_missing_after",
)
TARGET_NAMESPACE_SUMMARY_COLUMNS: Final = (
    "target_namespace",
    "output_gene_source",
    "output_genes_size",
    "gene_filter_size",
    "effective_target_size",
    "annotation_helper_size",
    "primary_annotation_helper_size",
    "metadata_fallback_helper_size",
    "output_genes_with_annotation_metadata",
    "annotation_metadata_coverage",
    "target_ids_missing_annotation_metadata",
    "annotation_ids_absent_from_target",
    "source_ensembl_ids_kept_without_annotation",
)
COLLECTION_SUMMARY_COLUMNS: Final = (
    "target_namespace",
    "family",
    "source_tag",
    "n_terms_before_filter",
    "n_terms_after_size_filter",
    "n_terms_after_redundancy",
    "median_size",
    "min_size",
    "max_size",
    "n_unique_genes",
)
MAPPING_SUMMARY_COLUMNS: Final = (
    "target_namespace",
    "family",
    "source_tag",
    "n_gene_members_original",
    "n_non_gene_token_dropped",
    "n_gene_members_considered_for_mapping",
    "n_unique_pairs_considered",
    "n_gene_members_mapped_raw",
    "n_gene_members_mapped_unique",
    "n_gene_members_collapsed_after_mapping",
    "n_gene_members_unmapped",
    "n_ambiguous",
    "mapping_rate_raw",
    "mapping_rate_unique",
    "n_terms_lost_because_too_small",
    "n_terms_lost_because_too_large",
)
TERM_LABEL_COLUMNS: Final = (
    "term_id",
    "source",
    "source_tag",
    "collection",
    "display_name",
    "external_id",
    "external_url",
    "description",
    "size_after_mapping",
    "size_protein_coding",
    "evidence_type",
    "trait_category",
    "direction",
    "pair_id",
    "name_group",
    "name_group_n_sources",
    "name_group_min_jaccard",
)
GENE_FREQUENCY_COLUMNS: Final = (
    "target_namespace",
    "gene",
    "gene_symbol",
    "source_tag",
    "n_terms",
    "share_of_source_terms",
    "n_terms_all_sources",
    "share_of_all_terms",
)
UNIVERSE_SENSITIVITY_COLUMNS: Final = (
    "target_namespace",
    "source_tag",
    "term_id",
    "universe",
    "size_full",
    "size_in_universe",
    "fraction_in_universe",
    "below_minimum",
)
UNIVERSE_SUMMARY_COLUMNS: Final = (
    "target_namespace",
    "universe",
    "universe_size",
    "source_tag",
    "n_terms",
    "n_below_minimum",
    "n_losing_over_20pct",
)
TERM_SIMILARITY_COLUMNS: Final = (
    "target_namespace",
    "term_a",
    "term_b",
    "size_a",
    "size_b",
    "intersection",
    "jaccard",
    "overlap_coefficient",
)
MULTIPLICITY_COLUMNS: Final = (
    "target_namespace",
    "source_tag",
    "n_terms",
    "n_near_copy",
    "n_family",
    "n_theme",
    "participation_ratio",
)
MEMBERSHIP_COLUMNS: Final = ("target_namespace", "term_id", "gene")
UNMATCHED_NAME_COLUMNS: Final = ("term_id", "source_tag", "original_name", "reason", "candidates")
TERM_RELATION_COLUMNS: Final = ("target_namespace", "term_id", "parent_term_id", "ontology", "n_steps")
NCBI_ID_DISAGREEMENT_COLUMNS: Final = (
    "target_namespace",
    "gene_symbol",
    "hgnc_ncbi_gene_id",
    "ncbi_gene_id",
    "used_gene_id",
)
GENE_ID_HELPER_COLUMNS: Final = ("target_gene_id", "gene_symbol", "gene_biotype")
TERM_CLUSTER_COLUMNS: Final = (
    "target_namespace",
    "term_id",
    "near_copy",
    "family",
    "theme",
)
TERM_SET_EXCEPTION_COLUMNS: Final = (
    "target_namespace",
    "family",
    "source_tag",
    "term_id",
    "size",
    "exception",
    "decided_by",
)
TERM_UNIVERSE_COLUMNS: Final = (
    "target_namespace",
    "term_id",
    "size_full",
    "size_in_universe",
    "fraction_in_universe",
    "tested",
)
ARCHIVE_SUMMARY_COLUMNS: Final = ("target_namespace", "rescue_status", "n")
NON_GENE_SUMMARY_COLUMNS: Final = ("target_namespace", "family", "source_tag", "reason", "n")
NCBI_SUMMARY_COLUMNS: Final = ("target_namespace", "ncbi_stage", "ncbi_status", "action", "n")
