"""Every metadata/ and qc/ table of a build, assembled from the results of its stages."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import pandas as pd

from ..config.schema import AlienConfig
from ..filtering import FilterResult
from ..filtering.genes import biotype_map, gene_frequency
from ..mapping import MappingResult
from ..model import Target, TermSet
from ..resources.gene_ids import disagreement_rows
from ..resources.term_annotation import TermAnnotations
from ..schema import (
    AMBIGUOUS_COLUMNS,
    ARCHIVE_AUDIT_COLUMNS,
    MAPPING_STATUS_COLUMNS,
    NCBI_AUDIT_COLUMNS,
    NON_GENE_COLUMNS,
    SOURCE_DISAGREEMENT_COLUMNS,
    SYMBOL_RESCUE_COLUMNS,
    UNMAPPED_COLUMNS,
)
from . import labels, manifest, qc, relations, similarity, universes


@dataclass(frozen=True, eq=False)
class BuildData:
    """What the stages of one build produced; ``filtered_input`` is what the filters received."""

    memberships: pd.DataFrame
    targets: Sequence[Target]
    mapping: MappingResult
    filtered_input: dict[str, TermSet]
    filtered: FilterResult
    annotations: TermAnnotations


def report_tables(data: BuildData, config: AlienConfig) -> dict[str, tuple[pd.DataFrame, Sequence[str] | None]]:
    """Every metadata/ and qc/ table, keyed by its path inside the output directory."""
    memberships, targets, mapping, filtered = data.memberships, data.targets, data.mapping, data.filtered
    annotations = data.annotations
    tables = {"unmapped": mapping.unmapped, "ambiguous": mapping.ambiguous, "non_gene": mapping.non_gene}
    biotypes = {target.name: biotype_map(target) for target in targets}
    term_manifest = manifest.build_term_manifest(
        memberships, mapping.terms, filtered, biotypes, data.filtered_input, annotations.fields
    )
    sensitivity = universes.universe_sensitivity(filtered.filtered, targets, config.filtering.min_size_default)
    found = {namespace: similarity.overlaps(terms) for namespace, terms in filtered.filtered.items()}
    clusters = similarity.term_clusters(filtered.filtered, found, config)
    return {
        "metadata/source_manifest.tsv": (manifest.build_source_manifest(memberships), None),
        "metadata/term_manifest.tsv.gz": (term_manifest, None),
        "metadata/term_labels.tsv": (labels.build_term_labels(term_manifest, filtered.filtered), None),
        "metadata/term_similarity.parquet": (similarity.similarity_table(found), None),
        "metadata/term_clusters.tsv.gz": (clusters, None),
        "metadata/term_relations.tsv.gz": (relations.term_relations(filtered.filtered, annotations), None),
        "metadata/unmatched_term_names.tsv": (annotations.unmatched_table(), None),
        "qc/multiplicity.tsv": (similarity.multiplicity(filtered.filtered, found, clusters), None),
        "metadata/ncbi_gene_id_disagreements.tsv": (disagreement_rows(targets), None),
        "metadata/target_metadata_fallbacks.tsv": (qc.metadata_fallback_table(targets), None),
        "metadata/target_output_genes.tsv.gz": (qc.target_gene_id_table(targets, "output_genes"), None),
        "metadata/target_gene_filter.tsv.gz": (qc.target_gene_id_table(targets, "gene_filter"), None),
        "metadata/removed_terms_size_filter.tsv.gz": (filtered.removed_size, None),
        "metadata/removed_terms_redundancy.tsv.gz": (filtered.removed_redundancy, None),
        "metadata/unmapped_genes.tsv.gz": (mapping.unmapped, UNMAPPED_COLUMNS),
        "metadata/symbol_rescues.tsv.gz": (mapping.symbol_rescues, SYMBOL_RESCUE_COLUMNS),
        "metadata/source_ensembl_disagreements.tsv.gz": (mapping.source_disagreements, SOURCE_DISAGREEMENT_COLUMNS),
        "metadata/dropped_non_gene_tokens.tsv.gz": (mapping.non_gene, NON_GENE_COLUMNS),
        "metadata/ambiguous_gene_mappings.tsv.gz": (mapping.ambiguous, AMBIGUOUS_COLUMNS),
        "metadata/ensembl_archive_audit.tsv.gz": (mapping.archive_audit, ARCHIVE_AUDIT_COLUMNS),
        "metadata/ncbi_gene_rescue_audit.tsv.gz": (mapping.ncbi_audit, NCBI_AUDIT_COLUMNS),
        "qc/ensembl_archive_summary.tsv": (qc.archive_summary(mapping.archive_audit), None),
        "qc/non_gene_token_summary.tsv": (qc.non_gene_summary(mapping.non_gene), None),
        "qc/ncbi_gene_rescue_summary.tsv": (qc.ncbi_summary(mapping.ncbi_audit), None),
        "qc/target_namespace_summary.tsv": (qc.target_namespace_summary(targets, memberships), None),
        "qc/mapping_status_summary.tsv": (mapping.status_summary, MAPPING_STATUS_COLUMNS),
        "qc/gene_frequency.tsv.gz": (gene_frequency(filtered.filtered, targets), None),
        "qc/universe_sensitivity.tsv.gz": (sensitivity, None),
        "qc/universe_summary.tsv": (universes.universe_summary(sensitivity, targets), None),
        "qc/mapping_summary.tsv": (
            qc.mapping_summary(memberships, mapping.terms, tables, filtered.removed_size, mapping.status_summary),
            None,
        ),
        "qc/term_set_exceptions.tsv": (filtered.exceptions, None),
        "qc/redundancy_summary.tsv": (filtered.redundancy_summary, None),
        "qc/collection_summary.tsv": (
            qc.collection_summary(mapping.terms, filtered.size_filtered, filtered.filtered),
            None,
        ),
    }
