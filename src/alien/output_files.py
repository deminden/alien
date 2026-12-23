"""The output-file catalogue: every file a build writes, its modes and columns, declared once.

``docs/outputs.md`` is generated from :data:`OUTPUT_FILES` (``python scripts/generate_outputs_doc.py``).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Final

from .schema import (
    AMBIGUOUS_COLUMNS,
    ANNOTATION_COLUMNS,
    ARCHIVE_AUDIT_COLUMNS,
    ARCHIVE_SUMMARY_COLUMNS,
    COLLECTION_SUMMARY_COLUMNS,
    GENE_FREQUENCY_COLUMNS,
    MAPPING_STATUS_COLUMNS,
    MAPPING_SUMMARY_COLUMNS,
    MEMBERSHIP_COLUMNS,
    METADATA_FALLBACK_COLUMNS,
    MULTIPLICITY_COLUMNS,
    NCBI_AUDIT_COLUMNS,
    NCBI_ID_DISAGREEMENT_COLUMNS,
    NCBI_SUMMARY_COLUMNS,
    NON_GENE_COLUMNS,
    NON_GENE_SUMMARY_COLUMNS,
    REDUNDANCY_REMOVED_COLUMNS,
    REDUNDANCY_SUMMARY_COLUMNS,
    SIZE_REMOVED_COLUMNS,
    SOURCE_DISAGREEMENT_COLUMNS,
    SOURCE_MANIFEST_COLUMNS,
    SYMBOL_RESCUE_COLUMNS,
    TARGET_GENE_ID_COLUMNS,
    TARGET_NAMESPACE_SUMMARY_COLUMNS,
    TERM_CLUSTER_COLUMNS,
    TERM_ID_COLLISION_COLUMNS,
    TERM_LABEL_COLUMNS,
    TERM_MANIFEST_COLUMNS,
    TERM_RELATION_COLUMNS,
    TERM_SET_EXCEPTION_COLUMNS,
    TERM_SIMILARITY_COLUMNS,
    TERM_UNIVERSE_COLUMNS,
    UNIVERSE_SENSITIVITY_COLUMNS,
    UNIVERSE_SUMMARY_COLUMNS,
    UNMAPPED_COLUMNS,
    UNMATCHED_NAME_COLUMNS,
)


@dataclass(frozen=True)
class OutputFile:
    path: str
    description: str
    columns: tuple[str, ...] = ()
    modes: tuple[str, ...] = ("full",)


OUTPUT_FILES: Final = (
    OutputFile(
        "gmt/<namespace>.gmt",
        "One GMT per namespace (symbols plus each target). Terms sorted by ID; genes sorted; empty terms omitted.",
        modes=("full", "minimal", "gmt"),
    ),
    OutputFile(
        "gmt_by_source/<namespace>/<SOURCE_TAG>.gmt",
        "Only with `outputs.split_by: source_tag`: the same terms, one GMT per source.",
        modes=("full", "minimal", "gmt"),
    ),
    OutputFile(
        "gmt_slim/<namespace>.gmt",
        "Only with `outputs.slim`: the representative of each cluster at the chosen level of `term_clusters`.",
        modes=("full", "minimal", "gmt"),
    ),
    OutputFile(
        "MANIFEST.json",
        "Every file in the build with sha256 and size, the ALIEN version (with `source_revision` when built from "
        "a development tree), output schema version and mode, and "
        "`empty_tables`: audit tables that had no rows and were therefore not written. Written last; `alien verify` "
        "re-hashes against it.",
        modes=("full", "minimal", "gmt"),
    ),
    OutputFile(
        "metadata/effective_config.yml",
        "The validated configuration used, without project.outdir.",
        modes=("full", "minimal"),
    ),
    OutputFile(
        "metadata/source_provenance.json",
        "ALIEN version, packages, platform, config sha256, every input file and remote resource with hashes, "
        "redundancy settings, worker count and warnings. The only file with a timestamp.",
        modes=("full", "minimal"),
    ),
    OutputFile(
        "metadata/alien.lock.json",
        "The remote resources (with sha256) and resolved choices this build used, in lock-file format: "
        "`alien build CONFIG --frozen --lock OUTDIR/metadata/alien.lock.json` rebuilds from the same bytes.",
        modes=("full", "minimal"),
    ),
    OutputFile(
        "metadata/source_manifest.tsv",
        "One row per loaded source collection.",
        SOURCE_MANIFEST_COLUMNS,
        ("full", "minimal"),
    ),
    OutputFile(
        "metadata/term_manifest.tsv.gz",
        "One row per (term, namespace) with the namespace-specific outcome.",
        TERM_MANIFEST_COLUMNS,
        ("full", "minimal"),
    ),
    OutputFile(
        "metadata/term_labels.tsv",
        "One row per term in any GMT, for labelling results downstream: its readable name (from GO, HPO, Reactome, "
        "WikiPathways or MONDO; the upstream spelling otherwise), the upstream identifier (GO, Reactome, WikiPathways, "
        "HPO, MONDO, EFO, UMLS or MSigDB M-number), its URL and description, and its sizes in the first target "
        "namespace that keeps it. `evidence_type` says what the memberships rest on; `trait_category` splits GWAS "
        "Catalog traits into diseases, measurements and others; `direction` and `pair_id` join the up and down halves "
        "of a signature; `name_group` joins terms of the same name from several sources, with the lowest Jaccard "
        "similarity between their gene sets.",
        TERM_LABEL_COLUMNS,
        ("full", "minimal"),
    ),
    OutputFile(
        "metadata/memberships.parquet",
        "Every kept (term, gene) pair per namespace, sorted; the GMTs as one table.",
        MEMBERSHIP_COLUMNS,
    ),
    OutputFile("metadata/universe_<target>.txt", "Every gene ID the target may hold, one per line."),
    OutputFile("metadata/genes_in_terms_<namespace>.txt", "The genes in at least one kept term, one per line."),
    OutputFile(
        "metadata/term_similarity.parquet",
        "Pairs of kept terms with a Jaccard similarity of at least 0.2 or an overlap coefficient of at least 0.8, for "
        "collapsing or reweighting results. Nothing is removed by it.",
        TERM_SIMILARITY_COLUMNS,
    ),
    OutputFile(
        "metadata/term_clusters.tsv.gz",
        "For every kept term, its representative at three levels: `near_copy` (Jaccard 0.7), `family` (Jaccard 0.5, or "
        "90% inside a term up to five times larger) and `theme` (Jaccard 0.5, or 90% inside any larger term). A term "
        "is always similar to its own representative.",
        TERM_CLUSTER_COLUMNS,
        ("full", "minimal"),
    ),
    OutputFile(
        "metadata/term_relations.tsv.gz",
        "For kept GO, HPO and Reactome terms, their nearest kept ancestors in the ontology (`n_steps` 1: a direct "
        "parent; more: the terms between were not kept).",
        TERM_RELATION_COLUMNS,
        ("full", "minimal"),
    ),
    OutputFile(
        "metadata/unmatched_term_names.tsv",
        "Enrichr disease terms whose name matches no MONDO or HPO label or exact synonym, or several equally well.",
        UNMATCHED_NAME_COLUMNS,
    ),
    OutputFile(
        "metadata/target_metadata_fallbacks.tsv",
        "What each annotation metadata fallback added.",
        METADATA_FALLBACK_COLUMNS,
        ("full", "minimal"),
    ),
    OutputFile(
        "metadata/target_output_genes.tsv.gz",
        "Configured output_genes per target.",
        TARGET_GENE_ID_COLUMNS,
        ("full", "minimal"),
    ),
    OutputFile(
        "metadata/target_gene_filter.tsv.gz",
        "Configured gene_filter IDs per target.",
        TARGET_GENE_ID_COLUMNS,
        ("full", "minimal"),
    ),
    OutputFile(
        "metadata/gene_mapping_<target>.tsv.gz",
        "The annotation helper used for one target (GTF, fallbacks and output-gene symbol rows). For `hgnc_symbol` and "
        "`ncbi_gene` targets it has the columns `target_gene_id`, `gene_symbol` and `gene_biotype`.",
        ANNOTATION_COLUMNS,
    ),
    OutputFile(
        "metadata/ncbi_gene_id_disagreements.tsv",
        "Only for `ncbi_gene` targets: symbols whose NCBI Gene ID differs between HGNC and NCBI Gene, and the ID used.",
        NCBI_ID_DISAGREEMENT_COLUMNS,
    ),
    OutputFile(
        "metadata/gene_symbol_master.tsv.gz",
        "The HGNC complete set used for symbol resolution; only with `outputs.copy_resources: true`.",
    ),
    OutputFile(
        "metadata/removed_terms_size_filter.tsv.gz",
        "Terms removed by size or broad-term filters.",
        SIZE_REMOVED_COLUMNS,
    ),
    OutputFile(
        "metadata/removed_terms_redundancy.tsv.gz",
        "Terms removed as exact or Jaccard duplicates.",
        REDUNDANCY_REMOVED_COLUMNS,
    ),
    OutputFile("metadata/unmapped_genes.tsv.gz", "Memberships that could not be mapped.", UNMAPPED_COLUMNS),
    OutputFile(
        "metadata/symbol_rescues.tsv.gz",
        "Each distinct source token mapped by anything other than a source Ensembl ID or an exact current symbol "
        "(previous symbol, alias, case, legacy name, NCBI, archive), with how many memberships and terms it reached.",
        SYMBOL_RESCUE_COLUMNS,
    ),
    OutputFile(
        "metadata/source_ensembl_disagreements.tsv.gz",
        "Members whose source Ensembl ID is a target ID while HGNC's ID for their exact current symbol is another "
        "target ID; `mapped_ensembl_id` says which was used (see gene_mapping.prefer_hgnc_over_source_ensembl).",
        SOURCE_DISAGREEMENT_COLUMNS,
    ),
    OutputFile(
        "metadata/dropped_non_gene_tokens.tsv.gz",
        "Memberships dropped as configured non-gene tokens.",
        NON_GENE_COLUMNS,
    ),
    OutputFile(
        "metadata/ambiguous_gene_mappings.tsv.gz",
        "Memberships dropped because a symbol matched several genes.",
        AMBIGUOUS_COLUMNS,
    ),
    OutputFile(
        "metadata/ensembl_archive_audit.tsv.gz",
        "Every source Ensembl ID checked against the Ensembl archive and its outcome.",
        ARCHIVE_AUDIT_COLUMNS,
    ),
    OutputFile(
        "metadata/ncbi_gene_rescue_audit.tsv.gz", "Every NCBI Gene rescue attempt and its outcome.", NCBI_AUDIT_COLUMNS
    ),
    OutputFile(
        "metadata/term_id_collisions.tsv",
        "Only when two sources produce the same term_id with different identities.",
        TERM_ID_COLLISION_COLUMNS,
    ),
    OutputFile(
        "qc/collection_summary.tsv", "Term counts and sizes after each filter stage.", COLLECTION_SUMMARY_COLUMNS
    ),
    OutputFile("qc/collection_summary.json", "The same table as JSON records."),
    OutputFile(
        "qc/report.md",
        "One page for a lab notebook: sources and versions, terms through each filter, mapping rate per source over "
        "unique pairs, rescues per status, the most frequent unmapped and ambiguous tokens, redundancy and warnings. "
        "Assembled from the other tables; each section names its table.",
        modes=("full", "minimal"),
    ),
    OutputFile(
        "qc/mapping_summary.tsv",
        "Mapping counts and rates per namespace, family and source.",
        MAPPING_SUMMARY_COLUMNS,
        ("full", "minimal"),
    ),
    OutputFile(
        "qc/gene_frequency.tsv.gz",
        "Per namespace, gene and source tag: how many kept terms hold the gene and their share of the source's terms "
        "(hub genes and common essentials stand out).",
        GENE_FREQUENCY_COLUMNS,
    ),
    OutputFile(
        "qc/multiplicity.tsv",
        "Per namespace and source tag (`*` for all): kept terms, clusters at each level of `term_clusters`, and the "
        "participation ratio of the Jaccard matrix, an estimate of how many independent terms are tested.",
        MULTIPLICITY_COLUMNS,
        ("full", "minimal"),
    ),
    OutputFile(
        "qc/term_set_exceptions.tsv",
        "Only with `filtering.decision_namespace` or `filtering.term_set`: kept terms that this namespace's own size "
        "limits would have removed (`below_minimum`, `above_maximum`), and terms without a gene here (`no_genes`).",
        TERM_SET_EXCEPTION_COLUMNS,
        ("full", "minimal"),
    ),
    OutputFile(
        "qc/universe_sensitivity.tsv.gz",
        "Size of every kept term within the protein-coding genes of the target and within each configured "
        "`targets[].reference_universes` list, and whether it falls below the minimum size there.",
        UNIVERSE_SENSITIVITY_COLUMNS,
    ),
    OutputFile(
        "qc/universe_summary.tsv",
        "The same per universe and source tag: terms below the minimum size, and terms that lose more than 20% of "
        "their genes.",
        UNIVERSE_SUMMARY_COLUMNS,
        ("full", "minimal"),
    ),
    OutputFile("qc/mapping_status_summary.tsv", "Membership counts per mapping status.", MAPPING_STATUS_COLUMNS),
    OutputFile(
        "qc/redundancy_summary.tsv",
        "Term counts through exact and Jaccard redundancy removal.",
        REDUNDANCY_SUMMARY_COLUMNS,
        ("full", "minimal"),
    ),
    OutputFile(
        "qc/target_namespace_summary.tsv",
        "Target ID-set sizes and annotation coverage.",
        TARGET_NAMESPACE_SUMMARY_COLUMNS,
        ("full", "minimal"),
    ),
    OutputFile("qc/ensembl_archive_summary.tsv", "Archive audit counts by status.", ARCHIVE_SUMMARY_COLUMNS),
    OutputFile("qc/non_gene_token_summary.tsv", "Dropped non-gene tokens by source.", NON_GENE_SUMMARY_COLUMNS),
    OutputFile("qc/ncbi_gene_rescue_summary.tsv", "NCBI rescue counts by stage and outcome.", NCBI_SUMMARY_COLUMNS),
    OutputFile("qc/warnings.txt", "Build warnings, one per line.", modes=("full", "minimal")),
    OutputFile(
        "metadata/term_universe.tsv",
        "Written by `alien subset` only: every term of the full build with its size before and after restriction to "
        "the gene list, and whether it still reaches the minimum size.",
        TERM_UNIVERSE_COLUMNS,
        ("subset",),
    ),
    OutputFile(
        "metadata/subset.json",
        "Written by `alien subset` only: hashes of the build's manifest and of the gene list, genes listed and "
        "matched, and the options used.",
        modes=("subset",),
    ),
)
