"""qc/report.md: a one-page summary of a build, assembled from tables the build already computed."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

import pandas as pd

from ..model import MappingStatus
from .provenance import development_version

#: Statuses left out of the rescue summary: the normal path, and memberships that were not mapped.
NOT_RESCUES = frozenset(
    {
        MappingStatus.DIRECT_SOURCE_ENSEMBL,
        MappingStatus.DIRECT_NCBI_GENE_ID,
        MappingStatus.HGNC_CURRENT_SYMBOL,
        MappingStatus.AMBIGUOUS_DROP,
        MappingStatus.UNMAPPED_DROP,
        MappingStatus.NOT_IN_OUTPUT_GENES,
        MappingStatus.NOT_IN_TARGET,
        MappingStatus.NON_GENE_TOKEN_DROP,
    }
)
TOP_TOKENS = 10


def _cell(value: Any) -> str:
    if isinstance(value, float):
        return f"{value:.4f}".rstrip("0").rstrip(".") if value % 1 else f"{int(value)}"
    return str(value).replace("|", "\\|")


def markdown_table(frame: pd.DataFrame, columns: Sequence[str] | None = None) -> list[str]:
    """A GitHub-flavoured Markdown table; an em dash line when the frame is empty."""
    if frame.empty:
        return ["—"]
    cols = list(columns or frame.columns)
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    lines += ["| " + " | ".join(_cell(row[c]) for c in cols) + " |" for _, row in frame[cols].iterrows()]
    return lines


def _sources(manifest: pd.DataFrame) -> list[str]:
    if manifest.empty:
        return ["—"]
    frame = manifest.fillna("").copy()
    frame["library or collection"] = [
        lib or " ".join(filter(None, [col, sub]))
        for lib, col, sub in zip(frame["selected_library"], frame["collection"], frame["subcollection"], strict=True)
    ]
    return markdown_table(
        frame, ["source", "source_tag", "library or collection", "db_version", "n_terms", "n_memberships"]
    )


def _development(provenance: Mapping[str, Any]) -> str:
    """The exact source revision when the build did not come from a tagged release."""
    revision = development_version(str(provenance.get("git_describe", "")))
    return f" (development tree {revision})" if revision else ""


def _licence_notices(manifest: pd.DataFrame) -> list[str]:
    """One line per source whose licence restricts what may be done with the GMTs (non-commercial, share alike)."""
    if manifest.empty:
        return []
    noted = manifest.fillna("").drop_duplicates(["source", "source_license_note"])
    restricted = noted[noted["source_license_note"].str.contains("CC BY-NC", regex=False)]
    return [
        f"**Licence:** this build contains {source} terms, and GMTs that include them carry their terms: {note}"
        for source, note in zip(restricted["source"], restricted["source_license_note"], strict=True)
    ]


def _top_tokens(frame: pd.DataFrame, detail: str) -> pd.DataFrame:
    if frame.empty:
        return frame
    grouped = frame.groupby(["input_gene", detail], dropna=False)
    top = grouped.agg(memberships=("term_id", "size"), terms=("term_id", "nunique")).reset_index()
    return top.sort_values(["memberships", "input_gene"], ascending=[False, True]).head(TOP_TOKENS)


def _rescues(status: pd.DataFrame) -> pd.DataFrame:
    if status.empty:
        return status
    rescued = status[~status["mapping_status"].isin([str(s) for s in NOT_RESCUES])].copy()
    rescued["n_gene_members"] = pd.to_numeric(rescued["n_gene_members"])
    summed = rescued.groupby(["target_namespace", "mapping_status"])["n_gene_members"].sum().reset_index()
    return summed.sort_values(["target_namespace", "n_gene_members"], ascending=[True, False])


def _removed(removed: pd.DataFrame) -> pd.DataFrame:
    if removed.empty:
        return removed
    return removed.groupby(["target_namespace", "reason"]).size().rename("n_terms").reset_index()


def _exceptions(frame: pd.DataFrame) -> list[str]:
    """Terms kept by one decision for all namespaces although this namespace's size limits differ."""
    if frame.empty:
        return []
    counts = frame.groupby(["target_namespace", "decided_by", "exception"]).size().rename("n_terms").reset_index()
    return [
        "Kept by the shared term list against a namespace's own limits (qc/term_set_exceptions.tsv):",
        "",
        *markdown_table(counts),
        "",
    ]


def render(tables: Mapping[str, pd.DataFrame], provenance: Mapping[str, Any], warnings: Sequence[str]) -> str:
    """The report text; ``tables`` maps output paths (as in the output directory) to the frames written there."""

    def table(name: str) -> pd.DataFrame:
        return tables.get(name, pd.DataFrame())

    lines = [
        "# ALIEN build report",
        "",
        f"ALIEN {provenance.get('alien_version', '')}{_development(provenance)}, "
        f"output schema {provenance.get('output_schema_version', '')}, "
        "cache mode {provenance.get('cache_mode', '')}. Versions, hashes and the configuration are in "
        "metadata/source_provenance.json and metadata/alien.lock.json. Every number below comes from a table in this "
        "output directory; the file is named in each heading.",
        "",
        "## Sources (metadata/source_manifest.tsv)",
        "",
        *_sources(table("metadata/source_manifest.tsv")),
        "",
        *(line for notice in _licence_notices(table("metadata/source_manifest.tsv")) for line in (notice, "")),
        "## Terms through the filters (qc/collection_summary.tsv)",
        "",
        *markdown_table(table("qc/collection_summary.tsv")),
        "",
        "Removed terms by reason (metadata/removed_terms_size_filter.tsv.gz):",
        "",
        *markdown_table(_removed(table("metadata/removed_terms_size_filter.tsv.gz"))),
        "",
        *_exceptions(table("qc/term_set_exceptions.tsv")),
        "## Terms within smaller gene universes (qc/universe_summary.tsv)",
        "",
        "Terms below the minimum size there would drop out of a test on those genes; `alien subset` applies a gene "
        "list to this build.",
        "",
        *markdown_table(table("qc/universe_summary.tsv")),
        "",
        "## Redundancy (qc/redundancy_summary.tsv)",
        "",
        *markdown_table(table("qc/redundancy_summary.tsv")),
        "",
        "## How many different terms are tested (qc/multiplicity.tsv)",
        "",
        "Clusters are listed in metadata/term_clusters.tsv.gz; the participation ratio estimates the number of "
        "independent terms.",
        "",
        *markdown_table(table("qc/multiplicity.tsv")),
        "",
        "## Mapping per source, over unique (term, gene) pairs (qc/mapping_summary.tsv)",
        "",
        *markdown_table(
            table("qc/mapping_summary.tsv"),
            [
                "target_namespace",
                "source_tag",
                "n_unique_pairs_considered",
                "mapping_rate_unique",
                "n_gene_members_unmapped",
                "n_ambiguous",
            ],
        ),
        "",
        "## Memberships mapped by a rescue rule (qc/mapping_status_summary.tsv)",
        "",
        *markdown_table(_rescues(table("qc/mapping_status_summary.tsv"))),
        "",
        f"## Most frequent unmapped tokens (metadata/unmapped_genes.tsv.gz, top {TOP_TOKENS})",
        "",
        *markdown_table(_top_tokens(table("metadata/unmapped_genes.tsv.gz"), "reason")),
        "",
        f"## Most frequent ambiguous tokens (metadata/ambiguous_gene_mappings.tsv.gz, top {TOP_TOKENS})",
        "",
        *markdown_table(_top_tokens(table("metadata/ambiguous_gene_mappings.tsv.gz"), "mapping_stage")),
        "",
        "## Warnings (qc/warnings.txt)",
        "",
        *([f"- {warning}" for warning in warnings] or ["None."]),
    ]
    return "\n".join(lines) + "\n"
