"""The kept terms in further forms: one GMT per source, representatives only, a Parquet table and gene lists."""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path

import pandas as pd

from ..config.schema import OutputsConfig
from ..io.atomic import atomic_write_text
from ..io.gmt import write_gmt
from ..io.tables import write_parquet
from ..model import Target, TermSet, sanitize_term_id
from ..schema import MEMBERSHIP_COLUMNS


def memberships_table(final: Mapping[str, TermSet]) -> pd.DataFrame:
    """Sorted (namespace, term, gene) rows; categories make the Parquet file small and quick to load."""
    rows = [
        (namespace, term_id, gene)
        for namespace, terms in final.items()
        for term_id in sorted(terms)
        for gene in sorted(terms[term_id].genes)
    ]
    return pd.DataFrame(rows, columns=list(MEMBERSHIP_COLUMNS)).astype("category")


def _write_list(path: Path, genes: Iterable[str]) -> None:
    atomic_write_text(path, "".join(f"{gene}\n" for gene in sorted(genes)))


def write_formats(
    outdir: Path,
    final: Mapping[str, TermSet],
    targets: Sequence[Target],
    clusters: pd.DataFrame,
    outputs: OutputsConfig,
) -> None:
    """Write everything beside the combined GMTs that restates their content for other tools."""
    metadata = outdir / "metadata"
    write_parquet(memberships_table(final), metadata / "memberships.parquet")
    for target in targets:
        _write_list(metadata / f"universe_{target.name}.txt", target.effective_ids)
    for namespace, terms in final.items():
        _write_list(metadata / f"genes_in_terms_{namespace}.txt", {g for r in terms.values() for g in r.genes})
        if outputs.split_by == "source_tag":
            for tag in sorted({record.source_tag for record in terms.values()}):
                own = {t: record for t, record in terms.items() if record.source_tag == tag}
                path = outdir / "gmt_by_source" / namespace / f"{sanitize_term_id(tag)}.gmt"
                write_gmt(own, path, outputs.gmt_description)
        if outputs.slim is not None:
            heads = set(clusters.loc[clusters["target_namespace"] == namespace, outputs.slim])
            slim = {t: record for t, record in terms.items() if t in heads}
            write_gmt(slim, outdir / "gmt_slim" / f"{namespace}.gmt", outputs.gmt_description)
