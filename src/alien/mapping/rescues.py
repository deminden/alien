"""The two per-token audit tables of a mapping: rescues (tokens mapped other than by an exact match) and
disagreements between a source Ensembl ID and HGNC."""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd

from ..model import (
    MappingStatus,
)
from ..schema import (
    SOURCE_DISAGREEMENT_COLUMNS,
    SYMBOL_RESCUE_COLUMNS,
)
from .resolver import MappingContext, MappingOutcome, source_hgnc_disagreement

if TYPE_CHECKING:
    from .project import Memberships

#: Statuses that are not a plain exact match; each distinct token reaching one is listed in symbol_rescues.
_PLAIN_STATUSES = frozenset(
    {MappingStatus.DIRECT_SOURCE_ENSEMBL, MappingStatus.DIRECT_NCBI_GENE_ID, MappingStatus.HGNC_CURRENT_SYMBOL}
)


def rescue_table(
    members: Memberships,
    namespace: str,
    codes: np.ndarray,
    keys: Sequence[tuple[Any, ...]],
    outcomes: Sequence[MappingOutcome],
) -> pd.DataFrame:
    """One row per (source tag, token) mapped by anything other than a direct ID or exact current symbol."""
    flagged = np.asarray([o.status.is_mapped and o.status not in _PLAIN_STATUSES for o in outcomes], dtype=bool)
    selected = np.flatnonzero(flagged[codes]) if len(codes) else np.asarray([], dtype=int)
    if not len(selected):
        return pd.DataFrame(columns=list(SYMBOL_RESCUE_COLUMNS))
    frame = pd.DataFrame(
        {
            "code": codes[selected],
            "source_tag": members.rows["source_tag"].to_numpy()[selected],
            "term_id": members.term_ids[selected],
        }
    )
    grouped = (
        frame.groupby(["source_tag", "code"], sort=False)
        .agg(n_memberships=("term_id", "size"), n_terms=("term_id", "nunique"), example_term_id=("term_id", "min"))
        .reset_index()
    )
    rows = []
    for tag, code, n_rows, n_terms, example in grouped.itertuples(index=False):
        outcome, key = outcomes[code], keys[code]
        rows.append(
            {
                "target_namespace": namespace,
                "source_tag": tag,
                "input_gene": str(key[0]),
                "source_ensembl_id": str(key[1]),
                "mapping_status": outcome.status.value,
                "mapped_symbol": outcome.current_symbol,
                "ensembl_gene_id": outcome.ensembl_id,
                "n_memberships": int(n_rows),
                "n_terms": int(n_terms),
                "example_term_id": example,
            }
        )
    table = pd.DataFrame(rows, columns=list(SYMBOL_RESCUE_COLUMNS))
    return table.sort_values(
        ["target_namespace", "mapping_status", "source_tag", "n_memberships", "input_gene"],
        ascending=[True, True, True, False, True],
        kind="mergesort",
    ).reset_index(drop=True)


def disagreement_table(
    members: Memberships, namespace: str, codes: np.ndarray, keys: Sequence[tuple[Any, ...]], ctx: MappingContext
) -> pd.DataFrame:
    """One row per (source tag, symbol, source ID) whose source Ensembl ID and HGNC ID are different target IDs."""
    official = [
        source_hgnc_disagreement(str(k[0]), str(k[1]), ctx) if str(k[1]) in ctx.target_ids else "" for k in keys
    ]
    flagged = np.asarray([bool(o) for o in official], dtype=bool)
    selected = np.flatnonzero(flagged[codes]) if len(codes) else np.asarray([], dtype=int)
    if not len(selected):
        return pd.DataFrame(columns=list(SOURCE_DISAGREEMENT_COLUMNS))
    frame = pd.DataFrame(
        {
            "code": codes[selected],
            "source_tag": members.rows["source_tag"].to_numpy()[selected],
            "term_id": members.term_ids[selected],
        }
    )
    grouped = (
        frame.groupby(["source_tag", "code"], sort=True)
        .agg(n_memberships=("term_id", "size"), n_terms=("term_id", "nunique"), example_term_id=("term_id", "min"))
        .reset_index()
    )
    rows = [
        {
            "target_namespace": namespace,
            "source_tag": tag,
            "input_gene": str(keys[code][0]),
            "source_ensembl_id": str(keys[code][1]),
            "hgnc_ensembl_id": official[code],
            "mapped_ensembl_id": official[code] if ctx.options.prefer_hgnc_over_source else str(keys[code][1]),
            "n_memberships": int(n),
            "n_terms": int(t),
            "example_term_id": example,
        }
        for tag, code, n, t, example in grouped.itertuples(index=False)
    ]
    return (
        pd.DataFrame(rows, columns=list(SOURCE_DISAGREEMENT_COLUMNS))
        .sort_values(["target_namespace", "source_tag", "input_gene", "source_ensembl_id"], kind="mergesort")
        .reset_index(drop=True)
    )
