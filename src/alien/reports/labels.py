"""term_labels.tsv: what a downstream table needs to name, group and filter the kept terms."""

from __future__ import annotations

import json
import re
from collections.abc import Mapping
from itertools import combinations
from typing import Any, Final

import pandas as pd

from ..config import defaults
from ..model import SYMBOLS_NAMESPACE, TermSet
from ..schema import TERM_LABEL_COLUMNS

EVIDENCE_TYPES: Final[dict[str, str]] = defaults.load("evidence_types")
#: Share of a DisGeNET term's genes that need a curated database for the term to count as curated.
CURATED_SHARE: Final = 0.5
_DIRECTION: Final = re.compile(r"^(?P<stem>.+)_(?P<end>UP|DN)$")
_DIRECTIONS: Final = {"UP": "up", "DN": "down"}


def evidence_type(meta: Mapping[str, Any]) -> str:
    """What a term's memberships rest on: by source tag, or from the evidence counts a source gives per term."""
    try:
        counts = json.loads(str(meta.get("metadata_json") or "{}")).get("genes_by_evidence")
    except (json.JSONDecodeError, AttributeError):
        counts = None
    if isinstance(counts, dict) and (largest := max(counts.values(), default=0)):
        return "curated" if counts.get("curated", 0) >= CURATED_SHARE * largest else "text_mined"
    return EVIDENCE_TYPES.get(str(meta.get("source_tag", "")), "")


def signed_pairs(kept: pd.DataFrame) -> pd.DataFrame:
    """``direction`` and ``pair_id`` for the ``_UP`` and ``_DN`` halves of a signature; no pair ID for a lone half."""
    parts = kept["original_name"].astype(str).str.extract(_DIRECTION)
    stem = kept["source_tag"].astype(str) + "__" + parts["stem"]
    both = stem.map(parts["end"].groupby(stem).nunique()).eq(2)
    return pd.DataFrame(
        {"direction": parts["end"].map(_DIRECTIONS).fillna(""), "pair_id": stem.where(both, "").fillna("")}
    )


def name_group_agreement(kept: pd.DataFrame, final: Mapping[str, TermSet]) -> pd.DataFrame:
    """For names that several sources share: how many sources kept one, and the lowest Jaccard similarity between their
    gene sets (each pair in a namespace that has both)."""
    rows = {}
    for name, group in kept[kept["name_group"] != ""].groupby("name_group"):
        lowest = [
            len(a & b) / len(a | b)
            for left, right in combinations(group.itertuples(), 2)
            if left.source_tag != right.source_tag and left.target_namespace == right.target_namespace
            for a, b in [[final[str(row.target_namespace)][str(row.term_id)].genes for row in (left, right)]]
        ]
        rows[name] = (group["source_tag"].nunique(), round(min(lowest), 4) if lowest else "")
    pairs = [rows.get(name, ("", "")) for name in kept["name_group"]]
    return pd.DataFrame(pairs, columns=["name_group_n_sources", "name_group_min_jaccard"], index=kept.index)


def build_term_labels(term_manifest: pd.DataFrame, final: Mapping[str, TermSet] | None = None) -> pd.DataFrame:
    """One row per term kept in any namespace.

    Sizes and similarities are those in the first namespace that keeps the term, target namespaces before symbols.
    """
    if term_manifest.empty:
        return pd.DataFrame(columns=list(TERM_LABEL_COLUMNS))
    kept = term_manifest[term_manifest["kept"].astype(str) == "True"]
    symbols_last = kept.assign(last=kept["target_namespace"] == SYMBOLS_NAMESPACE)
    ordered = symbols_last.sort_values(["term_id", "last"], kind="mergesort")
    labels = ordered.drop_duplicates("term_id")
    labels = pd.concat([labels, signed_pairs(labels), name_group_agreement(labels, final or {})], axis=1)
    labels = labels.reindex(columns=list(TERM_LABEL_COLUMNS)).astype(object)
    return labels.where(labels.notna(), "").reset_index(drop=True)
