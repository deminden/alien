"""Term manifest (one row per term and namespace) and source manifest (one row per source collection)."""

from __future__ import annotations

import json
from typing import Any

import pandas as pd

from ..filtering.genes import protein_coding_fraction, protein_coding_size
from ..filtering.redundancy import FilterResult
from ..model import SYMBOLS_NAMESPACE, RemovalReason, TermRecord, TermSet, name_key
from ..schema import SOURCE_MANIFEST_COLUMNS, TERM_LABEL_COLUMNS, TERM_MANIFEST_COLUMNS

_META_COLUMNS = tuple(
    column
    for column in TERM_MANIFEST_COLUMNS[
        TERM_MANIFEST_COLUMNS.index("original_name") : TERM_MANIFEST_COLUMNS.index("source_license_note") + 1
    ]
    if column != "name_group"
)
_SOURCE_GROUP = ("source", "source_tag", "collection", "subcollection", "family", "aspect", "db_version")


def _removals(*frames: pd.DataFrame) -> dict[tuple[str, str], dict[str, Any]]:
    out: dict[tuple[str, str], dict[str, Any]] = {}
    for frame in frames:
        for raw in frame.to_dict("records"):
            row = {str(key): value for key, value in raw.items()}
            out.setdefault((str(row["target_namespace"]), str(row["term_id"])), row)
    return out


def _fraction(record: TermRecord | None, original: int) -> float:
    mapped = len(record.genes) if record is not None else 0
    return round(mapped / original, 4) if original else 0.0


def name_groups(meta: pd.DataFrame) -> dict[str, str]:
    """term ID -> normalized name, for names that terms from two or more source tags share."""
    keys = meta["original_name"].map(name_key)
    tags = pd.DataFrame({"key": keys, "tag": meta["source_tag"]})
    shared = set(tags.groupby("key")["tag"].nunique().loc[lambda n: n > 1].index) - {""}
    return {str(t): str(k) for t, k in keys.items() if k in shared}


def build_term_manifest(
    memberships: pd.DataFrame,
    mapped: dict[str, TermSet],
    filtered: FilterResult,
    biotypes: dict[str, dict[str, str]] | None = None,
    filtered_input: dict[str, TermSet] | None = None,
) -> pd.DataFrame:
    """One row per (term, namespace) with the namespace-specific outcome.

    ``biotypes`` maps each target namespace's genes to biotypes; ``filtered_input`` is what the filters received,
    which may hold terms that mapping did not produce (the common-gene terms).
    """
    final, removed_size, removed_redundancy = filtered.filtered, filtered.removed_size, filtered.removed_redundancy
    biotypes = biotypes or {}
    filtered_input = filtered_input or final
    if memberships.empty:
        return pd.DataFrame(columns=list(TERM_MANIFEST_COLUMNS))
    meta = memberships.drop_duplicates("term_id").set_index("term_id")
    groups = name_groups(meta)
    original_sizes = memberships.groupby("term_id")["gene_symbol"].nunique().to_dict()
    removed = _removals(removed_size, removed_redundancy)
    rows: list[dict[str, Any]] = []
    derived = {t: r for terms in filtered_input.values() for t, r in terms.items() if t not in meta.index}
    for term_id in sorted(set(meta.index) | set(derived)):
        term_meta = meta.loc[term_id].to_dict() if term_id in meta.index else dict(derived[term_id].meta)
        if term_id in derived:
            original_sizes.setdefault(term_id, derived[term_id].source_size)
        for namespace, terms in mapped.items():
            record = terms.get(term_id) or filtered_input.get(namespace, {}).get(term_id)
            removal = removed.get((namespace, term_id), {})
            genes = record.genes if record is not None else set()
            coding = biotypes.get(namespace, {})
            kept = term_id in final.get(namespace, {})
            reason = str(removal.get("reason", "")) or ("" if kept else str(RemovalReason.NO_MAPPED_GENES))
            rows.append(
                {
                    "term_id": term_id,
                    "target_namespace": namespace,
                    **{column: term_meta.get(column, "") for column in _META_COLUMNS},
                    "name_group": groups.get(term_id, ""),
                    "original_size_symbols": original_sizes.get(term_id, 0),
                    "size_after_mapping": len(genes),
                    "mapped_fraction": _fraction(record, original_sizes.get(term_id, 0)),
                    "protein_coding_fraction": protein_coding_fraction(genes, coding),
                    "size_protein_coding": protein_coding_size(genes, coding),
                    "kept": kept,
                    "removed_reason": reason,
                    "representative_term_id": removal.get("representative_term_id", "") or term_id,
                    "redundancy_cluster_id": removal.get("redundancy_cluster_id", ""),
                }
            )
    return pd.DataFrame(rows, columns=list(TERM_MANIFEST_COLUMNS))


def build_term_labels(term_manifest: pd.DataFrame) -> pd.DataFrame:
    """One row per term kept in any namespace, for labelling results (display name, upstream ID and URL).

    Sizes are those in the first namespace that keeps the term, target namespaces before symbols."""
    if term_manifest.empty:
        return pd.DataFrame(columns=list(TERM_LABEL_COLUMNS))
    kept = term_manifest[term_manifest["kept"].astype(str) == "True"]
    symbols_last = kept.assign(last=kept["target_namespace"] == SYMBOLS_NAMESPACE)
    ordered = symbols_last.sort_values(["term_id", "last"], kind="mergesort")
    labels = ordered.drop_duplicates("term_id")
    labels = labels.reindex(columns=list(TERM_LABEL_COLUMNS)).astype(object)
    return labels.where(labels.notna(), "").reset_index(drop=True)


def _parse(value: object) -> dict[str, Any]:
    try:
        parsed = json.loads(str(value or "").strip() or "{}")
    except json.JSONDecodeError:
        return {}
    return parsed if isinstance(parsed, dict) else {}


def _joined(records: list[dict[str, Any]], key: str) -> str:
    return ";".join(sorted({str(r.get(key, "")).strip() for r in records if str(r.get(key, "")).strip()}))


def _list_values(records: list[dict[str, Any]], key: str) -> str:
    values: set[str] = set()
    for record in records:
        raw = record.get(key, [])
        if isinstance(raw, list):
            values.update(str(value).strip() for value in raw if str(value).strip())
        elif str(raw or "").strip():
            values.add(str(raw).strip())
    return json.dumps(sorted(values), ensure_ascii=True) if values else ""


def _single(series: pd.Series) -> str:
    values = sorted({str(value).strip() for value in series if str(value).strip()})
    return values[0] if len(values) == 1 else ";".join(values)


def build_source_manifest(memberships: pd.DataFrame) -> pd.DataFrame:
    """Resolved source collections: one row per (source, tag, collection, ...) with term and gene counts."""
    if memberships.empty:
        return pd.DataFrame(columns=list(SOURCE_MANIFEST_COLUMNS))
    frame = memberships.copy()
    for column in (*_SOURCE_GROUP, "source_url", "source_license_note", "metadata_json", "term_id", "gene_symbol"):
        if column not in frame:
            frame[column] = ""
    rows = []
    for key, group in frame.groupby(list(_SOURCE_GROUP), dropna=False, sort=True):
        records = [_parse(value) for value in group["metadata_json"].drop_duplicates()]
        rows.append(
            {
                **dict(zip(_SOURCE_GROUP, key, strict=True)),
                "selected_library": _joined(records, "selected_library"),
                "configured_name": _joined(records, "configured_name"),
                "match": _joined(records, "match"),
                "match_method": _joined(records, "match_method"),
                "candidate_libraries": _list_values(records, "candidate_libraries"),
                "n_terms": int(group["term_id"].nunique()),
                "n_memberships": len(group),
                "n_unique_symbols": int(group["gene_symbol"].nunique()),
                "source_url": _single(group["source_url"]),
                "source_license_note": _single(group["source_license_note"]),
            }
        )
    return pd.DataFrame(rows, columns=list(SOURCE_MANIFEST_COLUMNS))
