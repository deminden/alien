"""One term list for several namespaces: decided in one of them, or taken from an earlier build.

Filtering each namespace on its own lets a term cross a size limit, or a cluster choose another representative, in one
annotation and not in another. Two cohorts then share almost, but not exactly, one term list.
"""

from __future__ import annotations

import hashlib
from collections.abc import Collection, Iterable
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Final

import pandas as pd

from ..cache import ResourceCache
from ..config.schema import FilteringConfig
from ..errors import SourceError
from ..io.gmt import parse_gmt
from ..model import RemovalReason, TermRecord, TermSet
from ..schema import SIZE_REMOVED_COLUMNS, TERM_SET_EXCEPTION_COLUMNS
from .size import max_size_for_family

EXAMPLES: Final = 10


@dataclass(frozen=True)
class TermList:
    """Term IDs to keep, and where they come from."""

    origin: str
    ids: frozenset[str]


def _read_ids(path: Path) -> set[str]:
    if path.is_dir():
        return {record.name for gmt in sorted((path / "gmt").glob("*.gmt")) for record in parse_gmt(gmt)}
    if not path.is_file():
        raise SourceError(f"filtering.term_set {path} does not exist.")
    if path.suffix == ".gmt":
        return {record.name for record in parse_gmt(path)}
    lines = path.read_text(encoding="utf-8").splitlines()
    return {line.split("\t")[0].strip() for line in lines if line.strip()} - {"term_id"}


def load_term_list(path: Path, cache: ResourceCache) -> TermList:
    """The kept terms of an earlier build (its output directory), of a GMT, or of a table with IDs in column one."""
    ids = _read_ids(path)
    if not ids:
        raise SourceError(f"filtering.term_set {path} names no terms.")
    digest = hashlib.sha256("\n".join(sorted(ids)).encode("utf-8")).hexdigest()
    cache.record_content("filtering:term_set", "", path, digest, len(ids))
    return TermList(str(path), frozenset(ids))


def removal_row(record: TermRecord, namespace: str, reason: str, rule: str = "") -> dict[str, Any]:
    return {
        "target_namespace": namespace,
        "family": record.family,
        "term_id": record.term_id,
        "original_name": record.meta.get("original_name", ""),
        "source_tag": record.source_tag,
        "original_size_symbols": len(record.original_genes),
        "mapped_size": len(record.genes),
        "reason": reason,
        "exclusion_rule": rule,
    }


def select_terms(terms: TermSet, term_list: TermList, namespace: str) -> tuple[TermSet, pd.DataFrame]:
    """Exactly the listed terms, and the removal table; a listed term without genes here is an error."""
    missing = sorted(t for t in term_list.ids if t not in terms or not terms[t].genes)
    if missing:
        raise SourceError(
            f"{len(missing)} of the {len(term_list.ids)} terms listed in {term_list.origin} have no genes in "
            f"{namespace} (for example {', '.join(missing[:EXAMPLES])}). Build with the sources the list was made from."
        )
    kept = {term_id: terms[term_id] for term_id in sorted(term_list.ids)}
    reason = str(RemovalReason.NOT_IN_TERM_SET)
    rows = [removal_row(record, namespace, reason) for t, record in sorted(terms.items()) if t not in kept]
    return kept, pd.DataFrame(rows, columns=list(SIZE_REMOVED_COLUMNS))


def follow_removals(removed: pd.DataFrame, terms: TermSet, decided: Collection[str], namespace: str) -> pd.DataFrame:
    """The deciding namespace's removals, with this namespace's sizes; a term it never mapped is removed here too."""
    known = {str(row["term_id"]): row for row in removed.to_dict("records")}
    rows = []
    for term_id, record in sorted(terms.items()):
        if term_id in known:
            row = known[term_id]
            rows.append(removal_row(record, namespace, str(row["reason"]), str(row["exclusion_rule"])))
        elif term_id not in decided:
            rows.append(removal_row(record, namespace, str(RemovalReason.NOT_IN_TERM_SET)))
    return pd.DataFrame(rows, columns=list(SIZE_REMOVED_COLUMNS))


def exceptions(
    wanted: Iterable[str], terms: TermSet, reference: TermSet, namespace: str, config: FilteringConfig, decided_by: str
) -> pd.DataFrame:
    """Terms kept by decision that this namespace's own size limits would not keep, and terms with no gene here."""
    rows = []
    for term_id in sorted(wanted):
        record = terms.get(term_id)
        size = len(record.genes) if record is not None else 0
        source = record if record is not None else reference[term_id]
        if not size:
            exception = "no_genes"
        elif size < config.min_size_default:
            exception = "below_minimum"
        elif size > max_size_for_family(config, source.family):
            exception = "above_maximum"
        else:
            continue
        rows.append((namespace, source.family, source.source_tag, term_id, size, exception, decided_by))
    return pd.DataFrame(rows, columns=list(TERM_SET_EXCEPTION_COLUMNS))
