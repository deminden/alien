"""The filtering stage of a build: size filters and redundancy per namespace, or one decision for all of them."""

from __future__ import annotations

import logging
from collections.abc import Sequence
from dataclasses import dataclass, field

import pandas as pd

from ..config.schema import AlienConfig
from ..model import TermSet
from ..schema import (
    REDUNDANCY_REMOVED_COLUMNS,
    REDUNDANCY_SUMMARY_COLUMNS,
    SIZE_REMOVED_COLUMNS,
    TERM_SET_EXCEPTION_COLUMNS,
)
from .redundancy import GroupTask, redundancy_groups, removed_row, run_group, run_tasks
from .size import apply_size_filters
from .term_set import TermList, exceptions, follow_removals, select_terms

LOGGER = logging.getLogger("alien")


def _empty(columns: Sequence[str]) -> pd.DataFrame:
    return pd.DataFrame(columns=list(columns))


@dataclass
class FilterResult:
    size_filtered: dict[str, TermSet]
    filtered: dict[str, TermSet]
    removed_size: pd.DataFrame
    removed_redundancy: pd.DataFrame
    redundancy_summary: pd.DataFrame
    exceptions: pd.DataFrame = field(default_factory=lambda: _empty(TERM_SET_EXCEPTION_COLUMNS))


def _concat(frames: Sequence[pd.DataFrame], columns: Sequence[str]) -> pd.DataFrame:
    kept = [frame for frame in frames if not frame.empty]
    return pd.concat(kept, ignore_index=True)[list(columns)] if kept else _empty(columns)


def filter_namespaces(
    mapped: dict[str, TermSet], config: AlienConfig, workers: int, term_list: TermList | None = None
) -> FilterResult:
    """Filter each namespace on its own, follow ``filtering.decision_namespace``, or keep exactly ``term_list``."""
    if term_list is not None:
        return _filter_by_list(mapped, config, term_list)
    decision = config.filtering.decision_namespace
    if decision is not None:
        return _follow(_filter_each({decision: mapped[decision]}, config, workers), mapped, config, decision)
    return _filter_each(mapped, config, workers)


def _filter_each(mapped: dict[str, TermSet], config: AlienConfig, workers: int) -> FilterResult:
    """Size filters per namespace, then redundancy per (namespace, family) group, serially or in a pool."""
    size_filtered: dict[str, TermSet] = {}
    removed_size: list[pd.DataFrame] = []
    tasks: list[GroupTask] = []
    for namespace, terms in mapped.items():
        LOGGER.info("Filtering namespace %s with %d projected terms", namespace, len(terms))
        size = apply_size_filters(terms, namespace, config.filtering)
        size_filtered[namespace] = size.kept
        removed_size.append(size.removed)
        for family, subset in redundancy_groups(size.kept, config.redundancy.apply_per_family):
            tasks.append(GroupTask(namespace, family, subset, config.redundancy, dict(config.source_priority)))
    if tasks:
        LOGGER.info("Removing redundancy across %d namespace/family groups with %d worker(s)", len(tasks), workers)
    results = run_tasks(run_group, tasks, workers)
    filtered: dict[str, TermSet] = {namespace: {} for namespace in mapped}
    for task, result in zip(tasks, results, strict=True):
        filtered[task.namespace].update(result.kept)
    return FilterResult(
        size_filtered,
        filtered,
        _concat(removed_size, SIZE_REMOVED_COLUMNS),
        _concat([r.removed for r in results], REDUNDANCY_REMOVED_COLUMNS),
        _concat([r.summary for r in results], REDUNDANCY_SUMMARY_COLUMNS),
    )


def _follow_redundancy(removed: pd.DataFrame, terms: TermSet, namespace: str) -> pd.DataFrame:
    """The deciding namespace's redundancy removals with this namespace's sizes and similarities."""
    rows = []
    for row in removed.to_dict("records"):
        pair = (str(row["term_id"]), str(row["representative_term_id"]))
        if all(term_id in terms for term_id in pair):
            kind = "exact" if row["reason"] == "exact_duplicate" else "jaccard"
            rows.append({**removed_row(terms, namespace, str(row["family"]), pair, kind), "reason": row["reason"]})
    return pd.DataFrame(rows, columns=list(REDUNDANCY_REMOVED_COLUMNS))


def _follow(decided: FilterResult, mapped: dict[str, TermSet], config: AlienConfig, decision: str) -> FilterResult:
    """Apply the decisions made in one namespace to all of them."""
    size_ids, kept = decided.size_filtered[decision], decided.filtered[decision]
    size_filtered: dict[str, TermSet] = {}
    filtered: dict[str, TermSet] = {}
    removed_size, removed_redundancy, summaries, noted = [], [], [], []
    for namespace, terms in mapped.items():
        if namespace == decision:
            size_filtered[namespace], filtered[namespace] = size_ids, kept
            removed_size.append(decided.removed_size)
            removed_redundancy.append(decided.removed_redundancy)
            summaries.append(decided.redundancy_summary)
            continue
        present = {term_id: record for term_id, record in terms.items() if record.genes}
        size_filtered[namespace] = {t: present[t] for t in size_ids if t in present}
        filtered[namespace] = {t: present[t] for t in kept if t in present}
        removed_size.append(follow_removals(decided.removed_size, terms, size_ids, namespace))
        removed_redundancy.append(_follow_redundancy(decided.removed_redundancy, present, namespace))
        summaries.append(decided.redundancy_summary.assign(target_namespace=namespace))
        noted.append(exceptions(kept, present, kept, namespace, config.filtering, decision))
    return FilterResult(
        size_filtered,
        filtered,
        _concat(removed_size, SIZE_REMOVED_COLUMNS),
        _concat(removed_redundancy, REDUNDANCY_REMOVED_COLUMNS),
        _concat(summaries, REDUNDANCY_SUMMARY_COLUMNS),
        _concat(noted, TERM_SET_EXCEPTION_COLUMNS),
    )


def _filter_by_list(mapped: dict[str, TermSet], config: AlienConfig, term_list: TermList) -> FilterResult:
    kept: dict[str, TermSet] = {}
    removed, noted = [], []
    for namespace, terms in mapped.items():
        kept[namespace], frame = select_terms(terms, term_list, namespace)
        removed.append(frame)
        noted.append(exceptions(term_list.ids, terms, terms, namespace, config.filtering, term_list.origin))
    return FilterResult(
        kept,
        {namespace: dict(terms) for namespace, terms in kept.items()},
        _concat(removed, SIZE_REMOVED_COLUMNS),
        _empty(REDUNDANCY_REMOVED_COLUMNS),
        _empty(REDUNDANCY_SUMMARY_COLUMNS),
        _concat(noted, TERM_SET_EXCEPTION_COLUMNS),
    )


__all__ = ["FilterResult", "filter_namespaces"]
