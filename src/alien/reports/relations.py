"""Parent-child relations between kept terms, from the ontologies behind their external IDs."""

from __future__ import annotations

from collections.abc import Mapping

import pandas as pd

from ..model import TermSet
from ..resources.term_annotation import TermAnnotations
from ..schema import TERM_RELATION_COLUMNS


def kept_ancestors(entry: str, parents: Mapping[str, tuple[str, ...]], kept: Mapping[str, str]) -> dict[str, int]:
    """The nearest kept ancestors on every path upwards, with the number of steps to each."""
    found: dict[str, int] = {}
    seen, level, steps = {entry}, [entry], 0
    while level:
        steps += 1
        above = sorted({p for node in level for p in parents.get(node, ())} - seen)
        seen.update(above)
        found.update({node: steps for node in above if node in kept})
        level = [node for node in above if node not in kept]
    return found


def term_relations(final: Mapping[str, TermSet], annotations: TermAnnotations) -> pd.DataFrame:
    """One row per namespace, kept term and nearest kept ancestor (``n_steps`` 1: a direct parent)."""
    rows = []
    for namespace, terms in final.items():
        kept = {record.meta.get("external_id", ""): term_id for term_id, record in sorted(terms.items())}
        for entry, term_id in kept.items():
            for ancestor, steps in sorted(kept_ancestors(entry, annotations.parents, kept).items()):
                rows.append((namespace, term_id, kept[ancestor], annotations.ontology_of[entry], steps))
    frame = pd.DataFrame(rows, columns=list(TERM_RELATION_COLUMNS))
    return frame.sort_values(["target_namespace", "term_id", "parent_term_id"], kind="mergesort", ignore_index=True)
