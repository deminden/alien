"""How large each kept term is within smaller gene universes: protein-coding genes and the user's own gene lists."""

from __future__ import annotations

from collections.abc import Mapping, Sequence

import pandas as pd

from ..filtering.genes import PROTEIN_CODING, biotype_map
from ..model import Target, TermSet
from ..schema import UNIVERSE_SENSITIVITY_COLUMNS, UNIVERSE_SUMMARY_COLUMNS

#: A term keeping less than this share of its genes is a noticeably different set.
MOSTLY_KEPT = 0.8


def universes(target: Target) -> dict[str, frozenset[str]]:
    """The target's standard universe (protein-coding genes) and its configured ``reference_universes``."""
    coding = {gene for gene, biotype in biotype_map(target).items() if biotype == PROTEIN_CODING}
    standard = {PROTEIN_CODING: frozenset(coding & target.effective_ids)} if coding else {}
    return {**standard, **target.reference_universes}


def universe_sensitivity(final: Mapping[str, TermSet], targets: Sequence[Target], minimum: int) -> pd.DataFrame:
    """One row per kept term and universe, target namespaces only."""
    rows = [
        (target.name, record.source_tag, term_id, name, len(record.genes), size, size < minimum)
        for target in targets
        for name, genes in universes(target).items()
        for term_id, record in sorted(final.get(target.name, {}).items())
        for size in (len(record.genes & genes),)
    ]
    frame = pd.DataFrame(rows, columns=[c for c in UNIVERSE_SENSITIVITY_COLUMNS if c != "fraction_in_universe"])
    frame["fraction_in_universe"] = (frame["size_in_universe"] / frame["size_full"]).astype(float).round(4)
    return frame[list(UNIVERSE_SENSITIVITY_COLUMNS)]


def universe_summary(sensitivity: pd.DataFrame, targets: Sequence[Target]) -> pd.DataFrame:
    """Per namespace, universe and source tag: terms that fall below the minimum or lose more than a fifth."""
    if sensitivity.empty:
        return pd.DataFrame(columns=list(UNIVERSE_SUMMARY_COLUMNS))
    sizes = {(target.name, name): len(genes) for target in targets for name, genes in universes(target).items()}
    frame = sensitivity.assign(changed=sensitivity["fraction_in_universe"] < MOSTLY_KEPT)
    grouped = frame.groupby(["target_namespace", "universe", "source_tag"], sort=True)
    out = grouped.agg(
        n_terms=("term_id", "size"), n_below_minimum=("below_minimum", "sum"), n_losing_over_20pct=("changed", "sum")
    ).reset_index()
    keys = zip(out["target_namespace"], out["universe"], strict=True)
    out["universe_size"] = [sizes[(str(namespace), str(name))] for namespace, name in keys]
    return out[list(UNIVERSE_SUMMARY_COLUMNS)]
