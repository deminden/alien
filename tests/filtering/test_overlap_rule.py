"""B1: overlap-coefficient redundancy, scope across sources, and similarity to the representative."""

from __future__ import annotations

from alien.config.schema import RedundancyConfig
from alien.filtering.redundancy import overlap_pairs, remove_redundancy
from alien.model import TermRecord, TermSet


def _terms(spec: dict[str, tuple[str, set[str]]]) -> TermSet:
    return {
        t: TermRecord(t, "", {"source_tag": tag, "family": "f", "original_name": t}, set(genes))
        for t, (tag, genes) in spec.items()
    }


PARENT = {f"G{i}" for i in range(20)}
CHILD = {f"G{i}" for i in range(12)}  # nested in PARENT: Jaccard 0.6, overlap coefficient 1.0, size ratio 0.6
SMALL = {f"G{i}" for i in range(3)}  # nested too, but size ratio 0.15


def test_overlap_pairs_respect_cutoff_and_size_ratio() -> None:
    sets = [frozenset(PARENT), frozenset(CHILD), frozenset(SMALL)]
    assert overlap_pairs(sets, 0.9, 0.5) == [(0, 1)]
    assert sorted(overlap_pairs(sets, 0.9, 0.1)) == [(0, 1), (0, 2), (1, 2)]


def test_overlap_rule_removes_a_nested_term_that_jaccard_keeps() -> None:
    terms = _terms({"P": ("A", PARENT), "C": ("A", CHILD), "S": ("A", SMALL)})
    default = remove_redundancy(terms, "ns", "f", RedundancyConfig(), {})
    assert set(default.kept) == {"P", "C", "S"}
    config = RedundancyConfig(overlap_cutoff=0.9, min_size_ratio=0.5, linkage="representative")
    result = remove_redundancy(terms, "ns", "f", config, {})
    assert set(result.kept) == {"P", "S"}
    row = result.removed.iloc[0]
    assert (row["term_id"], row["representative_term_id"]) == ("C", "P")
    assert (row["jaccard_to_representative"], row["overlap_to_representative"]) == (0.6, 1.0)


def test_across_sources_scope_keeps_pairs_within_one_source() -> None:
    near = {f"G{i}" for i in range(19)}
    terms = _terms({"P": ("A", PARENT), "N": ("A", near), "X": ("B", near)})
    config = RedundancyConfig(scope="across_sources", exact_duplicate_removal=False, linkage="representative")
    result = remove_redundancy(terms, "ns", "f", config, {"f": ["A", "B"]})
    assert "N" in result.kept and "X" not in result.kept
