"""Boundaries of the overlap rule and the outputs of representative linkage (gaps found by mutation testing)."""

from __future__ import annotations

from alien.config.schema import RedundancyConfig
from alien.filtering import remove_redundancy
from alien.filtering.redundancy import overlap_pairs
from filtering.test_redundancy import PRIORITY, _record


def _genes(*names: str) -> frozenset[str]:
    return frozenset(names)


def test_overlap_rule_is_inclusive_at_both_thresholds() -> None:
    small = _genes("A", "B", "C", "D")
    large = _genes("A", "B", "C", "E", "F", "G", "H", "I")  # overlap 3/4 = 0.75, size ratio 4/8 = 0.5
    assert overlap_pairs([small, large], cutoff=0.75, min_ratio=0.5) == [(0, 1)]
    assert overlap_pairs([small, large], cutoff=0.76, min_ratio=0.5) == []  # overlap just below the cutoff
    assert overlap_pairs([small, large], cutoff=0.75, min_ratio=0.51) == []  # ratio just below the minimum


def test_overlap_rule_needs_both_conditions() -> None:
    nested = _genes("A", "B")
    big = frozenset({"A", "B", *(f"X{i}" for i in range(18))})  # fully nested (overlap 1.0) but ratio 0.1
    assert overlap_pairs([nested, big], cutoff=0.5, min_ratio=0.5) == []
    similar_size = _genes("A", "B", "C", "D")
    other = _genes("A", "E", "F", "G")  # ratio 1.0 but overlap 0.25
    assert overlap_pairs([similar_size, other], cutoff=0.5, min_ratio=0.5) == []


def test_representative_linkage_records_the_kept_term_it_was_compared_with() -> None:
    base = [f"G{i}" for i in range(10)]
    terms = {
        "A": _record("A", "REACTOME", base),
        "B": _record("B", "GOBP", [*base[:9], "Y1"]),  # similar to A
        "C": _record("C", "GOBP", [*base[1:], "Y2"]),  # similar to A and to B
    }
    config = RedundancyConfig(jaccard_cutoff=0.8, linkage="representative")
    result = remove_redundancy(terms, "symbols", "biology_process_pathway", config, PRIORITY)
    assert list(result.kept) == ["A"]
    assert result.kept["A"] is terms["A"]
    removed = result.removed.set_index("term_id")
    assert set(removed.index) == {"B", "C"}
    assert set(removed["representative_term_id"]) == {"A"}


def test_representative_linkage_keeps_terms_whose_only_neighbour_was_removed() -> None:
    terms = {
        "A": _record("A", "REACTOME", [f"G{i}" for i in range(10)]),
        "B": _record("B", "GOBP", [*(f"G{i}" for i in range(9)), "Y1"]),
        "C": _record("C", "GOBP", [*(f"G{i}" for i in range(1, 9)), "Y1", "Z1"]),  # similar to B only
    }
    config = RedundancyConfig(jaccard_cutoff=0.8, linkage="representative")
    result = remove_redundancy(terms, "symbols", "biology_process_pathway", config, PRIORITY)
    assert set(result.kept) == {"A", "C"}
    assert all(result.kept[t] is terms[t] for t in result.kept)
    assert result.removed.set_index("term_id").at["B", "representative_term_id"] == "A"
