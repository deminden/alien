"""B1/B3: similar pairs, clusters without chaining, and the effective number of terms."""

from __future__ import annotations

from collections.abc import Mapping
from itertools import combinations

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from alien.config import load_config
from alien.config.schema import AlienConfig
from alien.model import TermRecord, TermSet
from alien.reports.similarity import LEVELS, Level, cluster, multiplicity, overlaps, similarity_table, term_clusters

GENES = [f"g{i}" for i in range(14)]


def _terms(sets: Mapping[str, set[str]], tag: str = "S") -> TermSet:
    return {t: TermRecord(t, "", {"source_tag": tag, "family": "f"}, set(genes)) for t, genes in sets.items()}


@pytest.fixture(scope="module")
def config() -> AlienConfig:
    source = {"type": "symbol_gmt", "path": "x.gmt"}
    return load_config({"sources": [source], "source_priority": {"f": ["FIRST", "S"]}})


SETS = st.dictionaries(
    st.sampled_from([f"T{i}" for i in range(9)]), st.sets(st.sampled_from(GENES), min_size=1), min_size=1
)


@settings(max_examples=80, deadline=None)
@given(sets=SETS)
def test_pairs_match_a_direct_comparison(sets: dict[str, set[str]]) -> None:
    pairs = overlaps(_terms(sets)).pairs
    found = {(r.term_a, r.term_b): (r.intersection, r.jaccard) for r in pairs.itertuples()}
    expected = {}
    for a, b in combinations(sorted(sets), 2):
        left, right = sets[a], sets[b]
        inter, union = len(left & right), len(left | right)
        if inter / union >= 0.2 or inter / min(len(left), len(right)) >= 0.8:
            expected[(a, b)] = (inter, round(inter / union, 4))
    assert found == expected


@settings(max_examples=80, deadline=None)
@given(sets=SETS, data=st.data())
def test_clusters_do_not_chain_or_depend_on_order(sets: dict[str, set[str]], data: st.DataObject) -> None:
    pairs = overlaps(_terms(sets)).pairs
    shuffled = data.draw(st.permutations(sorted(sets)))
    for level in LEVELS:
        heads = cluster(sorted(sets), pairs, level, lambda t: (-len(sets[t]), t))
        assert heads == cluster(shuffled, pairs.iloc[::-1], level, lambda t: (-len(sets[t]), t))
        joined = pairs[level(pairs)]
        similar = set(zip(joined["term_a"], joined["term_b"], strict=True))
        for term, head in heads.items():
            assert head == heads[head]
            assert term == head or (min(term, head), max(term, head)) in similar


def test_levels_and_source_priority(config: AlienConfig) -> None:
    broad = {f"g{i}" for i in range(12)}
    terms = _terms({"BROAD": broad, "CHILD": {"g0"}, "HALF": {f"g{i}" for i in range(6)}, "APART": {"x", "y"}})
    terms |= _terms({"TWIN": broad - {"g11"}}, tag="FIRST")
    found = {"ns": overlaps(terms)}
    table = term_clusters({"ns": terms}, found, config).set_index("term_id")
    assert table["near_copy"].to_dict() == {
        "APART": "APART",
        "BROAD": "TWIN",  # the source listed first in source_priority represents the pair
        "CHILD": "CHILD",
        "HALF": "HALF",
        "TWIN": "TWIN",
    }
    assert table.loc["HALF", "family"] == "TWIN"
    assert (table.loc["CHILD", "family"], table.loc["CHILD", "theme"]) == ("CHILD", "TWIN")
    counts = multiplicity({"ns": terms}, found, table.reset_index()).set_index("source_tag")
    assert counts.loc["*", ["n_terms", "n_near_copy", "n_theme"]].tolist() == [5, 4, 2]
    assert counts.loc["S", "n_terms"] == 4
    assert similarity_table(found)["target_namespace"].unique().tolist() == ["ns"]


def test_participation_ratio_bounds(config: AlienConfig) -> None:
    for sets, expected in (({"A": {"a"}, "B": {"b"}, "C": {"c"}}, 3.0), ({"A": {"a"}, "B": {"a"}}, 1.0), ({}, 0.0)):
        terms = _terms(sets)
        found = {"ns": overlaps(terms)}
        table = multiplicity({"ns": terms}, found, term_clusters({"ns": terms}, found, config))
        assert table.set_index("source_tag").loc["*", "participation_ratio"] == expected


def test_overlap_rule_is_off_by_default() -> None:
    pairs = overlaps(_terms({"A": {"g1"}, "B": {"g1", "g2", "g3"}})).pairs
    assert not Level("x", 0.5)(pairs).any()
    assert Level("x", 0.5, 0.9)(pairs).all()
