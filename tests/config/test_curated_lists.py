"""Curated exclusion lists against the names they removed from real builds (tests/fixtures/real/excluded_names.tsv).

A pattern that removes nothing is dead weight and fails here unless it is a listed spelling variant; a recorded
term that its rule no longer removes means an edit narrowed the rule.
"""

from __future__ import annotations

import re
from collections import defaultdict
from pathlib import Path

import pytest

from alien.config import defaults

FIXTURE = Path(__file__).parents[1] / "fixtures" / "real" / "excluded_names.tsv"
BROAD = "broad_disease_regex"
#: Spelling and number variants of matched broad patterns, kept for libraries other than the bundled ones.
VARIANTS = {
    "^diseases$",
    "^malignant neoplasm$",
    "^tumor$",
    "^tumour$",
    "^genetic disorder$",
    "^(chronic disease|acute disease|disease susceptibility|genetic predisposition to disease)$",
}


def _recorded() -> dict[str, list[str]]:
    names: dict[str, list[str]] = defaultdict(list)
    for line in FIXTURE.read_text(encoding="utf-8").splitlines()[1:]:
        rule, _, name = line.split("\t")
        names[rule].append(name)
    return names


def _patterns() -> dict[str, list[str]]:
    rules = {name: rule.get("patterns", []) for name, rule in defaults.load("exclude_terms").items()}
    rules[BROAD] = defaults.load("broad_disease_regex")
    return {name: patterns for name, patterns in rules.items() if patterns}


def _matches(pattern: str, name: str) -> bool:
    return any(re.search(pattern, n, re.IGNORECASE) for n in (name, name.replace("_", " ")))


@pytest.mark.parametrize(("rule", "pattern"), [(r, p) for r, ps in _patterns().items() for p in ps])
def test_every_pattern_removes_a_recorded_term(rule: str, pattern: str) -> None:
    if pattern in VARIANTS:
        assert rule == BROAD
        return
    assert any(_matches(pattern, name) for name in _recorded()[rule]), f"{rule}: {pattern} matches no recorded term"


def test_every_recorded_term_is_still_removed() -> None:
    patterns = _patterns()
    lost = [
        (rule, name)
        for rule, names in _recorded().items()
        for name in names
        if not any(_matches(p, name) for p in patterns.get(rule, []))
    ]
    assert lost == []


def test_variants_are_still_dead_patterns() -> None:
    assert set(defaults.load("broad_disease_regex")) >= VARIANTS
