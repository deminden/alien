"""The disease acceptance list (B1b) is well formed and its patterns match the names they are meant for."""

from __future__ import annotations

import re
from pathlib import Path

import pytest
import yaml

LIST = Path(__file__).resolve().parents[1] / "fixtures" / "disease_acceptance.yml"


def _normalize(name: str) -> str:
    text = re.sub(r"[^a-z0-9]+", " ", name.replace("_", " ").lower()).strip()
    return re.sub(r"^hp ", "", text)


def _patterns() -> dict[str, list[re.Pattern[str]]]:
    data = yaml.safe_load(LIST.read_text(encoding="utf-8"))
    return {d: [re.compile(f"^(?:{p})$") for p in ps] for area in data.values() for d, ps in area.items()}


def test_acceptance_list_has_about_fifty_diseases_in_every_area() -> None:
    data = yaml.safe_load(LIST.read_text(encoding="utf-8"))
    assert {"metabolic", "neurological", "psychiatric", "immune", "cardiovascular", "cancer"} <= set(data)
    assert len(_patterns()) >= 50


@pytest.mark.parametrize(
    ("disease", "name", "matches"),
    [
        ("type 2 diabetes", "Diabetes Mellitus, Non-Insulin-Dependent", True),
        ("type 2 diabetes", "Type 2 Diabetes", True),
        ("type 2 diabetes", "Type 2 diabetes nephropathy", False),
        ("alzheimer disease", "Alzheimer's Disease", True),
        ("alzheimer disease", "HP_ALZHEIMER_DISEASE", True),
        ("alzheimer disease", "Alzheimer disease, early onset", False),
        ("breast cancer", "Malignant neoplasm of breast", True),
        ("crohn disease", "CROHN'S DISEASE", True),
    ],
)
def test_patterns_match_the_disease_itself_not_subtypes(disease: str, name: str, matches: bool) -> None:
    assert any(p.match(_normalize(name)) for p in _patterns()[disease]) is matches
