"""Curated default lists, kept as YAML so each entry sits beside the reason for it.

Each file holds one top-level key; :func:`load` returns its value. The lists are documented in place and what they
remove from the bundled presets is recorded under docs/validation/exclusions/.
"""

from __future__ import annotations

import copy
from functools import cache
from importlib.resources import files
from typing import Any

import yaml

#: File stem -> top-level key.
FILES = {
    "broad_disease_regex": "patterns",
    "evidence_types": "source_tags",
    "exclude_terms": "rules",
    "source_priority": "families",
    "missing_value_tokens": "tokens",
    "mitochondrial_legacy": "symbols",
}


@cache
def _read(name: str) -> Any:
    text = files(__name__).joinpath(f"{name}.yml").read_text(encoding="utf-8")
    return yaml.safe_load(text)[FILES[name]]


def load(name: str) -> Any:
    """A fresh copy of the default list or mapping in ``<name>.yml``."""
    return copy.deepcopy(_read(name))
