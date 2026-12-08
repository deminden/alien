"""Family names: the current name of a family, and deprecated names in a raw config replaced by it."""

from __future__ import annotations

import warnings
from typing import Any

from ..model import FAMILY_RENAMES


def canonical_family(name: Any) -> Any:
    """The current name of a family, warning when a deprecated one is used."""
    if isinstance(name, str) and name in FAMILY_RENAMES:
        warnings.warn(
            f"family {name!r} is renamed {FAMILY_RENAMES[name]!r}; the old name is accepted until 0.4.",
            DeprecationWarning,
            stacklevel=3,
        )
        return FAMILY_RENAMES[name]
    return name


def _source_families(source: Any) -> Any:
    """A source entry with deprecated family names (its own and its Enrichr libraries') replaced."""
    if not isinstance(source, dict):
        return source
    renamed = {**source, "family": canonical_family(source["family"])} if "family" in source else dict(source)
    if isinstance(renamed.get("libraries"), list):
        renamed["libraries"] = [_source_families(library) for library in renamed["libraries"]]
    return renamed


def _renamed_families(data: Any) -> Any:
    """Deprecated family names in sources, Enrichr libraries and source_priority, replaced by current ones."""
    if not isinstance(data, dict):
        return data
    data = dict(data)
    if "sources" in data:
        data["sources"] = [_source_families(source) for source in data["sources"] or []]
    if isinstance(data.get("source_priority"), dict):
        data["source_priority"] = {canonical_family(k): v for k, v in data["source_priority"].items()}
    return data
