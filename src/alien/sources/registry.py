"""The source-type registry: ``type:`` value -> loader returning canonical memberships."""

from __future__ import annotations

from collections.abc import Callable
from typing import Any, Protocol

import pandas as pd

from ..cache import ResourceCache

Loader = Callable[[Any, ResourceCache], pd.DataFrame]


class SourcePlugin(Protocol):
    """What an ``alien.sources`` entry point must be: called with the source's ``options`` mapping and the resource
    cache, it returns canonical memberships (see ``alien.schema.CANONICAL_COLUMNS``): one row per (term, gene),
    every value a string, ``term_id`` and ``gene_symbol`` non-empty, and ``source_tag`` and ``family`` either
    filled or set in the source config."""

    def __call__(self, options: dict[str, Any], cache: ResourceCache, /) -> pd.DataFrame: ...


_REGISTRY: dict[str, Loader] = {}


def register[SpecT](
    *type_names: str,
) -> Callable[[Callable[[SpecT, ResourceCache], pd.DataFrame]], Callable[[SpecT, ResourceCache], pd.DataFrame]]:
    """Register a loader for one or more ``type:`` values."""

    def decorator(
        loader: Callable[[SpecT, ResourceCache], pd.DataFrame],
    ) -> Callable[[SpecT, ResourceCache], pd.DataFrame]:
        for name in type_names:
            _REGISTRY[name] = loader
        return loader

    return decorator


def loader_for(type_name: str) -> Loader:
    return _REGISTRY[type_name]


def registered_types() -> list[str]:
    return sorted(_REGISTRY)
