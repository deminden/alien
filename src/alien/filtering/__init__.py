"""Term filtering: size and broad-term filters, then redundancy removal."""

from __future__ import annotations

from .redundancy import RedundancyResult, redundancy_groups, remove_redundancy
from .size import SizeResult, apply_size_filters
from .stage import FilterResult, filter_namespaces

__all__ = [
    "FilterResult",
    "RedundancyResult",
    "SizeResult",
    "apply_size_filters",
    "filter_namespaces",
    "redundancy_groups",
    "remove_redundancy",
]
