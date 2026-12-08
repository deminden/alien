from __future__ import annotations

from alien.mapping.symbols import AMBIGUOUS_STAGES, FAILED_STATUSES, SYMBOL_STATUSES, ResolutionStatus
from alien.model import MappingStatus


def test_every_resolution_status_is_classified_once() -> None:
    groups = [set(SYMBOL_STATUSES), set(AMBIGUOUS_STAGES), set(FAILED_STATUSES)]
    assert set().union(*groups) == set(ResolutionStatus)
    assert sum(len(group) for group in groups) == len(ResolutionStatus)


def test_mapped_statuses_name_mapping_statuses() -> None:
    assert {MappingStatus(value) for value in SYMBOL_STATUSES.values()}
    assert all(stage for stage in AMBIGUOUS_STAGES.values())
