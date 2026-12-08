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


def test_old_resolve_symbol_keywords_still_work_with_a_warning() -> None:
    import pytest

    from alien.mapping.symbols import SymbolOptions, resolve_symbol

    from conftest import hgnc_maps as make_maps

    hgnc_maps = make_maps([("TP53", "", "P53", "ENSG00000141510")])
    with pytest.warns(DeprecationWarning, match="options=SymbolOptions"):
        old = resolve_symbol("TP53", hgnc_maps, use_alias=False)
    assert old == resolve_symbol("TP53", hgnc_maps, options=SymbolOptions(use_alias=False))


def test_rule_table_declares_every_status_and_real_options() -> None:
    from dataclasses import fields

    from alien.mapping.symbols import SYMBOL_RULES, TIEBREAK_STATUSES, SymbolOptions

    declared = {status for rule in SYMBOL_RULES for status in rule.statuses} | set(TIEBREAK_STATUSES)
    assert declared == set(ResolutionStatus)
    option_names = {f.name for f in fields(SymbolOptions)}
    assert all(rule.option is None or rule.option in option_names for rule in SYMBOL_RULES)


def test_ncbi_statuses_cover_every_stage_and_outcome() -> None:
    from alien.mapping.ncbi_rescue import NcbiStatus, _status
    from alien.resources.ncbi import ID_STAGE, RESCUE_STATUSES

    built = {NcbiStatus.NOT_CHECKED}
    for stage in RESCUE_STATUSES:
        built |= {_status(stage), _status(stage, "ambiguous"), _status(stage, "not_in_output_genes")}
    built |= {_status(ID_STAGE, "withdrawn"), _status(ID_STAGE, "unknown")}
    assert built == set(NcbiStatus)
    assert all(MappingStatus(_status(stage)) for stage in RESCUE_STATUSES)  # rescued statuses are mapping statuses
