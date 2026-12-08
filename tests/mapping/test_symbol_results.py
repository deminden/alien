"""Complete SymbolResolution values for the guarded and rescue paths (gaps found by mutation testing): the symbol
must be empty whenever nothing is mapped, and candidates are always reported."""

from __future__ import annotations

import pandas as pd

from alien.mapping.symbols import ResolutionStatus as R
from alien.mapping.symbols import SymbolOptions, SymbolResolution, resolve_symbol
from alien.resources.hgnc import build_hgnc_maps

ROWS = [
    ("GENE1", "", "LOCX|ABCD", "ENSG00000000001"),
    ("Gene2", "", "", "ENSG00000000002"),
    ("SEPTIN1", "", "", "ENSG00000000003"),
    ("MARCHF1", "", "", "ENSG00000000004"),
    ("MTARC1", "", "", "ENSG00000000005"),
]
HGNC = build_hgnc_maps(
    pd.DataFrame([{"symbol": s, "prev_symbol": p, "alias_symbol": a, "ensembl_gene_id": e} for s, p, a, e in ROWS]),
    frozenset({"LOCX"}),
)


def test_withdrawn_symbol_reached_by_alias_maps_nothing() -> None:
    expected = SymbolResolution("", R.AMBIGUOUS_WITHDRAWN, ("GENE1",))
    assert resolve_symbol("LOCX", HGNC) == expected
    folded = resolve_symbol("locx", HGNC, options=SymbolOptions(case_insensitive=True))
    assert folded == expected


def test_short_alias_limit_is_inclusive_in_case_insensitive_lookup() -> None:
    at_limit = resolve_symbol("abcd", HGNC, options=SymbolOptions(case_insensitive=True, min_alias_length=4))
    assert at_limit == SymbolResolution("GENE1", R.CASE_INSENSITIVE, ("GENE1",))
    too_short = resolve_symbol("abcd", HGNC, options=SymbolOptions(case_insensitive=True, min_alias_length=5))
    assert too_short == SymbolResolution("", R.SHORT_ALIAS, ("GENE1",))


def test_case_insensitive_and_date_results_carry_their_candidates() -> None:
    assert resolve_symbol("GENE2", HGNC, options=SymbolOptions(case_insensitive=True)) == SymbolResolution(
        "Gene2", R.CASE_INSENSITIVE, ("Gene2",)
    )
    dates = SymbolOptions(excel_dates=True)
    assert resolve_symbol("1-Sep", HGNC, options=dates) == SymbolResolution("SEPTIN1", R.EXCEL_DATE, ("SEPTIN1",))
    assert resolve_symbol("1-Mar", HGNC, options=dates) == SymbolResolution(
        "", R.AMBIGUOUS_EXCEL_DATE, ("MARCHF1", "MTARC1")
    )
