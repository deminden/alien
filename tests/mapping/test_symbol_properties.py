"""Properties of resolve_symbol on random HGNC worlds (hypothesis).

Legacy mitochondrial names are the one rescue that runs before previous and alias symbols, on purpose: in the real
HGNC table `TRNP` is an alias of TRNP1, and the rule maps it to MT-TP, which the A4 judgement found correct in its
DisGeNET terms (docs/validation/a4_rescue_precision). The "a rescue never changes a resolved token" property is
therefore stated for the rescues that run after HGNC history: case-insensitive lookup, Excel dates and the
protein-coding tie-break.
"""

from __future__ import annotations

from dataclasses import replace

from hypothesis import given, settings
from hypothesis import strategies as st

from alien.mapping.symbols import ResolutionStatus, SymbolOptions, resolve_symbol

from conftest import hgnc_maps

NAMES = st.text(alphabet="ABCDEFGHKLMNPQRSTX0123456789-", min_size=1, max_size=6).filter(lambda s: s.strip() == s)


@st.composite
def worlds(draw: st.DrawFn) -> tuple[object, list[str]]:
    symbols = draw(st.lists(NAMES, min_size=1, max_size=12, unique=True))
    rows = []
    for index, symbol in enumerate(symbols):
        previous = ",".join(draw(st.lists(NAMES, max_size=2)))
        alias = ",".join(draw(st.lists(NAMES.map(str.lower) | NAMES, max_size=3)))
        rows.append((symbol, previous, alias, f"ENSG{index:011d}"))
    return hgnc_maps(rows), symbols


OPTIONS = st.builds(
    SymbolOptions,
    use_alias=st.booleans(),
    case_insensitive=st.booleans(),
    min_alias_length=st.integers(1, 5),
    mitochondrial_legacy=st.booleans(),
    excel_dates=st.booleans(),
    protein_coding_tiebreak=st.booleans(),
)
LATE_RESCUES = ("case_insensitive", "excel_dates", "protein_coding_tiebreak")


@settings(max_examples=150, deadline=None)
@given(worlds(), OPTIONS)
def test_an_exact_current_symbol_always_wins(world: tuple[object, list[str]], options: SymbolOptions) -> None:
    hgnc, symbols = world
    for symbol in symbols:
        result = resolve_symbol(symbol, hgnc, options=options)
        assert (result.symbol, result.status) == (symbol, ResolutionStatus.EXACT_CURRENT)


@settings(max_examples=150, deadline=None)
@given(worlds(), OPTIONS, NAMES, st.sampled_from(LATE_RESCUES))
def test_enabling_a_later_rescue_never_changes_a_resolved_token(
    world: tuple[object, list[str]], options: SymbolOptions, token: str, rescue: str
) -> None:
    hgnc, _ = world
    without = resolve_symbol(token, hgnc, options=replace(options, **{rescue: False}))
    if without.symbol:
        assert resolve_symbol(token, hgnc, options=replace(options, **{rescue: True})) == without


@settings(max_examples=150, deadline=None)
@given(worlds(), OPTIONS, NAMES)
def test_resolution_is_idempotent(world: tuple[object, list[str]], options: SymbolOptions, token: str) -> None:
    hgnc, _ = world
    first = resolve_symbol(token, hgnc, options=options)
    if first.symbol:
        again = resolve_symbol(first.symbol, hgnc, options=options)
        assert (again.symbol, again.status) == (first.symbol, ResolutionStatus.EXACT_CURRENT)


@settings(max_examples=150, deadline=None)
@given(worlds())
def test_case_insensitive_lookup_of_an_upper_cased_symbol_finds_it(world: tuple[object, list[str]]) -> None:
    hgnc, symbols = world
    options = SymbolOptions(case_insensitive=True)
    for symbol in symbols:
        result = resolve_symbol(symbol.upper(), hgnc, options=options)
        found = result.symbol == symbol or (not result.symbol and symbol in result.candidates)
        # When another current symbol differs only by case (Abc1 and ABC1), the exact match wins.
        assert found or result.symbol.upper() == symbol.upper()
