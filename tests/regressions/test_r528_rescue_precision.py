"""A4: rescue rules follow their measured precision (docs/validation/a4_rescue_precision).

- 4-character alias matches in text-mined libraries were right 4 times in 19: AAA1 (the abdominal aortic aneurysm 1
  locus) went to NPSR1-AS1. The short-alias guard now needs 5 characters.
- C18ORF21 (455 DepMap memberships) matched RMP24 and its pseudogene RMP24P1 and was dropped as ambiguous.
- TRNA is mostly the generic word tRNA in text, not MT-TA.
"""

from __future__ import annotations

from alien.config.schema import GeneMappingConfig
from alien.mapping.symbols import SymbolOptions, resolve_symbol
from alien.resources.hgnc import HgncMaps

HGNC = HgncMaps(
    current=frozenset({"NPSR1-AS1", "RMP24", "RMP24P1", "MT-TA", "MT-TK", "EPB41L4A-DT"}),
    alias={"AAA1": "NPSR1-AS1", "FLJ11235": "EPB41L4A-DT"},
    ambiguous_previous={"C18orf21": ["RMP24", "RMP24P1"]},
    protein_coding=frozenset({"RMP24"}),
)


def _guarded() -> SymbolOptions:
    return SymbolOptions.from_config(GeneMappingConfig(), short_alias_guard=True)


def test_four_character_alias_is_rejected_for_text_mined_sources() -> None:
    assert resolve_symbol("AAA1", HGNC, options=_guarded()).status == "short_alias_rejected"
    assert resolve_symbol("FLJ11235", HGNC, options=_guarded()).symbol == "EPB41L4A-DT"


def test_unique_protein_coding_candidate_breaks_the_tie() -> None:
    options = SymbolOptions.from_config(GeneMappingConfig())
    for token in ("C18orf21", "C18ORF21"):
        resolution = resolve_symbol(token, HGNC, options=options)
        assert (resolution.symbol, resolution.status) == ("RMP24", "hgnc_protein_coding_tiebreak")


def test_trna_is_not_a_mitochondrial_legacy_name() -> None:
    options = SymbolOptions.from_config(GeneMappingConfig())
    assert resolve_symbol("TRNA", HGNC, options=options).symbol == ""
    assert resolve_symbol("TRNK", HGNC, options=options).symbol == "MT-TK"
