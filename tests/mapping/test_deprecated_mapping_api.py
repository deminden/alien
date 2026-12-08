from __future__ import annotations

import pytest

from alien import mapping

from conftest import hgnc_maps


def test_resolve_current_symbol_still_answers_with_a_warning() -> None:
    hgnc = hgnc_maps([("TP53", "", "P53", "ENSG00000141510")])
    with pytest.warns(DeprecationWarning, match="resolve_current_symbol"):
        assert mapping.resolve_current_symbol("P53", hgnc) == ("TP53", "hgnc_alias_symbol", ["TP53"])


def test_moved_and_removed_names() -> None:
    with pytest.warns(DeprecationWarning, match="moved to alien.resources.ensembl_archive"):
        assert mapping.EnsemblArchiveResolver.__name__ == "EnsemblArchiveResolver"
    with pytest.raises(AttributeError, match=r"removed in 0\.2"):
        _ = mapping.map_symbols
    with pytest.raises(AttributeError, match="no attribute 'nothing'"):
        _ = mapping.nothing
