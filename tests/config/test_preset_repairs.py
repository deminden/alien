"""Every manual repair in a bundled preset resolves against real HGNC rows (pinned slice; live HGNC nightly)."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from alien.config import list_presets
from alien.mapping.symbols import resolve_repairs
from alien.pipeline import resolve_build_config
from alien.resources.hgnc import HgncMaps, build_hgnc_maps

SLICE = Path(__file__).resolve().parents[1] / "fixtures" / "real" / "hgnc_slice.tsv"


def _maps(path: Path) -> HgncMaps:
    return build_hgnc_maps(pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False))


@pytest.mark.parametrize("preset", [p.name for p in list_presets()])
def test_preset_repair_targets_resolve_against_pinned_hgnc(preset: str) -> None:
    repairs = resolve_build_config(preset).gene_mapping.manual_symbol_repairs
    assert set(resolve_repairs(repairs, _maps(SLICE))) == set(repairs)


@pytest.mark.network
@pytest.mark.parametrize("preset", [p.name for p in list_presets()])
def test_preset_repair_targets_resolve_against_live_hgnc(preset: str, tmp_path: Path) -> None:
    from alien.cache import ResourceCache
    from alien.config.schema import HgncConfig
    from alien.resources.hgnc import load_hgnc_table

    table = load_hgnc_table(ResourceCache(root=tmp_path), HgncConfig())
    repairs = resolve_build_config(preset).gene_mapping.manual_symbol_repairs
    assert set(resolve_repairs(repairs, build_hgnc_maps(table))) == set(repairs)
