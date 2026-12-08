"""A2: a manual repair whose target is not a current HGNC symbol must not silently unmap the token.

The target is resolved through the normal chain (current, previous, unambiguous alias); a target that resolves to
nothing, or to several genes, stops the build with a ConfigError naming the repair.
"""

from __future__ import annotations

import pytest

from alien import build
from alien.errors import ConfigError
from alien.mapping.symbols import resolve_repairs
from alien.resources.hgnc import HgncMaps

from conftest import MiniWorld, read_gmt

HGNC = HgncMaps(
    current=frozenset({"IL33R", "KMT2A", "G2", "G3"}),
    previous={"IL1RL1": "IL33R"},
    alias={"MLL": "KMT2A"},
    ambiguous_alias={"SHARED": ["G2", "G3"]},
)


def test_repair_target_that_is_a_previous_symbol_follows_the_rename() -> None:
    assert resolve_repairs({"ST2": "IL1RL1", "HRX": "MLL"}, HGNC) == {"ST2": "IL33R", "HRX": "KMT2A"}


def test_repair_target_that_resolves_to_nothing_is_a_config_error() -> None:
    with pytest.raises(ConfigError, match="ST2"):
        resolve_repairs({"ST2": "NOT_A_GENE"}, HGNC)


def test_repair_target_that_is_ambiguous_is_a_config_error() -> None:
    with pytest.raises(ConfigError, match="X1"):
        resolve_repairs({"X1": "SHARED"}, HGNC)


def test_build_follows_a_renamed_repair_target(mini_world: MiniWorld) -> None:
    gmt = mini_world.gmt("lib.gmt", {"T1": ["BROKEN", "G2", "G3"]})
    cfg = mini_world.config(gmt, gene_mapping={"manual_symbol_repairs": {"BROKEN": "OLDG1"}})
    result = build(config=cfg)
    assert mini_world.ensembl("G1") in read_gmt(result.outdir / "gmt" / "mini.gmt")["LOCAL__T1"]


def test_build_stops_on_an_unresolvable_repair_target(mini_world: MiniWorld) -> None:
    gmt = mini_world.gmt("lib.gmt", {"T1": ["BROKEN", "G2", "G3"]})
    cfg = mini_world.config(gmt, gene_mapping={"manual_symbol_repairs": {"BROKEN": "NOPE"}})
    with pytest.raises(ConfigError, match="BROKEN"):
        build(config=cfg)
