"""E2: the kept terms as Parquet, per-source GMTs, representatives and gene lists all restate the combined GMT."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

import alien
from alien.errors import ConfigError, SourceError

from conftest import MiniWorld, read_gmt

TERMS = {"All": ["G1", "G2", "G3", "G4"], "Part": ["G1", "G2", "G3"], "Else": ["G7", "G8"]}


def _config(world: MiniWorld, **outputs: object) -> dict:
    config = world.config(world.gmt("a.gmt", TERMS), outputs=outputs)
    second = world.gmt("b.gmt", {"Second": ["G5", "G6"]})
    config["sources"].append({"type": "symbol_gmt", "path": str(second), "source_tag": "OTHER", "family": "x"})
    return config


def _lines(path: Path) -> list[str]:
    return path.read_text(encoding="utf-8").splitlines()


def test_every_form_holds_the_same_terms(mini_world: MiniWorld) -> None:
    out = alien.build(_config(mini_world, split_by="source_tag", slim="family")).outdir
    combined = read_gmt(out / "gmt" / "mini.gmt")
    table = pd.read_parquet(out / "metadata" / "memberships.parquet")
    own = table[table["target_namespace"] == "mini"]
    assert own.groupby("term_id", observed=True)["gene"].agg(list).to_dict() == combined

    split = {path.stem: read_gmt(path) for path in (out / "gmt_by_source" / "mini").glob("*.gmt")}
    assert set(split) == {"LOCAL", "OTHER"}
    assert {**split["LOCAL"], **split["OTHER"]} == combined

    slim = read_gmt(out / "gmt_slim" / "mini.gmt")
    assert slim == {t: genes for t, genes in combined.items() if t != "LOCAL__Part"}
    clusters = alien.load(out).representatives("family", "mini")
    assert clusters["LOCAL__Part"] == "LOCAL__All"
    assert set(clusters.values()) == set(slim)

    in_terms = {gene for genes in combined.values() for gene in genes}
    assert _lines(out / "metadata" / "genes_in_terms_mini.txt") == sorted(in_terms)
    assert set(_lines(out / "metadata" / "universe_mini.txt")) >= in_terms
    assert set(alien.load(out).namespaces) == {"symbols", "mini"}


def test_extra_gmts_are_off_by_default_and_survive_gmt_mode(mini_world: MiniWorld) -> None:
    plain = alien.build(_config(mini_world)).outdir
    assert not (plain / "gmt_slim").exists() and not (plain / "gmt_by_source").exists()
    out = alien.build(_config(mini_world, slim="near_copy"), output_mode="gmt").outdir
    assert (out / "gmt_slim" / "mini.gmt").exists()
    with pytest.raises(SourceError, match="term_clusters"):
        alien.load(out).representatives("family", "mini")


def test_unknown_level(mini_world: MiniWorld) -> None:
    library = alien.load(alien.build(_config(mini_world)).outdir)
    with pytest.raises(ConfigError, match="choose one of: near_copy, family, theme"):
        library.representatives("topic", "mini")
