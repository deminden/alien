"""A1: one term list for several namespaces, decided in one of them or taken from an earlier build."""

from __future__ import annotations

from pathlib import Path

import pytest

from alien import build, fetch
from alien.errors import ConfigError, ResourceError, SourceError

from conftest import MiniWorld, read_gmt, read_tsv

TERMS = {
    "Edge": ["G1", "G2", "G3"],  # below the minimum of 3 in the smaller target
    "Same": ["G4", "G5", "G6", "G7"],
    "Copy": ["G4", "G5", "G6", "G7", "G8"],  # near copy of Same: one of the two is kept
    "Gone": ["G8", "G1"],  # too small everywhere
}
SECTIONS = {"redundancy": {"jaccard_cutoff": 0.7}}


def _config(world: MiniWorld, terms: dict[str, list[str]] = TERMS, **filtering: object) -> dict:
    targets = [world.target("large"), world.target("small", ["G1", "G2", "G4", "G5", "G6", "G7"])]
    filtering = {"min_size_default": 3, "max_size_default": 50, **filtering}
    return world.config(world.gmt("in.gmt", terms), targets, filtering=filtering, **SECTIONS)


def _kept(outdir: Path) -> dict[str, set[str]]:
    return {path.stem: set(read_gmt(path)) for path in (outdir / "gmt").glob("*.gmt")}


def test_namespaces_differ_without_a_decision(mini_world: MiniWorld) -> None:
    kept = _kept(build(_config(mini_world)).outdir)
    assert "LOCAL__Edge" in kept["large"] and "LOCAL__Edge" not in kept["small"]


def test_decision_namespace_gives_one_term_list(mini_world: MiniWorld) -> None:
    out = build(_config(mini_world, decision_namespace="large")).outdir
    kept = _kept(out)
    assert kept["large"] == kept["small"] == kept["symbols"] == {"LOCAL__Edge", "LOCAL__Copy"}
    noted = read_tsv(out / "qc" / "term_set_exceptions.tsv")
    assert noted[["target_namespace", "term_id", "size", "exception", "decided_by"]].to_numpy().tolist() == [
        ["small", "LOCAL__Edge", "2", "below_minimum", "large"]
    ]
    manifest = read_tsv(out / "metadata" / "term_manifest.tsv.gz").set_index(["target_namespace", "term_id"])
    assert manifest.loc[("small", "LOCAL__Same"), "removed_reason"] == "jaccard_duplicate"
    assert manifest.loc[("small", "LOCAL__Same"), "representative_term_id"] == "LOCAL__Copy"
    assert manifest.loc[("small", "LOCAL__Gone"), "removed_reason"] == "too_small"
    assert "| small | large | below_minimum | 1 |" in (out / "qc" / "report.md").read_text()


def test_a_term_without_genes_in_a_namespace_is_reported(mini_world: MiniWorld) -> None:
    terms = {"Lost": ["G3", "G8", "G1"], "Same": TERMS["Same"]}
    config = _config(mini_world, terms, decision_namespace="large")
    config["targets"][1] = mini_world.target("small", ["G4", "G5", "G6"])
    out = build(config).outdir
    assert _kept(out)["small"] == {"LOCAL__Same"}
    noted = read_tsv(out / "qc" / "term_set_exceptions.tsv").set_index("term_id")
    assert tuple(noted.loc["LOCAL__Lost", ["source_tag", "size", "exception"]]) == ("LOCAL", "0", "no_genes")


def test_a_term_the_deciding_namespace_never_mapped_is_dropped(mini_world: MiniWorld) -> None:
    config = _config(mini_world, {"Only": ["G3", "G8", "G1"], "Same": TERMS["Same"]}, decision_namespace="small")
    config["targets"][1] = mini_world.target("small", ["G4", "G5", "G6"])
    out = build(config).outdir
    assert _kept(out)["large"] == {"LOCAL__Same"}
    manifest = read_tsv(out / "metadata" / "term_manifest.tsv.gz").set_index(["target_namespace", "term_id"])
    assert manifest.loc[("large", "LOCAL__Only"), "removed_reason"] == "not_in_term_set"


def test_terms_from_an_earlier_build(mini_world: MiniWorld) -> None:
    first = build(_config(mini_world, decision_namespace="large"), outdir=mini_world.root / "first").outdir
    second = build(_config(mini_world), outdir=mini_world.root / "second", terms_from=first).outdir
    assert _kept(first) == _kept(second)
    assert set(read_tsv(second / "qc" / "term_set_exceptions.tsv")["term_id"]) == {"LOCAL__Edge"}
    assert '"filtering:term_set"' in (second / "metadata" / "alien.lock.json").read_text()

    listed = mini_world.root / "terms.tsv"
    listed.write_text("term_id\nLOCAL__Same\n")
    third = build(_config(mini_world), outdir=mini_world.root / "third", terms_from=listed).outdir
    assert _kept(third)["small"] == {"LOCAL__Same"}
    fourth = build(_config(mini_world), outdir=mini_world.root / "fourth", terms_from=first / "gmt" / "small.gmt")
    assert _kept(fourth.outdir) == _kept(first)


def test_a_listed_term_that_cannot_be_built_is_an_error(mini_world: MiniWorld) -> None:
    listed = mini_world.root / "terms.txt"
    listed.write_text("LOCAL__Same\nLOCAL__Unknown\n")
    with pytest.raises(SourceError, match=r"1 of the 2 terms .*LOCAL__Unknown"):
        build(_config(mini_world), terms_from=listed)
    listed.write_text("\n")
    with pytest.raises(SourceError, match="names no terms"):
        build(_config(mini_world), terms_from=listed)
    with pytest.raises(SourceError, match="does not exist"):
        build(_config(mini_world), terms_from=mini_world.root / "absent")


def test_the_list_is_pinned_in_the_lock(mini_world: MiniWorld) -> None:
    listed, lock = mini_world.root / "terms.txt", mini_world.root / "lock.json"
    listed.write_text("LOCAL__Same\n")
    fetch(_config(mini_world), terms_from=listed, lock=lock)
    build(_config(mini_world), terms_from=listed, lock=lock, frozen=True)
    listed.write_text("LOCAL__Copy\n")
    with pytest.raises(ResourceError, match="term_set"):
        build(_config(mini_world), terms_from=listed, lock=lock, frozen=True)


def test_invalid_settings(mini_world: MiniWorld) -> None:
    with pytest.raises(ConfigError, match="is not one of: symbols, large, small"):
        build(_config(mini_world, decision_namespace="other"))
    with pytest.raises(ConfigError, match="only one of"):
        build(_config(mini_world, decision_namespace="large", term_set="x"))


def test_a_listed_term_above_the_limit_is_reported(mini_world: MiniWorld) -> None:
    listed = mini_world.root / "terms.txt"
    listed.write_text("LOCAL__Copy\n")
    out = build(_config(mini_world, max_size_default=4), terms_from=listed).outdir
    noted = read_tsv(out / "qc" / "term_set_exceptions.tsv").set_index("target_namespace")["exception"]
    assert noted.to_dict() == {"symbols": "above_maximum", "large": "above_maximum"}
