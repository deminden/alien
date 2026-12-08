"""A6: a term that lost most of its members in mapping can be removed, and the fraction is always reported."""

from __future__ import annotations

from alien import build

from conftest import MiniWorld, read_tsv


def test_mapped_fraction_is_reported_and_can_filter(mini_world: MiniWorld) -> None:
    gmt = mini_world.gmt("lib.gmt", {"HALF": ["G1", "G2", "X1", "X2"], "WHOLE": ["G3", "G4", "G5", "G6"]})
    plain = build(config=mini_world.config(gmt))
    manifest = read_tsv(plain.outdir / "metadata" / "term_manifest.tsv.gz")
    rows = manifest[manifest["target_namespace"] == "mini"].set_index("term_id")
    assert rows.loc["LOCAL__HALF", "mapped_fraction"] == "0.5"
    filtered = build(config=mini_world.config(gmt, filtering={"min_mapped_fraction": 0.8}), force=True)
    removed = read_tsv(filtered.outdir / "metadata" / "removed_terms_size_filter.tsv.gz")
    reasons = set(
        removed.loc[(removed["term_id"] == "LOCAL__HALF") & (removed["target_namespace"] == "mini"), "reason"]
    )
    assert reasons == {"low_mapped_fraction"}
