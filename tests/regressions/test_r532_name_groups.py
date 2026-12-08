"""B1d: terms of the same name from different sources are linked by a shared name_group."""

from __future__ import annotations

import pytest

from alien import build
from alien.model import name_key

from conftest import MiniWorld, read_tsv


@pytest.mark.parametrize(
    ("a", "b"),
    [
        ("Abdominal Pain", "HP_ABDOMINAL_PAIN"),
        ("Cardiomyopathy, Dilated", "DILATED CARDIOMYOPATHY"),
        ("REACTOME_APOPTOSIS", "Apoptosis"),
        ("Alzheimer's Disease", "ALZHEIMER S DISEASE"),
    ],
)
def test_name_key_matches_across_source_conventions(a: str, b: str) -> None:
    assert name_key(a) == name_key(b)


def test_name_group_links_sources_only(mini_world: MiniWorld) -> None:
    one = mini_world.gmt("one.gmt", {"Abdominal Pain": ["G1", "G2", "G3"], "Only here": ["G4", "G5", "G6"]})
    two = mini_world.gmt("two.gmt", {"HP_ABDOMINAL_PAIN": ["G1", "G2", "G7"]})
    cfg = mini_world.config(one)
    cfg["sources"].append(
        {"type": "symbol_gmt", "path": str(two), "source_tag": "HPO", "family": "biology_process_pathway"}
    )
    manifest = read_tsv(build(config=cfg).outdir / "metadata" / "term_manifest.tsv.gz")
    groups = manifest[manifest["target_namespace"] == "mini"].set_index("original_name")["name_group"]
    assert groups["Abdominal Pain"] == groups["HP_ABDOMINAL_PAIN"] == "abdominal pain"
    assert groups["Only here"] == ""
