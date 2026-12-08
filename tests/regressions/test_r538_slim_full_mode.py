"""C5: full outputs carried a 4 MB copy of the HGNC table and several header-only tables. Empty tables are now left out
and listed in MANIFEST.json; the HGNC copy is opt-in."""

from __future__ import annotations

import json

from alien import build
from alien.outputs import verify_output_dir

from conftest import MiniWorld


def test_empty_tables_are_listed_not_written(mini_world: MiniWorld) -> None:
    gmt = mini_world.gmt("lib.gmt", {"A": ["G1", "G2", "G3"]})
    result = build(config=mini_world.config(gmt))
    manifest = json.loads((result.outdir / "MANIFEST.json").read_text())
    assert "metadata/ambiguous_gene_mappings.tsv.gz" in manifest["empty_tables"]
    assert not (result.outdir / "metadata" / "ambiguous_gene_mappings.tsv.gz").exists()
    assert not set(manifest["empty_tables"]) & set(manifest["files"])
    assert not (result.outdir / "metadata" / "gene_symbol_master.tsv.gz").exists()
    assert verify_output_dir(result.outdir) == []


def test_copy_resources_restores_the_hgnc_copy(mini_world: MiniWorld) -> None:
    gmt = mini_world.gmt("lib.gmt", {"A": ["G1", "G2", "G3"]})
    result = build(config=mini_world.config(gmt, outputs={"copy_resources": True}))
    assert (result.outdir / "metadata" / "gene_symbol_master.tsv.gz").exists()
