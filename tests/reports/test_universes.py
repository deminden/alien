"""A3: each kept term's size among protein-coding genes and in the user's reference universes."""

from __future__ import annotations

import json

from alien import build

from conftest import MiniWorld, read_tsv


def test_terms_are_measured_against_reference_universes(mini_world: MiniWorld) -> None:
    gtf = mini_world.gtf.read_text(encoding="utf-8")
    mini_world.gtf.write_text(
        gtf.replace('gene_name "G6"; gene_type "protein_coding"', 'gene_name "G6"; gene_type "lncRNA"')
    )
    gmt = mini_world.gmt("lib.gmt", {"A": ["G1", "G2", "G6"], "B": ["G1", "G6"]})
    genes = mini_world.root / "expressed.txt"
    genes.write_text("".join(f"{mini_world.ensembl(g)}.4\n" for g in ("G2", "G6")))
    target = {**mini_world.target("mini"), "reference_universes": {"expressed": str(genes)}}
    out = build(config=mini_world.config(gmt, [target])).outdir

    table = read_tsv(out / "qc" / "universe_sensitivity.tsv.gz").set_index(["universe", "term_id"])
    assert set(table["target_namespace"]) == {"mini"}
    assert table["size_in_universe"].to_dict() == {
        ("protein_coding", "LOCAL__A"): "2",
        ("protein_coding", "LOCAL__B"): "1",
        ("expressed", "LOCAL__A"): "2",
        ("expressed", "LOCAL__B"): "1",
    }
    assert table.loc[("expressed", "LOCAL__B"), "below_minimum"] == "True"
    summary = read_tsv(out / "qc" / "universe_summary.tsv").set_index("universe")
    assert tuple(summary.loc["expressed", ["universe_size", "n_terms", "n_below_minimum"]]) == ("2", "2", "1")
    assert "| mini | expressed | 2 | LOCAL | 2 | 1 | 2 |" in (out / "qc" / "report.md").read_text()

    labels = read_tsv(out / "metadata" / "term_labels.tsv").set_index("term_id")
    assert tuple(labels.loc["LOCAL__A", ["size_after_mapping", "size_protein_coding"]]) == ("3", "2")
    inputs = json.loads((out / "metadata" / "source_provenance.json").read_text())["input_files"]
    assert "target:mini:reference_universe:expressed" in {record["role"] for record in inputs}
