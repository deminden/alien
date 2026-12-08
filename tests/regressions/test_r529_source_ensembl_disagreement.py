"""A3: a source Ensembl ID that disagrees with HGNC's ID for the member's own symbol is audited.

MSigDB gives CLN3 the ID of an unnamed neighbouring gene and pseudoautosomal genes their Y copy. HGNC's ID is used
by default and every such pair is listed; ``prefer_hgnc_over_source_ensembl: false`` keeps the source ID.
"""

from __future__ import annotations

from alien import build

from conftest import MiniWorld, read_gmt, read_tsv


def _config(world: MiniWorld, **mapping: object) -> dict[str, object]:
    table = world.root / "msig.tsv"
    # G1 carries G4's Ensembl ID as its source ID; G2 and G3 agree with HGNC.
    g2, g3, g4 = (world.ensembl(s) for s in ("G2", "G3", "G4"))
    table.write_text(f"gs_name\tgene_symbol\tensembl_gene\nT\tG1\t{g4}\nT\tG2\t{g2}\nT\tG3\t{g3}\n", encoding="utf-8")
    cfg = world.config(world.gmt("unused.gmt", {}), gene_mapping=mapping)
    cfg["sources"] = [{"type": "msigdb_tsv", "path": str(table), "source_tag": "MS"}]
    return cfg


def test_disagreement_is_listed_and_source_id_kept_when_asked(mini_world: MiniWorld) -> None:
    result = build(config=_config(mini_world, prefer_hgnc_over_source_ensembl=False))
    assert mini_world.ensembl("G4") in read_gmt(result.outdir / "gmt" / "mini.gmt")["MSIGDB_MS__T"]
    table = read_tsv(result.outdir / "metadata" / "source_ensembl_disagreements.tsv.gz")
    row = table.iloc[0]
    assert (row["input_gene"], row["hgnc_ensembl_id"], row["mapped_ensembl_id"]) == (
        "G1",
        mini_world.ensembl("G1"),
        mini_world.ensembl("G4"),
    )


def test_hgnc_id_is_preferred_by_default(mini_world: MiniWorld) -> None:
    result = build(config=_config(mini_world))
    genes = read_gmt(result.outdir / "gmt" / "mini.gmt")["MSIGDB_MS__T"]
    assert mini_world.ensembl("G1") in genes and mini_world.ensembl("G4") not in genes
