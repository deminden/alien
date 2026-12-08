"""A2b: missing-value tokens never reach symbol resolution.

CCLE lists ``NA`` in 227 terms; HGNC has ``NA`` as a previous symbol of XK, so 0.2.0 put XK into every one of them.
"""

from __future__ import annotations

import pytest

from alien import build

from conftest import MiniWorld, read_gmt, read_tsv


@pytest.mark.parametrize("token", ["NA", "na", "N/A", "NaN", "NULL", "None", "-", "---", "."])
def test_missing_value_tokens_are_dropped_with_their_own_reason(mini_world: MiniWorld, token: str) -> None:
    # OLDG1 is a previous symbol of G1; make the missing-value token one too, as NA is for XK in real HGNC.
    hgnc = mini_world.source_dir / "hgnc" / "hgnc_complete_set.txt"
    hgnc.write_text(hgnc.read_text(encoding="utf-8").replace("OLDG1|PREVDUP", f"OLDG1|PREVDUP|{token}"), "utf-8")
    gmt = mini_world.gmt("lib.gmt", {"LINE": [token, "G2", "G3"]})
    result = build(config=mini_world.config(gmt))
    assert mini_world.ensembl("G1") not in read_gmt(result.outdir / "gmt" / "mini.gmt")["LOCAL__LINE"]
    assert token not in read_gmt(result.outdir / "gmt" / "symbols.gmt")["LOCAL__LINE"]
    assert "G1" not in read_gmt(result.outdir / "gmt" / "symbols.gmt")["LOCAL__LINE"]
    dropped = read_tsv(result.outdir / "metadata" / "dropped_non_gene_tokens.tsv.gz")
    assert set(dropped.loc[dropped["input_gene"] == token, "reason"]) == {"missing_value_token"}


def test_missing_value_token_with_a_source_ensembl_id_keeps_the_id(mini_world: MiniWorld) -> None:
    table = mini_world.root / "msig.tsv"
    g1 = mini_world.ensembl("G1")
    table.write_text(f"gs_name\tgene_symbol\tensembl_gene\nT\tNA\t{g1}\nT\tG2\t\nT\tG3\t\n", encoding="utf-8")
    cfg = mini_world.config(mini_world.gmt("unused.gmt", {}))
    cfg["sources"] = [{"type": "msigdb_tsv", "path": str(table), "source_tag": "MS"}]
    result = build(config=cfg)
    assert g1 in read_gmt(result.outdir / "gmt" / "mini.gmt")["MSIGDB_MS__T"]
