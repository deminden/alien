"""A2c: withdrawn phenotype and locus symbols are not mapped through an HGNC alias.

DisGeNET lists ``IBD2`` (the inflammatory bowel disease 2 locus) in colitis terms; HGNC has IBD2 as a withdrawn
entry and also as an alias of SEL1L, so 0.2.0 put SEL1L into those terms.
"""

from __future__ import annotations

import pytest

from alien import build

from conftest import MiniWorld, read_gmt, read_tsv


def _withdraw(world: MiniWorld, symbol: str) -> None:
    path = world.source_dir / "hgnc" / "withdrawn.txt"
    path.write_text(
        "HGNC_ID\tSTATUS\tWITHDRAWN_SYMBOL\tMERGED_INTO_REPORT(S)\n"
        f"HGNC:900\tEntry Withdrawn\t{symbol}\t\nHGNC:901\tMerged/Split\tALIASG1\tHGNC:1|G1|Approved\n",
        encoding="utf-8",
    )


@pytest.mark.parametrize("token", ["WRONGALIAS", "wrongalias"])
def test_withdrawn_symbol_is_not_alias_mapped(mini_world: MiniWorld, token: str) -> None:
    _withdraw(mini_world, "WRONGALIAS")
    gmt = mini_world.gmt("lib.gmt", {"COLITIS": [token, "G1", "G2"]})
    result = build(config=mini_world.config(gmt))
    assert mini_world.ensembl("G3") not in read_gmt(result.outdir / "gmt" / "mini.gmt")["LOCAL__COLITIS"]
    ambiguous = read_tsv(result.outdir / "metadata" / "ambiguous_gene_mappings.tsv.gz")
    stages = set(ambiguous.loc[ambiguous["input_gene"] == token, "mapping_stage"])
    assert stages == {"withdrawn_phenotype_symbol"}


def test_merged_entries_still_map_through_their_alias(mini_world: MiniWorld) -> None:
    _withdraw(mini_world, "WRONGALIAS")
    gmt = mini_world.gmt("lib.gmt", {"T": ["ALIASG1", "G2", "G3"]})
    result = build(config=mini_world.config(gmt))
    assert mini_world.ensembl("G1") in read_gmt(result.outdir / "gmt" / "mini.gmt")["LOCAL__T"]


def test_guard_can_be_switched_off(mini_world: MiniWorld) -> None:
    _withdraw(mini_world, "WRONGALIAS")
    gmt = mini_world.gmt("lib.gmt", {"COLITIS": ["WRONGALIAS", "G1", "G2"]})
    result = build(config=mini_world.config(gmt, gene_mapping={"withdrawn_symbol_guard": False}))
    assert mini_world.ensembl("G3") in read_gmt(result.outdir / "gmt" / "mini.gmt")["LOCAL__COLITIS"]
