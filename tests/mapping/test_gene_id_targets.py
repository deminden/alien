"""E1: targets that hold HGNC symbols or NCBI Gene IDs, mapped by the same chain as an annotation target."""

from __future__ import annotations

from typing import Any

import pytest

from alien import build
from alien.config import load_config
from alien.dryrun import dry_run_plan
from alien.errors import ConfigError
from alien.resources.gene_ids import ncbi_ids_by_symbol
from alien.resources.hgnc import HgncMaps
from alien.resources.ncbi import NcbiMaps, NcbiRecord

from conftest import MINI_GENES, MiniWorld, read_gmt, read_tsv

TARGETS = [{"name": "sym", "type": "hgnc_symbol"}, {"name": "entrez", "type": "ncbi_gene"}]


def _record(gene_id: str, symbol: str) -> NcbiRecord:
    return NcbiRecord(symbol, (gene_id,), ())


#: G1-G8 have NCBI IDs 101-108; 109 is a gene HGNC does not list; 90 was replaced by 104; G3 has moved to 203.
LIVE = {
    **{str(100 + i): _record(str(100 + i), f"G{i}") for i in (1, 2, 4, 5, 6, 7, 8)},
    "109": _record("109", "LOC109"),
}
LIVE["203"] = _record("203", "G3")
NCBI = NcbiMaps(
    stages={"ncbi_gene_history": {"RETIRED": _record("105", "G5")}}, gene_ids=LIVE, replaced_ids={"90": "104"}
)


@pytest.fixture
def world(mini_world: MiniWorld, monkeypatch: pytest.MonkeyPatch) -> MiniWorld:
    rows = ["symbol\tprev_symbol\talias_symbol\tensembl_gene_id\tentrez_id\tlocus_group"]
    rows += [f"{s}\t{p}\t{a}\t{e}\t{100 + int(s[1])}\tprotein-coding gene" for s, e, p, a in MINI_GENES]
    rows.append("NOID\t\t\t\t\tother")
    (mini_world.source_dir / "hgnc" / "hgnc_complete_set.txt").write_text("\n".join(rows) + "\n")
    monkeypatch.setattr("alien.pipeline.load_ncbi_maps", lambda *_: NCBI)
    return mini_world


def _config(world: MiniWorld, terms: dict[str, list[str]], **sections: Any) -> dict[str, Any]:
    sections = {"filtering": {"min_size_default": 1}, "outputs": {"include_symbols": False}, **sections}
    return world.config(
        world.gmt("in.gmt", terms), TARGETS, ncbi_gene={"enabled": True, "allowed_source_tags": ["LOCAL"]}, **sections
    )


def test_symbols_and_ncbi_ids_name_the_same_genes(world: MiniWorld) -> None:
    terms = {
        "Plain": ["G1", "OLDG1", "ALIASG1", "G4"],  # previous and alias names of G1
        "Ids": ["NCBIGene:102", "NCBIGene:90", "NCBIGene:109", "LOC105"],
        "Rescued": ["RETIRED", "G3", "NOID", "NOTAGENE"],
    }
    out = build(_config(world, terms)).outdir
    assert read_gmt(out / "gmt" / "sym.gmt") == {
        "LOCAL__Ids": ["G2", "G4", "G5"],
        "LOCAL__Plain": ["G1", "G4"],
        "LOCAL__Rescued": ["G3", "G5", "NOID"],
    }
    assert read_gmt(out / "gmt" / "entrez.gmt") == {
        "LOCAL__Ids": ["102", "104", "105", "109"],
        "LOCAL__Plain": ["101", "104"],
        "LOCAL__Rescued": ["105", "203"],
    }
    disagreements = read_tsv(out / "metadata" / "ncbi_gene_id_disagreements.tsv")
    assert disagreements.to_numpy().tolist() == [["entrez", "G3", "103", "203", "203"]]
    unmapped = read_tsv(out / "metadata" / "unmapped_genes.tsv.gz").set_index(["target_namespace", "input_gene"])
    assert unmapped.loc[("entrez", "NOID"), "reason"] == "locus_without_gene_id"
    assert unmapped.loc[("sym", "NCBIGene:109"), "reason"] == "not_in_target"
    helper = read_tsv(out / "metadata" / "gene_mapping_entrez.tsv.gz").set_index("gene_symbol")
    assert tuple(helper.loc["G1"]) == ("101", "protein_coding")
    labels = read_tsv(out / "metadata" / "term_labels.tsv").set_index("term_id")
    assert labels.loc["LOCAL__Plain", "size_protein_coding"] == "2"


def test_hgnc_id_is_kept_when_ncbi_has_no_single_alternative() -> None:
    hgnc = HgncMaps(current=frozenset({"A", "B"}), ncbi_gene_ids={"1": "A", "2": "B"})
    ncbi = NcbiMaps(
        gene_ids={"2": _record("2", "OTHER"), "7": _record("7", "B"), "8": _record("8", "A"), "9": _record("9", "A")}
    )
    ids, rows = ncbi_ids_by_symbol(hgnc, ncbi)
    assert ids["A"] == "1"  # two live IDs carry the symbol
    assert ids["B"] == "2"  # HGNC's ID is live
    assert rows == [("A", "1", "8;9", "1"), ("B", "2", "7", "2")]
    assert "OTHER" not in ids  # its ID already belongs to B


def test_invalid_combinations(world: MiniWorld) -> None:
    config = _config(world, {"T": ["G1"]})
    config["targets"] = [{"name": "x", "type": "ncbi_gene", "annotation": {"source": "GENCODE", "version": "47"}}]
    with pytest.raises(ConfigError, match="does not take: annotation"):
        load_config(config)
    config["targets"] = [{"name": "x"}]
    with pytest.raises(ConfigError, match="needs an annotation"):
        load_config(config)
    config["targets"], config["ncbi_gene"] = TARGETS, {"enabled": False}
    with pytest.raises(ConfigError, match=r"needs ncbi_gene\.enabled"):
        load_config(config)


def test_dry_run_has_no_annotation_for_these_targets(world: MiniWorld) -> None:
    plan = "\n".join(dry_run_plan(load_config(_config(world, {"T": ["G1"]}))))
    assert "GENCODE" not in plan and "entrez.gmt" in plan
    spec = load_config(_config(world, {"T": ["G1"]})).targets[0]
    with pytest.raises(ValueError, match="has no annotation"):
        _ = spec.gtf
