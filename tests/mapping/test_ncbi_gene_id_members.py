"""Members that a source lists by NCBI Gene ID (``NCBIGene:<GeneID>``)."""

from __future__ import annotations

from dataclasses import replace
from typing import Any

import pandas as pd

from alien.config import load_config
from alien.mapping import map_namespaces
from alien.model import SYMBOLS_NAMESPACE, ncbi_gene_token, parse_ncbi_gene_token
from alien.resources.ncbi import NcbiMaps, NcbiRecord

from conftest import hgnc_maps, make_target, membership

E1, E2, E3, E4, E5, E6, E7, E8 = (f"ENSG0000000000{i}" for i in range(1, 9))
HGNC = [
    ("INS", "", "", E1),
    ("MT-ND1", "", "", E6),
    ("TWICE", "", "", E7),
    ("NEWNAME", "OLDNAME", "", E2),
    ("AWAY", "", "", "ENSG00000000099"),
]
RECORDS = {
    "3630": NcbiRecord("INS", ("3630",), (E3,)),  # NCBI's cross-reference disagrees with HGNC
    "20": NcbiRecord("NCBIONLY", ("20",), (E4,)),
    "30": NcbiRecord("TWOFOLD", ("30",), (E4, E5)),
    "40": NcbiRecord("AWAY", ("40",), ()),
    "4535": NcbiRecord("ND1", ("4535",), ()),
    "60": NcbiRecord("TWICE", ("60",), (E7,)),
    "50": NcbiRecord("OLDNAME", ("50",), (E2,)),
}
NCBI = NcbiMaps(gene_ids=RECORDS, replaced_ids={"3629": "3630", "9": "-"})


def _hgnc() -> Any:
    ids = {"3630": "INS", "4535": "MT-ND1", "70": "PAIR"}  # HGNC's own NCBI Gene ID column
    return replace(hgnc_maps(HGNC), ncbi_gene_ids=ids)


def _map(ids: list[str], *, symbols: bool = False) -> Any:
    rows = [{"ensembl_gene_id": e, "gene_symbol": s} for e, s in ((E1, "INS"), (E2, "NEWNAME"), (E3, "X"))]
    rows += [{"ensembl_gene_id": e, "gene_symbol": ""} for e in (E4, E5, E6)]
    rows += [{"ensembl_gene_id": E7, "gene_symbol": "TWICE", "gene_biotype": "lncRNA"}]
    rows += [{"ensembl_gene_id": E8, "gene_symbol": "TWICE"}]
    config = load_config(
        {"sources": [{"type": "symbol_gmt", "path": "unused.gmt"}], "outputs": {"include_symbols": symbols}}
    )
    members = pd.DataFrame([membership("T", ncbi_gene_token(i), source_tag="DISGENET") for i in ids])
    return map_namespaces(members, config, [make_target("t", rows)], hgnc=_hgnc(), ncbi=NCBI, resolver=None)


def _statuses(result: Any) -> dict[str, int]:
    return dict(zip(result.status_summary["mapping_status"], result.status_summary["n_gene_members"], strict=True))


def test_token_round_trip() -> None:
    assert parse_ncbi_gene_token(ncbi_gene_token("3630")) == "3630"
    assert parse_ncbi_gene_token("LOC3630") == parse_ncbi_gene_token("NCBIGene:x") == ""


def test_ids_map_directly_and_hgnc_decides_the_target_id() -> None:
    result = _map(["3630", "3629", "20"])
    assert result.terms["t"]["T"].genes == {E1, E4}  # 3629 was replaced by 3630; HGNC's ID for INS wins over E3
    assert _statuses(result) == {"direct_ncbi_gene_id": 3}
    assert result.symbol_rescues.empty  # an ID lookup is not a rescue
    assert result.ncbi_audit.empty


def test_hgnc_names_the_gene() -> None:
    assert _map(["4535"]).terms["t"]["T"].genes == {E6}  # NCBI calls it ND1 and gives no Ensembl ID


def test_an_id_and_its_symbol_end_in_the_same_target_gene() -> None:
    """Two annotation genes share the name and HGNC still lists the non-coding one, as for CAST in GENCODE v47."""
    by_id = _map(["60"]).terms["t"]["T"].genes
    config = load_config(
        {"sources": [{"type": "symbol_gmt", "path": "unused.gmt"}], "outputs": {"include_symbols": False}}
    )
    rows = [{"ensembl_gene_id": E7, "gene_symbol": "TWICE", "gene_biotype": "lncRNA"}]
    rows += [{"ensembl_gene_id": E8, "gene_symbol": "TWICE"}]
    named = pd.DataFrame([membership("T", "TWICE")])
    by_symbol = (
        map_namespaces(named, config, [make_target("t", rows)], hgnc=_hgnc(), ncbi=NCBI, resolver=None)
        .terms["t"]["T"]
        .genes
    )
    assert by_id == by_symbol == {E8}


def test_ids_without_a_target_gene_are_listed_with_a_reason() -> None:
    result = _map(["9", "777", "40", "30"])
    assert dict(zip(result.unmapped["input_gene"], result.unmapped["reason"], strict=True)) == {
        "NCBIGene:9": "ncbi_gene_id_withdrawn",
        "NCBIGene:777": "ncbi_gene_id_unknown",
        "NCBIGene:40": "not_in_target",
    }
    assert result.ambiguous["mapping_stage"].tolist() == ["ncbi_gene_id"]
    assert _statuses(result) == {"ambiguous_drop": 1, "not_in_target": 1, "unmapped_drop": 2}


def test_an_id_whose_symbol_names_two_target_genes_is_ambiguous() -> None:
    config = load_config(
        {"sources": [{"type": "symbol_gmt", "path": "unused.gmt"}], "outputs": {"include_symbols": False}}
    )
    target = make_target("t", [{"ensembl_gene_id": e, "gene_symbol": "PAIR"} for e in (E1, E2)])
    members = pd.DataFrame([membership("T", ncbi_gene_token("70"))])  # known to HGNC only, not to the NCBI table
    result = map_namespaces(members, config, [target], hgnc=_hgnc(), ncbi=NCBI, resolver=None)
    assert result.ambiguous["possible_ensembl_ids"].tolist() == [f"{E1},{E2}"]
    assert _statuses(result) == {"ambiguous_drop": 1}


def test_symbols_namespace_uses_the_gene_symbol() -> None:
    result = _map(["3630", "50", "9"], symbols=True)
    assert result.terms[SYMBOLS_NAMESPACE]["T"].genes == {"INS", "NEWNAME"}
    unmapped = result.unmapped[result.unmapped["target_namespace"] == SYMBOLS_NAMESPACE]
    assert unmapped["reason"].tolist() == ["ncbi_gene_id_withdrawn"]
