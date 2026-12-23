"""Label columns: evidence type, signed pairs, agreement of same-named terms, and the hub share in the manifest."""

from __future__ import annotations

import json

import pytest

from alien import build, list_presets, load_preset_config
from alien.config.schema import EnrichrRemoteSource
from alien.filtering.genes import hub_fraction, hub_genes
from alien.model import TermRecord
from alien.reports.labels import EVIDENCE_TYPES, evidence_type

from conftest import MiniWorld, read_tsv


@pytest.mark.parametrize(
    ("counts", "expected"),
    [
        ({"curated": 5, "literature": 10, "inferred": 0}, "curated"),
        ({"curated": 4, "literature": 10, "inferred": 2}, "text_mined"),
        ({}, "association_study"),
    ],
)
def test_evidence_type_from_counts_or_source(counts: dict[str, int], expected: str) -> None:
    meta = {"source_tag": "GWAS_CATALOG", "metadata_json": json.dumps({"genes_by_evidence": counts})}
    assert evidence_type(meta) == expected


def test_evidence_type_of_an_unknown_source_is_empty() -> None:
    assert evidence_type({"source_tag": "LOCAL", "metadata_json": "not json"}) == ""


def test_every_enrichr_library_of_a_preset_has_an_evidence_type() -> None:
    tags = {
        library.source_tag
        for preset in list_presets()
        for spec in load_preset_config(preset.name).sources
        if isinstance(spec, EnrichrRemoteSource)
        for library in spec.libraries
    }
    assert tags - {"DISGENET"} <= set(EVIDENCE_TYPES)


def test_signed_pairs(mini_world: MiniWorld) -> None:
    gmt = mini_world.gmt(
        "in.gmt", {"KRAS_UP": ["G1", "G2"], "KRAS_DN": ["G3", "G4"], "ALONE_UP": ["G5", "G6"], "X": ["G7", "G8"]}
    )
    labels = read_tsv(build(mini_world.config(gmt)).outdir / "metadata" / "term_labels.tsv").set_index("term_id")
    assert labels["direction"].to_dict() == {
        "LOCAL__ALONE_UP": "up",
        "LOCAL__KRAS_DN": "down",
        "LOCAL__KRAS_UP": "up",
        "LOCAL__X": "",
    }
    assert labels["pair_id"].to_dict() == {
        "LOCAL__ALONE_UP": "",
        "LOCAL__KRAS_DN": "LOCAL__KRAS",
        "LOCAL__KRAS_UP": "LOCAL__KRAS",
        "LOCAL__X": "",
    }


def test_same_names_from_two_sources_are_compared(mini_world: MiniWorld) -> None:
    config = mini_world.config(mini_world.gmt("a.gmt", {"Asthma": ["G1", "G2", "G3"], "Other": ["G7", "G8"]}))
    second = mini_world.gmt("b.gmt", {"asthma": ["G3", "G4"]})
    config["sources"].append({"type": "symbol_gmt", "path": str(second), "source_tag": "OTHER", "family": "x"})
    labels = read_tsv(build(config).outdir / "metadata" / "term_labels.tsv").set_index("term_id")
    assert tuple(labels.loc["OTHER__asthma", ["name_group", "name_group_n_sources", "name_group_min_jaccard"]]) == (
        "asthma",
        "2",
        "0.25",
    )
    assert labels.loc["LOCAL__Other", "name_group_n_sources"] == ""


def test_hub_genes_are_the_most_frequent_percent_without_ties() -> None:
    def record(i: int, genes: set[str]) -> TermRecord:
        return TermRecord(f"T{i}", "", {"source_tag": "S"}, genes)

    others = {f"g{i}" for i in range(150)}
    terms = {f"T{i}": record(i, {"hub", f"g{i}"} | (others if i == 0 else set())) for i in range(3)}
    assert hub_genes(terms) == {"S": frozenset({"hub"})}
    assert hub_fraction({"hub", "g1"}, frozenset({"hub"})) == 0.5
    assert hub_genes({"T": record(0, {"a", "b"})}) == {"S": frozenset()}
