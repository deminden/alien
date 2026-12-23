"""Ontology names, external IDs, trait categories and relations, on small local ontology files."""

from __future__ import annotations

import hashlib
from dataclasses import replace
from pathlib import Path

import pandas as pd
import pytest

from alien import build, load_config, load_preset_config
from alien.dryrun import dry_run_plan
from alien.errors import SourceError
from alien.reports.relations import kept_ancestors
from alien.resources import term_annotation
from alien.resources.ontologies import Release, ResourceFile, read_gwas_traits, read_obo, read_reactome, text_key
from alien.resources.term_annotation import expected_releases

from conftest import MiniWorld, read_tsv

OBO = """format-version: 1.2

[Term]
id: GO:0000001
name: process one

[Term]
id: GO:0000002
name: middle step
is_a: GO:0000001 ! process one

[Term]
id: GO:0000003
name: 'de novo' NAD+ step
synonym: "a \\"quoted\\" step" EXACT []
synonym: "loosely related" RELATED []
is_a: GO:0000002 {source="x"} ! middle step
relationship: part_of GO:0000001 ! process one
relationship: regulates GO:0000009 ! ignored

[Term]
id: GO:0000004
name: old step
is_obsolete: true

[Term]
id: XX:1
name: foreign

[Typedef]
id: part_of
name: part of
"""
MONDO_OBO = """[Term]
id: MONDO:1
name: Alzheimer disease
synonym: "Alzheimer's disease" EXACT []

[Term]
id: MONDO:2
name: twin
[Term]
id: MONDO:3
name: Twin
"""
HP_OBO = "[Term]\nid: HP:1\nname: Abnormal gait\n"
TRAITS = (
    "Disease trait\tEFO term\tEFO URI\tParent term\tParent URI\n"
    "Hip index\thip\thttp://x/efo/EFO_7\tBody measurement\tu\n"
    "Gout or urate\tgout\thttp://x/efo/EFO_8\tMetabolic disorder\tu\n"
    "Gout or urate\turate\thttp://x/efo/EFO_9\tOther measurement\tu\n"
)


def _release(world: MiniWorld, name: str, kind: str, texts: list[str], prefix: str) -> Release:
    """A release whose files already are in the cache, so nothing is downloaded."""
    directory = world.source_dir / "ontologies"
    directory.mkdir(exist_ok=True)
    files = []
    for i, text in enumerate(texts):
        path = directory / f"{name}.{i}"
        path.write_bytes(text.encode("utf-8"))  # the same bytes on Windows, for the checksum
        files.append(ResourceFile(path.name, f"https://x/{path.name}", hashlib.sha256(text.encode()).hexdigest()))
    return Release(name, "1", kind, tuple(files), prefix)


@pytest.fixture
def ontologies(mini_world: MiniWorld, monkeypatch: pytest.MonkeyPatch) -> None:
    go = _release(mini_world, "GO", "obo", [OBO], "GO:")
    monkeypatch.setattr(term_annotation, "MSIGDB_ONTOLOGIES", {"T": {"GO": go}})
    monkeypatch.setattr(term_annotation, "MONDO", _release(mini_world, "MONDO", "obo", [MONDO_OBO], "MONDO:"))
    monkeypatch.setattr(term_annotation, "HPO", _release(mini_world, "HPO", "obo", [HP_OBO], "HP:"))
    monkeypatch.setattr(term_annotation, "GWAS_TRAITS", _release(mini_world, "GWAS", "gwas_traits", [TRAITS], ""))


def _canonical(world: MiniWorld, rows: list[dict[str, str]]) -> dict:
    """A config over a canonical table: each row is one term, given two genes."""
    frame = pd.DataFrame([{**row, "gene_symbol": gene} for row in rows for gene in row["genes"].split()]).fillna("")
    path = world.root / "terms.tsv"
    frame.drop(columns="genes").to_csv(path, sep="\t", index=False)
    config = world.config(path)
    config["sources"] = [{"type": "canonical_tsv", "path": str(path)}]
    config["redundancy"] = {"exact_duplicate_removal": False, "jaccard_cutoff": 1.0}
    return config


def _go(term: str, external: str, genes: str) -> dict[str, str]:
    base = {"source": "MSigDB", "source_tag": "GOBP", "family": "biology_process_pathway", "db_version": "T.Hs"}
    return {
        **base,
        "term_id": term,
        "original_name": term,
        "display_name": term,
        "external_id": external,
        "genes": genes,
    }


def _disease(name: str, collection: str = "ClinVar", genes: str = "G1 G2") -> dict[str, str]:
    tag = collection.split("_", maxsplit=1)[0].upper()
    base = {"source": "Enrichr", "source_tag": tag, "family": "disease_phenotype", "collection": collection}
    return {**base, "term_id": f"{tag}_{name}", "original_name": name, "display_name": name, "genes": genes}


def test_names_and_relations_from_the_identifier(mini_world: MiniWorld, ontologies: None) -> None:
    rows = [_go("ONE", "GO:0000001", "G1 G2 G3"), _go("TWO", "GO:0000002", "G4"), _go("THREE", "GO:0000003", "G1 G2")]
    rows += [_go("GONE", "GO:0000004", "G5 G6")]
    out = build(_canonical(mini_world, rows)).outdir
    labels = read_tsv(out / "metadata" / "term_labels.tsv").set_index("term_id")["display_name"]
    assert labels.to_dict() == {"GONE": "GONE", "ONE": "process one", "THREE": "'de novo' NAD+ step"}
    relations = read_tsv(out / "metadata" / "term_relations.tsv.gz")
    own = relations[relations["target_namespace"] == "mini"]
    # TWO has one gene and is not kept; part_of links THREE to ONE directly.
    assert own.drop(columns="target_namespace").to_numpy().tolist() == [["THREE", "ONE", "GO 1", "1"]]


def test_nearest_kept_ancestor_skips_terms_that_were_removed() -> None:
    parents = {"c": ("b",), "b": ("a",), "a": ("root",)}
    assert kept_ancestors("c", parents, {"a": "A", "c": "C", "root": "R"}) == {"a": 2}


def test_disease_names_match_exactly_or_not_at_all(mini_world: MiniWorld, ontologies: None) -> None:
    names = ["ALZHEIMERS DISEASE", "TWIN", "Abnormal Gait", "ALZHEIMER"]
    out = build(_canonical(mini_world, [_disease(name) for name in names])).outdir
    labels = read_tsv(out / "metadata" / "term_labels.tsv").set_index("term_id")
    assert labels["external_id"].to_dict() == {
        "CLINVAR_ALZHEIMER": "",
        "CLINVAR_ALZHEIMERS_DISEASE": "MONDO:1",
        "CLINVAR_Abnormal_Gait": "HP:1",
        "CLINVAR_TWIN": "",
    }
    assert labels.loc["CLINVAR_ALZHEIMERS_DISEASE", "display_name"] == "Alzheimer's disease"
    assert labels.loc["CLINVAR_Abnormal_Gait", "display_name"] == "Abnormal Gait"  # mixed case is kept as written
    unmatched = read_tsv(out / "metadata" / "unmatched_term_names.tsv").set_index("original_name")
    assert unmatched["reason"].to_dict() == {"ALZHEIMER": "no_exact_match", "TWIN": "ambiguous"}
    assert unmatched.loc["TWIN", "candidates"] == "MONDO:2;MONDO:3"


def test_gwas_traits_get_categories_a_rule_can_use(mini_world: MiniWorld, ontologies: None) -> None:
    rows = [_disease(name, "GWAS_Catalog_2025") for name in ("Hip Index", "Gout Or Urate", "Unknown")]
    config = _canonical(mini_world, rows)
    out = build(config).outdir
    labels = read_tsv(out / "metadata" / "term_labels.tsv").set_index("term_id")
    assert labels["trait_category"].to_dict() == {
        "GWAS_Gout_Or_Urate": "disease;measurement",
        "GWAS_Hip_Index": "measurement",
        "GWAS_Unknown": "",
    }
    assert labels.loc["GWAS_Hip_Index", "external_id"] == "EFO:7"
    unmatched = read_tsv(out / "metadata" / "unmatched_term_names.tsv").set_index("original_name")["reason"]
    assert unmatched["Gout Or Urate"] == "several_traits"

    config["filtering"]["exclude_terms"] = {"no_measurements": {"trait_categories": ["measurement"]}}
    removed = read_tsv(build(config).outdir / "metadata" / "removed_terms_size_filter.tsv.gz")
    assert set(removed["term_id"]) == {"GWAS_Hip_Index"}


def test_annotation_can_be_turned_off_and_unknown_releases_are_skipped(mini_world: MiniWorld, ontologies: None) -> None:
    rows = [_go("ONE", "GO:0000001", "G1 G2"), {**_go("NEW", "GO:0000002", "G3 G4"), "db_version": "2099.1.Hs"}]
    config = _canonical(mini_world, rows)
    names = read_tsv(build(config).outdir / "metadata" / "term_labels.tsv").set_index("term_id")["display_name"]
    assert names.to_dict() == {"NEW": "NEW", "ONE": "process one"}
    config["term_annotation"] = {"enabled": False}
    names = read_tsv(build(config).outdir / "metadata" / "term_labels.tsv")["display_name"]
    assert set(names) == {"ONE", "NEW"}


def test_parsers(tmp_path: Path) -> None:
    path = tmp_path / "x.obo"
    path.write_text(OBO)
    table = read_obo([path], "GO:").set_index("id")
    assert list(table.index) == ["GO:0000001", "GO:0000002", "GO:0000003"]
    assert table.loc["GO:0000003", ["parents", "synonyms"]].tolist() == ["GO:0000001\tGO:0000002", 'a "quoted" step']
    names, edges = tmp_path / "names", tmp_path / "edges"
    names.write_text("R-HSA-1\tTop \tHomo sapiens\nR-HSA-2\tSub\tHomo sapiens\nR-BTA-3\tCow\tBos taurus\n")
    edges.write_text("R-HSA-1\tR-HSA-2\n")
    pathways = read_reactome([names, edges], "R-HSA-")
    assert pathways[["id", "name", "parents"]].to_numpy().tolist() == [
        ["R-HSA-1", "Top", ""],
        ["R-HSA-2", "Sub", "R-HSA-1"],
    ]
    traits = tmp_path / "traits"
    traits.write_text(TRAITS)
    assert set(read_gwas_traits([traits], "")["synonyms"]) == {"measurement", "disease;measurement"}
    assert text_key("Behçet\u2019s Disease") == text_key("BEHÇETS disease")


def test_an_ontology_without_entries_is_an_error(
    mini_world: MiniWorld, ontologies: None, monkeypatch: pytest.MonkeyPatch
) -> None:
    release = replace(term_annotation.MONDO, prefix="NOTHING:")
    monkeypatch.setattr(term_annotation, "MONDO", release)
    with pytest.raises(SourceError, match="holds no MONDO entries"):
        build(_canonical(mini_world, [_disease("TWIN")]))


def test_dry_run_names_the_releases() -> None:
    assert [r.key for r in expected_releases(load_preset_config("pathways"))] == ["Reactome", "GO"]
    assert {r.key for r in expected_releases(load_preset_config("disease_phenotype"))} == {
        "HPO",
        "MONDO",
        "GWAS Catalog traits",
    }
    assert any("hp.2026-01-08.obo" in line for line in dry_run_plan(load_preset_config("disease_phenotype")))
    off = load_config({"extends": "pathways", "term_annotation": {"enabled": False}})
    assert expected_releases(off) == []
