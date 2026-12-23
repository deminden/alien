"""B1c: the Enrichr DisGeNET library's first member field is the term type (disease, phenotype, group), not a gene.

0.2.0 read it as a member, dropped it as a non-gene token (9,828 rows), counted it in original_size_symbols and lost
the one field that separates diseases from phenotypes and broad groups.
"""

from __future__ import annotations

from alien import build

from conftest import MiniWorld, read_tsv


def test_leading_field_becomes_the_term_aspect(mini_world: MiniWorld) -> None:
    gmt = mini_world.gmt(
        "disgenet.gmt",
        {"Colitis": ["disease", "G1", "G2", "G3"], "Bone Diseases": ["group", "G4", "G5", "G6"]},
    )
    cfg = mini_world.config(gmt)
    cfg["sources"][0].update(metadata_fields=["aspect"], family="disease_phenotype")
    result = build(config=cfg)
    manifest = read_tsv(result.outdir / "metadata" / "term_manifest.tsv.gz")
    rows = manifest[manifest["target_namespace"] == "mini"].set_index("original_name")
    assert rows.loc["Colitis", "aspect"] == "disease"
    assert rows.loc["Bone Diseases", "aspect"] == "group"
    assert rows.loc["Colitis", "original_size_symbols"] == "3"
    assert read_tsv(result.outdir / "metadata" / "dropped_non_gene_tokens.tsv.gz").empty


def test_disease_phenotype_enrichr_preset_reads_the_disgenet_type_field() -> None:
    from alien.pipeline import resolve_build_config

    config = resolve_build_config("disease_phenotype_enrichr")
    libraries = [lib for source in config.sources if source.type == "enrichr_remote" for lib in source.libraries]
    disgenet = next(lib for lib in libraries if lib.source_tag == "DISGENET")
    assert disgenet.metadata_fields == ["aspect"]


def test_group_terms_can_be_excluded_by_aspect(mini_world: MiniWorld) -> None:
    gmt = mini_world.gmt(
        "disgenet.gmt",
        {"Colitis": ["disease", "G1", "G2", "G3"], "Bone Diseases": ["group", "G4", "G5", "G6"]},
    )
    cfg = mini_world.config(gmt, filtering={"exclude_terms": {"disgenet_group_terms": {"enabled": True}}})
    cfg["sources"][0].update(metadata_fields=["aspect"], family="disease_phenotype", source_tag="DISGENET")
    result = build(config=cfg)
    removed = read_tsv(result.outdir / "metadata" / "removed_terms_size_filter.tsv.gz")
    assert set(removed.loc[removed["original_name"] == "Bone Diseases", "exclusion_rule"]) == {"disgenet_group_terms"}
    assert "Colitis" not in set(removed["original_name"])
