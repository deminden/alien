"""B1e: gene frequency per source, protein-coding share per term, and an optional biotype restriction."""

from __future__ import annotations

from alien import build

from conftest import MiniWorld, read_gmt, read_tsv


def _world_with_lncrna(world: MiniWorld) -> None:
    gtf = world.gtf.read_text(encoding="utf-8")
    world.gtf.write_text(
        gtf.replace('gene_name "G6"; gene_type "protein_coding"', 'gene_name "G6"; gene_type "lncRNA"')
    )


def test_gene_frequency_and_protein_coding_fraction(mini_world: MiniWorld) -> None:
    _world_with_lncrna(mini_world)
    gmt = mini_world.gmt("lib.gmt", {"A": ["G1", "G2", "G6"], "B": ["G1", "G3", "G4"]})
    result = build(config=mini_world.config(gmt))
    frequency = read_tsv(result.outdir / "qc" / "gene_frequency.tsv.gz")
    g1 = frequency[(frequency["target_namespace"] == "mini") & (frequency["gene_symbol"] == "G1")].iloc[0]
    assert (g1["n_terms"], g1["share_of_source_terms"]) == ("2", "1.0")
    manifest = read_tsv(result.outdir / "metadata" / "term_manifest.tsv.gz")
    a = manifest[(manifest["target_namespace"] == "mini") & (manifest["term_id"] == "LOCAL__A")].iloc[0]
    assert a["protein_coding_fraction"] == "0.6667"


def test_gene_biotypes_restricts_target_terms(mini_world: MiniWorld) -> None:
    _world_with_lncrna(mini_world)
    gmt = mini_world.gmt("lib.gmt", {"A": ["G1", "G2", "G6"]})
    result = build(config=mini_world.config(gmt, filtering={"gene_biotypes": ["protein_coding"]}))
    assert mini_world.ensembl("G6") not in read_gmt(result.outdir / "gmt" / "mini.gmt")["LOCAL__A"]
    assert "G6" in read_gmt(result.outdir / "gmt" / "symbols.gmt")["LOCAL__A"]


def test_common_genes_are_isolated_into_one_term(mini_world: MiniWorld) -> None:
    lines = {f"LINE{i}": ["G1", "G2", f"G{3 + i}", "G8"] for i in range(4)}
    lines["LINE0"] = ["G1", "G2", "G3", "G7"]
    gmt = mini_world.gmt("dep.gmt", lines)
    filtering = {"isolate_common_genes": {"LOCAL": 0.75}, "min_size_default": 1, "max_size_default": 2}
    cfg = mini_world.config(gmt, filtering=filtering)
    result = build(config=cfg)
    gmt_terms = read_gmt(result.outdir / "gmt" / "mini.gmt")
    common = {mini_world.ensembl(g) for g in ("G1", "G2", "G8")}
    assert set(gmt_terms["LOCAL__COMMON_GENES"]) == common  # 3 genes: exempt from the upper limit of 2
    assert not common & set(gmt_terms["LOCAL__LINE1"])
    manifest = read_tsv(result.outdir / "metadata" / "term_manifest.tsv.gz")
    assert "LOCAL__COMMON_GENES" in set(manifest.loc[manifest["kept"] == "True", "term_id"])
