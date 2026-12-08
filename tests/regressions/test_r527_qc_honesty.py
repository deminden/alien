"""C2, C3, C4, C10: QC tables and warnings say what happened.

- C2: ``mapping_rate_unique`` counted several source IDs of one gene as loss (Reactome read 90%), and the symbols
  rows reported every considered member as mapped.
- C3: a gene missing from an unrestricted target was reported as ``not_in_output_genes``.
- C4: some warnings went only to the log (a term name repeated in one GMT).
"""

from __future__ import annotations

from alien import build

from conftest import MiniWorld, read_tsv


def _summary(result: object, namespace: str) -> dict[str, str]:
    table = read_tsv(result.outdir / "qc" / "mapping_summary.tsv")  # type: ignore[attr-defined]
    return table[table["target_namespace"] == namespace].iloc[0].to_dict()


def test_unique_mapping_rate_counts_each_gene_once(mini_world: MiniWorld) -> None:
    table = mini_world.root / "msig.tsv"
    g1, g2, g3 = (mini_world.ensembl(s) for s in ("G1", "G2", "G3"))
    rows = f"T\tG1\t{g1}\nT\tG1\tENSG00000999001\nT\tG2\t{g2}\nT\tG3\t{g3}\n"
    table.write_text("gs_name\tgene_symbol\tensembl_gene\n" + rows, encoding="utf-8")
    cfg = mini_world.config(mini_world.gmt("unused.gmt", {}))
    cfg["sources"] = [{"type": "msigdb_tsv", "path": str(table), "source_tag": "MS"}]
    summary = _summary(build(config=cfg), "mini")
    assert summary["n_unique_pairs_considered"] == "3"
    assert summary["mapping_rate_unique"] == "1.0"


def test_symbols_rows_do_not_count_unresolved_members_as_mapped(mini_world: MiniWorld) -> None:
    gmt = mini_world.gmt("lib.gmt", {"T": ["G1", "G2", "NOT_A_GENE"]})
    summary = _summary(build(config=mini_world.config(gmt)), "symbols")
    assert summary["n_gene_members_mapped_raw"] == "2"


def test_gene_absent_from_an_unrestricted_target_is_not_in_target(mini_world: MiniWorld) -> None:
    hgnc = mini_world.source_dir / "hgnc" / "hgnc_complete_set.txt"
    hgnc.write_text(hgnc.read_text(encoding="utf-8") + "NEWGENE\t\t\tENSG00000000999\n", encoding="utf-8")
    gmt = mini_world.gmt("lib.gmt", {"T": ["G1", "G2", "NEWGENE"]})
    result = build(config=mini_world.config(gmt))
    unmapped = read_tsv(result.outdir / "metadata" / "unmapped_genes.tsv.gz")
    assert set(unmapped.loc[unmapped["input_gene"] == "NEWGENE", "reason"]) == {"not_in_target"}


def test_repeated_term_name_reaches_warnings_file(mini_world: MiniWorld) -> None:
    path = mini_world.root / "dup.gmt"
    path.write_text("T\td\tG1\tG2\nT\td\tG3\tG4\n", encoding="utf-8")
    result = build(config=mini_world.config(path))
    warnings = (result.outdir / "qc" / "warnings.txt").read_text(encoding="utf-8")
    assert "dup.gmt lists 1 term name(s) more than once" in warnings
    assert any("more than once" in w for w in result.warnings)
