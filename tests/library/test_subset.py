"""``alien.load`` and ``alien subset``: restricting a finished build to a measured gene list."""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

import alien
from alien.cli import main
from alien.errors import ConfigError, SourceError
from alien.library import Library, Term, read_gene_list
from alien.outputs import verify_output_dir

from conftest import MiniWorld, read_gmt, read_tsv

TERMS = {
    "Big term": ["G1", "G2", "G3", "G4", "G5"],
    "Mid term": ["G3", "G4", "G6"],
    "Small term": ["G7", "G8"],
}


@pytest.fixture
def built(mini_world: MiniWorld) -> Path:
    config = mini_world.config(mini_world.gmt("in.gmt", TERMS))
    return alien.build(config).outdir


def _ids(world: MiniWorld, *symbols: str) -> list[str]:
    return [world.ensembl(symbol) for symbol in symbols]


def test_restrict_reports_every_term(mini_world: MiniWorld, built: Path) -> None:
    result = alien.load(built).restrict(_ids(mini_world, "G1", "G2", "G3", "G6"), namespace="mini")
    table = result.universe.set_index("term_id")
    assert table["size_full"].to_dict() == {"LOCAL__Big_term": 5, "LOCAL__Mid_term": 3, "LOCAL__Small_term": 2}
    assert table["size_in_universe"].to_dict() == {"LOCAL__Big_term": 3, "LOCAL__Mid_term": 2, "LOCAL__Small_term": 0}
    assert table["tested"].to_dict() == {"LOCAL__Big_term": True, "LOCAL__Mid_term": True, "LOCAL__Small_term": False}
    assert set(result.library.terms()) == {"LOCAL__Big_term", "LOCAL__Mid_term"}


def test_versioned_and_par_ids_are_normalized(mini_world: MiniWorld, built: Path) -> None:
    genes = [f"{mini_world.ensembl('G1')}.7", f"{mini_world.ensembl('G2')}.3_PAR_Y"]
    result = alien.load(built).restrict(genes, namespace="mini")
    assert result.library.terms() == {"LOCAL__Big_term": sorted(_ids(mini_world, "G1", "G2"))}


def test_command_writes_a_verifiable_library(mini_world: MiniWorld, built: Path, capsys: pytest.CaptureFixture) -> None:
    table = mini_world.root / "de.tsv"
    table.write_text("gene_id\tstat\n" + "".join(f"{g}.1\t1\n" for g in _ids(mini_world, "G1", "G2", "G7")))
    out = mini_world.root / "subset"
    assert main(["-q", "subset", str(built), "--genes", str(table), "--outdir", str(out)]) == 0
    assert "mini: 3 of 4 listed genes" in capsys.readouterr().out
    assert verify_output_dir(out) == []
    assert read_gmt(out / "gmt" / "mini.gmt") == {"LOCAL__Big_term": _ids(mini_world, "G1", "G2")}
    assert not (out / "gmt" / "symbols.gmt").exists()  # the list holds Ensembl IDs only
    assert list(read_tsv(out / "metadata" / "term_labels.tsv")["term_id"]) == ["LOCAL__Big_term"]
    assert json.loads((out / "metadata" / "subset.json").read_text())["min_size"] == 2


def test_keep_all_terms_keeps_the_term_list(mini_world: MiniWorld, built: Path) -> None:
    result = alien.load(built).restrict(_ids(mini_world, "G1", "G3", "G7"), namespace="mini", keep_all_terms=True)
    assert set(result.library.terms()) == {"LOCAL__Big_term", "LOCAL__Mid_term", "LOCAL__Small_term"}
    assert int(result.universe["tested"].sum()) == 1


def test_subsetting_to_every_gene_is_the_identity(mini_world: MiniWorld, built: Path) -> None:
    genes = mini_world.root / "all.txt.gz"
    with gzip.open(genes, "wt") as handle:
        handle.write("\n".join(alien.load(built).genes("mini")))
    out = mini_world.root / "same"
    assert main(["-q", "subset", str(built), "--genes", str(genes), "--outdir", str(out)]) == 0
    assert (out / "gmt" / "mini.gmt").read_bytes() == (built / "gmt" / "mini.gmt").read_bytes()


def test_unmatched_genes_and_bad_paths_are_errors(mini_world: MiniWorld, built: Path) -> None:
    library = alien.load(built)
    with pytest.raises(SourceError, match="same ID type"):
        library.restrict(["7157", "672"])
    with pytest.raises(ConfigError, match="several namespaces"):
        library.terms()
    with pytest.raises(ConfigError, match="no namespace 'other'"):
        library.terms("other")
    with pytest.raises(SourceError, match="no gmt"):
        alien.load(mini_world.root / "absent")
    with pytest.raises(SourceError, match="does not exist"):
        read_gene_list(mini_world.root / "absent.txt")
    genes = mini_world.root / "genes.txt"
    genes.write_text("G1\nG2\n")
    assert main(["-q", "subset", str(built), "--genes", str(genes), "--outdir", str(built)]) == 2
    genes.write_text("\n")
    with pytest.raises(SourceError, match="is empty"):
        read_gene_list(genes)


def test_frame_joins_labels(built: Path) -> None:
    frame = alien.load(built).frame("symbols")
    assert len(frame) == 10
    assert set(frame["display_name"]) == set(TERMS)


GENES = [f"ENSG{i:011d}" for i in range(12)]


@settings(max_examples=60, deadline=None)
@given(
    sets=st.lists(st.sets(st.sampled_from(GENES), min_size=1), min_size=1, max_size=6),
    universe=st.sets(st.sampled_from(GENES), min_size=1),
    keep_all=st.booleans(),
)
def test_restriction_never_adds_a_gene_or_a_term(sets: list[set[str]], universe: set[str], keep_all: bool) -> None:
    terms = {f"T{i}": Term("", tuple(sorted(genes))) for i, genes in enumerate(sets)}
    library = Library(Path(), {"x": terms}, min_size=2)
    if not library.genes() & universe:
        return
    result = library.restrict(universe, keep_all_terms=keep_all)
    after = result.library.terms() if result.library.namespaces else {}
    assert set(after) <= set(terms)
    assert all(set(genes) == set(terms[t].genes) & universe for t, genes in after.items())
    assert len(result.universe) == len(terms)
