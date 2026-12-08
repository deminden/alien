"""Edge branches of the NCBI Gene rescue and of the gene-level filters."""

from __future__ import annotations

from types import SimpleNamespace

import pandas as pd

from alien.filtering.genes import biotype_map, isolate_common_genes
from alien.mapping.ncbi_rescue import NOT_CHECKED, ncbi_gene_id_rescue, ncbi_rescue
from alien.mapping.resolver import MappingContext
from alien.mapping.symbols import SymbolOptions
from alien.model import AnnotationCandidate, TermRecord
from alien.resources.hgnc import HgncMaps
from alien.resources.ncbi import NcbiMaps, NcbiRecord

A, B = "ENSG00000000001", "ENSG00000000002"


def _ctx(ncbi: NcbiMaps, target: frozenset[str], index: dict | None = None, **options: object) -> MappingContext:
    return MappingContext(
        target_ids=target,
        known_ids=target,
        symbol_index=index or {},
        hgnc=HgncMaps(),
        ncbi=ncbi,
        archive_lookup=None,
        repairs={},
        is_non_gene=lambda _: "",
        options=SymbolOptions(**options),  # type: ignore[arg-type]
    )


def test_short_synonyms_are_skipped_and_ambiguous_ones_reported() -> None:
    record = NcbiRecord("GENE1", ("1",), (A,))
    ncbi = NcbiMaps(
        stages={"ncbi_gene_info_synonym": {"AB": record}},
        ambiguous={"ncbi_gene_history": {"OLD": ["GENE1", "GENE2"]}},
    )
    assert ncbi_rescue("AB", True, _ctx(ncbi, frozenset({A}), min_alias_length=4)) == NOT_CHECKED
    assert ncbi_rescue("AB", True, _ctx(ncbi, frozenset({A}))).ensembl_gene_id == A
    ambiguous = ncbi_rescue("OLD", True, _ctx(ncbi, frozenset({A})))
    assert (ambiguous.status, ambiguous.possible_symbols) == ("ambiguous_ncbi_gene_history", ("GENE1", "GENE2"))


def test_loc_gene_id_with_two_target_genes_is_ambiguous() -> None:
    record = NcbiRecord("GENE1", ("1",), (A, B))
    index = {"GENE1": [AnnotationCandidate(A, "lncRNA"), AnnotationCandidate(B, "lncRNA")]}
    rescue = ncbi_gene_id_rescue("LOC1", _ctx(NcbiMaps(gene_ids={"1": record}), frozenset({A, B}), index))
    assert rescue.status == "ambiguous_ncbi_gene_id"
    assert rescue.possible_ensembl_ids == (A, B)


def _term(term_id: str, genes: set[str], tag: str) -> TermRecord:
    return TermRecord(term_id, "", {"source_tag": tag}, genes)


def test_gene_filters_without_data_change_nothing() -> None:
    assert biotype_map(SimpleNamespace(annotation=pd.DataFrame())) == {}  # type: ignore[arg-type]
    terms = {"T": _term("T", {"G1"}, "OTHER")}
    assert isolate_common_genes(terms, "DEPMAP", 0.25) is terms
    rare = {f"T{i}": _term(f"T{i}", {f"G{i}"}, "DEPMAP") for i in range(4)}
    assert isolate_common_genes(rare, "DEPMAP", 0.5) is rare
