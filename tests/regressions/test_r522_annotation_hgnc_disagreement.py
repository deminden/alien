"""A1: when HGNC's official Ensembl ID for a symbol is a target ID, it wins over a GTF gene of the same name.

The annotation and the HGNC snapshot can disagree about which gene a symbol names (a symbol moved between
genes). Before the fix the GTF gene was returned, labelled ``hgnc_current_symbol``.
"""

from __future__ import annotations

from alien.mapping.resolver import MappingContext, resolve
from alien.model import AnnotationCandidate, MappingStatus
from alien.resources.hgnc import HgncMaps
from alien.resources.ncbi import NcbiMaps

HGNC_ID = "ENSG00000000001"
GTF_ID = "ENSG00000000002"


def _context(target_ids: frozenset[str], hgnc_ids: dict[str, str] | None = None) -> MappingContext:
    ids = {"S": HGNC_ID} if hgnc_ids is None else hgnc_ids
    hgnc = HgncMaps(current=frozenset({"S", "OTHER"}), current_to_ensembl=ids)
    return MappingContext(
        target_ids=target_ids,
        known_ids=target_ids,
        symbol_index={"S": [AnnotationCandidate(GTF_ID, "protein_coding")]},
        hgnc=hgnc,
        ncbi=NcbiMaps(),
        archive_lookup=None,
        repairs={},
        use_alias=True,
        is_non_gene=lambda _: False,
    )


def test_hgnc_official_id_wins_over_annotation_gene_name() -> None:
    outcome = resolve(("S", "", False), _context(frozenset({HGNC_ID, GTF_ID})))
    assert outcome.ensembl_id == HGNC_ID
    assert outcome.status == MappingStatus.HGNC_ENSEMBL_PREFERRED


def test_annotation_gene_name_is_the_fallback_when_hgnc_id_is_not_in_target() -> None:
    outcome = resolve(("S", "", False), _context(frozenset({GTF_ID})))
    assert outcome.ensembl_id == GTF_ID
    assert outcome.status == MappingStatus.HGNC_CURRENT_SYMBOL


def test_annotation_gene_name_is_used_when_hgnc_has_no_id() -> None:
    outcome = resolve(("S", "", False), _context(frozenset({HGNC_ID, GTF_ID}), hgnc_ids={}))
    assert outcome.ensembl_id == GTF_ID
    assert outcome.status == MappingStatus.HGNC_CURRENT_SYMBOL
