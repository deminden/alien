"""NCBI Gene rescue: LOC<GeneID> tokens, then gene history and gene_info synonyms, mapped to a target ID."""

from __future__ import annotations

import re
from dataclasses import dataclass, replace
from typing import TYPE_CHECKING, Final

from ..model import AnnotationCandidate
from ..resources.ncbi import ID_STAGE as NCBI_ID_STAGE
from ..resources.ncbi import RESCUE_STATUSES as NCBI_RESCUE_STATUSES
from ..resources.ncbi import STAGES as NCBI_STAGES
from ..resources.ncbi import NcbiRecord
from .candidates import _in_target, choose_candidate, hgnc_tiebreak, symbol_candidates

if TYPE_CHECKING:
    from .resolver import MappingContext

_LOC_GENE_ID: Final = re.compile(r"^LOC([0-9]+)$")


@dataclass(frozen=True, slots=True)
class NcbiRescue:
    status: str
    stage: str = ""
    current_symbol: str = ""
    current_gene_ids: tuple[str, ...] = ()
    ncbi_ensembl_ids: tuple[str, ...] = ()
    possible_symbols: tuple[str, ...] = ()
    possible_ensembl_ids: tuple[str, ...] = ()
    ensembl_gene_id: str = ""

    @property
    def rescued(self) -> bool:
        return self.status in NCBI_RESCUE_STATUSES

    @property
    def checked(self) -> bool:
        return self.status != "ncbi_not_checked"


NOT_CHECKED: Final = NcbiRescue("ncbi_not_checked")


def _ncbi_candidate(
    record: NcbiRecord, ctx: MappingContext
) -> tuple[AnnotationCandidate | None, list[AnnotationCandidate]]:
    pool = [AnnotationCandidate(i, "", True, "NCBI") for i in record.ensembl_gene_ids if i in ctx.target_ids]
    pool += _in_target(symbol_candidates(record.current_symbol, ctx), ctx)
    first: dict[str, AnnotationCandidate] = {}
    for candidate in pool:
        first.setdefault(candidate.ensembl_gene_id, candidate)
    unique = list(first.values())
    chosen = choose_candidate(unique) or hgnc_tiebreak(record.current_symbol, unique, ctx)
    if chosen is None and len(unique) == 1:
        chosen = unique[0]
    return chosen, unique


def ncbi_gene_id_rescue(symbol_raw: str, ctx: MappingContext) -> NcbiRescue:
    """``LOC<GeneID>``: the gene that NCBI GeneID is now (following one replacement), mapped to a target ID."""
    match = _LOC_GENE_ID.match(symbol_raw.strip())
    if match is None or not ctx.ncbi:
        return NOT_CHECKED
    record, state = ctx.ncbi.by_gene_id(match.group(1))
    if record is None:
        return NcbiRescue(f"{NCBI_ID_STAGE}_{state}", NCBI_ID_STAGE)
    chosen, candidates = _ncbi_candidate(record, ctx)
    base = NcbiRescue(
        NCBI_ID_STAGE,
        NCBI_ID_STAGE,
        record.current_symbol,
        record.current_gene_ids,
        record.ensembl_gene_ids,
        (record.current_symbol,),
        tuple(sorted({c.ensembl_gene_id for c in candidates})),
    )
    if chosen is not None:
        return replace(base, ensembl_gene_id=chosen.ensembl_gene_id)
    return replace(base, status=f"ambiguous_{NCBI_ID_STAGE}" if candidates else f"{NCBI_ID_STAGE}_not_in_output_genes")


def ncbi_rescue(symbol_raw: str, allowed: bool, ctx: MappingContext) -> NcbiRescue:
    """NCBI Gene history, then gene_info synonyms; only after HGNC failed and only for allowed sources."""
    symbol = symbol_raw.strip()
    if not symbol or not ctx.ncbi or not allowed:
        return NOT_CHECKED
    for stage in NCBI_STAGES:
        if stage == "ncbi_gene_info_synonym" and len(symbol) < ctx.options.min_alias_length:
            continue
        if symbol in ctx.ncbi.ambiguous.get(stage, {}):
            return NcbiRescue(f"ambiguous_{stage}", stage, possible_symbols=tuple(ctx.ncbi.ambiguous[stage][symbol]))
        record = ctx.ncbi.stages.get(stage, {}).get(symbol)
        if record is None:
            continue
        chosen, candidates = _ncbi_candidate(record, ctx)
        base = NcbiRescue(
            stage,
            stage,
            record.current_symbol,
            record.current_gene_ids,
            record.ensembl_gene_ids,
            (record.current_symbol,),
            tuple(sorted({c.ensembl_gene_id for c in candidates})),
        )
        if chosen is not None:
            return replace(base, ensembl_gene_id=chosen.ensembl_gene_id)
        return replace(base, status=f"ambiguous_{stage}" if candidates else f"{stage}_not_in_output_genes")
    return NOT_CHECKED
