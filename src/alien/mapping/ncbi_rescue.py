"""NCBI Gene rescue: LOC<GeneID> tokens, then gene history and gene_info synonyms, mapped to a target ID."""

from __future__ import annotations

import re
from dataclasses import dataclass, replace
from enum import StrEnum
from typing import TYPE_CHECKING, Final

from ..model import AnnotationCandidate
from ..resources.hgnc import HgncMaps
from ..resources.ncbi import ID_STAGE as NCBI_ID_STAGE
from ..resources.ncbi import RESCUE_STATUSES as NCBI_RESCUE_STATUSES
from ..resources.ncbi import STAGES as NCBI_STAGES
from ..resources.ncbi import NcbiMaps, NcbiRecord
from .candidates import _in_target, choose_candidate, hgnc_tiebreak, symbol_candidates

if TYPE_CHECKING:
    from .resolver import MappingContext

_LOC_GENE_ID: Final = re.compile(r"^LOC([0-9]+)$")


class NcbiStatus(StrEnum):
    """Every outcome of the NCBI Gene rescue: per stage, rescued, ambiguous or not in the target; for ``LOC<GeneID>``
    also a GeneID that NCBI withdrew or does not know; and not checked."""

    NOT_CHECKED = "ncbi_not_checked"
    HISTORY = "ncbi_gene_history"
    AMBIGUOUS_HISTORY = "ambiguous_ncbi_gene_history"
    HISTORY_NOT_IN_TARGET = "ncbi_gene_history_not_in_output_genes"
    SYNONYM = "ncbi_gene_info_synonym"
    AMBIGUOUS_SYNONYM = "ambiguous_ncbi_gene_info_synonym"
    SYNONYM_NOT_IN_TARGET = "ncbi_gene_info_synonym_not_in_output_genes"
    GENE_ID = "ncbi_gene_id"
    AMBIGUOUS_GENE_ID = "ambiguous_ncbi_gene_id"
    GENE_ID_NOT_IN_TARGET = "ncbi_gene_id_not_in_output_genes"
    GENE_ID_WITHDRAWN = "ncbi_gene_id_withdrawn"
    GENE_ID_UNKNOWN = "ncbi_gene_id_unknown"


def _status(stage: str, outcome: str = "") -> NcbiStatus:
    """The status of ``stage`` with ``outcome`` ("" rescued, "ambiguous", "not_in_output_genes", or a GeneID state);
    a combination that is not a member of NcbiStatus raises ValueError."""
    if outcome == "ambiguous":
        return NcbiStatus(f"ambiguous_{stage}")
    return NcbiStatus(f"{stage}_{outcome}" if outcome else stage)


@dataclass(frozen=True, slots=True)
class NcbiRescue:
    status: NcbiStatus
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
        return self.status != NcbiStatus.NOT_CHECKED


NOT_CHECKED: Final = NcbiRescue(NcbiStatus.NOT_CHECKED)


def ncbi_candidate(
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


def gene_id_symbol(gene_id: str, hgnc: HgncMaps, ncbi: NcbiMaps) -> tuple[str, str]:
    """(symbol, "") of the gene an NCBI Gene ID stands for now, or ("", reason).

    HGNC names the gene (NCBI calls MT-ND1 ``ND1``), following one replacement of the ID in NCBI Gene; NCBI's own
    symbol is used for genes HGNC does not list.
    """
    record, state = ncbi.by_gene_id(gene_id)
    for current_id in (gene_id, *(record.current_gene_ids if record is not None else ())):
        if symbol := hgnc.ncbi_gene_ids.get(current_id):
            return symbol, ""
    return (record.current_symbol, "") if record is not None else ("", f"ncbi_gene_id_{state}")


def ncbi_gene_id_rescue(symbol_raw: str, ctx: MappingContext) -> NcbiRescue:
    """``LOC<GeneID>``: the gene that NCBI GeneID is now (following one replacement), mapped to a target ID."""
    match = _LOC_GENE_ID.match(symbol_raw.strip())
    if match is None or not ctx.ncbi:
        return NOT_CHECKED
    record, state = ctx.ncbi.by_gene_id(match.group(1))
    if record is None:
        return NcbiRescue(_status(NCBI_ID_STAGE, state), NCBI_ID_STAGE)
    chosen, candidates = ncbi_candidate(record, ctx)
    base = NcbiRescue(
        _status(NCBI_ID_STAGE),
        NCBI_ID_STAGE,
        record.current_symbol,
        record.current_gene_ids,
        record.ensembl_gene_ids,
        (record.current_symbol,),
        tuple(sorted({c.ensembl_gene_id for c in candidates})),
    )
    if chosen is not None:
        return replace(base, ensembl_gene_id=chosen.ensembl_gene_id)
    return replace(base, status=_status(NCBI_ID_STAGE, "ambiguous" if candidates else "not_in_output_genes"))


def ncbi_rescue(symbol_raw: str, allowed: bool, ctx: MappingContext) -> NcbiRescue:
    """NCBI Gene history, then gene_info synonyms; only after HGNC failed and only for allowed sources."""
    symbol = symbol_raw.strip()
    if not symbol or not ctx.ncbi or not allowed:
        return NOT_CHECKED
    for stage in NCBI_STAGES:
        if stage == "ncbi_gene_info_synonym" and len(symbol) < ctx.options.min_alias_length:
            continue
        if symbol in ctx.ncbi.ambiguous.get(stage, {}):
            return NcbiRescue(
                _status(stage, "ambiguous"), stage, possible_symbols=tuple(ctx.ncbi.ambiguous[stage][symbol])
            )
        record = ctx.ncbi.stages.get(stage, {}).get(symbol)
        if record is None:
            continue
        chosen, candidates = ncbi_candidate(record, ctx)
        base = NcbiRescue(
            _status(stage),
            stage,
            record.current_symbol,
            record.current_gene_ids,
            record.ensembl_gene_ids,
            (record.current_symbol,),
            tuple(sorted({c.ensembl_gene_id for c in candidates})),
        )
        if chosen is not None:
            return replace(base, ensembl_gene_id=chosen.ensembl_gene_id)
        return replace(base, status=_status(stage, "ambiguous" if candidates else "not_in_output_genes"))
    return NOT_CHECKED
