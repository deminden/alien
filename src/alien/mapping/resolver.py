"""The mapping decision for one (symbol, source Ensembl ID, NCBI-allowed) key in one target namespace.

:func:`resolve` is pure given its context. It runs an ordered chain of small steps; each returns a final
:class:`MappingOutcome` or ``None`` to pass control on. Steps after symbol resolution share a
:class:`_State` so that the NCBI rescue step appears once, whichever earlier step failed.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field, replace
from typing import Any, Final

from ..model import AnnotationCandidate, MappingStatus, ensembl_stable_id, parse_ncbi_gene_token
from ..resources.ensembl_archive import archive_target_matches, unresolved_status
from ..resources.hgnc import HgncMaps
from ..resources.ncbi import NcbiMaps
from .candidates import (
    _in_target,
    choose_candidate,
    hgnc_tiebreak,
    symbol_candidates,
)
from .ncbi_rescue import (
    NOT_CHECKED,
    NcbiRescue,
    gene_id_symbol,
    ncbi_candidate,
    ncbi_gene_id_rescue,
    ncbi_rescue,
)
from .symbols import (
    AMBIGUOUS_STAGES,
    MISSING_VALUE,
    SHORT_ALIAS,
    SYMBOL_STATUSES,
    ResolutionStatus,
    SymbolOptions,
    SymbolResolution,
    resolve_symbol,
)

MappingKey = tuple[str, str, bool]  # (gene symbol, stable source Ensembl ID, NCBI rescue allowed)


@dataclass(frozen=True, slots=True)
class AmbiguousDetail:
    stage: str
    symbols: tuple[str, ...]
    ensembl_ids: tuple[str, ...]
    action: str


@dataclass(frozen=True, slots=True)
class UnmappedDetail:
    attempted_symbol: str
    reason: str
    matches: tuple[str, ...]


@dataclass(frozen=True, slots=True)
class MappingOutcome:
    status: MappingStatus
    ensembl_id: str = ""
    current_symbol: str = ""
    candidates: tuple[str, ...] = ()
    failure: str = ""  # archive-audit label for a failed outcome
    ambiguous: AmbiguousDetail | None = None
    unmapped: UnmappedDetail | None = None
    ncbi: tuple[NcbiRescue, str] | None = None  # (rescue attempt, audit action)
    archive: tuple[dict[str, Any], str] | None = None  # (archive record, rescue_status)


@dataclass(frozen=True)
class MappingContext:
    """Everything one target namespace needs to resolve keys."""

    target_ids: frozenset[str]
    known_ids: frozenset[str]
    symbol_index: Mapping[str, Sequence[AnnotationCandidate]]
    hgnc: HgncMaps
    ncbi: NcbiMaps
    archive_lookup: Callable[[str], dict[str, Any]] | None
    repairs: Mapping[str, str]
    is_non_gene: Callable[[object], str]  # the reason a member is not a gene, "" when it may be one
    options: SymbolOptions = field(default_factory=SymbolOptions)
    restricted: bool = False  # the target has an output_genes list or a gene_filter


@dataclass(slots=True)
class _State:
    key: MappingKey
    resolution: SymbolResolution | None = None
    candidates: list[AnnotationCandidate] = field(default_factory=list)
    pending: str = ""  # failure awaiting an NCBI rescue: unmapped_symbol, not_in_output_genes, ambiguous_gencode
    rescue: NcbiRescue = NOT_CHECKED


# ------------------------------------------------------------------------------------------ candidates


def hgnc_disagreement(symbol: str, candidates: Sequence[AnnotationCandidate], ctx: MappingContext) -> str:
    """HGNC's official Ensembl ID for ``symbol`` when it is a target ID that no annotation gene of that name has.

    The annotation and the HGNC snapshot can disagree about which gene a symbol names (it moved between genes, or
    one of them is older); HGNC is the authority for symbols, so its ID wins when the target contains it.
    """
    if not ctx.options.prefer_hgnc_ensembl:
        return ""
    official = ensembl_stable_id(ctx.hgnc.current_to_ensembl.get(symbol, ""))
    named = [c for c in candidates if c.annotation_source != "HGNC"]
    if not official or official not in ctx.target_ids or not named:
        return ""
    return "" if any(c.ensembl_gene_id == official for c in named) else official


def target_miss_reason(symbol: str, ctx: MappingContext) -> str:
    """Why a resolved symbol has no target gene.

    ``not_in_primary_assembly``: HGNC places the gene only on an alternate reference locus (GSTT1, HLA-DRB3, KIR
    genes), so primary-assembly annotations lack it. ``locus_without_gene_id``: an HGNC symbol for a gene cluster or
    region with no Ensembl gene (IGH, TRA, UGT1A). ``not_in_output_genes``: the annotation has the gene but the
    target's output_genes or gene_filter leaves it out. ``not_in_target``: anything else (for example a gene newer or
    older than the annotation).
    """
    hgnc = ctx.hgnc
    if symbol in hgnc.alt_locus:
        return "not_in_primary_assembly"
    if symbol in hgnc.current and not hgnc.current_to_ensembl.get(symbol) and not ctx.symbol_index.get(symbol):
        return "locus_without_gene_id"
    if ctx.restricted and ctx.symbol_index.get(symbol):
        return "not_in_output_genes"
    return "not_in_target"


def source_hgnc_disagreement(symbol: str, source: str, ctx: MappingContext) -> str:
    """HGNC's official Ensembl ID for an exact current ``symbol`` when it is a target ID other than ``source``."""
    if symbol not in ctx.hgnc.current:
        return ""
    official = ensembl_stable_id(ctx.hgnc.current_to_ensembl.get(symbol, ""))
    return official if official and official != source and official in ctx.target_ids else ""


# ------------------------------------------------------------------------------------------ steps

Step = Callable[[_State, MappingContext], MappingOutcome | None]


def _symbol_resolution(state: _State, ctx: MappingContext) -> MappingOutcome | None:
    resolution = resolve_symbol(state.key[0], ctx.hgnc, ctx.repairs, options=ctx.options)
    state.resolution = resolution
    if resolution.is_ambiguous:
        detail = AmbiguousDetail(AMBIGUOUS_STAGES[resolution.status], resolution.candidates, (), "drop")
        return MappingOutcome(MappingStatus.AMBIGUOUS_DROP, failure="ambiguous_symbol", ambiguous=detail)
    if not resolution.symbol:
        state.pending = "unmapped_symbol"
    return None


def _annotation_candidate(state: _State, ctx: MappingContext) -> MappingOutcome | None:
    resolution = state.resolution
    if state.pending or resolution is None:
        return None
    state.candidates = _in_target(symbol_candidates(resolution.symbol, ctx), ctx)
    if not state.candidates:
        state.pending = "not_in_output_genes"
        return None
    if official := hgnc_disagreement(resolution.symbol, state.candidates, ctx):
        return MappingOutcome(MappingStatus.HGNC_ENSEMBL_PREFERRED, official, resolution.symbol)
    chosen = choose_candidate(state.candidates)
    if chosen is None:
        state.pending = "ambiguous_gencode"
        return None
    status = MappingStatus(SYMBOL_STATUSES[resolution.status])
    return MappingOutcome(status, chosen.ensembl_gene_id, resolution.symbol)


def _hgnc_tiebreak(state: _State, ctx: MappingContext) -> MappingOutcome | None:
    if state.pending != "ambiguous_gencode" or state.resolution is None:
        return None
    chosen = hgnc_tiebreak(state.resolution.symbol, state.candidates, ctx)
    if chosen is None:
        return None
    return MappingOutcome(MappingStatus.HGNC_ENSEMBL_TIEBREAK, chosen.ensembl_gene_id, state.resolution.symbol)


def _ncbi_gene_id(state: _State, ctx: MappingContext) -> MappingOutcome | None:
    """``LOC<GeneID>`` tokens: an ID lookup, so it runs for every source, not only NCBI-allowed ones."""
    if not state.pending:
        return None
    rescue = ncbi_gene_id_rescue(state.key[0], ctx)
    if rescue.checked:
        state.rescue = rescue
    if not rescue.rescued:
        return None
    return MappingOutcome(
        MappingStatus.NCBI_GENE_ID, rescue.ensembl_gene_id, rescue.current_symbol, ncbi=(rescue, "rescued")
    )


def _ncbi_rescue(state: _State, ctx: MappingContext) -> MappingOutcome | None:
    if not state.pending:
        return None
    rescue = ncbi_rescue(state.key[0], state.key[2], ctx)
    if rescue.checked or not state.rescue.checked:
        state.rescue = rescue
    if not state.rescue.rescued:
        return None
    return MappingOutcome(
        MappingStatus(state.rescue.status),
        state.rescue.ensembl_gene_id,
        state.rescue.current_symbol,
        ncbi=(state.rescue, "rescued"),
    )


def _target_miss(symbol: str, ctx: MappingContext) -> MappingOutcome:
    reason = target_miss_reason(symbol, ctx)
    status = MappingStatus.NOT_IN_OUTPUT_GENES if reason == "not_in_output_genes" else MappingStatus.NOT_IN_TARGET
    return MappingOutcome(status, current_symbol=symbol, failure=reason, unmapped=UnmappedDetail(symbol, reason, ()))


def _failure(state: _State, ctx: MappingContext) -> MappingOutcome:
    rescue, resolution = state.rescue, state.resolution
    current = resolution.symbol if resolution else ""
    if state.pending == "ambiguous_gencode":
        detail = AmbiguousDetail(
            "gencode_gene_name", (current,), tuple(c.ensembl_gene_id for c in state.candidates), "drop"
        )
        return MappingOutcome(MappingStatus.AMBIGUOUS_DROP, failure=state.pending, ambiguous=detail)
    if state.pending == "not_in_output_genes":
        missed = _target_miss(current, ctx)
        return replace(missed, ncbi=(rescue, missed.failure)) if rescue.checked else missed
    if rescue.status.startswith("ambiguous"):
        detail = AmbiguousDetail(rescue.status, rescue.possible_symbols, rescue.possible_ensembl_ids, "drop")
        return MappingOutcome(
            MappingStatus.AMBIGUOUS_DROP, failure=state.pending, ambiguous=detail, ncbi=(rescue, "ambiguous_drop")
        )
    matches = resolution.candidates if resolution else ()
    reason = SHORT_ALIAS if resolution is not None and resolution.status == SHORT_ALIAS else "unmapped_symbol"
    return MappingOutcome(
        MappingStatus.UNMAPPED_DROP,
        failure=state.pending,
        unmapped=UnmappedDetail("", reason, matches),
        ncbi=(rescue, "unmapped_drop") if rescue.checked else None,
    )


SYMBOL_STEPS: Final[tuple[Step, ...]] = (
    _symbol_resolution,
    _annotation_candidate,
    _hgnc_tiebreak,
    _ncbi_gene_id,
    _ncbi_rescue,
)


def _direct_ncbi_gene_id(gene_id: str, ctx: MappingContext) -> MappingOutcome:
    """A member that a source lists by NCBI Gene ID: looked up as an ID, never matched as a symbol.

    Once the ID has named the gene, the target ID is chosen as for a member that is that current symbol, so a gene
    listed by ID in one source and by symbol in another ends in one target ID. NCBI's Ensembl cross-reference is used
    only when that finds none.
    """
    symbol, failure = gene_id_symbol(gene_id, ctx.hgnc, ctx.ncbi)
    if not symbol:
        return MappingOutcome(MappingStatus.UNMAPPED_DROP, failure=failure, unmapped=UnmappedDetail("", failure, ()))
    state = _State(("", "", False), SymbolResolution(symbol, ResolutionStatus.EXACT_CURRENT, ()))
    outcome = _annotation_candidate(state, ctx) or _hgnc_tiebreak(state, ctx)
    if outcome is not None:
        return replace(outcome, status=MappingStatus.DIRECT_NCBI_GENE_ID)
    record, _ = ctx.ncbi.by_gene_id(gene_id)
    if state.candidates or record is None:
        return _failure(state, ctx)
    chosen, several = ncbi_candidate(record, ctx)
    if chosen is not None:
        return MappingOutcome(MappingStatus.DIRECT_NCBI_GENE_ID, chosen.ensembl_gene_id, symbol)
    if several:
        ids = tuple(c.ensembl_gene_id for c in several)
        detail = AmbiguousDetail("ncbi_gene_id", (symbol,), ids, "drop")
        return MappingOutcome(MappingStatus.AMBIGUOUS_DROP, failure="ambiguous_ncbi_gene_id", ambiguous=detail)
    return _failure(state, ctx)


def _archive_check(key: MappingKey, ctx: MappingContext) -> tuple[dict[str, Any], list[str]] | None:
    source = key[1]
    if not source or ctx.archive_lookup is None or source in ctx.known_ids:
        return None
    info = ctx.archive_lookup(source)
    return info, archive_target_matches(info, ctx.target_ids)


def resolve(key: MappingKey, ctx: MappingContext) -> MappingOutcome:
    """A member listed by NCBI Gene ID through that ID; any other through its source Ensembl ID or symbol."""
    gene_id = parse_ncbi_gene_token(key[0])
    return _direct_ncbi_gene_id(gene_id, ctx) if gene_id else _resolve_named(key, ctx)


def _resolve_named(key: MappingKey, ctx: MappingContext) -> MappingOutcome:
    """Non-gene token, direct source Ensembl, archive rescue, then the symbol chain and failure classification."""
    symbol, source, allowed = key
    if reason := ctx.is_non_gene(symbol):
        if reason != MISSING_VALUE or not source:
            return MappingOutcome(MappingStatus.NON_GENE_TOKEN_DROP, failure=str(reason))
        key = ("", source, allowed)  # a missing name with a source ID: the ID alone decides
    if source and source in ctx.target_ids:
        official = source_hgnc_disagreement(symbol, source, ctx)
        if official and ctx.options.prefer_hgnc_over_source:
            return MappingOutcome(MappingStatus.HGNC_ENSEMBL_PREFERRED, official, symbol)
        return MappingOutcome(MappingStatus.DIRECT_SOURCE_ENSEMBL, source)
    archive = _archive_check(key, ctx)
    if archive is not None and len(archive[1]) == 1:
        rescued = archive[1][0]
        return MappingOutcome(
            MappingStatus.ARCHIVE_ENSEMBL_RESCUE, rescued, archive=(archive[0], "archive_ensembl_rescue")
        )
    state = _State(key)
    outcome = next((result for step in SYMBOL_STEPS if (result := step(state, ctx)) is not None), None)
    outcome = outcome or _failure(state, ctx)
    if archive is None:
        return outcome
    info, matches = archive
    label = outcome.status.value if outcome.status.is_mapped else unresolved_status(info, matches, outcome.failure)
    return replace(outcome, archive=(info, label))
