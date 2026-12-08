"""Choosing among annotation candidates for a symbol: source rank, protein-coding and HGNC tie-breaks."""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, Final

from ..model import AnnotationCandidate, ensembl_stable_id

if TYPE_CHECKING:
    from .resolver import MappingContext

CANDIDATE_PRIORITY: Final = {"annotation_gtf": 0, "metadata_fallback": 1, "output_genes": 2, "HGNC": 3}
PROTEIN_CODING: Final = "protein_coding"


def choose_candidate(candidates: Sequence[AnnotationCandidate]) -> AnnotationCandidate | None:
    """One candidate, else prefer output genes, then annotation source priority, then a unique protein-coding gene."""
    if len(candidates) <= 1:
        return candidates[0] if candidates else None
    pool = _best_sourced(candidates)
    unique = pool if len(pool) == 1 else [c for c in pool if c.gene_biotype == PROTEIN_CODING]
    return unique[0] if len(unique) == 1 else None


def _best_sourced(candidates: Sequence[AnnotationCandidate]) -> list[AnnotationCandidate]:
    """Candidates in the output genes (if any), restricted to the best annotation source."""
    pool = [c for c in candidates if c.is_in_output_genes] or list(candidates)
    best = min(_source_rank(c) for c in pool)
    return [c for c in pool if _source_rank(c) == best]


def _source_rank(candidate: AnnotationCandidate) -> int:
    return CANDIDATE_PRIORITY.get(candidate.annotation_source, len(CANDIDATE_PRIORITY))


def hgnc_tiebreak(
    symbol: str, candidates: Sequence[AnnotationCandidate], ctx: MappingContext
) -> AnnotationCandidate | None:
    """The official HGNC Ensembl ID, when it is a target ID among several same-named candidates."""
    official = ensembl_stable_id(ctx.hgnc.current_to_ensembl.get(symbol, ""))
    if not official or official not in ctx.target_ids:
        return None
    return next((c for c in candidates if c.ensembl_gene_id == official), None)


def symbol_candidates(symbol: str, ctx: MappingContext) -> list[AnnotationCandidate]:
    candidates = list(ctx.symbol_index.get(symbol, ()))
    official = ensembl_stable_id(ctx.hgnc.current_to_ensembl.get(symbol, ""))
    if official and official not in {c.ensembl_gene_id for c in candidates}:
        candidates.append(AnnotationCandidate(official, "", True, "HGNC"))
    return candidates


def _in_target(candidates: Sequence[AnnotationCandidate], ctx: MappingContext) -> list[AnnotationCandidate]:
    return [c for c in candidates if c.ensembl_gene_id in ctx.target_ids]
