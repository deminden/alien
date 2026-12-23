"""Targets that are not an annotation: every current HGNC symbol, or every NCBI Gene ID behind one.

Such a target is an ordinary :class:`~alien.model.Target` whose gene IDs are symbols or NCBI Gene IDs, so mapping,
filtering and reports treat it like a GTF target. Its annotation table keeps the column name ``ensembl_gene_id`` for the
target's own ID inside the program; the written helper table calls it ``target_gene_id``.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import replace
from typing import Final

import pandas as pd

from ..cache import ResourceCache
from ..config.schema import AlienConfig, TargetSpec
from ..model import GeneIdList, Target
from ..schema import ANNOTATION_COLUMNS, GENE_ID_LIST_COLUMNS, NCBI_ID_DISAGREEMENT_COLUMNS
from .annotation import prepare_target
from .hgnc import HgncMaps, hgnc_path
from .ncbi import NcbiMaps, NcbiRecord

ENSEMBL_GTF: Final = "ensembl_gtf"
NCBI_GENE: Final = "ncbi_gene"
PROTEIN_CODING_GROUP: Final = "protein-coding gene"


def ncbi_ids_by_symbol(hgnc: HgncMaps, ncbi: NcbiMaps) -> tuple[dict[str, str], list[tuple[str, str, str, str]]]:
    """Symbol -> NCBI Gene ID, and the rows where HGNC and NCBI Gene disagree: (symbol, HGNC's ID, NCBI's ID, used).

    HGNC's ID is used while it is live in NCBI Gene; otherwise the live ID that NCBI Gene gives the same symbol. Genes
    that only NCBI Gene names (mostly ``LOC`` symbols) are added under their NCBI symbol.
    """
    by_symbol: dict[str, list[str]] = {}
    for gene_id, record in ncbi.gene_ids.items():
        by_symbol.setdefault(record.current_symbol, []).append(gene_id)
    ids: dict[str, str] = {}
    rows = []
    for gene_id, symbol in sorted(hgnc.ncbi_gene_ids.items()):
        theirs = sorted(by_symbol.get(symbol, []))
        used = gene_id if gene_id in ncbi.gene_ids or len(theirs) != 1 else theirs[0]
        ids[symbol] = used
        if theirs and gene_id not in theirs:
            rows.append((symbol, gene_id, ";".join(theirs), used))
    taken = set(ids.values())
    for symbol, theirs in by_symbol.items():
        if symbol not in ids and len(theirs) == 1 and theirs[0] not in taken:
            ids[symbol] = theirs[0]
    return ids, sorted(rows)


def _annotation(ids: dict[str, str], hgnc: HgncMaps, label: str) -> pd.DataFrame:
    symbols = sorted(ids)
    frame = pd.DataFrame({"ensembl_gene_id": [ids[s] for s in symbols], "gene_symbol": symbols})
    frame["gene_biotype"] = ["protein_coding" if s in hgnc.protein_coding else "" for s in symbols]
    frame["target_id_metadata_source"], frame["is_in_output_genes"] = label, True
    return frame.reindex(columns=list(ANNOTATION_COLUMNS), fill_value="")


def gene_id_target(spec: TargetSpec, config: AlienConfig, hgnc: HgncMaps, ncbi: NcbiMaps) -> Target:
    """The target of a spec with type ``hgnc_symbol`` or ``ncbi_gene``."""
    rows: list[tuple[str, str, str, str]] = []
    if spec.type == NCBI_GENE:
        ids, rows = ncbi_ids_by_symbol(hgnc, ncbi)
    else:
        ids = {symbol: symbol for symbol in hgnc.current}
    label = "HGNC"
    annotation = _annotation(ids, hgnc, label)
    empty = GeneIdList(None, pd.DataFrame(columns=list(GENE_ID_LIST_COLUMNS)), "none")
    genes = frozenset(ids.values())
    disagreements = pd.DataFrame(rows, columns=list(NCBI_ID_DISAGREEMENT_COLUMNS[1:]))
    disagreements.insert(0, NCBI_ID_DISAGREEMENT_COLUMNS[0], spec.name)
    return Target(
        name=spec.name,
        annotation=annotation,
        annotation_label=label,
        annotation_path=hgnc_path(config.project.source_dir, config.hgnc),
        output_genes=empty,
        gene_filter=empty,
        primary_annotation_ids=genes,
        helper_ids=genes,
        kind=spec.type,
        id_disagreements=disagreements,
    )


def prepare_all_targets(config: AlienConfig, cache: ResourceCache, hgnc: HgncMaps, ncbi: NcbiMaps) -> list[Target]:
    """Every configured target, in order."""
    return [
        prepare_target(spec, cache) if spec.type == ENSEMBL_GTF else gene_id_target(spec, config, hgnc, ncbi)
        for spec in config.targets
    ]


def own_ids(target: Target, hgnc: HgncMaps, ncbi: NcbiMaps) -> tuple[HgncMaps, NcbiMaps]:
    """The HGNC and NCBI lookups with this target's gene IDs where they normally hold Ensembl IDs."""
    ids = dict(zip(target.annotation["gene_symbol"], target.annotation["ensembl_gene_id"], strict=True))

    def own(record: NcbiRecord) -> NcbiRecord:
        return replace(record, ensembl_gene_ids=record.current_gene_ids if target.kind == NCBI_GENE else ())

    stages = {stage: {s: own(record) for s, record in records.items()} for stage, records in ncbi.stages.items()}
    gene_ids = {gene_id: own(record) for gene_id, record in ncbi.gene_ids.items()}
    return replace(hgnc, current_to_ensembl=ids), replace(ncbi, stages=stages, gene_ids=gene_ids)


def disagreement_rows(targets: Sequence[Target]) -> pd.DataFrame:
    frames = [target.id_disagreements for target in targets if not target.id_disagreements.empty]
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=list(NCBI_ID_DISAGREEMENT_COLUMNS))
