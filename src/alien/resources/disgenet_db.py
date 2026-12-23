"""DisGeNET's SQLite release reduced to one row per gene-disease pair."""

from __future__ import annotations

import sqlite3
from contextlib import closing
from pathlib import Path
from typing import Final

import pandas as pd

from ..errors import SourceError

PAIR_COLUMNS: Final = ("disease_id", "gene_id", "score", "ei", "el", "n_pmids", "sources", "curated")
DISEASE_COLUMNS: Final = ("disease_id", "name", "type", "mesh_classes")
#: DisGeNET's own grouping of its databases; every database belongs to one group.
EVIDENCE_GROUPS: Final[dict[str, tuple[str, ...]]] = {
    "curated": ("CGI", "CLINGEN", "CTD_human", "GENOMICS_ENGLAND", "ORPHANET", "PSYGENET", "UNIPROT"),
    "inferred": ("CLINVAR", "GWASCAT", "GWASDB", "HPO"),
    "animal_model": ("CTD_mouse", "CTD_rat", "MGD", "RGD"),
    "literature": ("BEFREE", "LHGDN"),
}
ANIMAL_DATABASES: Final = EVIDENCE_GROUPS["animal_model"]
#: Decimals kept of the evidence index, which the release stores with 15 digits.
EI_DECIMALS: Final = 4

_REQUIRED: Final[dict[str, frozenset[str]]] = {
    "geneDiseaseNetwork": frozenset({"diseaseNID", "geneNID", "source", "pmid", "score", "EL", "EI"}),
    "diseaseAttributes": frozenset({"diseaseNID", "diseaseId", "diseaseName", "type"}),
    "geneAttributes": frozenset({"geneNID", "geneId"}),
    "diseaseClass": frozenset({"diseaseClassNID", "vocabulary", "diseaseClass"}),
    "disease2class": frozenset({"diseaseNID", "diseaseClassNID"}),
}
_PAIRS_SQL: Final = """
SELECT d.diseaseId AS disease_id, g.geneId AS gene_id, p.score, p.ei, p.el, p.n_pmids, p.sources, p.n_scores
FROM (
    SELECT diseaseNID, geneNID, MAX(score) AS score, COUNT(DISTINCT score) AS n_scores, MAX(EI) AS ei,
           MAX(EL) AS el, COUNT(DISTINCT pmid) AS n_pmids, GROUP_CONCAT(DISTINCT source) AS sources
    FROM geneDiseaseNetwork GROUP BY diseaseNID, geneNID
) AS p
JOIN diseaseAttributes AS d ON d.diseaseNID = p.diseaseNID
JOIN geneAttributes AS g ON g.geneNID = p.geneNID
"""
_DISEASES_SQL: Final = """
SELECT d.diseaseId AS disease_id, d.diseaseName AS name, d.type,
       (SELECT GROUP_CONCAT(DISTINCT c.diseaseClass) FROM disease2class AS dc
        JOIN diseaseClass AS c ON c.diseaseClassNID = dc.diseaseClassNID
        WHERE dc.diseaseNID = d.diseaseNID AND c.vocabulary = 'MSH') AS mesh_classes
FROM diseaseAttributes AS d
WHERE EXISTS (SELECT 1 FROM geneDiseaseNetwork AS n WHERE n.diseaseNID = d.diseaseNID)
"""


def _check_schema(connection: sqlite3.Connection, path: Path) -> None:
    for table, required in _REQUIRED.items():
        columns = {str(row[1]) for row in connection.execute(f"PRAGMA table_info({table})")}
        if missing := sorted(required - columns):
            what = f"columns {', '.join(missing)} of table {table}" if columns else f"table {table}"
            raise SourceError(f"{path} is not a DisGeNET SQLite release: it has no {what}.")


def _sorted_list(value: object) -> str:
    return ";".join(sorted(value.split(","))) if isinstance(value, str) else ""


def _tidy_pairs(raw: pd.DataFrame, path: Path) -> pd.DataFrame:
    if raw["score"].isna().any() or (raw["n_scores"] != 1).any():
        raise SourceError(f"{path}: expected exactly one DisGeNET score per gene-disease pair.")
    lists = {value: _sorted_list(value) for value in raw["sources"].unique()}
    known = {database for group in EVIDENCE_GROUPS.values() for database in group}
    if unknown := sorted({name for text in lists.values() for name in text.split(";")} - known):
        raise SourceError(f"{path}: unknown DisGeNET source database(s): {', '.join(unknown)}.")
    curated = {text: int(bool(set(text.split(";")) & set(EVIDENCE_GROUPS["curated"]))) for text in lists.values()}
    sources = raw["sources"].map(lists)
    frame = raw.assign(
        gene_id=raw["gene_id"].astype(int),
        ei=raw["ei"].astype(float).round(EI_DECIMALS),
        el=raw["el"].fillna("").astype(str),
        sources=sources,
        curated=sources.map(curated).astype(int),
    )
    frame = frame.sort_values(["disease_id", "gene_id"], kind="mergesort").reset_index(drop=True)
    if frame.duplicated(["disease_id", "gene_id"]).any():
        raise SourceError(f"{path}: a disease or gene identifier is used by more than one entry.")
    return frame[list(PAIR_COLUMNS)]


def read_database(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(pairs, diseases) of a DisGeNET SQLite release, opened read-only; rows are sorted by identifier."""
    if not path.is_file():
        raise SourceError(f"DisGeNET database {path} does not exist.")
    try:
        with closing(sqlite3.connect(f"{path.resolve().as_uri()}?mode=ro&immutable=1", uri=True)) as connection:
            _check_schema(connection, path)
            raw = pd.read_sql_query(_PAIRS_SQL, connection)
            diseases = pd.read_sql_query(_DISEASES_SQL, connection)
    except (sqlite3.DatabaseError, pd.errors.DatabaseError) as exc:
        raise SourceError(f"{path} could not be read as a DisGeNET SQLite release: {exc}") from exc
    diseases["mesh_classes"] = diseases["mesh_classes"].map(_sorted_list)
    diseases = diseases.sort_values("disease_id", kind="mergesort").reset_index(drop=True)
    return _tidy_pairs(raw, path), diseases[list(DISEASE_COLUMNS)]


def only_from(sources: pd.Series, databases: frozenset[str]) -> pd.Series:
    """Which pairs are supported by nothing but ``databases`` (``sources`` holds ``;``-joined names)."""
    verdict = {text: set(str(text).split(";")) <= databases for text in sources.unique()}
    return sources.map(verdict).astype(bool)
