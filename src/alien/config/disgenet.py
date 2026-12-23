"""Configuration of the two DisGeNET sources: the derived pair table and the full SQLite release."""

from __future__ import annotations

from pathlib import Path
from typing import Annotated, Literal

from pydantic import Field, model_validator

from .base import Model, PositiveInt

DisgenetType = Literal["disease", "phenotype", "group"]
DisgenetDatabase = Literal[
    "BEFREE",
    "CGI",
    "CLINGEN",
    "CLINVAR",
    "CTD_human",
    "CTD_mouse",
    "CTD_rat",
    "GENOMICS_ENGLAND",
    "GWASCAT",
    "GWASDB",
    "HPO",
    "LHGDN",
    "MGD",
    "ORPHANET",
    "PSYGENET",
    "RGD",
    "UNIPROT",
]
Score = Annotated[float, Field(ge=0.0, le=1.0)]


class DisgenetRules(Model):
    """Which gene-disease pairs become term members. Rules apply in the order of the options below."""

    enabled: bool = True
    """Include this source; `false` keeps it in the file but skips it."""
    source_tag: str = "DISGENET"
    """Tag for the terms; term IDs are `<source_tag>__<UMLS CUI>`."""
    family: str = "disease_phenotype"
    """Term family."""
    types: list[DisgenetType] = Field(default=["disease", "phenotype", "group"], min_length=1)
    """DisGeNET entry types to build; the type becomes the term's `aspect`."""
    exclude_pairs_only_from: list[DisgenetDatabase] = Field(default=[])
    """Drop pairs whose every supporting database is in this list, for example the animal-model databases or those
    loaded as sources of their own (HPO, CLINVAR, GWASCAT). DisGeNET's score is an aggregate over databases and is
    not recomputed: this removes pairs, it does not rescore the others."""
    min_score: Score = 0.0
    """Lowest DisGeNET score of a member."""
    adaptive_score: Score | None = None
    """Per-disease threshold: use this score where it leaves at least `adaptive_min_genes` genes, otherwise the
    highest score that does, never below `min_score`. Unset: `min_score` applies to every disease."""
    adaptive_min_genes: PositiveInt = 10
    """Genes a disease should reach before `adaptive_score` is relaxed for it."""
    max_genes_per_term: PositiveInt | None = None
    """Keep at most this many genes per disease, best score first (counted before mapping to the target)."""
    cap_ties: Literal["score_boundary", "stable_rank"] = "stable_rank"
    """How the cap cuts genes of equal score: `stable_rank` orders them by number of publications, then evidence
    index, then NCBI Gene ID and fills the cap; `score_boundary` drops the whole tied group that crosses the cap
    (falling back to `stable_rank` when the best-scored group alone exceeds it)."""

    @model_validator(mode="after")
    def _adaptive_above_floor(self) -> DisgenetRules:
        if self.adaptive_score is not None and self.adaptive_score < self.min_score:
            raise ValueError("adaptive_score must not be below min_score")
        return self


class DisgenetSource(DisgenetRules):
    """DisGeNET gene-disease pairs from the table ALIEN's repository carries under CC BY-NC-SA 4.0."""

    type: Literal["disgenet"]
    """`disgenet`."""
    version: Literal["7.0"] = "7.0"
    """DisGeNET release."""
    path: Path | None = None
    """Directory with a pair table and a disease table of your own (made by `scripts/derive_disgenet.py`), read
    instead of the pinned files."""


class DisgenetSqliteSource(DisgenetRules):
    """DisGeNET's own SQLite release, for rules that need every pair (animal-model databases included)."""

    type: Literal["disgenet_sqlite"]
    """`disgenet_sqlite`."""
    path: Path
    """The SQLite file (`disgenet_2020.db` for v7.0)."""
    sha256: str | None = Field(default=None, pattern=r"^[0-9a-fA-F]{64}$")
    """Expected sha256 of the file; another file is refused."""
    db_version: str = "DisGeNET v7.0"
    """Release recorded in the manifest."""
