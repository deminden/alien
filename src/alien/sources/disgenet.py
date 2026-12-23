"""DisGeNET gene-disease associations with their scores: the derived pair table, or the full SQLite release."""

from __future__ import annotations

import json
import shutil
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Final

import pandas as pd

from ..cache import ResourceCache, derived_cache_path, file_sha256
from ..config.disgenet import DisgenetRules, DisgenetSource, DisgenetSqliteSource
from ..errors import SourceError
from ..io.http import file_digests
from ..io.tables import write_parquet
from ..model import clean_field, ncbi_gene_token
from ..resources.disgenet_db import DISEASE_COLUMNS, EVIDENCE_GROUPS, PAIR_COLUMNS, only_from, read_database
from ..schema import CANONICAL_COLUMNS
from ..version import __version__
from .frames import empty_memberships
from .registry import register

PAIRS_FILE: Final = "disgenet_v7_gene_disease.tsv.gz"
DISEASES_FILE: Final = "disgenet_v7_diseases.tsv"
DATA_DIRECTORY: Final = "third_party/disgenet"
#: sha256 of the files under third_party/disgenet, written by scripts/derive_disgenet.py.
PINNED_SHA256: Final = {
    PAIRS_FILE: "1625bcfef0dc6d5bec164c3a71db238139a904f7fcb839177fe50bf3085b30f5",
    DISEASES_FILE: "accf0a3a5051eafb494455bf204b2c6c05916a278b9da416779734363237b825",
}
RAW_URL: Final = "https://raw.githubusercontent.com/deminden/alien/{ref}/{directory}/{name}"
DISGENET_URL: Final = "https://www.disgenet.org"
MEDGEN_URL: Final = "https://www.ncbi.nlm.nih.gov/medgen/?term="
DISGENET_LICENSE: Final = (
    "CC BY-NC-SA 4.0 (DisGeNET v7.0): non-commercial use, share alike, cite DisGeNET with its version."
)


@dataclass(frozen=True, eq=False)
class DisgenetTables:
    pairs: pd.DataFrame
    diseases: pd.DataFrame


def checkout_file(name: str) -> Path | None:
    """The data file of a source checkout (the package lives in ``<root>/src/alien``), when there is one."""
    path = Path(__file__).resolve().parents[3] / DATA_DIRECTORY / name
    return path if path.is_file() else None


def data_urls(name: str) -> list[str]:
    """The file at this version's release tag, then on the main branch; the sha256 pin makes them equivalent."""
    return [RAW_URL.format(ref=ref, directory=DATA_DIRECTORY, name=name) for ref in (f"v{__version__}", "main")]


def _pinned_file(name: str, cache: ResourceCache) -> Path:
    """A pinned data file in ``source_dir``: copied from a source checkout when it has the right one, else fetched."""
    dest, pin = cache.root / "disgenet" / name, PINNED_SHA256[name]
    local = checkout_file(name)
    # file_digests, not file_sha256: a checkout must not get the cache's checksum side files.
    if local is not None and file_digests(local)[0] == pin:
        with cache.file_lock(dest):
            if not dest.exists() or file_sha256(dest) != pin:
                partial = dest.with_name(f".{name}.copy")
                shutil.copyfile(local, partial)
                partial.replace(dest)
        cache = replace(cache, force=False)  # shares the lock and records; nothing to download again
    return cache.fetch(f"disgenet:{name}", data_urls(name), dest, sha256=pin, upstream_version="DisGeNET v7.0")


def read_tables(pairs_path: Path, diseases_path: Path) -> DisgenetTables:
    text = {"disease_id": str, "gene_id": str, "el": str, "sources": str}
    pairs = pd.read_csv(pairs_path, sep="\t", dtype=text, keep_default_na=False, na_values={"ei": [""]})
    diseases = pd.read_csv(diseases_path, sep="\t", dtype=str, keep_default_na=False)
    for path, frame, columns in ((pairs_path, pairs, PAIR_COLUMNS), (diseases_path, diseases, DISEASE_COLUMNS)):
        if missing := [column for column in columns if column not in frame]:
            raise SourceError(f"{path} is missing DisGeNET columns: {', '.join(missing)}.")
    return DisgenetTables(pairs, diseases)


def _database_tables(spec: DisgenetSqliteSource, cache: ResourceCache) -> DisgenetTables:
    """The pair and disease tables of the SQLite release, aggregated once and cached by the file's sha256."""
    if not spec.path.is_file():
        raise SourceError(f"DisGeNET database {spec.path} does not exist.")
    digest = file_sha256(spec.path)
    if spec.sha256 and digest != spec.sha256.lower():
        raise SourceError(f"{spec.path}: sha256 is {digest}, expected {spec.sha256.lower()}.")
    cache.pin_file("disgenet:sqlite", DISGENET_URL, spec.path)
    directory = cache.root / "disgenet"
    paths = [
        derived_cache_path(directory, f"disgenet_{part}", {"sha256": digest, "format": 1})
        for part in ("pairs", "diseases")
    ]
    if cache.force or not all(path.exists() for path in paths):
        frames = read_database(spec.path)
        for path, frame in zip(paths, frames, strict=True):
            with cache.file_lock(path):
                write_parquet(frame, path)
    pairs, diseases = (pd.read_parquet(path) for path in paths)
    return DisgenetTables(pairs.assign(gene_id=pairs["gene_id"].astype(str)), diseases)


# ------------------------------------------------------------------------------------------ member rules


def _ranked(pairs: pd.DataFrame) -> pd.DataFrame:
    """Pairs by disease, best first: score, publications, evidence index, then NCBI Gene ID; ``rank`` from 1."""
    ordered = pairs.assign(_gene=pairs["gene_id"].astype(int)).sort_values(
        ["disease_id", "score", "n_pmids", "ei", "_gene"],
        ascending=[True, False, False, False, True],
        kind="mergesort",
        na_position="last",
    )
    return ordered.assign(rank=ordered.groupby("disease_id").cumcount() + 1).drop(columns="_gene")


def _score_at_rank(ranked: pd.DataFrame, rank: int) -> pd.Series:
    """Per row, the score of its disease's gene at ``rank`` (NaN when the disease has fewer genes)."""
    at_rank = ranked.loc[ranked["rank"] == rank].set_index("disease_id")["score"]
    return ranked["disease_id"].map(at_rank).astype(float)


def _capped(ranked: pd.DataFrame, cap: int, ties: str) -> pd.DataFrame:
    keep = ranked["rank"] <= cap
    if ties == "score_boundary":
        first_out = _score_at_rank(ranked, cap + 1)
        whole_groups = first_out.isna() | (ranked["score"] > first_out)
        cuttable = whole_groups.groupby(ranked["disease_id"]).transform("any")
        keep &= whole_groups | ~cuttable
    return ranked[keep]


def select_pairs(tables: DisgenetTables, rules: DisgenetRules) -> pd.DataFrame:
    """The pairs ``rules`` keep, best first within each disease, with ``n_eligible``: a disease's genes before the
    cap."""
    pairs = tables.pairs
    wanted = tables.diseases.loc[tables.diseases["type"].isin(rules.types), "disease_id"]
    pairs = pairs[pairs["disease_id"].isin(set(wanted)) & (pairs["score"] >= rules.min_score)]
    if rules.exclude_pairs_only_from:
        pairs = pairs[~only_from(pairs["sources"], frozenset(rules.exclude_pairs_only_from))]
    ranked = _ranked(pairs)
    if rules.adaptive_score is not None:
        reached = _score_at_rank(ranked, rules.adaptive_min_genes).fillna(rules.min_score)
        ranked = ranked[ranked["score"] >= reached.clip(upper=rules.adaptive_score)]
    ranked = ranked.assign(n_eligible=ranked.groupby("disease_id")["rank"].transform("size"))
    if rules.max_genes_per_term is not None:
        ranked = _capped(ranked, rules.max_genes_per_term, rules.cap_ties)
    return ranked.reset_index(drop=True)


# ------------------------------------------------------------------------------------------ canonical rows


def _term_metadata(selected: pd.DataFrame, mesh_classes: dict[str, str]) -> dict[str, str]:
    """disease ID -> metadata JSON: score summary, genes per evidence group and MeSH classes."""
    names = {str(text): set(str(text).split(";")) for text in selected["sources"].unique()}
    frame = selected[["disease_id", "score", "n_eligible"]].copy()
    for group, members in EVIDENCE_GROUPS.items():
        frame[group] = selected["sources"].map({text: bool(found & set(members)) for text, found in names.items()})
    summary = frame.groupby("disease_id").agg(
        score_mean=("score", "mean"),
        score_min=("score", "min"),
        genes_before_cap=("n_eligible", "first"),
        **{group: (group, "sum") for group in EVIDENCE_GROUPS},
    )
    records = dict(zip(summary.index.astype(str), summary.to_dict("records"), strict=True))
    return {
        disease: json.dumps(
            {
                "genes_by_evidence": {group: int(row[group]) for group in EVIDENCE_GROUPS},
                "genes_before_cap": int(row["genes_before_cap"]),
                "mesh_classes": [c for c in mesh_classes[disease].split(";") if c],
                "score_mean": round(row["score_mean"], 4),
                "score_min": round(row["score_min"], 4),
            },
            sort_keys=True,
        )
        for disease, row in records.items()
    }


def memberships(tables: DisgenetTables, rules: DisgenetRules, db_version: str) -> pd.DataFrame:
    """Canonical memberships; members are ``NCBIGene:<GeneID>`` tokens, which mapping looks up by ID."""
    selected = select_pairs(tables, rules)
    if selected.empty:
        return empty_memberships()
    known = tables.diseases.set_index("disease_id")
    mesh_classes = {str(disease): str(classes) for disease, classes in known["mesh_classes"].items()}
    disease = selected["disease_id"]
    names = disease.map(known["name"].map(clean_field))
    metadata = _term_metadata(selected, mesh_classes)
    frame = pd.DataFrame(
        {
            "term_id": f"{rules.source_tag}__" + disease,
            "original_name": names,
            "display_name": names,
            "description": names,
            "external_id": "UMLS:" + disease,
            "external_url": MEDGEN_URL + disease,
            "aspect": disease.map(known["type"]),
            "gene_symbol": selected["gene_id"].map(ncbi_gene_token),
            "metadata_json": disease.map(metadata),
        }
    )
    constants = {
        "source": "DisGeNET",
        "source_tag": rules.source_tag,
        "collection": "DisGeNET",
        "family": rules.family,
        "db_version": db_version,
        "source_url": DISGENET_URL,
        "source_license_note": DISGENET_LICENSE,
    }
    return frame.assign(**constants).reindex(columns=list(CANONICAL_COLUMNS), fill_value="")


@register("disgenet")
def load_disgenet(spec: DisgenetSource, cache: ResourceCache) -> pd.DataFrame:
    if spec.path is not None:
        paths = [spec.path / name for name in (PAIRS_FILE, DISEASES_FILE)]
        for path in paths:
            if not path.is_file():
                raise SourceError(f"Source file {path} does not exist.")
            cache.pin_file(f"disgenet:local:{path.name}", DISGENET_URL, path)
    else:
        paths = [_pinned_file(name, cache) for name in (PAIRS_FILE, DISEASES_FILE)]
    return memberships(read_tables(*paths), spec, f"DisGeNET v{spec.version}")


@register("disgenet_sqlite")
def load_disgenet_sqlite(spec: DisgenetSqliteSource, cache: ResourceCache) -> pd.DataFrame:
    return memberships(_database_tables(spec, cache), spec, spec.db_version)
