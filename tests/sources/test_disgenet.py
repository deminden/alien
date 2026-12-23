from __future__ import annotations

import json
import sqlite3
from contextlib import closing
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from alien.cache import LockFile, ResourceCache, file_sha256
from alien.config import load_config
from alien.config.disgenet import DisgenetSource, DisgenetSqliteSource
from alien.dryrun import dry_run_plan
from alien.errors import ConfigError, ResourceError, SourceError
from alien.io.http import file_digests
from alien.io.tables import write_table
from alien.resources.disgenet_db import read_database
from alien.schema import CANONICAL_COLUMNS
from alien.sources import disgenet
from alien.sources.disgenet import DISEASES_FILE, PAIRS_FILE, load_disgenet, load_disgenet_sqlite

ANIMAL = ["CTD_mouse", "CTD_rat", "MGD", "RGD"]


def _sets(database: Path, tmp_path: Path, **rules: Any) -> dict[str, list[str]]:
    spec = DisgenetSqliteSource(type="disgenet_sqlite", path=database, **rules)
    frame = load_disgenet_sqlite(spec, ResourceCache(tmp_path / "cache"))
    genes = frame["gene_symbol"].str.removeprefix("NCBIGene:")
    return {str(term): list(group) for term, group in genes.groupby(frame["term_id"])}


def test_pairs_are_aggregated_once_per_disease_and_gene(disgenet_db: Path) -> None:
    pairs, diseases = read_database(disgenet_db)
    assert len(pairs) == 11
    first = pairs.iloc[0].to_dict()
    assert first == {
        "disease_id": "C0000001",
        "gene_id": 1,
        "score": 0.9,
        "ei": 1.0,
        "el": "definitive",
        "n_pmids": 3,
        "sources": "BEFREE;CTD_human",
        "curated": 1,
    }
    rounded = pairs[(pairs["disease_id"] == "C0000002") & (pairs["gene_id"] == 2)]["ei"]
    assert rounded.tolist() == [0.1235]
    assert dict(zip(diseases["disease_id"], diseases["mesh_classes"], strict=True)) == {
        "C0000001": "C10;C16",
        "C0000002": "",
        "C0000003": "C04",
        "C0000004": "",
    }


def test_term_identity_and_metadata_come_from_the_release(disgenet_db: Path, tmp_path: Path) -> None:
    spec = DisgenetSqliteSource(type="disgenet_sqlite", path=disgenet_db, max_genes_per_term=3)
    frame = load_disgenet_sqlite(spec, ResourceCache(tmp_path / "cache"))
    assert list(frame.columns) == list(CANONICAL_COLUMNS)
    assert frame.map(lambda value: isinstance(value, str)).all().all()
    term = frame[frame["term_id"] == "DISGENET__C0000001"].iloc[0]
    assert (term["display_name"], term["external_id"], term["aspect"]) == (
        "Alpha Disease, Familial",
        "UMLS:C0000001",
        "disease",
    )
    assert term["db_version"] == "DisGeNET v7.0"
    assert "CC BY-NC-SA 4.0" in term["source_license_note"]
    assert json.loads(term["metadata_json"]) == {
        "genes_before_cap": 6,
        "genes_by_evidence": {"animal_model": 0, "curated": 2, "inferred": 0, "literature": 2},
        "mesh_classes": ["C10", "C16"],
        "score_mean": 0.4333,
        "score_min": 0.1,
    }


def test_member_rules(disgenet_db: Path, tmp_path: Path) -> None:
    alpha, beta, gamma, delta = (f"DISGENET__C000000{i}" for i in (1, 2, 3, 4))
    everything = _sets(disgenet_db, tmp_path)
    # Best score first; equal scores by publications, then evidence index, then the numeric gene ID (9 before 10).
    assert everything[alpha] == ["1", "2", "9", "10", "3", "4"]
    assert set(everything) == {alpha, beta, gamma, delta}
    assert _sets(disgenet_db, tmp_path, min_score=0.3) == {alpha: ["1", "2"], gamma: ["6", "5"]}
    assert set(_sets(disgenet_db, tmp_path, types=["phenotype"])) == {beta}
    no_animals = _sets(disgenet_db, tmp_path, exclude_pairs_only_from=ANIMAL)
    assert delta not in no_animals
    assert no_animals[gamma] == ["5"]
    # Pairs supported only by listed databases go, also by several of them together; LHGDN keeps gene 2 of Beta.
    inferred = _sets(disgenet_db, tmp_path, exclude_pairs_only_from=["HPO", "GWASCAT"])
    assert inferred[alpha] == ["1", "2", "9", "10", "3"]
    assert inferred[beta] == ["2"]


def test_cap_tie_rules(disgenet_db: Path, tmp_path: Path) -> None:
    alpha, gamma = "DISGENET__C0000001", "DISGENET__C0000003"
    ranked = _sets(disgenet_db, tmp_path, max_genes_per_term=3)
    assert ranked[alpha] == ["1", "2", "9"]
    whole = _sets(disgenet_db, tmp_path, max_genes_per_term=3, cap_ties="score_boundary")
    assert whole[alpha] == ["1", "2"]
    # The cap falls exactly between two scores: nothing tied is lost.
    assert _sets(disgenet_db, tmp_path, max_genes_per_term=5, cap_ties="score_boundary")[alpha] == [
        "1",
        "2",
        "9",
        "10",
        "3",
    ]
    # A best-scored group larger than the cap is ranked rather than dropped with its term.
    assert _sets(disgenet_db, tmp_path, max_genes_per_term=1, cap_ties="score_boundary")[gamma] == ["6"]


def test_adaptive_score_relaxes_only_small_diseases(disgenet_db: Path, tmp_path: Path) -> None:
    rules = {"min_score": 0.05, "adaptive_score": 0.3}
    two = _sets(disgenet_db, tmp_path, adaptive_min_genes=2, **rules)
    assert two["DISGENET__C0000001"] == ["1", "2"]  # two genes at 0.3 are enough
    four = _sets(disgenet_db, tmp_path, adaptive_min_genes=4, **rules)
    assert four["DISGENET__C0000001"] == ["1", "2", "9", "10", "3"]  # the next score that reaches four, whole
    assert four["DISGENET__C0000002"] == ["1"]  # never below the floor
    with pytest.raises(ValueError, match="adaptive_score must not be below min_score"):
        DisgenetSource(type="disgenet", min_score=0.4, adaptive_score=0.3)


def test_database_is_read_once_then_cached_and_pinned(
    disgenet_db: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    lock = LockFile(path=tmp_path / "alien.lock.json")
    spec = DisgenetSqliteSource(type="disgenet_sqlite", path=disgenet_db, sha256=file_sha256(disgenet_db))
    first = load_disgenet_sqlite(spec, ResourceCache(tmp_path / "cache", lock=lock))

    def unexpected(path: Path) -> None:
        raise AssertionError("the database was read again")

    monkeypatch.setattr(disgenet, "read_database", unexpected)
    again = load_disgenet_sqlite(spec, ResourceCache(tmp_path / "cache", lock=lock, frozen=True))
    pd.testing.assert_frame_equal(first, again)
    lock.resources["disgenet:sqlite"]["sha256"] = "0" * 64
    with pytest.raises(ResourceError, match="differs"):
        load_disgenet_sqlite(spec, ResourceCache(tmp_path / "cache", lock=lock, frozen=True))


def test_wrong_databases_are_refused(disgenet_db: Path, tmp_path: Path) -> None:
    cache = ResourceCache(tmp_path / "cache")
    with pytest.raises(SourceError, match="does not exist"):
        load_disgenet_sqlite(DisgenetSqliteSource(type="disgenet_sqlite", path=tmp_path / "no.db"), cache)
    with pytest.raises(SourceError, match="does not exist"):
        read_database(tmp_path / "no.db")
    with pytest.raises(SourceError, match="sha256 is"):
        load_disgenet_sqlite(DisgenetSqliteSource(type="disgenet_sqlite", path=disgenet_db, sha256="0" * 64), cache)
    text = tmp_path / "text.db"
    text.write_text("not a database " * 100, encoding="utf-8")
    with pytest.raises(SourceError, match="could not be read"):
        read_database(text)
    other = tmp_path / "other.db"
    with closing(sqlite3.connect(other)) as db:
        db.execute("CREATE TABLE geneDiseaseNetwork (diseaseNID)")
        db.commit()
    with pytest.raises(SourceError, match="has no columns EI, EL"):
        read_database(other)


@pytest.mark.parametrize(
    ("statement", "message"),
    [
        ("UPDATE geneDiseaseNetwork SET score = 0.8 WHERE source = 'CTD_human' AND pmid = 11", "exactly one"),
        ("UPDATE geneDiseaseNetwork SET source = 'NEWDB' WHERE source = 'RGD'", "unknown DisGeNET source.*NEWDB"),
        ("UPDATE geneAttributes SET geneId = 1 WHERE geneId = 2", "used by more than one entry"),
    ],
)
def test_inconsistent_content_is_refused(disgenet_db: Path, statement: str, message: str) -> None:
    with closing(sqlite3.connect(disgenet_db)) as db:
        db.execute(statement)
        db.commit()
    with pytest.raises(SourceError, match=message):
        read_database(disgenet_db)


def _published(database: Path, directory: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """The synthetic release as the two published files, pinned."""
    for name, frame in zip((PAIRS_FILE, DISEASES_FILE), read_database(database), strict=True):
        write_table(frame, directory / name)
        monkeypatch.setitem(disgenet.PINNED_SHA256, name, file_digests(directory / name)[0])
    return directory


def test_pair_table_equals_the_database(disgenet_db: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    directory = _published(disgenet_db, tmp_path / "published", monkeypatch)
    cache = ResourceCache(tmp_path / "cache")
    from_table = load_disgenet(DisgenetSource(type="disgenet", path=directory), cache)
    from_database = load_disgenet_sqlite(DisgenetSqliteSource(type="disgenet_sqlite", path=disgenet_db), cache)
    pd.testing.assert_frame_equal(from_table, from_database)
    with pytest.raises(SourceError, match="does not exist"):
        load_disgenet(DisgenetSource(type="disgenet", path=tmp_path / "nowhere"), cache)
    write_table(pd.DataFrame({"disease_id": ["C1"]}), directory / DISEASES_FILE)
    with pytest.raises(SourceError, match="missing DisGeNET columns: name"):
        load_disgenet(DisgenetSource(type="disgenet", path=directory), cache)


def test_checkout_copy_is_used_without_network_and_refreshes_a_stale_cache(
    disgenet_db: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    directory = _published(disgenet_db, tmp_path / "checkout", monkeypatch)
    monkeypatch.setattr(disgenet, "checkout_file", lambda name: directory / name)
    stale = tmp_path / "cache" / "disgenet" / PAIRS_FILE
    stale.parent.mkdir(parents=True)
    stale.write_bytes(b"an older release")
    cache = ResourceCache(tmp_path / "cache", force=True)
    assert load_disgenet(DisgenetSource(type="disgenet"), cache)["term_id"].nunique() == 4
    assert sorted(path.name for path in directory.iterdir()) == sorted([PAIRS_FILE, DISEASES_FILE])
    entry = cache.lock.resources[f"disgenet:{PAIRS_FILE}"]
    assert entry["sha256"] == disgenet.PINNED_SHA256[PAIRS_FILE]
    assert entry["path"] == f"disgenet/{PAIRS_FILE}"
    assert entry["upstream_version"] == "DisGeNET v7.0"
    frozen = ResourceCache(tmp_path / "cache", frozen=True, lock=cache.lock)
    assert not load_disgenet(DisgenetSource(type="disgenet"), frozen).empty


def test_installed_package_downloads_the_pinned_files(
    disgenet_db: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_http: Any
) -> None:
    directory = _published(disgenet_db, tmp_path / "server", monkeypatch)
    monkeypatch.setattr(disgenet, "checkout_file", lambda name: None)
    for name in (PAIRS_FILE, DISEASES_FILE):
        release, main = disgenet.data_urls(name)
        assert "/v" in release
        fake_http.routes[main] = (directory / name).read_bytes()  # no release tag yet: main is the fallback
    cache = ResourceCache(tmp_path / "cache")
    assert load_disgenet(DisgenetSource(type="disgenet"), cache)["term_id"].nunique() == 4
    fake_http.routes = {url: b"changed" for name in (PAIRS_FILE, DISEASES_FILE) for url in disgenet.data_urls(name)}
    with pytest.raises(ResourceError, match="every URL failed"):
        load_disgenet(DisgenetSource(type="disgenet"), ResourceCache(tmp_path / "other"))


def test_rules_that_keep_nothing_give_no_rows(disgenet_db: Path, tmp_path: Path) -> None:
    assert _sets(disgenet_db, tmp_path, min_score=1.0) == {}


def test_config_needs_the_ncbi_gene_table(disgenet_db: Path) -> None:
    source = {"type": "disgenet_sqlite", "path": str(disgenet_db)}
    with pytest.raises(ConfigError, match=r"needs ncbi_gene\.enabled"):
        load_config({"sources": [source], "ncbi_gene": {"enabled": False}})
    load_config({"sources": [{**source, "enabled": False}, source | {"type": "disgenet", "path": "d"}]})


def test_dry_run_names_the_files(disgenet_db: Path, tmp_path: Path) -> None:
    plan = "\n".join(
        dry_run_plan(
            load_config({"sources": [{"type": "disgenet"}, {"type": "disgenet_sqlite", "path": str(disgenet_db)}]})
        )
    )
    assert PAIRS_FILE in plan
    assert str(disgenet_db) in plan
    with pytest.raises(ConfigError, match="do not exist"):
        dry_run_plan(load_config({"sources": [{"type": "disgenet", "path": str(tmp_path / "gone")}]}))
