"""B2: Enrichr libraries without a year in their name are not versioned upstream; builds warn about them unless
frozen or pinned, and a library entry can pin the expected sha256."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

from alien.cache import ResourceCache
from alien.config.schema import EnrichrRemoteSource
from alien.diagnostics import collect
from alien.errors import ResourceError
from alien.sources.enrichr import load_enrichr_remote

from conftest import FakeServer

INDEX = "https://example.test/enrichr/datasetStatistics"
LIBRARY = "https://example.test/enrichr/geneSetLibrary?mode=text&libraryName={library}"
BODY = "TERM_A\tdesc\tTP53\tGENE2\n"


def _spec(tmp_path: Path, name: str, sha256: str | None = None) -> EnrichrRemoteSource:
    library: dict[str, object] = {"name": name, "source_tag": "LIB"}
    if sha256:
        library["sha256"] = sha256
    return EnrichrRemoteSource.model_validate(
        {
            "type": "enrichr_remote",
            "cache_dir": tmp_path / "enrichr",
            "dataset_statistics_endpoint": INDEX,
            "library_download_endpoint": LIBRARY,
            "libraries": [library],
        }
    )


def _serve(server: FakeServer) -> None:
    names = ["DisGeNET", "ClinVar_2025"]
    server.routes[INDEX] = json.dumps({"statistics": [{"libraryName": name} for name in names]})
    for name in names:
        server.routes[LIBRARY.format(library=name)] = BODY


def test_unversioned_library_warns(tmp_path: Path, fake_http: FakeServer) -> None:
    _serve(fake_http)
    with collect() as warnings:
        load_enrichr_remote(_spec(tmp_path, "DisGeNET"), ResourceCache(tmp_path))
        load_enrichr_remote(_spec(tmp_path, "ClinVar_2025"), ResourceCache(tmp_path))
    assert len(warnings) == 1
    assert "DisGeNET has no year" in warnings[0]


def test_pinned_library_is_verified_and_does_not_warn(tmp_path: Path, fake_http: FakeServer) -> None:
    _serve(fake_http)
    digest = hashlib.sha256(BODY.encode()).hexdigest()
    with collect() as warnings:
        load_enrichr_remote(_spec(tmp_path, "DisGeNET", digest), ResourceCache(tmp_path))
    assert warnings == []
    with pytest.raises(ResourceError):
        load_enrichr_remote(_spec(tmp_path / "other", "DisGeNET", "0" * 64), ResourceCache(tmp_path / "other"))


def test_regex_resolution_in_an_unfrozen_build_warns(tmp_path: Path, fake_http: FakeServer) -> None:
    _serve(fake_http)
    spec = EnrichrRemoteSource.model_validate(
        {
            "type": "enrichr_remote",
            "cache_dir": tmp_path / "enrichr",
            "dataset_statistics_endpoint": INDEX,
            "library_download_endpoint": LIBRARY,
            "libraries": [{"name": "ClinVar", "match": "^ClinVar_[0-9]{4}$", "source_tag": "CLINVAR"}],
        }
    )
    with collect() as warnings:
        load_enrichr_remote(spec, ResourceCache(tmp_path))
    assert any("ClinVar_2025 was chosen by the pattern" in w for w in warnings)
