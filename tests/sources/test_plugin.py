from __future__ import annotations

from importlib.metadata import EntryPoint
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from alien.cache import ResourceCache
from alien.config import load_config
from alien.errors import ConfigError, SourceError
from alien.sources import load_source_memberships


def plugin_loader(options: dict[str, Any], cache: ResourceCache) -> pd.DataFrame:
    return pd.DataFrame({"term_id": [options["term"]] * 2, "gene_symbol": ["A", "B"]})


def bad_loader(options: dict[str, Any], cache: ResourceCache) -> Any:
    return {"not": "a frame"}


def _install(monkeypatch: pytest.MonkeyPatch, name: str, target: str) -> None:
    point = EntryPoint(name=name, value=f"{__name__}:{target}", group="alien.sources")
    monkeypatch.setattr("alien.sources.entry_points", lambda group: [point] if group == "alien.sources" else [])


def untagged_loader(options: dict[str, Any], cache: ResourceCache) -> pd.DataFrame:
    return pd.DataFrame({"term_id": ["P1"], "gene_symbol": ["A"]})


def numeric_loader(options: dict[str, Any], cache: ResourceCache) -> pd.DataFrame:
    return pd.DataFrame({"term_id": ["P1"], "gene_symbol": [7], "source_tag": ["X"], "family": ["f"]})


def extra_column_loader(options: dict[str, Any], cache: ResourceCache) -> pd.DataFrame:
    return pd.DataFrame({"term_id": ["P1"], "gene_symbol": ["A"], "score": ["0.9"]})


def _config(name: str, **source: Any) -> Any:
    spec = {"type": "plugin", "plugin": name, "options": {"term": "P1"}, "source_tag": "INTERNAL", "family": "f"}
    return load_config({"sources": [{**spec, **source}], "targets": []})


def test_plugin_source_through_entry_point(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    _install(monkeypatch, "internal_db", "plugin_loader")
    frame = load_source_memberships(_config("internal_db"), ResourceCache(tmp_path))
    assert frame["term_id"].tolist() == ["P1", "P1"]
    assert "metadata_json" in frame.columns


def test_plugin_errors(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    _install(monkeypatch, "bad", "bad_loader")
    with pytest.raises(SourceError, match="did not return a DataFrame"):
        load_source_memberships(_config("bad"), ResourceCache(tmp_path))
    with pytest.raises(ConfigError, match="No source plugin named 'missing'"):
        load_source_memberships(_config("missing"), ResourceCache(tmp_path))


def test_plugin_contract_is_checked(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    _install(monkeypatch, "untagged", "untagged_loader")
    with pytest.raises(SourceError, match=r"no family \(or set family in the source config\)"):
        load_source_memberships(_config("untagged", family=None), ResourceCache(tmp_path))
    frame = load_source_memberships(_config("untagged"), ResourceCache(tmp_path))
    assert (frame["source_tag"].tolist(), frame["family"].tolist()) == (["INTERNAL"], ["f"])
    _install(monkeypatch, "numeric", "numeric_loader")
    with pytest.raises(SourceError, match="gene_symbol holds non-string values"):
        load_source_memberships(_config("numeric"), ResourceCache(tmp_path))
    _install(monkeypatch, "extra", "extra_column_loader")
    with pytest.raises(SourceError, match="not canonical: score"):
        load_source_memberships(_config("extra"), ResourceCache(tmp_path))
