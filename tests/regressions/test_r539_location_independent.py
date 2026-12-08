"""D1: outputs embedded absolute paths (gene_mapping source_gtf, effective_config.yml, provenance), so two builds of one
config were byte-identical only at a fixed location. Paths under the config or source directory are now written as
``${config_dir}/...`` / ``${source_dir}/...``; only source_provenance.json (timestamp, path roots) differs."""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import pytest

from alien import build

FIXTURE = Path(__file__).parents[1] / "golden" / "fixture"
DIFFERS = {"metadata/source_provenance.json", "MANIFEST.json"}


def _build_at(root: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    shutil.copytree(FIXTURE, root)
    monkeypatch.chdir(root)
    return build(config=Path("config.yml"), outdir=root / "out", workers=1).outdir


def test_builds_in_two_directories_are_byte_identical(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    first = _build_at(tmp_path / "one" / "fixture", monkeypatch)
    second = _build_at(tmp_path / "elsewhere" / "deeper" / "fixture", monkeypatch)
    files = sorted(p.relative_to(first).as_posix() for p in first.rglob("*") if p.is_file())
    assert files == sorted(p.relative_to(second).as_posix() for p in second.rglob("*") if p.is_file())
    different = [f for f in files if (first / f).read_bytes() != (second / f).read_bytes()]
    assert set(different) <= DIFFERS
    manifests = [json.loads((out / "MANIFEST.json").read_text())["files"] for out in (first, second)]
    assert {k for k in manifests[0] if manifests[0][k] != manifests[1][k]} <= DIFFERS
    roots = json.loads((second / "metadata" / "source_provenance.json").read_text())["path_roots"]
    assert Path(roots["config_dir"]).parts[-2:] == ("deeper", "fixture")
