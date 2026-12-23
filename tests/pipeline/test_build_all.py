"""E3: several presets by several namespaces in one command, from lock files it writes itself; D4: dev versions."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
import yaml

from alien import matrix
from alien.cli import main
from alien.errors import ConfigError
from alien.outputs import verify_output_dir
from alien.pipeline import build, fetch
from alien.reports.provenance import development_version
from alien.version import __version__

from conftest import MiniWorld, read_gmt, read_tsv


@pytest.fixture
def presets(mini_world: MiniWorld, monkeypatch: pytest.MonkeyPatch) -> MiniWorld:
    """Two presets, `one` and `two`, that are config files of the mini world."""
    files = {}
    for name, terms in (("one", {"Edge": ["G1", "G2"], "A": ["G3", "G4"]}), ("two", {"B": ["G5", "G6", "G7"]})):
        config = mini_world.config(mini_world.gmt(f"{name}.gmt", terms), outputs={"include_symbols": False})
        files[name] = mini_world.root / f"{name}.yml"
        files[name].write_text(yaml.safe_dump(config))
    monkeypatch.setattr(matrix, "is_preset_name", files.__contains__)
    monkeypatch.setattr(matrix, "DEFAULT_PRESETS", ("one", "two"))
    monkeypatch.setattr(matrix, "build", lambda name, **options: build(files[name], **options))
    monkeypatch.setattr(matrix, "fetch", lambda name, **options: fetch(files[name], **options))
    return mini_world


def _targets(world: MiniWorld) -> list[Path]:
    paths = []
    for name, genes in (("large", None), ("small", ["G1", "G3", "G4", "G5", "G6"])):
        path = world.root / f"{name}.targets.yml"
        path.write_text(yaml.safe_dump({"targets": [world.target(name, genes)]}))
        paths.append(path)
    return paths


def test_every_preset_for_every_namespace(presets: MiniWorld, capsys: pytest.CaptureFixture) -> None:
    out, targets = presets.root / "all", [str(path) for path in _targets(presets)]
    command = ["-q", "build-all", "--targets", *targets, "--outdir", str(out), "--decide", "large"]
    assert main(command) == 0
    assert "small" in capsys.readouterr().out
    table = read_tsv(out / "builds.tsv")
    assert table[["preset", "namespace", "n_terms"]].to_numpy().tolist() == [
        ["one", "large", "2"],
        ["one", "small", "2"],
        ["two", "large", "1"],
        ["two", "small", "1"],
    ]
    assert set(read_gmt(out / "one" / "gmt" / "small.gmt")) == {"LOCAL__Edge", "LOCAL__A"}
    assert verify_output_dir(out / "one") == []
    before = (out / "builds.tsv").read_bytes()
    assert main([*command, "--frozen"]) == 0
    assert (out / "builds.tsv").read_bytes() == before


def test_bad_arguments(presets: MiniWorld) -> None:
    with pytest.raises(ConfigError, match="Not a bundled preset: three"):
        matrix.build_all(["three"], [], presets.root / "all")
    path = presets.root / "bad.yml"
    path.write_text("targets: []\nfiltering: {}\n")
    with pytest.raises(ConfigError, match="nothing else"):
        matrix.build_all(["one"], [path], presets.root / "all")


def test_development_builds_name_their_revision(mini_world: MiniWorld, monkeypatch: pytest.MonkeyPatch) -> None:
    config = mini_world.config(mini_world.gmt("a.gmt", {"A": ["G1", "G2"]}))
    for described, expected in (("v0.0.1-5-gabc", "v0.0.1-5-gabc"), (f"v{__version__}", ""), ("", "")):
        assert development_version(described) == expected
        monkeypatch.setattr("alien.reports.provenance.git_describe", lambda value=described: value)
        out = build(config).outdir
        assert json.loads((out / "MANIFEST.json").read_text())["source_revision"] == expected
        assert ("development tree" in (out / "qc" / "report.md").read_text()) == bool(expected)
