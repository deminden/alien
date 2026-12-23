"""The separately licensed DisGeNET files: pinned, labelled, reproducible, and never packaged."""

from __future__ import annotations

import importlib.util
import os
import shutil
import subprocess
import sys
import tarfile
import tomllib
import zipfile
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from alien.io.http import file_digests
from alien.reports import report_md
from alien.resources.disgenet_db import ANIMAL_DATABASES, only_from
from alien.sources.disgenet import (
    DATA_DIRECTORY,
    DISEASES_FILE,
    DISGENET_LICENSE,
    PAIRS_FILE,
    PINNED_SHA256,
    checkout_file,
    read_tables,
)

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / DATA_DIRECTORY
DATABASE = Path(os.environ.get("ALIEN_DISGENET_DB", ROOT / "data" / "disgenet_2020.db"))


def _script(name: str) -> Any:
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_committed_files_match_their_pins() -> None:
    for name, pin in PINNED_SHA256.items():
        assert checkout_file(name) == DATA / name
        assert file_digests(DATA / name)[0] == pin


def test_committed_tables_are_consistent() -> None:
    tables = read_tables(DATA / PAIRS_FILE, DATA / DISEASES_FILE)
    assert len(tables.pairs) == 1_125_165
    assert set(tables.pairs["disease_id"]) == set(tables.diseases["disease_id"])
    assert tables.pairs["score"].between(0.01, 1).all()
    assert not only_from(tables.pairs["sources"], frozenset(ANIMAL_DATABASES)).any()


def test_directory_states_its_own_licence() -> None:
    assert (DATA / "LICENSE").read_text(encoding="utf-8").startswith("Attribution-NonCommercial-ShareAlike 4.0")
    readme = (DATA / "README.md").read_text(encoding="utf-8")
    for needed in ("DisGeNET v7.0", "CC-BY-NC-SA-4.0", "Changes made", "derive_disgenet.py", "Please cite"):
        assert needed in readme
    annotation = tomllib.loads((DATA / "REUSE.toml").read_text(encoding="utf-8"))["annotations"][0]
    assert annotation["SPDX-License-Identifier"] == "CC-BY-NC-SA-4.0"
    assert set(PINNED_SHA256) <= set(annotation["path"])


def test_report_names_the_licence_only_when_disgenet_terms_are_there() -> None:
    columns = ["source", "source_tag", "collection", "subcollection", "selected_library", "db_version"]
    base = dict.fromkeys(columns, "") | {"n_terms": 1, "n_memberships": 1}
    noted = [base | {"source": "DisGeNET", "source_license_note": DISGENET_LICENSE, "aspect": a} for a in "ab"]
    plain = [base | {"source": "Enrichr", "source_license_note": "terms apply"}]
    text = report_md.render({"metadata/source_manifest.tsv": pd.DataFrame(noted + plain)}, {}, [])
    assert text.count("**Licence:**") == 1
    assert DISGENET_LICENSE in text
    assert "Licence" not in report_md.render({"metadata/source_manifest.tsv": pd.DataFrame(plain)}, {}, [])


def test_packages_leave_the_data_out(tmp_path: Path) -> None:
    pytest.importorskip("setuptools", minversion="69")
    pytest.importorskip("wheel")
    project = tmp_path / "project"
    project.mkdir()
    for name in ("pyproject.toml", "MANIFEST.in", "README.md", "README-PYPI.md", "LICENSE"):
        shutil.copy(ROOT / name, project)
    shutil.copytree(ROOT / "src", project / "src", ignore=shutil.ignore_patterns("__pycache__", "*.egg-info"))
    shutil.copytree(ROOT / "third_party", project / "third_party")
    code = "from setuptools import build_meta as b; b.build_sdist('dist'); b.build_wheel('dist')"
    subprocess.run([sys.executable, "-c", code], cwd=project, check=True, capture_output=True)
    (sdist,), (wheel,) = list((project / "dist").glob("*.tar.gz")), list((project / "dist").glob("*.whl"))
    with tarfile.open(sdist) as archive, zipfile.ZipFile(wheel) as zipped:
        names = [*archive.getnames(), *zipped.namelist()]
    assert any(name.endswith("sources/disgenet.py") for name in names)
    assert [
        name for name in names if "third_party" in name or "disgenet_v7" in name or "enrichr_term_ids" in name
    ] == []


@pytest.mark.skipif(not DATABASE.exists(), reason="the DisGeNET v7.0 SQLite release is not available")
def test_derivation_reproduces_the_committed_files(tmp_path: Path) -> None:
    module = _script("derive_disgenet")
    assert file_digests(DATABASE)[0] == module.DATABASE_SHA256
    committed = (
        pd.read_csv(DATA / name, sep="\t", dtype=str, keep_default_na=False) for name in (PAIRS_FILE, DISEASES_FILE)
    )
    for name, frame, expected in zip((PAIRS_FILE, DISEASES_FILE), module.derive(DATABASE), committed, strict=True):
        # Compared as text: gzip bytes depend on the zlib build, the table does not.
        written = tmp_path / name.removesuffix(".gz")
        module.write_table(frame, written)
        pd.testing.assert_frame_equal(pd.read_csv(written, sep="\t", dtype=str, keep_default_na=False), expected)


def test_old_enrichr_ids_map_to_ids_of_the_release() -> None:
    table = pd.read_csv(DATA / "enrichr_term_ids.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert table["enrichr_term_id"].is_unique
    assert table["enrichr_term_id"].str.startswith("ENRICHR_DisGeNET__").all()
    known = read_tables(DATA / PAIRS_FILE, DATA / DISEASES_FILE).diseases["disease_id"]
    mapped = table[table["term_id"] != ""]
    assert set(mapped["term_id"]) <= set("DISGENET__" + known)
    assert (mapped["match"] != "").all()
    crohn = table.set_index("enrichr_term_id").loc["ENRICHR_DisGeNET__Crohn_Disease"]
    assert (crohn["term_id"], crohn["match"]) == ("DISGENET__C0010346", "exact")


def test_id_mapping_never_guesses() -> None:
    module = _script("map_disgenet_ids")
    old = pd.DataFrame({"term_id": ["O1", "O2", "O3", "O4"], "original_name": ["Gout", "Beta-x", "Two way", "New"]})
    new = pd.DataFrame({"name": ["GOUT", "Beta x", "Two-way", "Two, way"], "disease_id": ["C1", "C2", "C3", "C4"]})
    table = module.map_ids(old, new)
    assert table["term_id"].tolist() == ["DISGENET__C1", "DISGENET__C2", "", ""]
    assert table["match"].tolist() == ["exact", "punctuation", "", ""]
