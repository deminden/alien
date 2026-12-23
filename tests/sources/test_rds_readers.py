"""ALIEN's RDS reader and rdata give the same tables, and rdata takes what the reader does not cover."""

from __future__ import annotations

import logging
from pathlib import Path

import pytest

from alien.io.rds import UnsupportedRds, read_rds_table
from alien.sources import msigdb
from io_fixtures.rds_bytes import HEADER, frame_bytes, strings, write_rds
from sources.test_msigdb import _write_tiny_rds_release


def test_readers_agree(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    columns = {"gs_name": strings("A", "A"), "gene": strings("Sjögren", None), "url": strings("", "x")}
    path = write_rds(tmp_path / "t.rds", HEADER + frame_bytes(columns))
    own = read_rds_table(path).fillna("").astype(str)
    assert own.equals(msigdb._read_rds_rdata(path).reset_index(drop=True))  # rdata counts rows from 1, as R does
    monkeypatch.setattr(msigdb, "_read_rds_rdata", lambda _: pytest.fail("rdata is not needed here"))
    assert msigdb.read_rds_frame(path).equals(own)


def test_an_uncovered_layout_falls_back_to_rdata(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    path = _write_tiny_rds_release(tmp_path)[0]  # rdata's writer stores the row names as an ALTREP sequence
    with pytest.raises(UnsupportedRds, match="R type 238"):
        read_rds_table(path)
    with caplog.at_level(logging.INFO, logger="alien"):
        assert msigdb.read_rds_frame(path).equals(msigdb._read_rds_rdata(path))
    assert "with rdata (R type 238)" in caplog.text
