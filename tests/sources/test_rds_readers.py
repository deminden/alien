"""pyreadr and rdata read the same tables (run where pyreadr is installed, e.g. with bioalien[fast])."""

from __future__ import annotations

from pathlib import Path

import pytest

from alien.sources import msigdb
from sources.test_msigdb import _write_tiny_rds_release

pytest.importorskip("pyreadr")


def test_readers_agree_on_every_file_of_a_release(tmp_path: Path) -> None:
    for path in _write_tiny_rds_release(tmp_path):
        assert msigdb.read_rds_frame(path).equals(msigdb._read_rds_rdata(path)), path.name
