"""D3: a killed build left `.<outdir>.staging-*` behind for good, and two builds could target one outdir at once."""

from __future__ import annotations

import os
import time

import pytest
from filelock import FileLock

from alien import build
from alien.errors import OutputDirectoryError

from conftest import MiniWorld


def test_stale_staging_is_removed_and_fresh_staging_kept(mini_world: MiniWorld) -> None:
    gmt = mini_world.gmt("lib.gmt", {"A": ["G1", "G2", "G3"]})
    outdir = mini_world.root / "out"
    stale = mini_world.root / ".out.staging-dead"
    fresh = mini_world.root / ".out.staging-running-old-version"
    for path in (stale, fresh):
        path.mkdir()
    old = time.time() - 2 * 3600
    os.utime(stale, (old, old))
    build(config=mini_world.config(gmt))
    assert outdir.is_dir()
    assert not stale.exists()
    assert fresh.exists()


def test_second_build_on_one_outdir_fails_fast(mini_world: MiniWorld) -> None:
    gmt = mini_world.gmt("lib.gmt", {"A": ["G1", "G2", "G3"]})
    with FileLock(str(mini_world.root / ".out.lock")), pytest.raises(OutputDirectoryError, match="Another ALIEN build"):
        build(config=mini_world.config(gmt))
