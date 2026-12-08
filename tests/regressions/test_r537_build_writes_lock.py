"""C11: a build wrote no lock, so an output could not be rebuilt from the same bytes unless `alien fetch` had been run
first. Builds now write metadata/alien.lock.json with what they used."""

from __future__ import annotations

import json
from pathlib import Path

from alien import build
from alien.cache import LockFile, ResourceCache

from conftest import MiniWorld


def test_build_writes_the_lock_it_used(mini_world: MiniWorld) -> None:
    gmt = mini_world.gmt("lib.gmt", {"A": ["G1", "G2", "G3"]})
    result = build(config=mini_world.config(gmt))
    lock_path = result.outdir / "metadata" / "alien.lock.json"
    lock = LockFile.load(lock_path)
    assert json.loads(lock_path.read_text())["lock_version"] == lock.to_dict()["lock_version"]
    rebuilt = build(
        config=mini_world.config(gmt, project={"outdir": str(mini_world.root / "again")}),
        frozen=True,
        lock=lock_path,
    )
    assert (rebuilt.outdir / "gmt" / "mini.gmt").read_bytes() == (result.outdir / "gmt" / "mini.gmt").read_bytes()


def test_used_lock_holds_only_what_was_served(tmp_path: Path) -> None:
    cache = ResourceCache(tmp_path)
    cache.lock.resolutions["other"] = "x"
    assert cache.resolve("enrichr:library:A:", lambda: "A_2025") == "A_2025"
    assert cache.used_lock().resolutions == {"enrichr:library:A:": "A_2025"}


def test_unfrozen_build_updates_an_explicit_lock(mini_world: MiniWorld) -> None:
    gmt = mini_world.gmt("lib.gmt", {"A": ["G1", "G2", "G3"]})
    lock_path = mini_world.root / "explicit.lock.json"
    build(config=mini_world.config(gmt), lock=lock_path)
    assert LockFile.load(lock_path).to_dict()["lock_version"]
    assert lock_path.exists()
