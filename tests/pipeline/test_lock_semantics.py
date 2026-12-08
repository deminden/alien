"""D5: what happens when configs share one lock file, or keep separate locks over one source directory."""

from __future__ import annotations

import json
from typing import Any

import pytest

from alien import build, fetch
from alien.cache import LockFile
from alien.errors import ResourceError

from conftest import FakeServer, MiniWorld

INDEX = "https://example.test/enrichr/datasetStatistics"
LIBRARY = "https://example.test/enrichr/geneSetLibrary?mode=text&libraryName={library}"


def _serve(server: FakeServer, body: str = "T\tdesc\tG1\tG2\tG3\n") -> None:
    server.routes[INDEX] = json.dumps({"statistics": [{"libraryName": n} for n in ("LIB_A_2025", "LIB_B_2025")]})
    for name in ("LIB_A_2025", "LIB_B_2025"):
        server.routes[LIBRARY.format(library=name)] = body


def _config(world: MiniWorld, library: str, outdir: str) -> dict[str, Any]:
    cfg = world.config(world.gmt("unused.gmt", {"X": ["G1"]}), project={"outdir": str(world.root / outdir)})
    cfg["sources"] = [
        {
            "type": "enrichr_remote",
            "dataset_statistics_endpoint": INDEX,
            "library_download_endpoint": LIBRARY,
            "libraries": [{"name": library, "source_tag": library[:5]}],
        }
    ]
    return cfg


def test_configs_sharing_one_lock_accumulate_pins(mini_world: MiniWorld, fake_http: FakeServer) -> None:
    _serve(fake_http)
    lock = mini_world.root / "alien.lock.json"
    fetch(_config(mini_world, "LIB_A_2025", "a"), lock=lock)
    fetch(_config(mini_world, "LIB_B_2025", "b"), lock=lock)
    keys = set(LockFile.load(lock).resources)
    assert {"enrichr:LIB_A_2025", "enrichr:LIB_B_2025"} <= keys
    for library, outdir in (("LIB_A_2025", "a"), ("LIB_B_2025", "b")):
        build(_config(mini_world, library, outdir), frozen=True, lock=lock)


def test_separate_locks_over_one_source_dir_detect_a_changed_file(mini_world: MiniWorld, fake_http: FakeServer) -> None:
    _serve(fake_http)
    lock_a, lock_b = mini_world.root / "a.lock.json", mini_world.root / "b.lock.json"
    fetch(_config(mini_world, "LIB_A_2025", "a"), lock=lock_a)
    # Another project refreshed the shared cached library (as `alien fetch --force-download` would) and locked it.
    cached = next(mini_world.source_dir.rglob("LIB_A_2025.gmt"))
    cached.write_text("T\tdesc\tG1\tG2\tG4\n", encoding="utf-8")
    fetch(_config(mini_world, "LIB_A_2025", "b"), lock=lock_b)
    with pytest.raises(ResourceError, match="enrichr:LIB_A_2025"):
        build(_config(mini_world, "LIB_A_2025", "a"), frozen=True, lock=lock_a)
    build(_config(mini_world, "LIB_A_2025", "b"), frozen=True, lock=lock_b)
