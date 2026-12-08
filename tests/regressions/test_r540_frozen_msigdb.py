"""D2: with the archive deleted and the release extracted, a frozen build skipped MSigDB verification entirely, so a
changed RDS file went unnoticed. The extracted files a build reads are now pinned in the lock."""

from __future__ import annotations

from pathlib import Path

import pytest

from alien.cache import LockFile, ResourceCache
from alien.errors import ResourceError
from alien.sources.msigdb import load_msigdb_remote
from sources.test_msigdb import _tiny_release_spec


def _locked(tmp_path: Path) -> LockFile:
    cache = ResourceCache(tmp_path, lock=LockFile(path=tmp_path / "alien.lock.json"))
    load_msigdb_remote(_tiny_release_spec(tmp_path), cache)
    cache.lock.save()
    return LockFile.load(tmp_path / "alien.lock.json")


def test_extracted_files_are_pinned(tmp_path: Path) -> None:
    lock = _locked(tmp_path)
    pinned = [key for key in lock.resources if key.startswith("msigdb:msigdb.test.zip:")]
    assert "msigdb:msigdb.test.zip:msigdb.test.summary.rds" in pinned
    assert len(pinned) >= 2


def test_frozen_build_without_the_archive_detects_a_changed_rds(tmp_path: Path) -> None:
    lock = _locked(tmp_path)
    spec = _tiny_release_spec(tmp_path)
    (tmp_path / "remote" / "msigdb.test.zip").unlink()
    frozen = ResourceCache(tmp_path, frozen=True, lock=lock)
    load_msigdb_remote(spec, frozen)  # unchanged files pass
    release = tmp_path / "remote" / "msigdb.test"
    rds = next(p for p in sorted(release.rglob("*.rds")) if "summary" not in p.name)
    rds.write_bytes(rds.read_bytes() + b"\0")
    with pytest.raises(ResourceError, match="differs"):
        load_msigdb_remote(spec, ResourceCache(tmp_path, frozen=True, lock=lock))
