from __future__ import annotations

from alien.cache import LockFile
from alien.cli import lock_summary


def test_fetch_summary_lists_each_pinned_resource() -> None:
    lock = LockFile(
        resources={
            "hgnc:complete_set": {"url": "https://example.test/hgnc.txt", "sha256": "ab" * 32, "size": 4_000_000},
            "msigdb:x.zip:x.rds": {
                "url": "https://example.test/x.zip#x.rds",
                "sha256": "cd" * 32,
                "scope": "extracted",
            },
        }
    )
    lines = lock_summary(lock)
    assert lines[0].startswith("resource")
    assert "4.0 MB" in lines[1] and "abababababab" in lines[1] and lines[1].endswith("https://example.test/hgnc.txt")
    assert lines[2].startswith("msigdb:x.zip:x.rds")
