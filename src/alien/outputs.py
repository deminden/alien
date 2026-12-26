"""The output-directory contract: staging, output modes, MANIFEST.json and verification."""

from __future__ import annotations

import gzip
import hashlib
import logging
import shutil
import time
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path
from typing import Final

from filelock import FileLock, Timeout

from .errors import OutputDirectoryError
from .io.atomic import atomic_dir_swap, atomic_write_json, unique_sibling
from .output_files import OUTPUT_FILES

LOGGER = logging.getLogger("alien")
MANIFEST_NAME: Final = "MANIFEST.json"
#: Staging directories older than this, left by a killed build, are removed when the next build starts.
STALE_STAGING_SECONDS: Final = 3600
FAILED_DIR: Final = "failed"
OUTPUT_MODES: Final = ("full", "minimal", "gmt")
LEGACY_TOP_LEVEL: Final = frozenset({"gmt", "metadata", "qc", FAILED_DIR})
#: Files kept by ``--output-mode minimal`` besides the GMTs, taken from the output catalogue in alien.schema.
MINIMAL_FILES: Final = tuple(
    output.path
    for output in OUTPUT_FILES
    if "minimal" in output.modes and not output.path.startswith("gmt/") and output.path != "MANIFEST.json"
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def is_alien_output_dir(path: Path) -> bool:
    """True when ``path`` is absent, empty, or looks like an earlier ALIEN build."""
    if not path.exists():
        return True
    if not path.is_dir():
        return False
    entries = {entry.name for entry in path.iterdir()}
    return not entries or MANIFEST_NAME in entries or entries <= LEGACY_TOP_LEVEL


def selected_files(root: Path, mode: str) -> list[str]:
    """Relative paths kept for an output mode."""
    gmts = sorted(path.relative_to(root).as_posix() for path in (root / "gmt").glob("*.gmt"))
    if mode == "gmt":
        return gmts
    if mode == "minimal":
        return gmts + [name for name in MINIMAL_FILES if (root / name).exists()]
    return sorted(path.relative_to(root).as_posix() for path in root.rglob("*") if path.is_file())


def prune_to_mode(root: Path, mode: str) -> None:
    keep = set(selected_files(root, mode))
    for path in sorted(root.rglob("*"), reverse=True):
        rel = path.relative_to(root).as_posix()
        if path.is_file() and rel not in keep:
            path.unlink()
        elif path.is_dir() and not any(path.iterdir()):
            path.rmdir()


def _is_header_only(path: Path) -> bool:
    with path.open("rb") as raw:
        compressed = raw.read(2) == b"\x1f\x8b"
    opener = gzip.open if compressed else open
    with opener(path, "rt", encoding="utf-8") as handle:
        return sum(1 for _, _line in zip(range(2), handle, strict=False)) <= 1


def drop_empty_tables(root: Path) -> list[str]:
    """Delete tables with a header and no rows; return their relative paths for the manifest."""
    empty = []
    for path in sorted(root.rglob("*.tsv*")):
        if path.is_file() and path.name.endswith((".tsv", ".tsv.gz")) and _is_header_only(path):
            empty.append(path.relative_to(root).as_posix())
            path.unlink()
    return empty


def write_manifest(
    root: Path, *, mode: str, alien_version: str, schema_version: int, empty_tables: list[str] | None = None
) -> Path:
    files = {
        rel: {"sha256": sha256_file(root / rel), "size": (root / rel).stat().st_size}
        for rel in selected_files(root, "full")
    }
    manifest = {
        "tool": "ALIEN",
        "alien_version": alien_version,
        "output_schema_version": schema_version,
        "output_mode": mode,
        "files": files,
        "empty_tables": sorted(empty_tables or []),
    }
    path = root / MANIFEST_NAME
    atomic_write_json(path, manifest)
    return path


def remove_stale_staging(outdir: Path, max_age_seconds: float = STALE_STAGING_SECONDS) -> list[Path]:
    """Delete staging directories of ``outdir`` older than ``max_age_seconds``; call it holding :func:`output_lock`."""
    if not outdir.parent.exists():
        return []
    now = time.time()
    stale = [
        path
        for path in sorted(outdir.parent.glob(f".{outdir.name}.staging-*"))
        if path.is_dir() and now - path.stat().st_mtime > max_age_seconds
    ]
    for path in stale:
        LOGGER.info("Removing stale staging directory %s", path)
        shutil.rmtree(path, ignore_errors=True)
    return stale


@contextmanager
def output_lock(outdir: Path) -> Iterator[None]:
    """Hold ``outdir`` for one build: a second build targeting it fails at once instead of interleaving."""
    outdir.parent.mkdir(parents=True, exist_ok=True)
    lock = FileLock(str(outdir.parent / f".{outdir.name}.lock"))
    try:
        lock.acquire(timeout=0)
    except Timeout:
        raise OutputDirectoryError(
            f"Another ALIEN build is writing to {outdir}; wait for it or choose another --outdir."
        ) from None
    try:
        remove_stale_staging(outdir)
        yield
    finally:
        lock.release()


@dataclass
class StagedOutput:
    """A build that writes into a hidden sibling directory and is swapped into place on success."""

    outdir: Path
    force: bool = False
    staging: Path = field(init=False)

    def __post_init__(self) -> None:
        if not self.force and not is_alien_output_dir(self.outdir):
            raise OutputDirectoryError(
                f"Refusing to overwrite {self.outdir}: it is not empty and has no ALIEN {MANIFEST_NAME}. "
                "Choose another --outdir or pass --force."
            )
        self.staging = unique_sibling(self.outdir, "staging")

    @property
    def failed_dir(self) -> Path:
        return self.outdir / FAILED_DIR

    def commit(self) -> None:
        if self.outdir.exists() and not self.outdir.is_dir():
            self.outdir.unlink()
        atomic_dir_swap(self.staging, self.outdir)

    def fail(self) -> Path:
        """Keep the staged diagnostics under ``outdir/failed`` and leave any previous build intact."""
        self.outdir.mkdir(parents=True, exist_ok=True)
        if self.failed_dir.exists():
            shutil.rmtree(self.failed_dir)
        self.staging.replace(self.failed_dir)
        return self.failed_dir

    def discard(self) -> None:
        shutil.rmtree(self.staging, ignore_errors=True)


def _valid_file_record(entry: object) -> bool:
    if not isinstance(entry, dict) or not isinstance(entry.get("sha256"), str):
        return False
    size = entry.get("size")
    # JSON true and false compare equal to the sizes of one-byte and empty files.
    return isinstance(size, int) and not isinstance(size, bool) and size >= 0


def verify_output_dir(root: Path) -> list[str]:
    """Problems found re-hashing ``root`` against its MANIFEST.json (empty when everything matches)."""
    import json  # noqa: PLC0415

    manifest_path = root / MANIFEST_NAME
    if not manifest_path.exists():
        return [f"{manifest_path} does not exist"]
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        return [f"{manifest_path} is unreadable: {exc}"]
    files = manifest.get("files") if isinstance(manifest, dict) else None
    if not isinstance(files, dict):
        return [f"{manifest_path} must contain a 'files' object"]
    problems = []
    for rel, entry in sorted(files.items()):
        if not _valid_file_record(entry):
            problems.append(f"{MANIFEST_NAME}: invalid file record for {rel!r}")
            continue
        path = root / rel
        if not path.is_file():
            problems.append(f"missing: {rel}")
        elif path.stat().st_size != entry["size"] or sha256_file(path) != entry["sha256"]:
            problems.append(f"changed: {rel}")
    listed = set(files) | {MANIFEST_NAME}
    for path in sorted(root.rglob("*")):
        rel = path.relative_to(root).as_posix()
        if path.is_file() and rel not in listed and not rel.startswith(f"{FAILED_DIR}/"):
            problems.append(f"unexpected: {rel}")
    return problems
