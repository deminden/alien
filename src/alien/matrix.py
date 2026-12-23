"""``alien build-all``: several presets for several gene namespaces, one build directory per preset."""

from __future__ import annotations

import logging
from collections.abc import Sequence
from pathlib import Path
from typing import Any, Final

import pandas as pd

from .config import is_preset_name, read_layer
from .errors import ConfigError
from .io.tables import write_table
from .library import load
from .outputs import sha256_file
from .pipeline import BuildOptions, build, fetch

LOGGER = logging.getLogger("alien")
DEFAULT_PRESETS: Final = ("pathways", "function_location", "disease_phenotype", "cancer_programs")
BUILDS_TABLE: Final = "builds.tsv"
BUILDS_COLUMNS: Final = ("preset", "namespace", "gmt", "n_terms", "n_genes", "sha256")


def joined_targets(paths: Sequence[Path]) -> list[dict[str, Any]]:
    """The ``targets`` of every file, in order; anything else in such a file is an error."""
    targets: list[dict[str, Any]] = []
    for path in paths:
        layer = read_layer(path)
        if set(layer) != {"targets"} or not isinstance(layer["targets"], list):
            raise ConfigError(f"{path} must hold a targets: list and nothing else.")
        targets += layer["targets"]
    return targets


def _overlay(targets: list[dict[str, Any]], decide: str | None) -> dict[str, Any]:
    overlay: dict[str, Any] = {"targets": targets} if targets else {}
    if decide is not None:
        overlay["filtering"] = {"decision_namespace": decide}
    return overlay


def build_all(
    presets: Sequence[str],
    target_files: Sequence[Path],
    outdir: Path,
    *,
    decide: str | None = None,
    lock_dir: Path | None = None,
    options: BuildOptions | None = None,
) -> pd.DataFrame:
    """Build every preset with every target; returns (and writes as ``builds.tsv``) one row per GMT.

    ``options`` are those of :func:`alien.build`; the overrides, lock and output directory are set here.
    """
    names = list(presets) or list(DEFAULT_PRESETS)
    if unknown := [name for name in names if not is_preset_name(name)]:
        raise ConfigError(f"Not a bundled preset: {', '.join(unknown)}. `alien presets` lists them.")
    overlay = _overlay(joined_targets(target_files), decide)
    locks = lock_dir if lock_dir is not None else outdir / "locks"
    rows = []
    for name in names:
        LOGGER.info("Building %s", name)
        lock = locks / f"{name}.lock.json"
        chosen = BuildOptions() if options is None else options.copy()
        chosen["overrides"], chosen["lock"] = [overlay], lock
        if not chosen.get("frozen"):
            fetch(name, **chosen)
        chosen["outdir"], chosen["frozen"] = outdir / name, True
        result = build(name, **chosen)
        library = load(result.outdir)
        rows += [
            (
                name,
                namespace,
                path.relative_to(outdir).as_posix(),
                len(library.namespaces[namespace]),
                len(library.genes(namespace)),
                sha256_file(path),
            )
            for namespace, path in result.gmt_paths.items()
        ]
    table = pd.DataFrame(rows, columns=list(BUILDS_COLUMNS))
    write_table(table, outdir / BUILDS_TABLE)
    return table
