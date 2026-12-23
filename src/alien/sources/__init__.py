"""Gene-set sources: a registry of loaders that each return the canonical membership table.

Built-in loaders register themselves with :func:`register`. A project can add its own source without
forking ALIEN: publish a callable ``load(options: dict, cache: ResourceCache) -> DataFrame`` under the
``alien.sources`` entry-point group and configure it as ``{type: plugin, plugin: <entry-point name>,
options: {...}}``.
"""

from __future__ import annotations

import hashlib
import logging
from importlib.metadata import entry_points
from pathlib import Path
from typing import Any

import pandas as pd

from ..cache import ResourceCache
from ..config.schema import AlienConfig, PluginSource
from ..diagnostics import warn
from ..errors import ConfigError, SourceError, TermIdCollisionError
from ..io.tables import write_table
from ..model import FAMILY_RENAMES
from ..schema import CANONICAL_COLUMNS, TERM_ID_COLLISION_COLUMNS, TERM_ID_IDENTITY_COLUMNS
from . import disgenet, enrichr, local, msigdb  # noqa: F401  (importing them registers the built-in loaders)
from .frames import concat_memberships, empty_memberships
from .registry import SourcePlugin, loader_for, register, registered_types

LOGGER = logging.getLogger("alien")
ENTRY_POINT_GROUP = "alien.sources"


@register("plugin")
def load_plugin(spec: PluginSource, cache: ResourceCache) -> pd.DataFrame:
    matches = [ep for ep in entry_points(group=ENTRY_POINT_GROUP) if ep.name == spec.plugin]
    if not matches:
        raise ConfigError(
            f"No source plugin named {spec.plugin!r} is installed (entry-point group {ENTRY_POINT_GROUP})."
        )
    plugin: SourcePlugin = matches[0].load()
    frame = plugin(dict(spec.options), cache)
    if not isinstance(frame, pd.DataFrame):
        raise SourceError(f"Source plugin {spec.plugin!r} did not return a DataFrame.")
    return check_plugin_frame(frame, spec)


#: Columns every membership row needs, after the source config's defaults are applied.
PLUGIN_KEY_COLUMNS = ("term_id", "gene_symbol", "source_tag", "family")


def check_plugin_frame(frame: pd.DataFrame, spec: PluginSource) -> pd.DataFrame:
    """A plugin's rows as canonical memberships, or a SourceError naming what breaks the contract."""
    name = spec.plugin
    unknown = sorted(set(frame.columns) - set(CANONICAL_COLUMNS))
    if unknown:
        raise SourceError(f"Source plugin {name!r} returned columns that are not canonical: {', '.join(unknown)}.")
    frame = concat_memberships([frame])
    for column, default in (("source_tag", spec.source_tag), ("family", spec.family)):
        if default:
            frame[column] = frame[column].where(frame[column].astype(str).str.strip().ne(""), default)
    for column in CANONICAL_COLUMNS:
        bad = frame[column].map(lambda value: not isinstance(value, str))
        if bad.any():
            raise SourceError(f"Source plugin {name!r}: column {column} holds non-string values; convert them.")
    for column in PLUGIN_KEY_COLUMNS:
        empty = frame[column].str.strip().eq("")
        if empty.any():
            hint = f" (or set {column} in the source config)" if column in {"source_tag", "family"} else ""
            raise SourceError(f"Source plugin {name!r}: {int(empty.sum())} row(s) have no {column}{hint}.")
    return frame


def load_source_memberships(config: AlienConfig, cache: ResourceCache) -> pd.DataFrame:
    """Load every enabled source into one canonical membership table."""
    memberships = concat_memberships([loader_for(spec.type)(spec, cache) for spec in config.sources if spec.enabled])
    if memberships.empty:
        raise SourceError("No source gene-set memberships were loaded.")
    old = memberships["family"].isin(list(FAMILY_RENAMES))
    if old.any():
        names = ", ".join(sorted(set(memberships.loc[old, "family"])))
        warn("Source rows use the deprecated family name(s) %s; they are read as the current name(s).", names)
        memberships.loc[old, "family"] = memberships.loc[old, "family"].map(FAMILY_RENAMES)
    return memberships


SAMPLE_SYMBOLS = 12


def _distinct(values: pd.Series) -> list[str]:
    return sorted({str(value) for value in values if str(value)})


def _n_distinct(values: pd.Series) -> int:
    return len(_distinct(values))


def _sample(values: pd.Series) -> str:
    return ";".join(_distinct(values)[:SAMPLE_SYMBOLS])


def _identity_counts(working: pd.DataFrame, columns: list[str]) -> pd.DataFrame:
    identity = working[["term_id", *columns]].drop_duplicates()
    return identity.groupby("term_id", sort=False).size().rename("n_identities_for_term").reset_index()


def term_id_collision_audit(memberships: pd.DataFrame) -> pd.DataFrame:
    """Rows describing each distinct identity behind a term_id that more than one identity uses."""
    columns = [column for column in TERM_ID_IDENTITY_COLUMNS if column in memberships.columns]
    audit_columns = [
        c
        for c in TERM_ID_COLLISION_COLUMNS
        if c not in ("action", "resolved_term_id") and (c in columns or c not in TERM_ID_IDENTITY_COLUMNS)
    ]
    working = (
        memberships.reindex(columns=list(dict.fromkeys(["term_id", "gene_symbol", *columns]))).fillna("").astype(str)
    )
    counts = _identity_counts(working, columns)
    collided = set(counts.loc[counts["n_identities_for_term"] > 1, "term_id"])
    if not collided:
        return pd.DataFrame(columns=audit_columns)
    grouped = (
        working[working["term_id"].isin(collided)]
        .groupby(["term_id", *columns], dropna=False, sort=False)
        .agg(
            n_rows=("gene_symbol", "size"),
            n_gene_symbols=("gene_symbol", _n_distinct),
            sample_gene_symbols=("gene_symbol", _sample),
        )
        .reset_index()
        .merge(counts, on="term_id", how="left")
        .sort_values(["term_id", *columns], kind="mergesort")
        .reset_index(drop=True)
    )
    grouped["collision_identity_id"] = grouped.groupby("term_id").cumcount() + 1
    return grouped[audit_columns]


def _suffix(values: list[str]) -> str:
    return hashlib.sha1("\x1f".join(values).encode("utf-8")).hexdigest()[:8]


def _renamed_ids(audit: pd.DataFrame) -> list[str]:
    """New term IDs: the first identity of each colliding ID keeps it, the others get ``__<hash>`` of their source
    tag and original name (all identity fields when those two do not tell them apart)."""
    columns = [c for c in TERM_ID_IDENTITY_COLUMNS if c in audit.columns]
    records = audit.reset_index(drop=True).astype(str)
    rows = records.to_dict("records")
    short = pd.Series([_suffix([row.get("source_tag", ""), row.get("original_name", "")]) for row in rows])
    full = pd.Series([_suffix([row.get(c, "") for c in columns]) for row in rows])
    # Identities of one term ID whose short hashes coincide need the full-identity hash.
    clash = short.groupby(records["term_id"]).transform(lambda hashes: hashes.duplicated(keep=False))
    keeps = records["collision_identity_id"].astype(int) == 1
    suffix = full.where(clash.astype(bool), short)
    return [t if keep else f"{t}__{h}" for t, keep, h in zip(records["term_id"], keeps, suffix, strict=True)]


def _apply_renames(memberships: pd.DataFrame, audit: pd.DataFrame) -> pd.DataFrame:
    columns = [c for c in TERM_ID_IDENTITY_COLUMNS if c in audit.columns and c in memberships.columns]
    changes = audit[audit["resolved_term_id"] != audit["term_id"]]
    if changes.empty:
        return memberships
    keys = ["term_id", *columns]
    lookup = changes[[*keys, "resolved_term_id"]].astype(str)
    working = memberships.reset_index(drop=True)
    probe = working.reindex(columns=keys).fillna("").astype(str)
    merged = probe.merge(lookup, on=keys, how="left")
    new_ids = merged["resolved_term_id"].fillna("")
    working = working.copy()
    working["term_id"] = working["term_id"].where(new_ids.eq("").to_numpy(), new_ids.to_numpy())
    return working


def check_term_id_collisions(
    memberships: pd.DataFrame,
    action: str,
    metadata_dir: Path,
    report_metadata_dir: Path,
    warnings: list[str] | None = None,  # unused; warnings go through alien.diagnostics.warn
) -> pd.DataFrame:
    """Write term_id_collisions.tsv when term IDs collide; rename, raise or warn per ``action``.

    Returns the memberships, with colliding identities given distinct term IDs for action ``rename``.
    """
    audit = term_id_collision_audit(memberships)
    if audit.empty:
        return memberships
    audit = audit.assign(action=action)
    audit["resolved_term_id"] = _renamed_ids(audit) if action == "rename" else audit["term_id"]
    name = "term_id_collisions.tsv"
    write_table(audit, metadata_dir / name)
    message = (
        f"Detected {len(audit)} conflicting term/source identities across {audit['term_id'].nunique()} "
        "term_id value(s)."
    )
    if action == "error":
        raise TermIdCollisionError(
            f"{message} See {report_metadata_dir / name}. Use term_id_collisions.action 'rename' to keep both, "
            "rename or prefix the colliding term IDs, or choose 'warn'/'merge' to combine them."
        )
    if action == "rename":
        renamed = int((audit["resolved_term_id"] != audit["term_id"]).sum())
        LOGGER.info("%s Kept them apart by renaming %d; see metadata/%s.", message, renamed, name)
        return _apply_renames(memberships, audit)
    message = f"{message} See metadata/{name}."
    warn("%s Continuing because term_id_collisions.action is %r.", message, action)
    return memberships


_MOVED = {
    "build_hgnc_maps": ("alien.resources.hgnc", "build_hgnc_maps"),
    "read_output_genes": ("alien.resources.output_genes", "read_gene_id_list"),
    "gencode_annotation_url": ("alien.resources.annotation", "gencode_annotation_url"),
    "resolve_enrichr_library": ("alien.sources.enrichr", "resolve_enrichr_library"),
    "read_symbol_gmt_source": ("alien.sources.local", "read_symbol_gmt"),
    "read_canonical_memberships": ("alien.sources.local", "read_canonical_memberships"),
    "read_msigdb_like_table": ("alien.sources.msigdb", "read_msigdb_like_table"),
}


def __getattr__(name: str) -> Any:
    """Deprecated 0.1.x import paths; removed in 0.3."""
    if name in _MOVED:
        import importlib  # noqa: PLC0415
        import warnings  # noqa: PLC0415

        module, attribute = _MOVED[name]
        warnings.warn(f"alien.sources.{name} moved to {module}.{attribute}.", DeprecationWarning, stacklevel=2)
        return getattr(importlib.import_module(module), attribute)
    raise AttributeError(f"module 'alien.sources' has no attribute {name!r}")


__all__ = [
    "CANONICAL_COLUMNS",
    "check_term_id_collisions",
    "empty_memberships",
    "load_source_memberships",
    "register",
    "registered_types",
    "term_id_collision_audit",
]
