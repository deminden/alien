"""Load everything one preset build maps with, without writing outputs: for validation measurements.

Usage from another script in this directory::

    from world import load_world, outcome_frame
    world = load_world("pathways", source_dir=..., lock=..., overrides=[...])
    keys = world.keys()
    frame = outcome_frame(keys, world.resolve_keys(target_name, keys))
"""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from alien.config.schema import AlienConfig
from alien.mapping.project import Memberships, _guards, _ncbi_allowed, target_context
from alien.mapping.resolver import MappingContext, MappingOutcome, resolve
from alien.model import Target
from alien.pipeline import _withdrawn, make_cache, resolve_build_config
from alien.resources.annotation import prepare_targets
from alien.resources.ensembl_archive import build_archive_resolver
from alien.resources.hgnc import HgncMaps, build_hgnc_maps, load_hgnc_table
from alien.resources.ncbi import NcbiMaps, load_ncbi_maps
from alien.sources import check_term_id_collisions, load_source_memberships

PRESETS = ("pathways", "function_location", "disease_phenotype", "cancer_programs", "cell_line_signatures")


@dataclass
class World:
    config: AlienConfig
    memberships: pd.DataFrame
    hgnc_table: pd.DataFrame
    hgnc: HgncMaps
    ncbi: NcbiMaps
    targets: list[Target]
    contexts: dict[str, MappingContext] = field(default_factory=dict)

    def keys(self) -> pd.DataFrame:
        """Distinct mapping keys with the memberships and terms behind each, per source tag."""
        members = Memberships(self.memberships)
        frame = pd.DataFrame(
            {
                "symbol": members.symbols,
                "source_ensembl": members.source_stable,
                "ncbi_allowed": _ncbi_allowed(members, self.config, self.ncbi),
                "guarded": _guards(members, self.config),
                "source_tag": members.rows["source_tag"].to_numpy(),
                "term_id": members.term_ids,
            }
        )
        keys = ["symbol", "source_ensembl", "ncbi_allowed", "guarded", "source_tag"]
        grouped = frame.groupby(keys, sort=True).agg(memberships=("term_id", "size"), terms=("term_id", "nunique"))
        return grouped.reset_index()

    def resolve_keys(
        self, target: str, keys: pd.DataFrame, context: MappingContext | None = None
    ) -> list[MappingOutcome]:
        ctx = context or self.contexts[target]
        open_ctx = replace(ctx, symbol_options=replace(ctx.options, min_alias_length=1))
        cache: dict[tuple[Any, ...], MappingOutcome] = {}
        out = []
        columns = (keys["symbol"], keys["source_ensembl"], keys["ncbi_allowed"], keys["guarded"])
        for s, e, a, g in zip(*columns, strict=True):
            key = (str(s), str(e), bool(a), bool(g))
            if key not in cache:
                cache[key] = resolve(key[:3], ctx if g else open_ctx)
            out.append(cache[key])
        return out


def load_world(
    preset: str, *, source_dir: Path, lock: Path, overrides: Sequence[Path] = (), archive: bool = True
) -> World:
    config = resolve_build_config(preset, overrides=list(overrides), source_dir=source_dir)
    cache = make_cache(config, preset, {"frozen": True, "lock": lock})
    memberships = load_source_memberships(config, cache)
    scratch = Path(cache.root) / ".validation_scratch"
    memberships = check_term_id_collisions(memberships, config.term_id_collisions.action, scratch, scratch, [])
    hgnc_table = load_hgnc_table(cache, config.hgnc)
    hgnc = build_hgnc_maps(hgnc_table, _withdrawn(config, cache))
    ncbi = load_ncbi_maps(config.ncbi_gene, cache)
    targets = prepare_targets(config.targets, cache, [])
    resolver = build_archive_resolver(config.ensembl_archive, cache) if archive else None
    world = World(config, memberships, hgnc_table, hgnc, ncbi, targets)
    world.contexts = {t.name: target_context(t, config, hgnc, ncbi, resolver) for t in targets}
    return world


def outcome_frame(keys: pd.DataFrame, outcomes: list[MappingOutcome]) -> pd.DataFrame:
    return keys.assign(
        status=[o.status.value for o in outcomes],
        ensembl_id=[o.ensembl_id for o in outcomes],
        current_symbol=[o.current_symbol for o in outcomes],
        mapped=np.asarray([o.status.is_mapped for o in outcomes], dtype=bool),
    )


def parser(description: str) -> argparse.ArgumentParser:
    """Common arguments: the review_run cache, the locks directory, and an optional target overlay."""
    p = argparse.ArgumentParser(description=description)
    p.add_argument("--source-dir", type=Path, required=True)
    p.add_argument("--locks", type=Path, required=True, help="Directory with <preset>[.<suffix>].lock.json")
    p.add_argument("--override", type=Path, default=None, help="Target overlay (for example the v29 target)")
    p.add_argument("--lock-suffix", default="", help="Lock name suffix, e.g. 'v29' for <preset>.v29.lock.json")
    p.add_argument("--presets", nargs="*", default=list(PRESETS))
    p.add_argument("--out", type=Path, required=True)
    return p


def world_for(args: argparse.Namespace, preset: str) -> World:
    suffix = f".{args.lock_suffix}" if args.lock_suffix else ""
    overrides = [args.override] if args.override else []
    return load_world(
        preset, source_dir=args.source_dir, lock=args.locks / f"{preset}{suffix}.lock.json", overrides=overrides
    )
