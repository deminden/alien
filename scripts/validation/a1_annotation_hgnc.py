"""A1: symbols whose GTF gene-name candidates disagree with HGNC's official Ensembl ID, both in the target.

Writes ``disagreement_symbols_<target>.tsv`` (one row per symbol, for hand checking) and
``affected_<target>.tsv`` (memberships and terms per preset and source tag mapped through such a symbol).
"""

from __future__ import annotations

import pandas as pd
from world import outcome_frame, parser, world_for

from alien.mapping.symbols import SYMBOL_STATUSES
from alien.model import ensembl_stable_id

SYMBOL_PATH = {*SYMBOL_STATUSES.values(), "hgnc_ensembl_preferred"}


def disagreements(world, target: str) -> pd.DataFrame:  # type: ignore[no-untyped-def]
    ctx = world.contexts[target]
    hgnc_by_id = {ensembl_stable_id(e): s for s, e in world.hgnc.current_to_ensembl.items()}
    rows = []
    for symbol in sorted(world.hgnc.current):
        official = ensembl_stable_id(world.hgnc.current_to_ensembl.get(symbol, ""))
        if not official or official not in ctx.target_ids:
            continue
        gtf = [c.ensembl_gene_id for c in ctx.symbol_index.get(symbol, ()) if c.ensembl_gene_id in ctx.target_ids]
        if gtf and official not in gtf:
            rows.append(
                {
                    "symbol": symbol,
                    "hgnc_ensembl_id": official,
                    "gtf_ids_named_symbol": ",".join(gtf),
                    "hgnc_symbol_of_gtf_ids": ",".join(hgnc_by_id.get(g, "") for g in gtf),
                    "gtf_name_of_hgnc_id": ",".join(
                        sorted({s for s, cs in ctx.symbol_index.items() for c in cs if c.ensembl_gene_id == official})
                    ),
                }
            )
    return pd.DataFrame(rows)


def main() -> None:
    args = parser(__doc__.split("\n", 1)[0]).parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    affected: dict[str, list[pd.DataFrame]] = {}
    symbols: dict[str, pd.DataFrame] = {}
    for preset in args.presets:
        world = world_for(args, preset)
        keys = world.keys()
        for target in world.contexts:
            if target not in symbols:
                symbols[target] = disagreements(world, target)
            bad = set(symbols[target]["symbol"]) if len(symbols[target]) else set()
            frame = outcome_frame(keys, world.resolve_keys(target, keys))
            hit = frame[frame["status"].isin(SYMBOL_PATH) & frame["current_symbol"].isin(bad)]
            summary = hit.groupby(["source_tag", "current_symbol", "symbol", "ensembl_id"]).agg(
                memberships=("memberships", "sum"), terms=("terms", "sum")
            )
            affected.setdefault(target, []).append(summary.reset_index().assign(preset=preset))
            print(preset, target, "symbols", len(bad), "memberships", int(hit["memberships"].sum()))
    for target, frame in symbols.items():
        frame.to_csv(args.out / f"disagreement_symbols_{target}.tsv", sep="\t", index=False)
        pd.concat(affected[target]).to_csv(args.out / f"affected_{target}.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
