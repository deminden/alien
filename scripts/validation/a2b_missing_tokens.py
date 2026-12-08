"""A2b: missing-value tokens (NA, NaN, NULL, -, ...) among source members, and what 0.2.0 mapped them to."""

from __future__ import annotations

import pandas as pd
from world import outcome_frame, parser, world_for

CANDIDATES = {"na", "n/a", "nan", "null", "none", "-", "--", "---", ".", "", "?", "n.a.", "#n/a", "nil"}


def main() -> None:
    args = parser(__doc__.split("\n", 1)[0]).parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    frames = []
    for preset in args.presets:
        world = world_for(args, preset)
        keys = world.keys()
        hit = keys[keys["symbol"].astype(str).str.strip().str.casefold().isin(CANDIDATES)].reset_index(drop=True)
        for target in world.contexts:
            frame = outcome_frame(hit, world.resolve_keys(target, hit))
            frames.append(frame.assign(preset=preset, target=target))
    out = pd.concat(frames, ignore_index=True)
    columns = ["preset", "target", "source_tag", "symbol", "source_ensembl", "status", "ensembl_id", "current_symbol"]
    out = out.groupby(columns, dropna=False)[["memberships", "terms"]].sum().reset_index()
    out.to_csv(args.out / "missing_value_tokens.tsv", sep="\t", index=False)
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
