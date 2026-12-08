"""A3: how often a source Ensembl ID and HGNC's ID for the source symbol disagree (both target IDs).

Per preset and source tag: memberships mapped directly by their source Ensembl ID, and among them those whose
source symbol resolves (exactly) to an HGNC gene with a different Ensembl ID that is also a target ID. Writes
``summary.tsv`` and ``disagreements.tsv`` (distinct symbol / source ID / HGNC ID triples, for hand checking).
"""

from __future__ import annotations

import pandas as pd
from world import outcome_frame, parser, world_for

from alien.model import ensembl_stable_id


def main() -> None:
    args = parser(__doc__.split("\n", 1)[0]).parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    summaries, details = [], []
    for preset in args.presets:
        world = world_for(args, preset)
        keys = world.keys()
        for target, ctx in world.contexts.items():
            frame = outcome_frame(keys, world.resolve_keys(target, keys))
            direct = frame[frame["status"] == "direct_source_ensembl"].copy()
            to_ensembl = world.hgnc.current_to_ensembl
            official = direct["symbol"].map(lambda s, m=to_ensembl: ensembl_stable_id(m.get(s, "")))
            direct["hgnc_id"] = official
            clash = direct[(official != "") & (official != direct["source_ensembl"]) & official.isin(ctx.target_ids)]
            summary = direct.groupby("source_tag").agg(direct=("memberships", "sum"))
            summary["disagree"] = clash.groupby("source_tag")["memberships"].sum()
            summary = summary.fillna(0).astype(int).reset_index().assign(preset=preset, target=target)
            summary["rate"] = (summary["disagree"] / summary["direct"]).round(5)
            summaries.append(summary)
            columns = ["source_tag", "symbol", "source_ensembl", "hgnc_id"]
            details.append(clash.groupby(columns)["memberships"].sum().reset_index().assign(preset=preset))
    out = pd.concat(summaries, ignore_index=True)
    out.to_csv(args.out / "summary.tsv", sep="\t", index=False)
    pd.concat(details, ignore_index=True).to_csv(args.out / "disagreements.tsv", sep="\t", index=False)
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
