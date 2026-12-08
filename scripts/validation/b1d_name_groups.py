"""B1d: same-named terms from different sources (name_group) and how far their gene sets agree.

    python b1d_name_groups.py OUTROOT DEST

For every build under OUTROOT: the name groups among kept terms, the Jaccard of every cross-source pair in a group,
and how many terms a "one representative per name group when Jaccard >= t" rule would remove (by source priority).
"""

from __future__ import annotations

import itertools
import sys
from pathlib import Path

import pandas as pd
import yaml

THRESHOLDS = (0.5, 0.7, 0.9)


def read_gmt(path: Path) -> dict[str, set[str]]:
    return {p[0]: set(p[2:]) for p in (line.split("\t") for line in path.read_text().splitlines())}


def jaccard(a: set[str], b: set[str]) -> float:
    return len(a & b) / len(a | b) if a | b else 0.0


def review(build: Path) -> tuple[pd.DataFrame, dict[str, object]]:
    gmt = next(p for p in (build / "gmt").glob("*.gmt") if p.stem != "symbols")
    terms = read_gmt(gmt)
    manifest = pd.read_csv(build / "metadata/term_manifest.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    kept = manifest[(manifest["target_namespace"] == gmt.stem) & (manifest["kept"] == "True")]
    kept = kept[kept["name_group"] != ""]
    config = yaml.safe_load((build / "metadata/effective_config.yml").read_text())
    rows = []
    for group, members in kept.groupby("name_group"):
        for a, b in itertools.combinations(members.itertuples(), 2):
            if a.source_tag != b.source_tag:
                rows.append(
                    {
                        "name_group": group,
                        "term_a": a.term_id,
                        "term_b": b.term_id,
                        "tag_a": a.source_tag,
                        "tag_b": b.source_tag,
                        "jaccard": round(jaccard(terms[a.term_id], terms[b.term_id]), 3),
                    }
                )
    pairs = pd.DataFrame(rows)
    summary: dict[str, object] = {
        "preset": build.name,
        "groups": kept["name_group"].nunique(),
        "terms_in_groups": len(kept),
        "cross_source_pairs": len(pairs),
    }
    if not pairs.empty:
        summary["median_jaccard"] = float(pairs["jaccard"].median())
        priority = {t: i for f in config.get("source_priority", {}).values() for i, t in enumerate(f)}
        for t in THRESHOLDS:
            agree = pairs[pairs["jaccard"] >= t]
            losers = {
                p.term_b if priority.get(p.tag_a, 99) <= priority.get(p.tag_b, 99) else p.term_a
                for p in agree.itertuples()
            }
            summary[f"removable_at_{t}"] = len(losers)
    return pairs.assign(preset=build.name), summary


def main() -> None:
    root, dest = Path(sys.argv[1]), Path(sys.argv[2])
    dest.mkdir(parents=True, exist_ok=True)
    results = [review(b) for b in sorted(p for p in root.iterdir() if (p / "MANIFEST.json").exists())]
    pd.concat([r[0] for r in results]).to_csv(dest / "pairs.tsv", sep="\t", index=False)
    summary = pd.DataFrame([r[1] for r in results])
    summary.to_csv(dest / "summary.tsv", sep="\t", index=False)
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
