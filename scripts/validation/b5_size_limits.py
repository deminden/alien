"""B5: distribution of term sizes per family and source, and what the 10-500 limits remove.

Reads `metadata/term_manifest.tsv.gz` of each preset build and writes, per family and source tag, the quantiles of
source size (before mapping) and mapped size, and how many terms each candidate upper limit removes.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

LIMITS = (300, 500, 1000, 2000)
QUANTILES = (0.5, 0.9, 0.95, 0.99)


def load(builds: Path) -> pd.DataFrame:
    frames = []
    for preset in sorted(p for p in builds.iterdir() if (p / "metadata/term_manifest.tsv.gz").exists()):
        frame = pd.read_csv(preset / "metadata/term_manifest.tsv.gz", sep="\t", low_memory=False)
        frames.append(frame.assign(preset=preset.name))
    terms = pd.concat(frames, ignore_index=True)
    # One namespace per preset: the first, so each term counts once.
    first = terms.groupby("preset")["target_namespace"].transform("first")
    terms = terms[terms["target_namespace"] == first]
    return terms.drop_duplicates("term_id")


def summarize(terms: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (family, tag), group in terms.groupby(["family", "source_tag"]):
        mapped = group["size_after_mapping"]
        row = {"family": family, "source_tag": tag, "terms": len(group)}
        for q in QUANTILES:
            row[f"source_q{int(q * 100)}"] = group["original_size_symbols"].quantile(q)
        for limit in LIMITS:
            row[f"over_{limit}"] = int((mapped > limit).sum())
        row["under_10"] = int((mapped < 10).sum())
        rows.append(row)
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("builds", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    terms = load(args.builds)
    table = summarize(terms)
    table.to_csv(args.out / "sizes_by_source.tsv", sep="\t", index=False, float_format="%.0f")
    overall = terms["original_size_symbols"].quantile(list(QUANTILES))
    print(table.to_string(index=False))
    print("all terms:", len(terms), "source size quantiles:", overall.round().to_dict())


if __name__ == "__main__":
    main()
