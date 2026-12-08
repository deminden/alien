"""B1b: what the scored JensenLab DISEASES downloads offer, compared with Enrichr's flattened Jensen libraries.

    python b1b_scored_sources.py DISEASES_DIR ENRICHR_DIR DEST

DISEASES_DIR holds human_disease_{knowledge,experiments,textmining}_filtered.tsv from download.jensenlab.org.
Writes ``scored_size_by_threshold.tsv`` (terms and size quantiles per channel and score threshold),
``acceptance_scored.tsv`` (genes per acceptance-list disease per threshold) and ``enrichr_size_caps.tsv`` (Enrichr
Jensen terms at suspicious round sizes).
"""

from __future__ import annotations

import collections
import sys
from pathlib import Path

import pandas as pd
from b1b_acceptance import ACCEPTANCE, load_acceptance, normalize

COLUMNS = {
    "knowledge": ["protein", "gene", "doid", "disease", "source", "evidence", "score"],
    "experiments": ["protein", "gene", "doid", "disease", "source", "evidence", "score"],
    "textmining": ["protein", "gene", "doid", "disease", "zscore", "score", "url"],
}
THRESHOLDS = {"knowledge": [0, 3, 4], "experiments": [0, 1, 2], "textmining": [2, 3, 3.5, 4]}


def read_channel(directory: Path, channel: str) -> pd.DataFrame:
    path = directory / f"human_disease_{channel}_filtered.tsv"
    frame = pd.read_csv(path, sep="\t", header=None, names=COLUMNS[channel], dtype=str, keep_default_na=False)
    frame["score"] = pd.to_numeric(frame["score"], errors="coerce").fillna(0)
    return frame[frame["protein"].str.startswith("ENSP")]


def size_table(channels: dict[str, pd.DataFrame]) -> pd.DataFrame:
    rows = []
    for channel, frame in channels.items():
        for threshold in THRESHOLDS[channel]:
            sizes = frame[frame["score"] >= threshold].groupby("disease")["gene"].nunique()
            q = sizes.quantile([0.5, 0.9, 0.99, 1]).round(0).astype(int).tolist() if len(sizes) else [0] * 4
            rows.append(
                {
                    "channel": channel,
                    "min_score": threshold,
                    "terms": len(sizes),
                    "terms_10_to_500": int(sizes.between(10, 500).sum()),
                    "terms_over_500": int((sizes > 500).sum()),
                    "size_median": q[0],
                    "size_p90": q[1],
                    "size_p99": q[2],
                    "size_max": q[3],
                }
            )
    return pd.DataFrame(rows)


def acceptance_table(channels: dict[str, pd.DataFrame]) -> pd.DataFrame:
    acceptance = load_acceptance(ACCEPTANCE)
    rows = []
    for channel, frame in channels.items():
        names = frame["disease"].map(normalize)
        for disease, (_, patterns) in acceptance.items():
            hit = frame[names.map(lambda n, ps=patterns: any(p.match(n) for p in ps))]
            row = {"channel": channel, "disease": disease, "doids": ",".join(sorted(set(hit["doid"])))}
            for threshold in THRESHOLDS[channel]:
                row[f"genes_score_ge_{threshold}"] = hit.loc[hit["score"] >= threshold, "gene"].nunique()
            rows.append(row)
    return pd.DataFrame(rows)


def enrichr_caps(enrichr: Path) -> pd.DataFrame:
    rows = []
    for path in sorted(enrichr.glob("Jensen*.gmt")):
        sizes = collections.Counter(
            len([g for g in line.rstrip("\n").split("\t")[2:] if g]) for line in path.read_text().splitlines()
        )
        rows.extend(
            {
                "library": path.stem,
                "size": size,
                "terms": sizes.get(size, 0),
                "max_size": max(sizes),
                "terms_over_500": sum(n for s, n in sizes.items() if s > 500),
            }
            for size in (1000, 1001)
        )
    return pd.DataFrame(rows)


def main() -> None:
    diseases, enrichr, dest = (Path(a) for a in sys.argv[1:4])
    dest.mkdir(parents=True, exist_ok=True)
    channels = {channel: read_channel(diseases, channel) for channel in COLUMNS}
    for name, table in (
        ("scored_size_by_threshold", size_table(channels)),
        ("acceptance_scored", acceptance_table(channels)),
        ("enrichr_size_caps", enrichr_caps(enrichr)),
    ):
        table.to_csv(dest / f"{name}.tsv", sep="\t", index=False)
        print(table.to_string(index=False))


if __name__ == "__main__":
    main()
