"""B1/B2: candidate cluster levels and representative orders on finished builds.

    python b2_clusters.py --builds DIR --namespace NAME --out DEST

For every build under ``--builds`` and every (level, order) the table gives the clusters, the genes their
representatives cover, the share of representatives fully nested in another one, their participation ratio and median
size. Orders: ``priority`` (ALIEN's: source priority, then larger), ``smaller`` (source priority, then smaller) and
``window`` (source priority, then distance of the size from 30 to 150 genes, then larger).
"""

from __future__ import annotations

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

import alien
from alien.model import TermRecord, TermSet
from alien.reports.similarity import Level, cluster, overlaps

LEVELS = (
    Level("J0.85", 0.85),
    Level("J0.7", 0.7),
    Level("J0.5", 0.5),
    Level("J0.5|OC0.9r0.5", 0.5, 0.9, 0.5),
    Level("J0.5|OC0.9r0.2", 0.5, 0.9, 0.2),
    Level("J0.5|OC0.9", 0.5, 0.9),
    Level("J0.3|OC0.8", 0.3, 0.8),
    Level("J0.5|OC0.95", 0.5, 0.95),
)


def term_set(library: alien.Library, namespace: str) -> TermSet:
    tags = dict(zip(library.labels["term_id"], library.labels["source_tag"], strict=True))
    return {
        t: TermRecord(t, "", {"source_tag": tags[t]}, set(term.genes))
        for t, term in library.namespaces[namespace].items()
    }


def orders(terms: TermSet, priority: list[str]) -> dict:
    rank = {t: priority.index(r.source_tag) if r.source_tag in priority else len(priority) for t, r in terms.items()}
    size = {t: len(r.genes) for t, r in terms.items()}
    off = {t: max(0.0, np.log(30 / n), np.log(n / 150)) for t, n in size.items()}
    return {
        "priority": lambda t: (rank[t], -size[t], t),
        "size only": lambda t: (-size[t], rank[t], t),
        "smaller": lambda t: (rank[t], size[t], t),
        "window": lambda t: (rank[t], round(off[t], 6), -size[t], t),
        "window, any source": lambda t: (round(off[t], 6), rank[t], -size[t], t),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("--builds", type=Path, required=True)
    parser.add_argument("--namespace", required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    rows = []
    for outdir in sorted(path for path in args.builds.iterdir() if (path / "gmt").is_dir()):
        library = alien.load(outdir)
        terms = term_set(library, args.namespace)
        config = yaml.safe_load((outdir / "metadata" / "effective_config.yml").read_text())
        priority = [tag for tags in config["source_priority"].values() for tag in tags]
        start = time.perf_counter()
        pairs = overlaps(terms).pairs
        print(outdir.name, len(terms), "terms", len(pairs), "pairs", round(time.perf_counter() - start, 1), "s")
        universe = {g for r in terms.values() for g in r.genes}
        for level in LEVELS:
            for order, key in orders(terms, priority).items():
                heads = set(cluster(list(terms), pairs, level, key).values())
                inside = pairs[pairs["term_a"].isin(heads) & pairs["term_b"].isin(heads)]
                full = inside[inside["overlap_coefficient"] >= 1]
                smaller = np.where(full["size_a"] <= full["size_b"], full["term_a"], full["term_b"])
                n = len(heads)
                covered = {g for t in heads for g in terms[t].genes}
                rows.append(
                    {
                        "preset": outdir.name,
                        "level": level.name,
                        "order": order,
                        "terms": len(terms),
                        "clusters": n,
                        "share": round(n / len(terms), 3),
                        "genes_covered": round(len(covered) / len(universe), 4),
                        "nested": round(len(set(smaller)) / n, 3),
                        "participation": round(n * n / (n + 2 * float((inside["jaccard"] ** 2).sum()))),
                        "median_size": float(np.median([len(terms[t].genes) for t in heads])),
                    }
                )
    args.out.mkdir(parents=True, exist_ok=True)
    frame = pd.DataFrame(rows)
    frame.to_csv(args.out / "levels.tsv", sep="\t", index=False, lineterminator="\n")
    print(frame.to_string(index=False))


if __name__ == "__main__":
    main()
