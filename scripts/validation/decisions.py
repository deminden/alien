"""Evidence for three open decisions: C3 (DisGeNET phenotypes or HPO), C6 (consensus disease sets), A4 (size limits).

    python decisions.py --build DISEASE_BUILD --builds DIR --universe FILE [--universe FILE ...] --out DEST

``--build`` is a full disease_phenotype build and ``--builds`` holds all four presets, each with one namespace;
``--universe`` files list the genes a data set measured, in the builds' ID type.
"""

from __future__ import annotations

import argparse
from collections import Counter
from itertools import combinations
from pathlib import Path

import pandas as pd
from b1b_acceptance import ACCEPTANCE, load_acceptance, normalize

import alien
from alien.filtering.genes import COMMON_GENES_ASPECT
from alien.library import read_gene_list
from alien.model import name_key

LIMITS = ((10, 500), (15, 500), (10, 600), (10, 1000), (10, 2000))


def manifest(build: Path) -> pd.DataFrame:
    return pd.read_csv(build / "metadata" / "term_manifest.tsv.gz", sep="\t", low_memory=False)


def phenotypes(build: Path) -> pd.DataFrame:
    """C3: DisGeNET phenotype and group terms against the HPO term of the same name."""
    library, table = alien.load(build), manifest(build)
    genes = {t: set(g) for t, g in library.terms().items()}
    kept = table[table["kept"]].assign(key=lambda f: f["original_name"].map(name_key))
    hpo = kept[kept["source_tag"] == "HPO"].drop_duplicates("key").set_index("key")["term_id"]
    rows = []
    for aspect, group in kept[kept["source_tag"] == "DISGENET"].groupby("aspect"):
        pairs = [(t, hpo[k]) for t, k in zip(group["term_id"], group["key"], strict=True) if k in hpo.index]
        jaccard = pd.Series([len(genes[a] & genes[b]) / len(genes[a] | genes[b]) for a, b in pairs], dtype=float)
        only = {g for t in group["term_id"] for g in genes[t]} - {
            g for t in genes if t not in set(group["term_id"]) for g in genes[t]
        }
        rows.append(
            {
                "disgenet_type": aspect,
                "terms": len(group),
                "median_size": group["size_after_mapping"].median(),
                "same_name_in_hpo": len(pairs),
                "median_jaccard": round(jaccard.median(), 3),
                "jaccard_below_0.1": int((jaccard < 0.1).sum()),
                "genes_only_here": len(only),
            }
        )
    return pd.DataFrame(rows)


def consensus(build: Path) -> pd.DataFrame:
    """C6: genes that at least two sources give for one disease name."""
    library, table = alien.load(build), manifest(build)
    genes = {t: set(g) for t, g in library.terms().items()}
    kept = table[table["kept"] & table["name_group"].notna() & (table["name_group"] != "")]
    rows = []
    for name, group in kept.groupby("name_group"):
        if group["source_tag"].nunique() == 1:
            continue
        sets = [genes[t] for t in group["term_id"]]
        counts = Counter(g for s in sets for g in s)
        shared = [g for g, n in counts.items() if n > 1]
        lowest = min(len(a & b) / len(a | b) for a, b in combinations(sets, 2)) if len(sets) > 1 else 1.0
        rows.append(
            {
                "name_group": name,
                "sources": ";".join(sorted(group["source_tag"].unique())),
                "n_sources": group["source_tag"].nunique(),
                "union": len(counts),
                "in_two_or_more": len(shared),
                "min_jaccard": round(lowest, 3),
                "names": "|".join(sorted(set(group["original_name"]))),
            }
        )
    return pd.DataFrame(rows).sort_values(["in_two_or_more", "name_group"], ascending=[False, True])


def size_limits(builds: Path, universes: dict[str, frozenset[str]]) -> pd.DataFrame:
    """A4: terms inside each pair of limits (before redundancy), and those with 10 genes left in each universe."""
    rows = []
    for build in sorted(path for path in builds.iterdir() if (path / "gmt").is_dir()):
        table = manifest(build)
        judged = table["removed_reason"].fillna("").isin(["", "too_small", "too_large", "jaccard_duplicate"])
        table = table[judged & (table["aspect"] != COMMON_GENES_ASPECT)]
        genes = alien.load(build).terms()
        for tag, group in [("*", table), *table.groupby("source_tag")]:
            size = group["size_after_mapping"]
            row = {"preset": build.name, "source_tag": tag}
            row |= {f"{low}-{high}": int(size.between(low, high).sum()) for low, high in LIMITS}
            kept = [genes[t] for t in group.loc[group["kept"], "term_id"]]
            for name, universe in universes.items():
                left = [len(universe.intersection(g)) for g in kept]
                small = [n for n, g in zip(left, kept, strict=True) if len(g) < 15]
                row[f"kept_with_10_in_{name}"] = round(sum(n >= 10 for n in left) / max(len(left), 1), 3)
                row[f"size10to14_with_10_in_{name}"] = (
                    round(sum(n >= 10 for n in small) / len(small), 3) if small else ""
                )
            rows.append(row)
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("--build", type=Path, required=True)
    parser.add_argument("--builds", type=Path, required=True)
    parser.add_argument("--universe", type=Path, action="append", required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    universes = {path.stem: frozenset(read_gene_list(path)) for path in args.universe}
    found = consensus(args.build)
    for name, frame in (
        ("c3_phenotypes", phenotypes(args.build)),
        ("c6_consensus", found),
        ("a4_size_limits", size_limits(args.builds, universes)),
    ):
        frame.to_csv(args.out / f"{name}.tsv", sep="\t", index=False, lineterminator="\n")
        print(name, frame.head(30).to_string(index=False), sep="\n")
    usable = found[found["in_two_or_more"] >= 10]
    listed = load_acceptance(ACCEPTANCE)
    names = [name for text in usable["names"] for name in text.split("|")]
    hits = [
        d for d, (_, patterns) in listed.items() if any(p.match(normalize(name)) for p in patterns for name in names)
    ]
    print(
        "acceptance diseases with a consensus set:",
        len(hits),
        "of",
        len(listed),
        "missing",
        sorted(set(listed) - set(hits)),
    )
    print(len(found), "shared names;", len(usable), "with 10 or more genes in two sources")


if __name__ == "__main__":
    main()
