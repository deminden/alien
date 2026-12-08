"""B1e and B4: hub genes, protein-coding share, and what common essentials do to the DepMap cell-line terms.

    python b1e_gene_views.py OUTROOT DEST

OUTROOT holds one full build per preset. Writes ``protein_coding.tsv`` (per preset and source: median protein-coding
fraction of kept terms and terms below 0.9 and 0.5), ``hubs.tsv`` (genes in at least 10% of a source's kept terms)
and, when cell_line_signatures is present, ``depmap.tsv`` (common-essential genes and their share of DepMap
memberships) and ``depmap_lineages.tsv`` (lineage-level dependency sets built from the per-line terms, lineage taken
from the CCLE name of the same cell line).
"""

from __future__ import annotations

import re
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

COMMON = 0.25  # a gene in at least this share of DepMap lines counts as common
LINEAGE_SHARE = 0.5  # lineage set: genes essential in at least half the lineage's lines


def read(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def protein_coding(build: Path) -> pd.DataFrame:
    manifest = read(build / "metadata/term_manifest.tsv.gz")
    kept = manifest[(manifest["kept"] == "True") & (manifest["protein_coding_fraction"] != "")]
    kept = kept.assign(pc=kept["protein_coding_fraction"].astype(float))
    out = kept.groupby("source_tag")["pc"].agg(
        terms="size",
        median="median",
        below_0_9=lambda s: int((s < 0.9).sum()),
        below_0_5=lambda s: int((s < 0.5).sum()),
    )
    return out.round(3).reset_index().assign(preset=build.name)


def hubs(build: Path) -> pd.DataFrame:
    frequency = read(build / "qc/gene_frequency.tsv.gz")
    frequency = frequency[frequency["target_namespace"] != "symbols"]
    share = frequency["share_of_source_terms"].astype(float)
    return frequency[share >= 0.1].assign(preset=build.name)


def depmap(build: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    gmt = next(p for p in (build / "gmt").glob("*.gmt") if p.stem != "symbols")
    terms = {p[0]: set(p[2:]) for p in (line.split("\t") for line in gmt.read_text().splitlines())}
    dep = {t: g for t, g in terms.items() if "DepMap" in t}
    ccle = {t: g for t, g in terms.items() if "Cancer_Cell_Line_Encyclopedia" in t}
    counts = Counter(g for genes in dep.values() for g in genes)
    common = {g for g, n in counts.items() if n >= COMMON * len(dep)}
    memberships = sum(counts.values())
    summary = pd.DataFrame(
        [
            {
                "depmap_terms": len(dep),
                "common_genes": len(common),
                "common_share_of_memberships": round(sum(counts[g] for g in common) / memberships, 3),
                "median_size": int(pd.Series([len(g) for g in dep.values()]).median()),
                "median_size_without_common": int(pd.Series([len(g - common) for g in dep.values()]).median()),
                "terms_under_10_without_common": sum(len(g - common) < 10 for g in dep.values()),
            }
        ]
    )

    def key(name: str) -> str:
        return re.sub(r"[^A-Z0-9]", "", name.upper())

    lineage = {}
    for term in ccle:
        line, _, tissue = term.split("__", 1)[1].partition("_")
        lineage[key(line)] = tissue
    by_lineage: dict[str, list[set[str]]] = {}
    for term, genes in dep.items():
        tissue = lineage.get(key(term.split("__", 1)[1]))
        if tissue:
            by_lineage.setdefault(tissue, []).append(genes - common)
    rows = []
    for tissue, sets in sorted(by_lineage.items()):
        line_counts = Counter(g for genes in sets for g in genes)
        selected = {g for g, n in line_counts.items() if n >= LINEAGE_SHARE * len(sets)}
        rows.append({"lineage": tissue, "lines": len(sets), "lineage_set_size": len(selected)})
    lineages = pd.DataFrame(rows)
    summary["lines_with_lineage"] = int(lineages["lines"].sum()) if not lineages.empty else 0
    return summary, lineages


def main() -> None:
    root, dest = Path(sys.argv[1]), Path(sys.argv[2])
    dest.mkdir(parents=True, exist_ok=True)
    builds = sorted(p for p in root.iterdir() if (p / "MANIFEST.json").exists())
    pd.concat([protein_coding(b) for b in builds]).to_csv(dest / "protein_coding.tsv", sep="\t", index=False)
    pd.concat([hubs(b) for b in builds]).to_csv(dest / "hubs.tsv", sep="\t", index=False)
    cell = root / "cell_line_signatures"
    if cell.exists():
        summary, lineages = depmap(cell)
        summary.to_csv(dest / "depmap.tsv", sep="\t", index=False)
        lineages.to_csv(dest / "depmap_lineages.tsv", sep="\t", index=False)
        print(summary.to_string(index=False))
        print(lineages.to_string(index=False))
    print(read(dest / "protein_coding.tsv").to_string(index=False))


if __name__ == "__main__":
    main()
