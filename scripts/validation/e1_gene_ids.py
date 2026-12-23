"""E1: the hgnc_symbol and ncbi_gene namespaces against msigdbr's own gene symbol and NCBI Gene ID columns.

    python e1_gene_ids.py --build DIR [--build DIR ...] --source-dir SRC --symbols NAME --ncbi NAME --out DEST

For every kept MSigDB term: its genes in ALIEN's namespace against the release's column, over the terms' union. Writes
``summary.tsv`` (per source and namespace) and ``differences.tsv`` (each gene that differs, with the terms it affects).
"""

from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

import pandas as pd

import alien
from alien.cache import ResourceCache
from alien.model import sanitize_term_id
from alien.sources.msigdb import cached_rds_frame

RELEASE = "msigdb_remote/msigdb.2026.1"


def msigdb_sets(source_dir: Path, wanted: set[str], column: str) -> dict[str, set[str]]:
    """gs_name (as in term IDs) -> values of ``column`` for the terms the builds kept."""
    cache, sets = ResourceCache(source_dir, offline=True), {}
    for path in sorted((source_dir / RELEASE).glob("*.rds")):
        if "summary" in path.name or ".HS" not in path.name.upper():
            continue
        frame = cached_rds_frame(path, cache, force=False)
        if column not in frame:
            continue
        for name, values in frame.groupby("gs_name", observed=True)[column]:
            key = sanitize_term_id(name)
            if key in wanted:
                sets[key] = set(values.astype(str)) - {"", "nan"}
    return sets


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("--build", type=Path, action="append", required=True)
    parser.add_argument("--source-dir", type=Path, required=True)
    parser.add_argument("--symbols", required=True)
    parser.add_argument("--ncbi", required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    summary, differences = [], []
    for column, namespace in (("db_gene_symbol", args.symbols), ("db_ncbi_gene", args.ncbi)):
        for build in args.build:
            library = alien.load(build)
            tags = dict(zip(library.labels["term_id"], library.labels["source_tag"], strict=True))
            terms = {t: set(g) for t, g in library.terms(namespace).items() if t.startswith("MSIGDB_")}
            source = msigdb_sets(args.source_dir, {t.split("__", 1)[1] for t in terms}, column)
            for tag in sorted({tags[t] for t in terms}):
                pairs = [(terms[t], source[t.split("__", 1)[1]]) for t in terms if tags[t] == tag]
                only_alien = Counter(g for ours, theirs in pairs for g in ours - theirs)
                only_msigdb = Counter(g for ours, theirs in pairs for g in theirs - ours)
                summary.append(
                    {
                        "column": column,
                        "source_tag": tag,
                        "terms": len(pairs),
                        "identical": sum(ours == theirs for ours, theirs in pairs),
                        "memberships": sum(len(theirs) for _, theirs in pairs),
                        "shared": sum(len(ours & theirs) for ours, theirs in pairs),
                        "only_alien": sum(only_alien.values()),
                        "only_msigdb": sum(only_msigdb.values()),
                    }
                )
                for side, counts in (("alien", only_alien), ("msigdb", only_msigdb)):
                    differences += [
                        {"column": column, "source_tag": tag, "only_in": side, "gene": g, "terms": n}
                        for g, n in counts.most_common()
                    ]
    frame = pd.DataFrame(summary)
    frame["share"] = (frame["shared"] / frame["memberships"]).round(5)
    frame.to_csv(args.out / "summary.tsv", sep="\t", index=False, lineterminator="\n")
    table = pd.DataFrame(differences)
    table.to_csv(args.out / "differences.tsv", sep="\t", index=False, lineterminator="\n")
    print(frame.to_string(index=False))
    print(table.groupby(["column", "only_in", "gene"])["terms"].sum().sort_values(ascending=False).head(40).to_string())


if __name__ == "__main__":
    main()
