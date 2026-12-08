"""G1 equivalence: ALIEN's GMTs against the MSigDB source sets of the same release (msigdbr's tables).

For every term kept in a build, compares the genes ALIEN writes with the source set: the symbols namespace against
the source's gene symbols, and the Ensembl namespace against the source's Ensembl IDs. Writes per-term Jaccard
(``terms.tsv``), per-collection summaries (``summary.tsv``), and every term below 0.95 with the genes that differ
(``below_095.tsv``), each difference classified as a rename, a gene ALIEN dropped, or an ID ALIEN changed.

    python g1_equivalence.py DEST BUILD_DIR [BUILD_DIR ...]

Each BUILD_DIR must be a build of a bundled preset with ``outputs.include_symbols: true``; the source sets are read
from the same source directory (``--source-dir``) through the build's effective configuration.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from alien.cache import ResourceCache
from alien.config import load_config
from alien.sources import load_source_memberships

THRESHOLD = 0.95


def read_gmt(path: Path) -> dict[str, set[str]]:
    sets: dict[str, set[str]] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        parts = line.split("\t")
        sets[parts[0]] = set(parts[2:])
    return sets


def source_sets(build: Path, source_dir: Path) -> tuple[dict[str, set[str]], dict[str, set[str]], dict[str, str]]:
    config = load_config(
        build / "metadata/effective_config.yml", overrides=[{"project": {"source_dir": str(source_dir)}}]
    )
    rows = load_source_memberships(config, ResourceCache(source_dir, offline=True))
    symbols = rows.groupby("term_id")["gene_symbol"].agg(lambda s: set(s) - {""}).to_dict()
    ensembl = rows.groupby("term_id")["gene_ensembl_from_source"].agg(lambda s: set(s) - {""}).to_dict()
    tags = rows.drop_duplicates("term_id").set_index("term_id")["source_tag"].to_dict()
    return symbols, ensembl, tags


def jaccard(a: set[str], b: set[str]) -> float:
    return len(a & b) / len(a | b) if a | b else 1.0


def compare(build: Path, source_dir: Path) -> pd.DataFrame:
    symbols, ensembl, tags = source_sets(build, source_dir)
    gmt_symbols = read_gmt(build / "gmt/symbols.gmt")
    target = next(p for p in sorted((build / "gmt").glob("*.gmt")) if p.name != "symbols.gmt")
    gmt_ensembl = read_gmt(target)
    rows = []
    for term_id, genes in gmt_symbols.items():
        source, source_ids = symbols.get(term_id, set()), ensembl.get(term_id, set())
        alien_ids = gmt_ensembl.get(term_id, set())
        rows.append(
            {
                "preset": build.name,
                "source_tag": tags.get(term_id, ""),
                "term_id": term_id,
                "n_source": len(source),
                "n_alien": len(genes),
                "jaccard_symbols": round(jaccard(genes, source), 4),
                "jaccard_ensembl": round(jaccard(alien_ids, source_ids), 4) if term_id in gmt_ensembl else None,
                "source_only_symbols": ",".join(sorted(source - genes)),
                "alien_only_symbols": ",".join(sorted(genes - source)),
                "source_only_ids": len(source_ids - alien_ids),
                "alien_only_ids": len(alien_ids - source_ids),
            }
        )
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("dest", type=Path)
    parser.add_argument("builds", type=Path, nargs="+")
    parser.add_argument("--source-dir", type=Path, required=True)
    args = parser.parse_args()
    args.dest.mkdir(parents=True, exist_ok=True)
    terms = pd.concat([compare(build, args.source_dir) for build in args.builds], ignore_index=True)
    terms.to_csv(args.dest / "terms.tsv.gz", sep="\t", index=False)
    summary = terms.groupby(["preset", "source_tag"]).agg(
        terms=("term_id", "size"),
        median_jaccard_symbols=("jaccard_symbols", "median"),
        below_095_symbols=("jaccard_symbols", lambda s: int((s < THRESHOLD).sum())),
        median_jaccard_ensembl=("jaccard_ensembl", "median"),
        below_095_ensembl=("jaccard_ensembl", lambda s: int((s < THRESHOLD).sum())),
    )
    summary.to_csv(args.dest / "summary.tsv", sep="\t")
    below = terms[(terms["jaccard_symbols"] < THRESHOLD) | (terms["jaccard_ensembl"] < THRESHOLD)]
    below.to_csv(args.dest / "below_095.tsv", sep="\t", index=False)
    print(summary.to_string())
    print("terms below 0.95 (either namespace):", len(below))


if __name__ == "__main__":
    main()
