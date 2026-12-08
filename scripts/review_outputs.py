"""Review one ALIEN output directory: invariants, mapping audit, term loss, redundancy and overlap structure.

Writes deterministic TSVs so that two runs can be compared with ``git diff``::

    python scripts/review_outputs.py OUTDIR DEST            # one build
    python scripts/review_outputs.py --all OUTROOT DEST     # every preset directory under OUTROOT

Each TSV is described in ``docs/validation/README.md``. The script reads only files a ``full`` build writes; it
does not import ALIEN, so it also reviews builds made by older versions.
"""

from __future__ import annotations

import argparse
import collections
import re
import sys
from collections.abc import Callable
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import sparse
from scipy.sparse import csgraph

TOP_UNMAPPED = 200
TOP_RESCUES = 50
LOW_MAPPED_FRACTION = 0.8
SYMBOLS = "symbols"


def read_tsv(root: Path, name: str) -> pd.DataFrame:
    path = root / name
    if not path.exists():
        return pd.DataFrame()
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def read_gmt(path: Path) -> dict[str, list[str]]:
    terms: dict[str, list[str]] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        parts = line.split("\t")
        terms.setdefault(parts[0], []).extend(parts[2:])
    return terms


class Build:
    """The parts of one output directory the review needs, for its first target namespace."""

    def __init__(self, root: Path) -> None:
        self.root = root
        gmts = sorted((root / "gmt").glob("*.gmt"))
        targets = [g for g in gmts if g.stem != SYMBOLS] or gmts
        self.namespace = targets[0].stem
        self.raw_terms = read_gmt(targets[0])
        self.terms = {t: set(g) for t, g in self.raw_terms.items()}
        self.config = yaml.safe_load((root / "metadata/effective_config.yml").read_text(encoding="utf-8"))
        manifest = read_tsv(root, "metadata/term_manifest.tsv.gz")
        self.manifest = manifest[manifest["target_namespace"] == self.namespace].reset_index(drop=True)
        self.annotation = read_tsv(root, f"metadata/gene_mapping_{self.namespace}.tsv.gz")

    def table(self, name: str) -> pd.DataFrame:
        frame = read_tsv(self.root, name)
        if "target_namespace" in frame:
            frame = frame[frame["target_namespace"] == self.namespace]
        return frame.reset_index(drop=True)

    def target_ids(self) -> set[str]:
        output = self.table("metadata/target_output_genes.tsv.gz")
        if len(output):
            return set(output["ensembl_gene_id"])
        return set(self.annotation["ensembl_gene_id"]) if len(self.annotation) else set()


def max_size(filtering: dict[str, object], family: str) -> int:
    by_family = filtering.get("max_size_by_family") or {}
    if isinstance(by_family, dict) and family in by_family:
        return int(by_family[family])
    legacy = {"disease_phenotype": "max_size_disease", "cancer_dependency_state": "max_size_cancer"}  # 0.2 builds
    key = legacy.get(family, "max_size_default")
    return int(filtering.get(key, filtering.get("max_size_default", 10**9)))  # type: ignore[call-overload]


def _check(name: str, failures: list[str], total: int) -> dict[str, object]:
    return {
        "check": name,
        "passed": not failures,
        "n_checked": total,
        "n_failed": len(failures),
        "examples": ";".join(failures[:5]),
    }


def invariants(build: Build) -> pd.DataFrame:
    """The output contract, checked on the files alone."""
    target = build.target_ids()
    manifest, terms = build.manifest, build.raw_terms
    filtering = build.config.get("filtering", {})
    family = dict(zip(manifest["term_id"], manifest["family"], strict=True))
    exempt = set(manifest.loc[manifest["aspect"] == "common_genes", "term_id"])  # reference sets, no upper limit
    kept = set(manifest.loc[manifest["kept"] == "True", "term_id"])
    lines = [
        line.split("\t", 1)[0] for line in (build.root / "gmt" / f"{build.namespace}.gmt").read_text().splitlines()
    ]
    sizes = {t: len(g) for t, g in build.terms.items()}
    low = int(filtering.get("min_size_default", 0))
    removed = manifest[manifest["kept"] != "True"]
    status = build.table("qc/mapping_status_summary.tsv")
    sources = read_tsv(build.root, "metadata/source_manifest.tsv")
    by_status = status.assign(n=status["n_gene_members"].astype(int)).groupby("source_tag")["n"].sum()
    by_source = sources.assign(n=sources["n_memberships"].astype(int)).groupby("source_tag")["n"].sum()
    rows = [
        _check("gmt_ids_in_target", sorted({g for gs in build.terms.values() for g in gs} - target), len(target)),
        _check("no_duplicate_term_ids", [t for t, n in collections.Counter(lines).items() if n > 1], len(lines)),
        _check("no_duplicate_genes_in_term", [t for t, g in terms.items() if len(g) != len(set(g))], len(terms)),
        _check(
            "sizes_within_limits",
            [
                t
                for t, n in sizes.items()
                if n < low or (n > max_size(filtering, family.get(t, "")) and t not in exempt)
            ],
            len(sizes),
        ),
        _check("gmt_equals_kept_manifest_rows", sorted(set(terms) ^ kept), len(kept)),
        _check(
            "removed_rows_have_one_reason",
            list(removed.loc[removed["removed_reason"].isin(["", "nan"]), "term_id"]),
            len(removed),
        ),
        _check(
            "status_counts_sum_to_memberships",
            [f"{t}:{by_status.get(t, 0)}!={n}" for t, n in by_source.items() if by_status.get(t, 0) != n],
            len(by_source),
        ),
    ]
    rows += _removal_reason_checks(build)
    return pd.DataFrame(rows)


def _removal_reason_checks(build: Build) -> list[dict[str, object]]:
    size = build.table("metadata/removed_terms_size_filter.tsv.gz")
    redundancy = build.table("metadata/removed_terms_redundancy.tsv.gz")
    ids = list(size.get("term_id", [])) + list(redundancy.get("term_id", []))
    twice = [t for t, n in collections.Counter(ids).items() if n > 1]
    return [_check("each_removed_term_listed_once", twice, len(ids))]


def source_summary(build: Build) -> pd.DataFrame:
    """Per source tag: memberships, tokens, mapped fraction over unique (term, gene) pairs, removals."""
    sources = read_tsv(build.root, "metadata/source_manifest.tsv")
    manifest = build.manifest.assign(
        o=build.manifest["original_size_symbols"].astype(int), m=build.manifest["size_after_mapping"].astype(int)
    )
    pairs = manifest.groupby("source_tag").agg(
        n_terms=("term_id", "size"),
        unique_pairs_in=("o", "sum"),
        unique_pairs_mapped=("m", "sum"),
        n_kept=("kept", lambda k: int((k == "True").sum())),
    )
    pairs["mapped_fraction_unique_pairs"] = (pairs["unique_pairs_mapped"] / pairs["unique_pairs_in"]).round(4)
    tokens = sources.assign(n=sources["n_memberships"].astype(int), u=sources["n_unique_symbols"].astype(int))
    tokens = tokens.groupby("source_tag").agg(memberships=("n", "sum"), distinct_tokens=("u", "sum"))
    reasons = manifest[manifest["kept"] != "True"].pivot_table(
        index="source_tag", columns="removed_reason", values="term_id", aggfunc="size", fill_value=0
    )
    out = tokens.join(pairs, how="outer").join(reasons.add_prefix("removed_"), how="left").fillna(0)
    return out.reset_index()


def status_counts(build: Build) -> pd.DataFrame:
    status = build.table("qc/mapping_status_summary.tsv")
    status = status.assign(n=status["n_gene_members"].astype(int))
    return status.pivot_table(
        index="mapping_status", columns="source_tag", values="n", aggfunc="sum", fill_value=0
    ).reset_index()


def _token_table(frame: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
    if frame.empty:
        return pd.DataFrame(columns=[*keys, "memberships", "terms"])
    grouped = frame.groupby(keys).agg(memberships=("term_id", "size"), terms=("term_id", "nunique")).reset_index()
    return grouped.sort_values(["memberships", *keys], ascending=[False] + [True] * len(keys), kind="mergesort")


def unmapped_tokens(build: Build) -> pd.DataFrame:
    table = _token_table(build.table("metadata/unmapped_genes.tsv.gz"), ["input_gene", "reason", "possible_matches"])
    return table.head(TOP_UNMAPPED)


def ambiguous_tokens(build: Build) -> pd.DataFrame:
    keys = ["input_gene", "mapping_stage", "possible_symbols"]
    return _token_table(build.table("metadata/ambiguous_gene_mappings.tsv.gz"), keys)


def rescues(build: Build) -> pd.DataFrame:
    table = build.table("metadata/symbol_rescues.tsv.gz")
    if table.empty:
        return table
    table = table.assign(n=table["n_memberships"].astype(int), t=table["n_terms"].astype(int))
    grouped = table.groupby(["mapping_status", "input_gene", "mapped_symbol"]).agg(
        memberships=("n", "sum"), terms=("t", "sum"), source_tags=("source_tag", lambda s: ",".join(sorted(set(s))))
    )
    grouped = grouped.reset_index().sort_values(
        ["mapping_status", "memberships", "input_gene"], ascending=[True, False, True], kind="mergesort"
    )
    return grouped.groupby("mapping_status", sort=True).head(TOP_RESCUES)


def term_loss(build: Build) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Distribution of size_after_mapping / original_size_symbols per source, and the kept terms below 0.8."""
    frame = build.manifest.assign(
        original=build.manifest["original_size_symbols"].astype(int),
        mapped=build.manifest["size_after_mapping"].astype(int),
    )
    frame = frame[frame["original"] > 0]
    frame = frame.assign(fraction=(frame["mapped"] / frame["original"]).round(4))
    quantiles = frame.groupby("source_tag")["fraction"].quantile([0, 0.01, 0.05, 0.25, 0.5]).unstack().round(4)
    quantiles["n_below_0.8"] = frame[frame["fraction"] < LOW_MAPPED_FRACTION].groupby("source_tag").size()
    low = frame[(frame["kept"] == "True") & (frame["fraction"] < LOW_MAPPED_FRACTION)]
    low = low.sort_values(["fraction", "term_id"], kind="mergesort")
    return quantiles.fillna(0).reset_index(), low[["term_id", "source_tag", "original", "mapped", "fraction"]]


def redundancy(build: Build) -> tuple[pd.DataFrame, pd.DataFrame]:
    removed = build.table("metadata/removed_terms_redundancy.tsv.gz")
    if removed.empty:
        return pd.DataFrame(columns=["cluster_size", "n_clusters"]), removed
    sizes = removed.groupby("representative_term_id").size() + 1
    distribution = sizes.value_counts().sort_index().rename_axis("cluster_size").reset_index(name="n_clusters")
    columns = [
        c
        for c in (
            "term_id",
            "representative_term_id",
            "reason",
            "mapped_size",
            "jaccard_to_representative",
            "overlap_to_representative",
        )
        if c in removed
    ]
    return distribution, removed[columns].sort_values(["representative_term_id", "term_id"], kind="mergesort")


def pair_statistics(terms: dict[str, set[str]]) -> tuple[list[str], np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Every overlapping pair of terms: (ids, a, b, jaccard, overlap coefficient)."""
    ids = sorted(terms)
    genes = sorted(set().union(*terms.values())) if terms else []
    index = {g: i for i, g in enumerate(genes)}
    rows = [i for i, t in enumerate(ids) for _ in terms[t]]
    cols = [index[g] for t in ids for g in terms[t]]
    matrix = sparse.csr_matrix((np.ones(len(rows), dtype=np.int32), (rows, cols)), shape=(len(ids), len(genes)))
    product = (matrix @ matrix.T).tocoo()
    upper = product.row < product.col
    a, b, inter = product.row[upper], product.col[upper], product.data[upper]
    size = np.asarray(matrix.sum(1)).ravel()
    jaccard = inter / (size[a] + size[b] - inter)
    overlap = inter / np.minimum(size[a], size[b])
    return ids, a, b, jaccard, overlap


def _components(n: int, a: np.ndarray, b: np.ndarray, selected: np.ndarray) -> tuple[int, int]:
    graph = sparse.coo_matrix((np.ones(int(selected.sum())), (a[selected], b[selected])), shape=(n, n))
    count, labels = csgraph.connected_components(graph, directed=False)
    return int(count), int(np.bincount(labels).max()) if n else 0


def overlap_structure(build: Build) -> pd.DataFrame:
    """Nesting and similarity among kept terms, plus the effective number of independent sets."""
    ids, a, b, jaccard, overlap = pair_statistics(build.terms)
    n = len(ids)
    rows: list[dict[str, object]] = []
    for name, values, cuts in (
        ("jaccard", jaccard, (0.5, 0.7, 0.85)),
        ("overlap_coefficient", overlap, (0.8, 0.9, 1.0)),
    ):
        for cut in cuts:
            selected = values >= cut
            involved = len(set(a[selected]) | set(b[selected]))
            clusters, largest = _components(n, a, b, selected)
            rows.append(
                {
                    "measure": name,
                    "threshold": cut,
                    "pairs": int(selected.sum()),
                    "terms_involved": involved,
                    "share_involved": round(involved / n, 4) if n else 0,
                    "clusters": clusters,
                    "largest_cluster": largest,
                }
            )
    rows.append(
        {
            "measure": "participation_ratio_jaccard",
            "threshold": "",
            "pairs": len(jaccard),
            "terms_involved": n,
            "share_involved": "",
            "clusters": round(participation_ratio(n, a, b, jaccard), 1),
            "largest_cluster": "",
        }
    )
    return pd.DataFrame(rows)


def participation_ratio(n: int, a: np.ndarray, b: np.ndarray, weights: np.ndarray) -> float:
    """(sum lambda)^2 / sum lambda^2 of the term-term Jaccard matrix (diagonal 1): an effective number of sets."""
    if not n:
        return 0.0
    trace = float(n)
    frobenius = n + 2.0 * float(np.sum(weights**2))
    return trace**2 / frobenius


def gmt_summary(build: Build) -> pd.DataFrame:
    sizes = pd.Series({t: len(g) for t, g in build.terms.items()}, dtype=int)
    genes = set().union(*build.terms.values()) if build.terms else set()
    biotype = {}
    if len(build.annotation):
        biotype = build.annotation.drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id")["gene_biotype"]
    counts = collections.Counter(biotype.get(g, "not_in_annotation") for g in genes) if len(biotype) else {}
    quantiles = sizes.quantile([0, 0.05, 0.25, 0.5, 0.75, 0.95, 1]).round(0).astype(int).tolist() if len(sizes) else []
    rows = [
        ("terms", len(sizes)),
        ("unique_genes", len(genes)),
        ("memberships", int(sizes.sum())),
        ("size_quantiles_0_5_25_50_75_95_100", ",".join(map(str, quantiles))),
    ]
    rows += [(f"genes_biotype_{k}", v) for k, v in sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[:10]]
    return pd.DataFrame(rows, columns=["metric", "value"])


def gene_frequency(build: Build, top: int = 50) -> pd.DataFrame:
    counts = collections.Counter(g for genes in build.terms.values() for g in genes)
    symbol = {}
    if len(build.annotation):
        symbol = dict(zip(build.annotation["ensembl_gene_id"], build.annotation["gene_symbol"], strict=False))
    rows = [
        {
            "ensembl_gene_id": g,
            "gene_symbol": symbol.get(g, ""),
            "n_terms": n,
            "share_of_terms": round(n / len(build.terms), 4),
        }
        for g, n in counts.items()
    ]
    frame = pd.DataFrame(rows).sort_values(["n_terms", "ensembl_gene_id"], ascending=[False, True], kind="mergesort")
    return frame.head(top)


def same_name_groups(build: Build) -> pd.DataFrame:
    def key(name: str) -> str:
        name = re.sub(r"^(HP|WP|GOBP|GOMF|GOCC|REACTOME|KEGG MEDICUS REFERENCE|HALLMARK)[ _]", "", name, flags=re.I)
        return re.sub(r"[^a-z0-9]+", " ", name.lower()).strip()

    kept = build.manifest[build.manifest["kept"] == "True"]
    groups = kept.assign(name_key=kept["original_name"].map(key)).groupby("name_key")["source_tag"]
    shared = groups.agg(lambda s: ",".join(sorted(set(s))))
    counts = groups.nunique()
    out = pd.DataFrame({"name_key": shared.index, "source_tags": shared.values, "n_sources": counts.values})
    return out[out["n_sources"] > 1].reset_index(drop=True)


REPORTS: dict[str, Callable[[Build], pd.DataFrame]] = {
    "invariants": invariants,
    "source_summary": source_summary,
    "status_counts": status_counts,
    "unmapped_top": unmapped_tokens,
    "ambiguous": ambiguous_tokens,
    "rescues_top": rescues,
    "overlap_structure": overlap_structure,
    "gmt_summary": gmt_summary,
    "gene_frequency_top": gene_frequency,
    "same_name_groups": same_name_groups,
}


def review(root: Path, dest: Path) -> bool:
    """Write every review table for one build; True when every invariant holds."""
    build = Build(root)
    dest.mkdir(parents=True, exist_ok=True)
    tables = {name: function(build) for name, function in REPORTS.items()}
    tables["term_loss_distribution"], tables["term_loss_below_0.8"] = term_loss(build)
    tables["redundancy_cluster_sizes"], tables["redundancy_removed"] = redundancy(build)
    for name, frame in sorted(tables.items()):
        frame.to_csv(dest / f"{name}.tsv", sep="\t", index=False, lineterminator="\n")
    failed = tables["invariants"][~tables["invariants"]["passed"].astype(bool)]
    for row in failed.itertuples(index=False):
        print(f"{root.name}: invariant {row.check} failed ({row.n_failed}): {row.examples}", file=sys.stderr)
    return failed.empty


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("outdir", type=Path, help="An ALIEN output directory, or with --all a directory of them")
    parser.add_argument("dest", type=Path, help="Where to write the review TSVs")
    parser.add_argument("--all", action="store_true", help="Review every build directory under OUTDIR")
    args = parser.parse_args(argv)
    roots = sorted(p for p in args.outdir.iterdir() if (p / "MANIFEST.json").exists()) if args.all else [args.outdir]
    ok = [review(root, args.dest / root.name if args.all else args.dest) for root in roots]
    return 0 if all(ok) else 1


if __name__ == "__main__":
    raise SystemExit(main())
