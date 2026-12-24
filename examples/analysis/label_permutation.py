"""Test gene sets against shuffled sample labels, refitting the contrast for every shuffle.

    python label_permutation.py --counts counts.tsv --design design.tsv --strata strata.tsv --size-factors factors.tsv
                                --gmt FILE... --work DIR --out terms.tsv [--permutations 200] [--jobs 4]

Preranked enrichment treats genes as independent. Genes of one set move together, so a random split of the samples also
gives "significant" sets. Here each set is compared with itself: its score with the real labels against its scores
with labels shuffled within strata, each from a full rsdeseq2 Wald fit with the same covariates.

A set's score is the mean normal score of its genes' ranks, times the square root of the number of genes. Ranks keep a
few extreme genes (XIST, the Y chromosome) from deciding the result; NES is bounded, so it separates less.

``design.tsv`` has one row per sample, an ``Intercept``, the covariates (numeric ones scaled) and ``label`` (0/1) last.
``strata.tsv`` has columns ``sample`` and ``stratum``. Fits are kept in ``--work``; an interrupted run continues.
Needs rsdeseq2 (``cargo install rsdeseq2``), numpy, pandas and scipy.
"""

from __future__ import annotations

import argparse
import hashlib
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse, stats


def shuffled(label: np.ndarray, strata: np.ndarray, seed: int, run: int) -> np.ndarray:
    """Run 0 is the real label; the others are shuffled within each stratum."""
    out = label.copy()
    if run:
        rng = np.random.default_rng([seed, run])
        for stratum in np.unique(strata):
            where = np.flatnonzero(strata == stratum)
            out[where] = rng.permutation(label[where])
    return out


def fit(args: argparse.Namespace, design: pd.DataFrame, strata: np.ndarray, run: int) -> pd.Series:
    saved = args.work / f"{run:04d}.parquet"
    if not saved.exists():
        design_path, output = args.work / f"{run:04d}.design.tsv", args.work / f"{run:04d}.wald.tsv"
        label = shuffled(design["label"].to_numpy(), strata, args.seed, run)
        design.assign(label=label).to_csv(design_path, sep="\t", index_label="sample")
        command = [args.rsdeseq2, "wald", "--counts", str(args.counts), "--design", str(design_path)]
        command += ["--size-factors", str(args.size_factors), "--coefficient-name", "label", "--output", str(output)]
        done = subprocess.run(command, capture_output=True, text=True, check=False)
        if done.returncode:
            raise SystemExit(f"rsdeseq2 failed on shuffle {run}: {done.stderr.strip()[-500:]}")
        part = saved.with_suffix(".part")
        pd.read_csv(output, sep="\t", index_col="gene")[["stat"]].astype("float32").to_parquet(part)
        part.replace(saved)
        for path in (design_path, output, Path(f"{output}.complete.json")):
            path.unlink(missing_ok=True)
    return pd.read_parquet(saved)["stat"].rename(run)


def fingerprint(args: argparse.Namespace) -> str:
    digest = hashlib.sha256(str(args.seed).encode())
    for path in (args.counts, args.design, args.strata, args.size_factors):
        digest.update(path.read_bytes())
    return digest.hexdigest()


def fit_all(args: argparse.Namespace) -> pd.DataFrame:
    """Wald statistics, genes by runs."""
    args.work.mkdir(parents=True, exist_ok=True)
    marker, now = args.work / "inputs.sha256", fingerprint(args)
    if marker.exists() and marker.read_text() != now:
        raise SystemExit(f"{args.work} holds fits of other inputs; use another --work directory.")
    marker.write_text(now)
    design = pd.read_csv(args.design, sep="\t", index_col=0)
    strata = pd.read_csv(args.strata, sep="\t", index_col=0, dtype=str)["stratum"].reindex(design.index).to_numpy()
    if design.columns[-1] != "label" or pd.isna(strata).any():
        raise SystemExit("The design must end with a column 'label' and every sample needs a stratum.")
    with ThreadPoolExecutor(args.jobs) as pool:
        columns = list(pool.map(lambda run: fit(args, design, strata, run), range(args.permutations + 1)))
    return pd.concat(columns, axis=1).dropna()


def set_scores(fits: pd.DataFrame, sets: dict[str, list[str]], smallest: int, largest: int) -> pd.DataFrame:
    """Scores, sets by runs, with the number of ranked genes as column ``size``."""
    normal = stats.norm.ppf((fits.rank().to_numpy() - 0.5) / len(fits))
    index = pd.Index(fits.index.str.replace(r"\.\d+", "", regex=True))
    members = {name: index.get_indexer(pd.Index(genes).unique()) for name, genes in sets.items()}
    members = {name: found[found >= 0] for name, found in members.items()}
    members = {name: found for name, found in members.items() if smallest <= len(found) <= largest}
    sizes = np.array([len(found) for found in members.values()])
    where = (np.repeat(np.arange(len(members)), sizes), np.concatenate(list(members.values())))
    matrix = sparse.csr_matrix((np.ones(sizes.sum()), where), shape=(len(members), len(fits)))
    scores = pd.DataFrame((matrix @ normal) / np.sqrt(sizes)[:, None], index=list(members), columns=fits.columns)
    scores.insert(0, "size", sizes)
    return scores


def against_others(null: np.ndarray) -> np.ndarray:
    """Each shuffle standardized by the other shuffles, as the real contrast is by all of them."""
    n = len(null)
    total, squares = null.sum(0), (null**2).sum(0)
    mean = (total - null) / (n - 1)
    variance = ((squares - null**2) / (n - 1) - mean**2) * (n - 1) / (n - 2)
    return (null - mean) / np.sqrt(np.maximum(variance, 1e-12))


def test_sets(scores: pd.DataFrame) -> pd.DataFrame:
    """z, permutation p-value per set, and the false discovery rate over the sets given."""
    values = scores.drop(columns="size").to_numpy().T
    real, null = values[0], values[1:]
    centre, spread = null.mean(0), null.std(0, ddof=1)
    z = (real - centre) / spread
    p = (1 + (np.abs(null - centre) >= np.abs(real - centre)).sum(0)) / (len(null) + 1)
    order = np.argsort(-np.abs(z))
    pooled = np.sort(np.abs(against_others(null)).ravel())
    beaten = len(pooled) - np.searchsorted(pooled, np.abs(z)[order], side="left")
    expected = np.maximum(beaten, 1) / len(null)  # a finite number of shuffles never shows a rate of zero
    ratio = expected / np.arange(1, len(z) + 1)
    fdr = np.empty(len(z))
    fdr[order] = np.minimum(np.minimum.accumulate(ratio[::-1])[::-1], 1)
    table = {"size": scores["size"], "z": z, "p_permutation": p, "fdr_permutation": fdr}
    return pd.DataFrame(table, index=scores.index)


def read_sets(path: Path) -> dict[str, list[str]]:
    rows = (line.split("\t") for line in path.read_text(encoding="utf-8").splitlines())
    return {row[0]: row[2:] for row in rows}


def parser() -> argparse.ArgumentParser:
    out = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    for name in ("--counts", "--design", "--strata", "--size-factors", "--work", "--out"):
        out.add_argument(name, type=Path, required=True)
    out.add_argument("--gmt", type=Path, nargs="+", required=True)
    out.add_argument("--permutations", type=int, default=200)
    out.add_argument("--jobs", type=int, default=4, help="fits at the same time")
    out.add_argument("--seed", type=int, default=42)
    out.add_argument("--min-size", type=int, default=10)
    out.add_argument("--max-size", type=int, default=500)
    out.add_argument("--rsdeseq2", default=os.environ.get("RSDESEQ2_BIN", "rsdeseq2"))
    return out


def main() -> None:
    args = parser().parse_args()
    fits = fit_all(args)
    tables = []
    for gmt in args.gmt:
        scores = set_scores(fits, read_sets(gmt), args.min_size, args.max_size)
        tables.append(test_sets(scores).assign(gmt=str(gmt)))
    table = pd.concat(tables).rename_axis("pathway").reset_index()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    table.round({"z": 3, "p_permutation": 5, "fdr_permutation": 5}).to_csv(args.out, sep="\t", index=False)
    print(f"{len(table)} sets, {fits.shape[1] - 1} shuffles, {len(fits)} genes: {args.out}")


if __name__ == "__main__":
    main()
