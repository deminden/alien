"""A4: precision of every rescue stage, checked against NCBI Gene and then by hand.

    python a4_rescue_precision.py BUILD_ROOT GENE_INFO DEST [--judged JUDGED_TSV]

BUILD_ROOT holds one full build per preset (one target). For every mapping status other than a direct source ID
or an exact current symbol, the distinct (status, source tag, token) rows of ``symbol_rescues`` are pooled across
presets. 100 tokens per status are drawn with probability proportional to their memberships (all tokens when a
status has fewer). Each sampled token gets an automatic verdict from NCBI Gene, a nomenclature source independent
of HGNC's alias table:

- ``agrees``: NCBI lists the token as the symbol or a synonym of the mapped gene and of no other gene;
- ``conflict``: NCBI lists the token as the official symbol of a different gene;
- ``shared``: NCBI lists it as a synonym of the mapped gene and of other genes too;
- ``no_evidence``: NCBI does not list it for the mapped gene.

A hand-judged table (``--judged``; columns status, source_tag, input_gene, judgement in correct, wrong,
undecidable) overrides the automatic verdict. Precision is correct / (correct + wrong) per status and per source
tag, weighted by sampled tokens, with a Wilson 95% interval. ``agrees`` counts as correct and ``conflict`` as wrong
unless overridden; ``shared`` and ``no_evidence`` are undecidable until judged.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np
import pandas as pd

PLAIN = {"direct_source_ensembl", "hgnc_current_symbol"}
SAMPLE = 100
SEED = 20261208
AUTO = {"agrees": "correct", "conflict": "wrong", "shared": "undecidable", "no_evidence": "undecidable"}


def ncbi_index(path: Path) -> tuple[dict[str, set[str]], dict[str, set[str]]]:
    """Upper-cased token -> HGNC symbols of the NCBI genes whose symbol is it, and whose synonyms include it.

    Genes are compared by their nomenclature-authority (HGNC) symbol, so a gene with several Ensembl IDs, or none
    (mitochondrial genes), still compares correctly.
    """
    columns = ["Symbol", "Synonyms", "Symbol_from_nomenclature_authority"]
    info = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, usecols=columns)
    symbol: dict[str, set[str]] = {}
    synonym: dict[str, set[str]] = {}
    for sym, syns, authority in info.itertuples(index=False):
        gene = authority if authority not in ("", "-") else sym
        symbol.setdefault(sym.upper(), set()).add(gene)
        for name in syns.split("|") if syns != "-" else ():
            synonym.setdefault(name.upper(), set()).add(gene)
    return symbol, synonym


def verdict(token: str, gene: str, symbol: dict[str, set[str]], synonym: dict[str, set[str]]) -> str:
    """``gene`` is the HGNC symbol ALIEN mapped the token to."""
    key = token.upper()
    own, syn = symbol.get(key, set()), synonym.get(key, set())
    if gene in own:
        return "agrees" if not (syn - {gene}) else "shared"
    if own:
        return "conflict"
    if gene in syn:
        return "shared" if syn - {gene} else "agrees"
    return "no_evidence"


def pooled_rescues(root: Path) -> pd.DataFrame:
    frames = []
    for build in sorted(p for p in root.iterdir() if (p / "MANIFEST.json").exists()):
        table = pd.read_csv(build / "metadata/symbol_rescues.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
        frames.append(table.assign(preset=build.name))
    table = pd.concat(frames, ignore_index=True)
    table = table[~table["mapping_status"].isin(PLAIN)]
    table["n_memberships"] = table["n_memberships"].astype(int)
    keys = ["mapping_status", "source_tag", "input_gene", "mapped_symbol", "ensembl_gene_id"]
    return (
        table.groupby(keys)
        .agg(
            memberships=("n_memberships", "sum"),
            presets=("preset", lambda s: ",".join(sorted(set(s)))),
            example_term_id=("example_term_id", "first"),
        )
        .reset_index()
    )


def sample(pooled: pd.DataFrame) -> pd.DataFrame:
    rng = np.random.default_rng(SEED)
    picks = []
    for _, group in pooled.groupby("mapping_status", sort=True):
        if len(group) <= SAMPLE:
            picks.append(group)
            continue
        weights = group["memberships"].to_numpy(dtype=float)
        chosen = rng.choice(len(group), size=SAMPLE, replace=False, p=weights / weights.sum())
        picks.append(group.iloc[np.sort(chosen)])
    return pd.concat(picks, ignore_index=True)


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if not n:
        return (math.nan, math.nan)
    p = k / n
    centre = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return (round(centre - half, 3), round(centre + half, 3))


def precision(frame: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
    rows = []
    for key, group in frame.groupby(keys, sort=True):
        counts = group["judgement"].value_counts()
        k, w = int(counts.get("correct", 0)), int(counts.get("wrong", 0))
        low, high = wilson(k, k + w)
        rows.append(
            {
                **dict(zip(keys, key if isinstance(key, tuple) else (key,), strict=True)),
                "tokens_judged": len(group),
                "correct": k,
                "wrong": w,
                "undecidable": int(counts.get("undecidable", 0)),
                "precision": round(k / (k + w), 3) if k + w else math.nan,
                "ci_low": low,
                "ci_high": high,
                "memberships_in_sample": int(group["memberships"].sum()),
            }
        )
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("root", type=Path)
    parser.add_argument("gene_info", type=Path)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--judged", type=Path, default=None)
    args = parser.parse_args()
    args.dest.mkdir(parents=True, exist_ok=True)
    symbol, synonym = ncbi_index(args.gene_info)
    pooled = pooled_rescues(args.root)
    drawn = sample(pooled)
    drawn["ncbi_verdict"] = [
        verdict(t, g, symbol, synonym) for t, g in zip(drawn["input_gene"], drawn["mapped_symbol"], strict=True)
    ]
    drawn["judgement"] = drawn["ncbi_verdict"].map(AUTO)
    if args.judged is not None and args.judged.exists():
        judged = pd.read_csv(args.judged, sep="\t", dtype=str, keep_default_na=False)
        override = judged.set_index(["mapping_status", "source_tag", "input_gene"])["judgement"].to_dict()
        keys = zip(drawn["mapping_status"], drawn["source_tag"], drawn["input_gene"], strict=True)
        drawn["judgement"] = [override.get(k, j) for k, j in zip(keys, drawn["judgement"], strict=True)]
    totals = pooled.groupby("mapping_status").agg(tokens=("input_gene", "size"), memberships=("memberships", "sum"))
    totals.reset_index().to_csv(args.dest / "status_totals.tsv", sep="\t", index=False)
    drawn.to_csv(args.dest / "sample.tsv", sep="\t", index=False)
    by_status = precision(drawn, ["mapping_status"])
    by_status.to_csv(args.dest / "precision_by_status.tsv", sep="\t", index=False)
    precision(drawn, ["mapping_status", "source_tag"]).to_csv(
        args.dest / "precision_by_status_and_source.tsv", sep="\t", index=False
    )
    print(totals.to_string())
    print(by_status.to_string(index=False))


if __name__ == "__main__":
    main()
