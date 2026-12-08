"""A2c: alias-mapped tokens that HGNC lists as withdrawn entries (often phenotype or locus symbols).

    python a2c_withdrawn.py WITHDRAWN_TXT OUTROOT DEST

OUTROOT holds one full build per preset. Writes ``alias_rescues_withdrawn.tsv`` (every alias-mapped token whose
name is an HGNC "Entry Withdrawn" symbol, with an example term for hand checking) and ``summary.tsv``.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

ALIAS_STATUSES = {"hgnc_alias_symbol", "hgnc_case_insensitive_symbol"}
REVIEW_TOKENS = ("AAA1", "AAT1", "IBD2", "COD2", "PCAP", "SMA4", "HPC3", "PKD3")


def withdrawn_symbols(path: Path) -> pd.DataFrame:
    table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    table.columns = ["hgnc_id", "status", "symbol", "merged_into"]
    return table


def main() -> None:
    withdrawn_path, root, dest = (Path(a) for a in sys.argv[1:4])
    dest.mkdir(parents=True, exist_ok=True)
    withdrawn = withdrawn_symbols(withdrawn_path)
    entry = set(withdrawn.loc[withdrawn["status"] == "Entry Withdrawn", "symbol"])
    frames = []
    for build in sorted(p for p in root.iterdir() if (p / "MANIFEST.json").exists()):
        rescues = pd.read_csv(build / "metadata/symbol_rescues.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
        frames.append(rescues[rescues["mapping_status"].isin(ALIAS_STATUSES)].assign(preset=build.name))
    alias = pd.concat(frames, ignore_index=True)
    alias["n_memberships"] = alias["n_memberships"].astype(int)
    alias["withdrawn_entry"] = alias["input_gene"].isin(entry)
    alias["withdrawn_entry_casefold"] = alias["input_gene"].str.upper().isin({s.upper() for s in entry})
    hits = alias[alias["withdrawn_entry_casefold"]].sort_values(
        ["n_memberships", "input_gene"], ascending=[False, True]
    )
    columns = [
        "preset",
        "source_tag",
        "input_gene",
        "mapping_status",
        "mapped_symbol",
        "n_memberships",
        "n_terms",
        "example_term_id",
    ]
    hits[columns].to_csv(dest / "alias_rescues_withdrawn.tsv", sep="\t", index=False)
    summary = alias.groupby("source_tag").agg(
        alias_tokens=("input_gene", "nunique"),
        alias_memberships=("n_memberships", "sum"),
        withdrawn_tokens=("input_gene", lambda s: s[alias.loc[s.index, "withdrawn_entry_casefold"]].nunique()),
        withdrawn_memberships=("n_memberships", lambda s: s[alias.loc[s.index, "withdrawn_entry_casefold"]].sum()),
    )
    summary.reset_index().to_csv(dest / "summary.tsv", sep="\t", index=False)
    review = pd.DataFrame({"token": REVIEW_TOKENS, "entry_withdrawn": [t in entry for t in REVIEW_TOKENS]})
    review.to_csv(dest / "review_tokens.tsv", sep="\t", index=False)
    print(summary.to_string())
    print(review.to_string(index=False))
    print(hits[columns].to_string(index=False))


if __name__ == "__main__":
    main()
