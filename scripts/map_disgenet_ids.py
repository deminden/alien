#!/usr/bin/env python3
"""Map the term IDs of Enrichr's DisGeNET library to the IDs of the scored DisGeNET source, by disease name.

    python scripts/map_disgenet_ids.py BUILD_DIR [--out third_party/disgenet/enrichr_term_ids.tsv]

BUILD_DIR is a full build of ``disease_phenotype_enrichr``. Names are compared ignoring case (``exact``), then also
ignoring punctuation when that leaves one candidate (``punctuation``); others stay unmatched. Nothing is guessed.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import pandas as pd

from alien.io.tables import read_table, write_table
from alien.sources.disgenet import DATA_DIRECTORY, DISEASES_FILE

ROOT = Path(__file__).resolve().parents[1]


def _plain(name: str) -> str:
    return re.sub(r"[^a-z0-9]+", " ", name.lower()).strip()


def map_ids(old: pd.DataFrame, diseases: pd.DataFrame) -> pd.DataFrame:
    """``old`` has ``term_id`` and ``original_name``; one row per old term, sorted by ID."""
    exact = {name.lower(): cui for name, cui in zip(diseases["name"], diseases["disease_id"], strict=True)}
    plain: dict[str, set[str]] = {}
    for name, cui in zip(diseases["name"], diseases["disease_id"], strict=True):
        plain.setdefault(_plain(name), set()).add(cui)
    rows = []
    for term_id, name in sorted(zip(old["term_id"], old["original_name"], strict=True)):
        cui, how = exact.get(name.lower(), ""), "exact"
        if not cui:
            candidates = plain.get(_plain(name), set())
            cui, how = (next(iter(candidates)), "punctuation") if len(candidates) == 1 else ("", "")
        rows.append((term_id, f"DISGENET__{cui}" if cui else "", name, how))
    return pd.DataFrame(rows, columns=["enrichr_term_id", "term_id", "name", "match"])


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("build", type=Path)
    parser.add_argument("--out", type=Path, default=ROOT / DATA_DIRECTORY / "enrichr_term_ids.tsv")
    args = parser.parse_args()
    manifest = read_table(args.build / "metadata" / "term_manifest.tsv.gz")
    old = manifest[manifest["source_tag"] == "DISGENET"].drop_duplicates("term_id")
    table = map_ids(old, read_table(ROOT / DATA_DIRECTORY / DISEASES_FILE))
    write_table(table, args.out)
    print(table["match"].replace("", "unmatched").value_counts().to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
