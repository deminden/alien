#!/usr/bin/env python3
"""Derive third_party/disgenet/*.tsv[.gz] from DisGeNET's SQLite release, deterministically.

    python scripts/derive_disgenet.py data/disgenet_2020.db [--out third_party/disgenet]

One row per gene-disease pair, without pairs that only animal-model databases support. The two files are licensed
CC BY-NC-SA 4.0, not MIT. Prints their sha256 for PINNED_SHA256 in src/alien/sources/disgenet.py; gzip bytes depend
on the zlib build, so another machine may give another sha256 for the same (compared) content.
"""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

import pandas as pd

from alien.errors import SourceError
from alien.io.http import file_digests
from alien.io.tables import write_table
from alien.resources.disgenet_db import ANIMAL_DATABASES, only_from, read_database
from alien.sources.disgenet import DATA_DIRECTORY, DISEASES_FILE, PAIRS_FILE

ROOT = Path(__file__).resolve().parents[1]
DATABASE_SHA256 = "a20f1b4084cac6335104c69455a84b78f5a85ffc31ace7e94eee8bc6a217bc7e"


def derive(database: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """The pair and disease tables as committed; diseases left without a pair are dropped."""
    pairs, diseases = read_database(database)
    pairs = pairs[~only_from(pairs["sources"], frozenset(ANIMAL_DATABASES))].reset_index(drop=True)
    return pairs, diseases[diseases["disease_id"].isin(set(pairs["disease_id"]))].reset_index(drop=True)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("database", type=Path)
    parser.add_argument("--out", type=Path, default=ROOT / DATA_DIRECTORY)
    args = parser.parse_args()
    digest = file_digests(args.database)[0]
    if digest != DATABASE_SHA256:
        raise SourceError(f"{args.database}: sha256 {digest} is not DisGeNET v7.0 ({DATABASE_SHA256}).")
    for name, frame in zip((PAIRS_FILE, DISEASES_FILE), derive(args.database), strict=True):
        write_table(frame, args.out / name)
        data = (args.out / name).read_bytes()
        print(f"{name}\t{len(frame)} rows\t{len(data)} bytes\t{hashlib.sha256(data).hexdigest()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
