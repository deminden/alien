#!/usr/bin/env python3
"""Compare one preset's review tables against the committed reference and report upstream drift.

    python scripts/drift_check.py REVIEW_DIR REFERENCE_DIR [--tolerance 0.05] [--report drift.md]

Both directories hold the tables `scripts/review_outputs.py` writes for one preset. Drift is: a failed invariant; a
source tag that appears or disappears; kept terms or memberships of a source changing by more than the tolerance,
or the terms removed by exclusion rules by more than 20%;
or most frequent unmapped tokens that are new (the reference's top list is the expected set). Exit status 1 on drift.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

NEW_UNMAPPED_LIMIT = 10
#: Exclusion rules match term names; a change of more than this share in what they remove means upstream renamed terms.
EXCLUSION_TOLERANCE = 0.20


def _read(directory: Path, name: str) -> pd.DataFrame:
    path = directory / name
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False) if path.exists() else pd.DataFrame()


def _relative_change(new: float, old: float) -> float:
    return abs(new - old) / old if old else float(new != old)


def source_drift(review: pd.DataFrame, reference: pd.DataFrame, tolerance: float) -> list[str]:
    """Sources added or removed, and kept-term or membership counts moving by more than ``tolerance``."""
    new = review.set_index("source_tag") if not review.empty else pd.DataFrame()
    old = reference.set_index("source_tag") if not reference.empty else pd.DataFrame()
    findings = [f"source {tag} is missing" for tag in sorted(set(old.index) - set(new.index))]
    findings += [f"source {tag} is new" for tag in sorted(set(new.index) - set(old.index))]
    for tag in sorted(set(new.index) & set(old.index)):
        for column, limit in (
            ("n_kept", tolerance),
            ("memberships", tolerance),
            ("removed_excluded_term", EXCLUSION_TOLERANCE),
        ):
            if column not in new.columns or column not in old.columns:
                continue
            now, before = float(new.at[tag, column] or 0), float(old.at[tag, column] or 0)
            if _relative_change(now, before) > limit:
                findings.append(f"{tag} {column}: {before:g} -> {now:g}")
    return findings


def unmapped_drift(review: pd.DataFrame, reference: pd.DataFrame) -> list[str]:
    """Tokens among the most frequent unmapped ones that the reference did not list at all."""
    if review.empty:
        return []
    known = set(reference.get("token", reference.get("input_gene", pd.Series(dtype=str))))
    column = "token" if "token" in review else "input_gene"
    new = [token for token in review[column].head(50) if token not in known]
    if len(new) > NEW_UNMAPPED_LIMIT:
        return [f"{len(new)} new tokens among the 50 most frequent unmapped: {', '.join(new[:20])}"]
    return []


def drift(review_dir: Path, reference_dir: Path, tolerance: float) -> list[str]:
    invariants = _read(review_dir, "invariants.tsv")
    failed = invariants[invariants["passed"].str.lower() != "true"] if not invariants.empty else invariants
    findings = [f"invariant {row.check} failed: {row.examples}" for row in failed.itertuples()]
    findings += source_drift(
        _read(review_dir, "source_summary.tsv"), _read(reference_dir, "source_summary.tsv"), tolerance
    )
    findings += unmapped_drift(_read(review_dir, "unmapped_top.tsv"), _read(reference_dir, "unmapped_top.tsv"))
    return findings


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("review", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("--tolerance", type=float, default=0.05)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    findings = drift(args.review, args.reference, args.tolerance)
    text = "\n".join([f"## Drift in {args.review.name}", "", *(f"- {f}" for f in findings or ["none"])]) + "\n"
    if args.report:
        args.report.write_text(text, encoding="utf-8")
    sys.stdout.write(text)
    return 1 if findings else 0


if __name__ == "__main__":
    raise SystemExit(main())
