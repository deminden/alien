"""Compare two review directories written by scripts/review_outputs.py (one sub-directory per preset).

    python compare_reviews.py BASE NEW [DEST]

Prints, per preset, failed invariants, kept terms and genes, and status counts that changed; with DEST also writes
``status_changes.tsv`` and ``kept_changes.tsv`` there.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd


def read(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False) if path.exists() else pd.DataFrame()


def status_changes(base: Path, new: Path, preset: str) -> pd.DataFrame:
    def long(path: Path) -> pd.Series:
        frame = read(path / preset / "status_counts.tsv")
        if frame.empty:
            return pd.Series(dtype=int)
        melted = frame.melt(id_vars="mapping_status", var_name="source_tag", value_name="n")
        return melted.set_index(["mapping_status", "source_tag"])["n"].astype(int)

    joined = pd.concat({"before": long(base), "after": long(new)}, axis=1).fillna(0).astype(int)
    joined = joined[joined["before"] != joined["after"]].reset_index()
    return joined.assign(preset=preset, change=joined["after"] - joined["before"])


def kept_changes(base: Path, new: Path, preset: str) -> pd.DataFrame:
    def summary(path: Path) -> dict[str, str]:
        frame = read(path / preset / "gmt_summary.tsv")
        return dict(zip(frame["metric"], frame["value"], strict=True)) if not frame.empty else {}

    before, after = summary(base), summary(new)
    rows = [
        {"preset": preset, "metric": m, "before": before.get(m, ""), "after": after.get(m, "")}
        for m in ("terms", "unique_genes", "memberships")
        if before.get(m) != after.get(m)
    ]
    return pd.DataFrame(rows, columns=["preset", "metric", "before", "after"])


def main() -> None:
    base, new = Path(sys.argv[1]), Path(sys.argv[2])
    dest = Path(sys.argv[3]) if len(sys.argv) > 3 else None
    presets = sorted(p.name for p in new.iterdir() if p.is_dir())
    statuses, kept = [], []
    for preset in presets:
        invariants = read(new / preset / "invariants.tsv")
        failed = invariants[invariants["passed"] != "True"] if not invariants.empty else invariants
        print(f"== {preset}: invariants {'all hold' if failed.empty else 'FAILED: ' + ', '.join(failed['check'])}")
        kept.append(kept_changes(base, new, preset))
        statuses.append(status_changes(base, new, preset))
        print(kept[-1].to_string(index=False) if not kept[-1].empty else "   terms, genes and memberships unchanged")
        if not statuses[-1].empty:
            print(statuses[-1].drop(columns="preset").to_string(index=False))
    if dest is not None:
        dest.mkdir(parents=True, exist_ok=True)
        pd.concat(statuses).to_csv(dest / "status_changes.tsv", sep="\t", index=False)
        pd.concat(kept).to_csv(dest / "kept_changes.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
