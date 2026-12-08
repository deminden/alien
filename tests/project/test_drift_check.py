from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pandas as pd

SCRIPT = Path(__file__).parents[2] / "scripts" / "drift_check.py"
_spec = importlib.util.spec_from_file_location("drift_check", SCRIPT)
assert _spec and _spec.loader
drift_check = importlib.util.module_from_spec(_spec)
sys.modules["drift_check"] = drift_check
_spec.loader.exec_module(drift_check)


def _write(directory: Path, kept: dict[str, int], unmapped: list[str], passed: bool = True) -> Path:
    directory.mkdir(parents=True)
    rows = [{"source_tag": tag, "n_kept": n, "memberships": n * 10} for tag, n in kept.items()]
    pd.DataFrame(rows).to_csv(directory / "source_summary.tsv", sep="\t", index=False)
    pd.DataFrame({"input_gene": unmapped, "memberships": range(len(unmapped), 0, -1)}).to_csv(
        directory / "unmapped_top.tsv", sep="\t", index=False
    )
    invariants = pd.DataFrame([{"check": "sizes_within_limits", "passed": passed, "examples": "" if passed else "T1"}])
    invariants.to_csv(directory / "invariants.tsv", sep="\t", index=False)
    return directory


def test_no_drift_within_tolerance(tmp_path: Path) -> None:
    reference = _write(tmp_path / "ref", {"GOBP": 1000, "H": 50}, ["A", "B"])
    review = _write(tmp_path / "now", {"GOBP": 1030, "H": 50}, ["B", "A"])
    assert drift_check.drift(review, reference, 0.05) == []


def test_drift_is_reported(tmp_path: Path) -> None:
    reference = _write(tmp_path / "ref", {"GOBP": 1000, "H": 50}, ["A"])
    review = _write(tmp_path / "now", {"GOBP": 800, "NEW": 5}, ["A", *[f"T{i}" for i in range(12)]], passed=False)
    findings = drift_check.drift(review, reference, 0.05)
    assert "invariant sizes_within_limits failed: T1" in findings
    assert "source H is missing" in findings and "source NEW is new" in findings
    assert any(f.startswith("GOBP n_kept: 1000 -> 800") for f in findings)
    assert any("12 new tokens" in f for f in findings)


def test_exclusion_counts_have_their_own_tolerance(tmp_path: Path) -> None:
    reference = _write(tmp_path / "ref", {"KEGG_MEDICUS": 100}, ["A"])
    review = _write(tmp_path / "now", {"KEGG_MEDICUS": 100}, ["A"])
    for directory, excluded in ((reference, 254), (review, 180)):
        table = pd.read_csv(directory / "source_summary.tsv", sep="\t")
        table["removed_excluded_term"] = excluded
        table.to_csv(directory / "source_summary.tsv", sep="\t", index=False)
    assert drift_check.drift(review, reference, 0.05) == ["KEGG_MEDICUS removed_excluded_term: 254 -> 180"]
