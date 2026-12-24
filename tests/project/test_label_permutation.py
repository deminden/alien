"""The label-permutation test of the example contrasts (examples/analysis/label_permutation.py)."""

from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("scipy")
SCRIPT = Path(__file__).resolve().parents[2] / "examples" / "analysis" / "label_permutation.py"


@pytest.fixture(scope="module")
def lp():
    spec = importlib.util.spec_from_file_location("label_permutation", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_labels_move_only_within_strata(lp) -> None:
    label, strata = np.array([1.0, 1, 0, 0, 1, 0, 0, 0]), np.array(list("aaaabbbb"))
    assert (lp.shuffled(label, strata, 1, 0) == label).all()
    runs = [lp.shuffled(label, strata, 1, run) for run in range(1, 30)]
    assert all(run[:4].sum() == 2 and run[4:].sum() == 1 for run in runs)
    assert len({tuple(run) for run in runs}) > 5
    assert (runs[0] == lp.shuffled(label, strata, 1, 1)).all()


def test_coordinated_set_is_not_evidence_but_a_planted_shift_is(lp) -> None:
    rng = np.random.default_rng(0)
    fits = pd.DataFrame(rng.normal(size=(3000, 101)), index=[f"ENSG{i:011d}.1" for i in range(3000)])
    fits.iloc[:50] += rng.normal(scale=2, size=101)  # these genes move together under every labelling
    fits.iloc[:50, 0] = fits.iloc[:50, 0] - fits.iloc[:50, 0].mean() + 2
    fits.iloc[50:100, 0] += 2
    genes = list(fits.index.str.replace(".1", "", regex=False))
    sets = {"together": genes[:50], "shifted": genes[50:100]}
    sets |= {f"other{i}": genes[100 + 20 * i : 120 + 20 * i] for i in range(100)}
    table = lp.test_sets(lp.set_scores(fits, sets | {"tiny": genes[:3]}, 10, 500))
    assert "tiny" not in table.index and table.loc["shifted", "size"] == 50
    assert table.loc["shifted", "fdr_permutation"] < 0.05 and table.loc["shifted", "z"] > 5
    assert (table["fdr_permutation"] > 0).all()
    assert table.loc["together", "p_permutation"] > 0.1
    assert (table["fdr_permutation"] < 0.05).sum() <= 2


def test_fits_of_other_inputs_are_not_reused(lp, tmp_path: Path) -> None:
    paths = {name: tmp_path / name for name in ("counts", "design", "strata", "size_factors")}
    paths["counts"].write_text("gene\ts1\ts2\ng\t1\t2\n")
    paths["design"].write_text("sample\tIntercept\tlabel\ns1\t1\t0\ns2\t1\t1\n")
    paths["strata"].write_text("sample\tstratum\ns1\ta\ns2\ta\n")
    paths["size_factors"].write_text("sample\tf\ns1\t1\ns2\t1\n")
    args = argparse.Namespace(**paths, work=tmp_path / "fits", permutations=1, jobs=1, seed=1, rsdeseq2="none")
    args.work.mkdir()
    for run in (0, 1):
        pd.DataFrame({"stat": [1.0]}, index=pd.Index(["g"], name="gene")).to_parquet(args.work / f"{run:04d}.parquet")
    assert lp.fit_all(args).shape == (1, 2)
    paths["counts"].write_text("gene\ts1\ts2\ng\t1\t3\n")
    with pytest.raises(SystemExit, match="other inputs"):
        lp.fit_all(args)
