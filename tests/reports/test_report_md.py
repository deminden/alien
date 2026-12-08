from __future__ import annotations

import pandas as pd

from alien import build
from alien.reports.report_md import markdown_table

from conftest import MiniWorld


def test_report_summarizes_the_build(mini_world: MiniWorld) -> None:
    gmt = mini_world.gmt("lib.gmt", {"A": ["G1", "G2", "G3", "NOPE1"], "TINY": ["G1"]})
    result = build(config=mini_world.config(gmt))
    report = (result.outdir / "qc" / "report.md").read_text(encoding="utf-8")
    assert report.startswith("# ALIEN build report")
    for heading in ("## Sources", "## Terms through the filters", "## Mapping per source", "## Warnings"):
        assert heading in report
    assert "| NOPE1 |" in report  # the unmapped token is listed
    assert "too_small" in report  # TINY is removed by size
    assert "| LOCAL |" in report


def test_markdown_table_escapes_pipes_and_formats_numbers() -> None:
    frame = pd.DataFrame({"name": ["a|b"], "rate": [0.9996361], "n": [3.0]})
    assert markdown_table(frame) == ["| name | rate | n |", "|---|---|---|", "| a\\|b | 0.9996 | 3 |"]
    assert markdown_table(pd.DataFrame()) == ["—"]
