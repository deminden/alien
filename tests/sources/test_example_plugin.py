"""The example plugin under examples/plugin, exercised when it is installed (as in CI)."""

from __future__ import annotations

from pathlib import Path

import pytest

from alien.cache import ResourceCache
from alien.config import load_config
from alien.sources import load_source_memberships

pytest.importorskip("alien_example_plugin")


def test_example_plugin_loads_through_its_entry_point(tmp_path: Path) -> None:
    table = tmp_path / "lab_sets.tsv"
    table.write_text("term\tgene\nT cell activation\tCD3E\nT cell activation\tCD28\n", encoding="utf-8")
    config = load_config(
        {
            "sources": [
                {
                    "type": "plugin",
                    "plugin": "example_tsv",
                    "source_tag": "LAB",
                    "family": "biology_process_pathway",
                    "options": {"path": str(table)},
                }
            ],
            "targets": [],
        }
    )
    frame = load_source_memberships(config, ResourceCache(tmp_path))
    assert frame["term_id"].unique().tolist() == ["LAB__T_CELL_ACTIVATION"]
    assert sorted(frame["gene_symbol"]) == ["CD28", "CD3E"]
