"""A minimal ALIEN source plugin: term and gene columns from a TSV file.

Install it next to ALIEN (``pip install ./examples/plugin``) and configure::

    sources:
      - type: plugin
        plugin: example_tsv
        source_tag: LAB
        family: biology_process_pathway
        options: {path: lab_sets.tsv}
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd

from alien.cache import ResourceCache


def load(options: dict[str, Any], cache: ResourceCache) -> pd.DataFrame:
    """Rows of ``options["path"]`` (columns ``term`` and ``gene``) as canonical memberships."""
    path = Path(options["path"])
    table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    return pd.DataFrame(
        {
            "term_id": "LAB__" + table["term"].str.upper().str.replace(r"[^A-Z0-9]+", "_", regex=True),
            "original_name": table["term"],
            "gene_symbol": table["gene"],
            "source": "Lab gene sets",
            "collection": path.stem,
        }
    )
