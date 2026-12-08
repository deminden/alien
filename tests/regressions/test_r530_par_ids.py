"""A5: every spelling of a pseudoautosomal chrY copy normalizes to the gene's stable ID."""

from __future__ import annotations

import pytest

from alien.model import ensembl_stable_id


@pytest.mark.parametrize(
    ("raw", "stable"),
    [
        ("ENSG00000182378.15", "ENSG00000182378"),
        ("ENSG00000182378.15_PAR_Y", "ENSG00000182378"),
        ("ENSG00000182378_PAR_Y", "ENSG00000182378"),
        ("ENSGR0000182378.5", "ENSG00000182378"),
        ("ENSGR0000182378", "ENSG00000182378"),
        ("ENSG00000182378", "ENSG00000182378"),
        ("PLCXD1", "PLCXD1"),
    ],
)
def test_par_forms_collapse_to_one_id(raw: str, stable: str) -> None:
    assert ensembl_stable_id(raw) == stable
