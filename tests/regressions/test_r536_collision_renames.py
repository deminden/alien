"""C7: collision renames looked up each identity's hash by index label and compared every row with every other row of
its term ID; an audit with a non-default index failed, and large collisions were quadratic."""

from __future__ import annotations

import pandas as pd

from alien.sources import _renamed_ids


def _audit(index: list[int]) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "term_id": ["T", "T", "T", "U"],
            "source_tag": ["A", "A", "B", "A"],
            "original_name": ["t", "t", "t", "u"],
            "description": ["one", "two", "", ""],
            "collision_identity_id": [1, 2, 3, 1],
        },
        index=index,
    )


def test_renames_do_not_depend_on_the_index() -> None:
    default = _renamed_ids(_audit([0, 1, 2, 3]))
    assert _renamed_ids(_audit([10, 11, 12, 13])) == default
    assert default[0] == "T" and default[3] == "U"
    assert len(set(default)) == 4


def test_identities_sharing_tag_and_name_use_the_full_identity() -> None:
    renamed = _renamed_ids(_audit([0, 1, 2, 3]))
    # Rows 0 and 1 share source tag and name: row 1 needs the full-identity hash, row 2 the short one.
    assert renamed[1] != renamed[2]
    assert all(r.startswith("T__") for r in renamed[1:3])
