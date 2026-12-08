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


def test_a_new_identity_sorting_first_takes_the_bare_id() -> None:
    """The documented limit of the rule: suffixes are stable, the bare ID goes to the first identity in sort order."""
    before = _renamed_ids(_audit([0, 1, 2, 3]))
    added = _audit([0, 1, 2, 3])
    added.loc[4] = {
        "term_id": "T",
        "source_tag": "0",
        "original_name": "t",
        "description": "",
        "collision_identity_id": 1,
    }
    added = added.sort_values(["term_id", "source_tag", "original_name", "description"], kind="mergesort")
    added["collision_identity_id"] = added.groupby("term_id").cumcount() + 1
    after = dict(zip(added["source_tag"] + added["description"], _renamed_ids(added), strict=True))
    assert after["0"] == "T"
    assert after["Aone"] != "T"  # the former holder of the bare ID now carries a suffix
    assert after["B"] == before[2]  # suffixes of the others do not change
