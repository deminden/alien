"""R5-42: sources spell possessive disease names with and without the apostrophe; both must share a name group."""

from __future__ import annotations

import pytest

from alien.model import name_key


@pytest.mark.parametrize(
    "name", ["Alzheimer's Disease", "Alzheimers Disease", "ALZHEIMER\u2019S DISEASE", "ALZHEIMER_S_DISEASE"]
)
def test_apostrophes_do_not_split_a_name(name: str) -> None:
    assert name_key(name) == "alzheimers disease"
