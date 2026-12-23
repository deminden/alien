from __future__ import annotations

import bz2
import gzip
import lzma
import struct
from collections.abc import Callable
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from alien.io import rds
from alien.io.rds import UnsupportedRds, read_rds_table
from io_fixtures.rds_bytes import (
    ATTRIBUTES,
    HEADER,
    NIL,
    OBJECT,
    TAG,
    attribute,
    char,
    frame_bytes,
    integers,
    strings,
    write_rds,
)


@pytest.mark.parametrize("compress", [gzip.compress, bz2.compress, lzma.compress, bytes])
def test_reads_text_and_numbers_in_every_compression(tmp_path: Path, compress: Callable[[bytes], bytes]) -> None:
    columns = {
        "gene": strings("TP53", "TP53", None, "", "Sjögren"),
        "n": struct.pack(">Ii", 13, 5) + integers(1, 2, 3, 4, 5),
        "x": struct.pack(">Ii", 14, 5) + struct.pack(">5d", 0.5, 1, 2, 3, 4),
    }
    frame = read_rds_table(write_rds(tmp_path / "t.rds", HEADER + frame_bytes(columns), compress))
    assert frame["gene"].tolist() == ["TP53", "TP53", "", "", "Sjögren"]
    assert frame["n"].tolist() == [1, 2, 3, 4, 5]
    assert frame["x"].tolist() == [0.5, 1.0, 2.0, 3.0, 4.0]


def test_records_across_block_boundaries(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    texts = [f"gene{i // 3}" * (i % 7) for i in range(400)]
    path = write_rds(tmp_path / "t.rds", HEADER + frame_bytes({"a": strings(*texts), "b": strings(*reversed(texts))}))
    whole = read_rds_table(path)
    assert whole["a"].tolist() == texts
    for block in (1, 7, 64, 1000):
        monkeypatch.setattr(rds, "_BLOCK", block)
        pd.testing.assert_frame_equal(read_rds_table(path), whole)


def test_text_columns_with_a_class_repeat_symbols_by_reference(tmp_path: Path) -> None:
    glue = strings("a", "b", extra=OBJECT | ATTRIBUTES)
    first = glue + attribute("class", strings("glue", "character")) + NIL
    reference = struct.pack(">I", 1 << 8 | 255)  # the symbol "class" again
    second = glue + struct.pack(">I", 2 | TAG) + reference + strings("glue", "character") + NIL
    long_reference = struct.pack(">Ii", 255, 1)
    third = glue + struct.pack(">I", 2 | TAG) + long_reference + strings("glue") + NIL
    frame = read_rds_table(write_rds(tmp_path / "t.rds", HEADER + frame_bytes({"x": first, "y": second, "z": third})))
    assert frame.to_dict("list") == {"x": ["a", "b"], "y": ["a", "b"], "z": ["a", "b"]}


def test_latin1_text_and_format_version_2(tmp_path: Path) -> None:
    column = struct.pack(">Ii", 16, 1) + char("Ménière", "latin-1", 1 << 14)
    header = b"X\n" + struct.pack(">iii", 2, 0x40501, 0x20300)
    assert read_rds_table(write_rds(tmp_path / "t.rds", header + frame_bytes({"d": column})))["d"].tolist() == [
        "Ménière"
    ]


FACTOR = struct.pack(">Ii", 13 | OBJECT | ATTRIBUTES, 2) + integers(1, 2) + attribute("levels", strings("u", "v")) + NIL
PLAIN = strings("a", "b")


@pytest.mark.parametrize(
    ("data", "reason"),
    [
        (b"A\n" + HEADER[2:] + frame_bytes({"a": PLAIN}), "binary serialization"),
        (b"X\n" + struct.pack(">iii", 9, 0, 0), "serialization version 9"),
        ((HEADER + frame_bytes({"a": PLAIN}))[:60], "ends early"),
        (HEADER + PLAIN, "not a data frame"),
        (HEADER + frame_bytes({"a": PLAIN}, ("list",)), "not a data frame"),
        (HEADER + frame_bytes({"a": FACTOR}), "neither text nor plain numbers"),
        (HEADER + frame_bytes({"a": struct.pack(">Ii", 13, 2) + integers(1, -(2**31))}), "missing numbers"),
        (HEADER + frame_bytes({"a": struct.pack(">Ii", 14, 1) + struct.pack(">d", np.nan)}), "missing numbers"),
        (HEADER + frame_bytes({"a": struct.pack(">I", 238)}), "R type 238"),
        (HEADER + frame_bytes({"a": struct.pack(">Ii", 16, -1)}), "long vectors"),
        (HEADER + frame_bytes({"a": struct.pack(">Ii", 16, 1) + struct.pack(">Ii", 13, 1)}), "holds something else"),
        (HEADER + struct.pack(">Ii", 16 | ATTRIBUTES, 0) + struct.pack(">I", 2), "unusual attributes"),
        (HEADER + struct.pack(">Ii", 16 | ATTRIBUTES, 0) + struct.pack(">II", 2 | TAG, 16), "without a name"),
        (HEADER + struct.pack(">Ii", 16 | ATTRIBUTES, 0) + struct.pack(">II", 2 | TAG, 5 << 8 | 255), "unknown symbol"),
    ],
)
def test_other_layouts_are_refused_not_guessed(tmp_path: Path, data: bytes, reason: str) -> None:
    with pytest.raises(UnsupportedRds, match=reason):
        read_rds_table(write_rds(tmp_path / "t.rds", data))
