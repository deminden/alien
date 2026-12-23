"""Hand-written RDS files: R's binary serialization of a data frame, record by record."""

from __future__ import annotations

import gzip
import struct
from collections.abc import Callable
from pathlib import Path

HEADER = b"X\n" + struct.pack(">iii", 3, 0x40501, 0x30500) + struct.pack(">i", 5) + b"UTF-8"
NIL = struct.pack(">I", 254)
OBJECT, ATTRIBUTES, TAG = 0x100, 0x200, 0x400


def integers(*values: int) -> bytes:
    return struct.pack(f">{len(values)}i", *values)


def char(text: str | None, encoding: str = "utf-8", flag: int = 1 << 15) -> bytes:
    if text is None:
        return struct.pack(">Ii", 9, -1)
    raw = text.encode(encoding)
    return struct.pack(">Ii", 9 | flag, len(raw)) + raw


def strings(*texts: str | None, extra: int = 0) -> bytes:
    return struct.pack(">Ii", 16 | extra, len(texts)) + b"".join(char(t) for t in texts)


def attribute(name: str, value: bytes) -> bytes:
    return struct.pack(">I", 2 | TAG) + struct.pack(">I", 1) + char(name) + value


def frame_bytes(columns: dict[str, bytes], classes: tuple[str, ...] = ("data.frame",)) -> bytes:
    body = struct.pack(">Ii", 19 | OBJECT | ATTRIBUTES, len(columns)) + b"".join(columns.values())
    names, row_names = attribute("names", strings(*columns)), struct.pack(">Ii", 13, 2) + integers(-(2**31), -2)
    return body + names + attribute("row.names", row_names) + attribute("class", strings(*classes)) + NIL


def write_rds(path: Path, data: bytes, compress: Callable[[bytes], bytes] = gzip.compress) -> Path:
    path.write_bytes(compress(data))
    return path
