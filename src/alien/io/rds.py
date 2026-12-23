"""A streaming reader for RDS files that hold one data frame of plain columns, the layout of MSigDB's releases.

A general RDS parser builds an object per R string; MSigDB's C5 file has 23 million of them. This one reads the
decompressed stream in blocks and shares equal strings, so memory stays near the size of the finished table. It covers
R's binary (XDR) serialization of character, integer, double and logical columns without missing numbers; anything else
raises :class:`UnsupportedRds`, and the caller can use a general parser.
"""

from __future__ import annotations

import bz2
import gzip
import lzma
import struct
from pathlib import Path
from typing import BinaryIO, Final, cast

import numpy as np
import pandas as pd

_SYMBOL, _PAIRLIST, _CHAR, _LOGICAL, _INTEGER, _DOUBLE, _STRING, _LIST = 1, 2, 9, 10, 13, 14, 16, 19
_REFERENCE, _NIL = 255, 254
_HAS_ATTRIBUTES, _HAS_TAG = 0x200, 0x400
_LATIN1 = 1 << 14
_NA_INTEGER: Final = -(2**31)
_BLOCK: Final = 1 << 22
_WORD: Final = struct.Struct(">i")
_PAIR: Final = struct.Struct(">Ii")
_FORMAT_VERSION: Final = 3

Attributes = dict[str, object]


class UnsupportedRds(Exception):
    """The file is not a data frame this reader covers."""


def _open(path: Path) -> BinaryIO:
    with path.open("rb") as handle:
        magic = handle.read(6)
    if magic.startswith(b"\x1f\x8b"):
        return cast(BinaryIO, gzip.open(path, "rb"))
    if magic.startswith(b"BZh"):
        return cast(BinaryIO, bz2.open(path, "rb"))
    if magic == b"\xfd7zXZ\x00":
        return cast(BinaryIO, lzma.open(path, "rb"))
    return path.open("rb")


class _Reader:
    def __init__(self, stream: BinaryIO) -> None:
        self.stream = stream
        self.buffer = b""
        self.position = 0
        self.symbols: list[str] = []

    def _need(self, size: int) -> None:
        """Have at least ``size`` unread bytes in the buffer."""
        parts, held = [self.buffer[self.position :]], len(self.buffer) - self.position
        while held < size:
            block = self.stream.read(max(_BLOCK, size - held))
            if not block:
                raise UnsupportedRds("the file ends early")
            parts.append(block)
            held += len(block)
        self.buffer, self.position = b"".join(parts), 0

    def take(self, size: int) -> bytes:
        if self.position + size > len(self.buffer):
            self._need(size)
        start, self.position = self.position, self.position + size
        return self.buffer[start : self.position]

    def integer(self) -> int:
        return int(_WORD.unpack(self.take(4))[0])

    def length(self) -> int:
        size = self.integer()
        if size < 0:
            raise UnsupportedRds("long vectors are not supported")
        return size

    def header(self) -> None:
        if self.take(2) != b"X\n":
            raise UnsupportedRds("not R's binary serialization")
        version, _, _ = self.integer(), self.integer(), self.integer()
        if version == _FORMAT_VERSION:
            self.take(self.length())  # native encoding
        elif version != _FORMAT_VERSION - 1:
            raise UnsupportedRds(f"serialization version {version}")

    def strings(self) -> list[str]:
        """A character vector; ``NA`` reads as an empty string. Equal strings are one object."""
        remaining, out, seen = self.length(), list[str](), dict[bytes, str]()
        previous, text = b"", ""
        while remaining:
            remaining -= 1
            # Columns repeat a value for every gene of a set: compare with the last record before decoding one.
            if previous and self.buffer.startswith(previous, self.position):
                self.position += len(previous)
                out.append(text)
                continue
            start = self.position
            if start + 8 > len(self.buffer):
                self._need(8)
                start = 0
            flags, size = _PAIR.unpack_from(self.buffer, start)
            if flags & 0xFF != _CHAR:
                raise UnsupportedRds("a character vector holds something else")
            end = start + 8 + max(size, 0)
            if end > len(self.buffer):
                self._need(end - start)
                start, end = 0, end - start
            previous, self.position = self.buffer[start:end], end
            known = seen.get(previous)
            if known is None:
                known = "" if size < 0 else previous[8:].decode("latin-1" if flags & _LATIN1 else "utf-8")
                seen[previous] = known
            text = known
            out.append(text)
        return out

    def numbers(self, kind: int) -> np.ndarray:
        size = self.length()
        if kind == _DOUBLE:
            return np.frombuffer(self.take(8 * size), dtype=">f8").astype(np.float64)
        return np.frombuffer(self.take(4 * size), dtype=">i4").astype(np.int32)

    def symbol(self, flags: int) -> str:
        if flags & 0xFF == _REFERENCE:
            index = flags >> 8 or self.integer()
            if not 0 < index <= len(self.symbols):
                raise UnsupportedRds("a reference to an unknown symbol")
            return self.symbols[index - 1]
        if flags & 0xFF != _SYMBOL:
            raise UnsupportedRds("an attribute without a name")
        _, size = _PAIR.unpack(self.take(8))
        self.symbols.append(self.take(max(size, 0)).decode("utf-8"))
        return self.symbols[-1]

    def attributes(self) -> Attributes:
        found: Attributes = {}
        while (flags := self.integer() & 0xFFFFFFFF) & 0xFF != _NIL:
            if flags & 0xFF != _PAIRLIST or not flags & _HAS_TAG or flags & _HAS_ATTRIBUTES:
                raise UnsupportedRds("unusual attributes")
            name = self.symbol(self.integer() & 0xFFFFFFFF)
            found[name] = self.value()[0]
        return found

    def value(self) -> tuple[object, Attributes]:
        flags = self.integer() & 0xFFFFFFFF
        kind = flags & 0xFF
        content: object
        if kind == _STRING:
            content = self.strings()
        elif kind in (_INTEGER, _DOUBLE, _LOGICAL):
            content = self.numbers(kind)
        elif kind == _LIST:
            content = [self.value() for _ in range(self.length())]
        else:
            raise UnsupportedRds(f"R type {kind}")
        return content, self.attributes() if flags & _HAS_ATTRIBUTES else {}


def _column(content: object, attributes: Attributes) -> object:
    if isinstance(content, list) and (not content or isinstance(content[0], str)):
        return content
    if not isinstance(content, np.ndarray) or attributes:
        raise UnsupportedRds("a column that is neither text nor plain numbers")  # factors, dates, list columns
    missing = np.isnan(content) if content.dtype.kind == "f" else content == _NA_INTEGER
    if missing.any():
        raise UnsupportedRds("missing numbers")
    return content


def read_rds_table(path: Path) -> pd.DataFrame:
    """The data frame in ``path``; raises :class:`UnsupportedRds` when it is outside the covered layout."""
    with _open(path) as stream:
        reader = _Reader(stream)
        reader.header()
        columns, attributes = reader.value()
    names, classes = attributes.get("names"), attributes.get("class")
    if not (isinstance(columns, list) and isinstance(names, list) and isinstance(classes, list)):
        raise UnsupportedRds("not a data frame")
    if "data.frame" not in classes or len(names) != len(columns):
        raise UnsupportedRds("not a data frame")
    return pd.DataFrame({name: _column(*column) for name, column in zip(names, columns, strict=True)})
