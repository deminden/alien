"""Portable paths in outputs: absolute paths under the source or config directory are written as ``${name}/rel``.

The roots themselves are recorded once, in ``metadata/source_provenance.json`` (``path_roots``), so two builds of the
same configuration in different directories write the same bytes.
"""

from __future__ import annotations

import re
from collections.abc import Callable, Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pandas as pd

#: Output columns that hold input paths.
PATH_COLUMNS = ("source_gtf", "source_path")


def _portable(name: str) -> Callable[[re.Match[str]], str]:
    def replace(match: re.Match[str]) -> str:
        return "${" + name + "}/" + match.group(1).replace("\\", "/")

    return replace


@dataclass(frozen=True)
class PathRoots:
    """Named directories, most specific first; each also in its resolved spelling (``/tmp`` vs ``/private/tmp``)."""

    roots: tuple[tuple[str, str], ...] = ()

    @classmethod
    def of(cls, named: Mapping[str, Path]) -> PathRoots:
        spellings = {
            (name, spelling) for name, path in named.items() for spelling in {str(path.absolute()), str(path.resolve())}
        }
        ordered = sorted(spellings, key=lambda item: (-len(item[1]), item[0], item[1]))
        return cls(tuple((name, prefix.rstrip("/\\")) for name, prefix in ordered))

    def record(self) -> dict[str, str]:
        """Each root's absolute path, as written to provenance."""
        record: dict[str, str] = {}
        for name, prefix in self.roots:
            record.setdefault(name, prefix)
        return dict(sorted(record.items()))

    def text(self, value: str) -> str:
        """``value`` with every absolute path under a root rewritten as ``${root}/relative``, with forward slashes on
        every platform (Windows paths included), so outputs are the same bytes on every system."""
        for name, prefix in self.roots:
            if not prefix or prefix in {"/", "\\"}:
                continue
            pattern = re.compile(re.escape(prefix.rstrip("/\\")) + r"[/\\]([^\s\"'\t]*)")
            value = pattern.sub(_portable(name), value)
        return value

    def walk(self, value: Any) -> Any:
        """``value`` (nested dicts, lists and strings) with :meth:`text` applied to every string."""
        if isinstance(value, str):
            return self.text(value)
        if isinstance(value, dict):
            return {key: self.walk(item) for key, item in value.items()}
        if isinstance(value, list | tuple):
            return [self.walk(item) for item in value]
        return value

    def frame(self, frame: pd.DataFrame) -> pd.DataFrame:
        """``frame`` with its path columns made portable."""
        columns = [column for column in PATH_COLUMNS if column in frame.columns]
        if not self.roots or not columns or frame.empty:
            return frame
        frame = frame.copy()
        for column in columns:
            frame[column] = frame[column].astype(str).map(self.text)
        return frame
