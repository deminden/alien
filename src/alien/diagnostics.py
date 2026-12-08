"""Build warnings: one call logs a warning and records it for ``qc/warnings.txt`` and ``BuildResult.warnings``.

Any stage calls :func:`warn`; :func:`collect` (used by the pipeline around a build) gathers what was warned. Outside
a ``collect`` block :func:`warn` only logs, so library functions stay usable on their own.
"""

from __future__ import annotations

import logging
from collections.abc import Iterator
from contextlib import contextmanager
from contextvars import ContextVar

LOGGER = logging.getLogger("alien")
_COLLECTOR: ContextVar[list[str] | None] = ContextVar("alien_warnings", default=None)


def warn(message: str, *args: object) -> None:
    """Log ``message % args`` as a warning and record it in the active collector, once."""
    text = message % args if args else message
    LOGGER.warning("%s", text)
    collector = _COLLECTOR.get()
    if collector is not None and text not in collector:
        collector.append(text)


@contextmanager
def collect() -> Iterator[list[str]]:
    """Collect every :func:`warn` made inside the block, in order."""
    collected: list[str] = []
    token = _COLLECTOR.set(collected)
    try:
        yield collected
    finally:
        _COLLECTOR.reset(token)
