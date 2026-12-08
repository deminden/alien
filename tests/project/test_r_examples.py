"""The R examples: every script parses, and the shared helpers pass their smoke test (tests/r/).

Runs when an Rscript with data.table and ggplot2 is found: ``ALIEN_RSCRIPT``, else ``Rscript`` on PATH; skipped
otherwise. CI installs R for it.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
RSCRIPT = os.environ.get("ALIEN_RSCRIPT") or shutil.which("Rscript")

pytestmark = pytest.mark.skipif(RSCRIPT is None, reason="Rscript not found (set ALIEN_RSCRIPT)")


def _run(*args: str) -> subprocess.CompletedProcess[str]:
    assert RSCRIPT is not None
    return subprocess.run([RSCRIPT, *args], cwd=ROOT, capture_output=True, text=True, check=False, timeout=300)


@pytest.mark.parametrize("script", sorted((ROOT / "examples" / "analysis").glob("*.R")), ids=lambda p: p.name)
def test_example_script_parses(script: Path) -> None:
    result = _run("-e", f"invisible(parse('{script.as_posix()}'))")
    assert result.returncode == 0, result.stderr


def test_example_helpers_smoke() -> None:
    result = _run("tests/r/test_examples_smoke.R", str(ROOT))
    assert result.returncode == 0, result.stderr
    assert "all checks passed" in result.stdout
