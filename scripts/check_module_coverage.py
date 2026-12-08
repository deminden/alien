#!/usr/bin/env python3
"""Fail when a module under a listed package falls below its branch-coverage floor.

python -m pytest --cov=alien --cov-branch --cov-report=json && python scripts/check_module_coverage.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

#: Package path fragment -> minimum percent covered (lines and branches) for every module in it.
FLOORS = {"alien/mapping/": 95.0, "alien/filtering/": 95.0}  # the plan aims at 98


def main() -> int:
    report = json.loads(Path(sys.argv[1] if len(sys.argv) > 1 else "coverage.json").read_text(encoding="utf-8"))
    failures = []
    for path, data in sorted(report["files"].items()):
        for fragment, floor in FLOORS.items():
            percent = data["summary"]["percent_covered"]
            if fragment in path.replace("\\", "/") and percent < floor:
                failures.append(f"{path}: {percent:.1f}% < {floor:.0f}%")
    print("\n".join(failures) or "per-module coverage floors hold")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
