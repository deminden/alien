import subprocess
import sys
import tomllib
from pathlib import Path


def test_pypi_readme_is_generated_from_readme():
    root = Path(__file__).resolve().parents[2]
    result = subprocess.run(
        [sys.executable, "scripts/generate_pypi_readme.py", "--check"],
        cwd=root,
        capture_output=True,
        text=True,
        check=False,
    )

    assert result.returncode == 0, result.stderr


def test_pypi_readme_uses_tagged_github_example_links():
    root = Path(__file__).resolve().parents[2]
    text = (root / "README-PYPI.md").read_text(encoding="utf-8")
    version = tomllib.loads((root / "pyproject.toml").read_text(encoding="utf-8"))["project"]["version"]

    assert f"https://github.com/deminden/alien/tree/v{version}/examples/" in text
    assert f"https://github.com/deminden/alien/blob/v{version}/docs/usage.md" in text
