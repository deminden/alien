from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def test_outputs_doc_is_generated_from_schema() -> None:
    result = subprocess.run(
        [sys.executable, "scripts/generate_outputs_doc.py", "--check"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr


def test_config_doc_is_generated_from_models() -> None:
    result = subprocess.run(
        [sys.executable, "scripts/generate_config_doc.py", "--check"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr


def test_every_config_option_is_described() -> None:
    from pydantic import BaseModel

    from alien.config import schema

    missing = []
    seen: set[type[BaseModel]] = set()
    stack: list[type[BaseModel]] = [schema.AlienConfig, *schema.SourceSpec.__args__[0].__args__]
    while stack:
        model = stack.pop()
        if model in seen:
            continue
        seen.add(model)
        for name, field in model.model_fields.items():
            if not field.description:
                missing.append(f"{model.__name__}.{name}")
            for arg in [field.annotation, *getattr(field.annotation, "__args__", ())]:
                inner = [arg, *getattr(arg, "__args__", ())]
                stack += [t for t in inner if isinstance(t, type) and issubclass(t, BaseModel)]
    assert missing == []


def test_every_written_file_is_documented(tmp_path: Path, monkeypatch: object) -> None:
    import shutil

    from alien import build
    from alien.output_files import OUTPUT_FILES

    fixture = ROOT / "tests" / "golden" / "fixture"
    shutil.copytree(fixture, tmp_path / "fixture")
    result = build(tmp_path / "fixture" / "config.yml", outdir=tmp_path / "out")
    documented = [re.sub(r"<\w+>", "[^/]+", f.path.replace(".", r"\.")) for f in OUTPUT_FILES]
    for path in result.outdir.rglob("*"):
        rel = path.relative_to(result.outdir).as_posix()
        assert not path.is_file() or any(re.fullmatch(pattern, rel) for pattern in documented), rel


def test_sources_doc_is_generated_from_presets() -> None:
    result = subprocess.run(
        [sys.executable, "scripts/generate_sources_doc.py", "--check"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr


def test_symbol_rules_doc_is_generated_from_the_rule_table() -> None:
    result = subprocess.run(
        [sys.executable, "scripts/generate_rules_doc.py", "--check"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr
