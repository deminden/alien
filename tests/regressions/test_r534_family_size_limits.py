"""B5: per-family upper size limits, and the 0.2 names (max_size_disease/cancer, cancer_dependency_state) kept as
deprecated aliases until 0.4."""

from __future__ import annotations

import pytest

from alien import build
from alien.config.schema import AlienConfig, FilteringConfig

from conftest import MiniWorld, read_gmt, read_tsv


def test_max_size_by_family_overrides_default(mini_world: MiniWorld) -> None:
    gmt = mini_world.gmt("lib.gmt", {"BIG": ["G1", "G2", "G3", "G4"], "SMALL": ["G1", "G2"]})
    cfg = mini_world.config(
        gmt, filtering={"max_size_default": 3, "max_size_by_family": {"biology_process_pathway": 4}}
    )
    result = build(config=cfg)
    assert "LOCAL__BIG" in read_gmt(result.outdir / "gmt" / "mini.gmt")


def test_deprecated_size_keys_are_read() -> None:
    with pytest.warns(DeprecationWarning, match="max_size_by_family.disease_phenotype"):
        config = FilteringConfig.model_validate({"max_size_default": 500, "max_size_disease": 1000})
    assert config.max_size_by_family == {"disease_phenotype": 1000}
    with pytest.warns(DeprecationWarning):
        config = FilteringConfig.model_validate({"max_size_cancer": 500})
    assert config.max_size_by_family == {}


def test_deprecated_family_name_is_renamed(mini_world: MiniWorld) -> None:
    gmt = mini_world.gmt("lib.gmt", {"A": ["G1", "G2"]})
    cfg = mini_world.config(gmt, source_priority={"cancer_dependency_state": ["LOCAL"]})
    cfg["sources"][0]["family"] = "cancer_dependency_state"
    with pytest.warns(DeprecationWarning, match="cancer_program"):
        config = AlienConfig.model_validate(cfg)
    assert config.sources[0].family == "cancer_program"  # type: ignore[union-attr]
    assert set(config.source_priority) == {"cancer_program"}
    result = build(config=config)
    manifest = read_tsv(result.outdir / "metadata" / "term_manifest.tsv.gz")
    assert set(manifest["family"]) == {"cancer_program"}
