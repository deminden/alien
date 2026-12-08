"""Unit behaviour of mapping/project.py helpers that builds only reach indirectly."""

from __future__ import annotations

import numpy as np
import pandas as pd

from alien.cache import ResourceCache
from alien.config import load_config
from alien.mapping.project import Memberships, project_target, status_counts, symbol_index, target_context
from alien.model import MappingStatus
from alien.resources.annotation import prepare_targets
from alien.resources.hgnc import build_hgnc_maps, load_hgnc_table
from alien.resources.ncbi import NcbiMaps

from conftest import MiniWorld, membership


def test_collect_terms_skips_rows_without_a_gene() -> None:
    members = Memberships(pd.DataFrame([membership("T1", "G1"), membership("T1", "G2")]))
    terms = members.collect_terms(np.asarray(["ENSG1", ""], dtype=object), np.asarray([True, True]))
    assert terms["T1"].genes == {"ENSG1"}
    assert terms["T1"].source_size == 2


def test_symbol_index_ignores_rows_without_a_symbol() -> None:
    annotation = pd.DataFrame(
        {
            "ensembl_gene_id": ["E1", "E2", "E3"],
            "gene_symbol": ["A", "", None],
            "gene_biotype": ["protein_coding"] * 3,
            "is_in_output_genes": [True, False, False],
            "target_id_metadata_source": ["annotation_gtf"] * 3,
        }
    )
    index = symbol_index(annotation)
    assert list(index) == ["A"]
    assert index["A"][0].ensembl_gene_id == "E1"


def test_project_target_defaults_to_guarding_every_row(mini_world: MiniWorld) -> None:
    gmt = mini_world.gmt("lib.gmt", {"A": ["G1", "G2"]})
    model = load_config(mini_world.config(gmt))
    cache = ResourceCache(mini_world.source_dir)
    target = prepare_targets(model.targets, cache, [])[0]
    hgnc = build_hgnc_maps(load_hgnc_table(cache, model.hgnc))
    ctx = target_context(target, model, hgnc, NcbiMaps(), None)
    members = Memberships(pd.DataFrame([membership("A", "G1"), membership("A", "G2")]))
    projection = project_target(members, target, ctx, np.zeros(2, dtype=bool))
    assert projection.terms["A"].genes == {mini_world.ensembl("G1"), mini_world.ensembl("G2")}


def test_status_counts_sum_per_status() -> None:
    frame = pd.DataFrame(
        {"mapping_status": ["hgnc_current_symbol", "hgnc_current_symbol", "unmapped_drop"], "n_gene_members": [2, 3, 1]}
    )
    assert status_counts(frame) == {MappingStatus.HGNC_CURRENT_SYMBOL: 5, MappingStatus.UNMAPPED_DROP: 1}
