"""C1: which DisGeNET v7.0 gene sets should the disease preset carry? Builds the preset with each candidate rule.

    python c1_disgenet.py --source-dir SRC --work WORK --out docs/validation/c1_disgenet \\
        [--override v29=target_v29.yml] [--database data/disgenet_2020.db]

Every variant replaces only the Enrichr DisGeNET library of ``disease_phenotype_enrichr``; ``enrichr (current)`` is that
preset as it is, the default when the rules were compared. Writes ``rules.tsv`` (one row per variant and target),
``acceptance.tsv`` (genes per acceptance-list disease), ``cap_rules.tsv`` (what the two tie rules do to capped diseases)
and, with ``--database``, ``id_vs_symbol.tsv`` (where a gene's NCBI Gene ID and its symbol in the database lead). Only
counts are written there, no gene sets; the per-gene table stays in WORK. ``--measure-only`` reuses the builds in WORK.
"""

from __future__ import annotations

import argparse
import sqlite3
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from b1b_acceptance import ACCEPTANCE, load_acceptance, matching_terms
from scipy import sparse

from alien import build
from alien.config import load_preset_config
from alien.config.disgenet import DisgenetSource
from alien.mapping.project import target_context
from alien.mapping.resolver import resolve
from alien.model import ncbi_gene_token
from alien.pipeline import _withdrawn, make_cache, resolve_build_config
from alien.resources.annotation import prepare_targets
from alien.resources.hgnc import build_hgnc_maps, load_hgnc_table
from alien.resources.ncbi import load_ncbi_maps
from alien.sources.disgenet import DATA_DIRECTORY, DISEASES_FILE, PAIRS_FILE, read_tables, select_pairs

ROOT = Path(__file__).resolve().parents[2]
PRESET = "disease_phenotype_enrichr"  # the preset as it was when the rules were compared
CURRENT = "enrichr (current)"
SEPARATE = ["CTD_mouse", "CTD_rat", "MGD", "RGD", "HPO", "CLINVAR", "GWASCAT"]
BROAD: dict[str, Any] = {"min_score": 0.1, "max_genes_per_term": 300, "exclude_pairs_only_from": SEPARATE}
ADAPTIVE: dict[str, Any] = {**BROAD, "adaptive_score": 0.3, "adaptive_min_genes": 10}
VARIANTS: dict[str, dict[str, Any]] = {
    "1 curated: 0.3, cap 300": {"min_score": 0.3, "max_genes_per_term": 300},
    "2 broad: 0.1, cap 300": BROAD,
    "2b broad, whole tied groups": {**BROAD, "cap_ties": "score_boundary"},
    "2c broad, no group terms": {**BROAD, "types": ["disease", "phenotype"]},
    "3a floor 0.06, cap 300": {**BROAD, "min_score": 0.06},
    "3b floor 0.1, cap 500": {**BROAD, "max_genes_per_term": 500},
    "3c floor 0.02, cap 300": {**BROAD, "min_score": 0.02},
    "3d every score, cap 300": {**BROAD, "min_score": 0.0},
    "3e every score, only animal pairs left out": {**BROAD, "min_score": 0.0, "exclude_pairs_only_from": SEPARATE[:4]},
    "4a adaptive: 0.3 or 10 genes, floor 0.1": ADAPTIVE,
    "4b adaptive: 0.3 or 10 genes, floor 0.06": {**ADAPTIVE, "min_score": 0.06},
    "5 floor 0.05, cap 300 (chosen)": {**BROAD, "min_score": 0.05},
}


def variant_sources(rules: dict[str, Any] | None) -> list[dict[str, Any]]:
    """The preset's sources, with Enrichr's DisGeNET library replaced by the scored source when rules are given."""
    sources = [spec.model_dump(mode="json", exclude_none=True) for spec in load_preset_config(PRESET).sources]
    if rules is None:
        return sources
    for spec in sources:
        if "libraries" in spec:
            spec["libraries"] = [lib for lib in spec["libraries"] if lib.get("source_tag") != "DISGENET"]
    return [*sources, {"type": "disgenet", **rules}]


def read_build(outdir: Path) -> tuple[pd.DataFrame, dict[str, frozenset[str]]]:
    manifest = pd.read_csv(outdir / "metadata/term_manifest.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    (gmt,) = (outdir / "gmt").glob("*.gmt")
    lines = (line.split("\t") for line in gmt.read_text(encoding="utf-8").splitlines())
    return manifest, {parts[0]: frozenset(parts[2:]) for parts in lines}


def nested_share(sets: dict[str, frozenset[str]], own: set[str]) -> float:
    """Share of ``own`` terms that contain, or are contained in, another kept term."""
    terms = sorted(sets)
    genes = {gene: i for i, gene in enumerate(sorted(frozenset().union(*sets.values())))}
    rows = np.repeat(np.arange(len(terms)), [len(sets[t]) for t in terms])
    columns = np.fromiter((genes[g] for t in terms for g in sets[t]), dtype=np.int64, count=len(rows))
    matrix = sparse.csr_matrix((np.ones(len(rows), dtype=np.int32), (rows, columns)), shape=(len(terms), len(genes)))
    sizes = np.asarray([len(sets[t]) for t in terms])
    pairs = (matrix @ matrix.T).tocoo()
    hit = (pairs.row != pairs.col) & (pairs.data == np.minimum(sizes[pairs.row], sizes[pairs.col]))
    nested = {terms[i] for i in np.unique(pairs.row[hit])}
    return len(nested & own) / len(own) if own else 0.0


def same_name_jaccard(kept: pd.DataFrame, sets: dict[str, frozenset[str]]) -> tuple[int, float]:
    """(pairs, median Jaccard) of kept DisGeNET terms and same-named kept terms of the other sources."""
    values = []
    for _, group in kept[kept["name_group"] != ""].groupby("name_group"):
        own = group.loc[group["source_tag"] == "DISGENET", "term_id"]
        others = group.loc[group["source_tag"] != "DISGENET", "term_id"]
        values += [len(sets[a] & sets[b]) / len(sets[a] | sets[b]) for a in own for b in others]
    return len(values), round(float(np.median(values)), 3) if values else 0.0


def measure(outdir: Path, acceptance: dict[str, Any]) -> tuple[dict[str, Any], pd.DataFrame]:
    manifest, sets = read_build(outdir)
    kept = manifest[manifest["kept"] == "True"]
    own = kept[kept["source_tag"] == "DISGENET"]
    removed = manifest[(manifest["source_tag"] == "DISGENET") & (manifest["kept"] != "True")]["removed_reason"]
    members = pd.Series([gene for term in own["term_id"] for gene in sets[term]])
    frequency = members.value_counts()
    sizes = own["size_after_mapping"].astype(int)
    annotation = pd.read_csv(next((outdir / "metadata").glob("gene_mapping_*.tsv.gz")), sep="\t", dtype=str)
    symbols = annotation.drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id")["gene_symbol"]
    named = frequency.rename(index=symbols.to_dict())
    pairs, median = same_name_jaccard(kept, sets)
    rows = []
    for disease, (_, patterns) in acceptance.items():
        terms = matching_terms(kept, patterns)
        disgenet = terms.loc[terms["source_tag"] == "DISGENET", "size_after_mapping"].astype(int)
        rows.append(
            {
                "disease": disease,
                "kept_terms": len(terms),
                "disgenet_genes": int(disgenet.max() if len(disgenet) else 0),
            }
        )
    found = pd.DataFrame(rows)
    row = {
        "preset_terms": len(kept),
        "preset_genes": len(frozenset().union(*sets.values())),
        "disgenet_terms": len(own),
        **{f"disgenet_{aspect}": int((own["aspect"] == aspect).sum()) for aspect in ("disease", "phenotype", "group")},
        "removed_too_small": int((removed == "too_small").sum()),
        "removed_too_large": int((removed == "too_large").sum()),
        "removed_redundant": int(removed.str.contains("duplicate").sum()),
        "below_15_genes": round(float((sizes < 15).mean()), 3),
        "size_median": int(sizes.median()),
        "size_max": int(sizes.max()),
        "disgenet_memberships": len(members),
        "disgenet_genes": len(frequency),
        "share_top_gene": f"{named.index[0]} {frequency.iloc[0] / len(own):.3f}",
        "share_TP53": round(float(named.get("TP53", 0)) / len(own), 3),
        "memberships_in_top_10pct_genes": round(frequency.head(len(frequency) // 10).sum() / len(members), 3),
        "nested_share": round(nested_share(sets, set(own["term_id"])), 3),
        "same_name_pairs": pairs,
        "same_name_median_jaccard": median,
        "acceptance_any_source": int((found["kept_terms"] > 0).sum()),
        "acceptance_disgenet": int((found["disgenet_genes"] > 0).sum()),
    }
    return row, found


def cap_table() -> pd.DataFrame:
    """Diseases above the cap: what each tie rule leaves of them, in genes before mapping."""
    tables = read_tables(ROOT / DATA_DIRECTORY / PAIRS_FILE, ROOT / DATA_DIRECTORY / DISEASES_FILE)
    rows = []
    for cap in (300, 500):
        chosen = {}
        for ties in ("stable_rank", "score_boundary"):
            spec = DisgenetSource.model_validate(
                {"type": "disgenet", **BROAD, "max_genes_per_term": cap, "cap_ties": ties}
            )
            pairs = select_pairs(tables, spec)
            chosen[ties] = (
                pairs[pairs["n_eligible"] > cap]
                .groupby("disease_id")
                .agg(genes=("gene_id", "size"), lowest=("score", "min"), eligible=("n_eligible", "first"))
            )
        boundary = chosen["score_boundary"]["genes"]
        rows.append(
            {
                "cap": cap,
                "diseases_above_cap": len(boundary),
                "cut_inside_a_tied_group": int((boundary < cap).sum()),
                "boundary_genes_median": int(boundary.median()),
                "boundary_genes_min": int(boundary.min()),
                "boundary_below_half_the_cap": int((boundary < cap / 2).sum()),
                "boundary_below_10_genes": int((boundary < 10).sum()),
                "stable_rank_genes": cap,
            }
        )
    return pd.DataFrame(rows)


def id_against_symbol(database: Path, source_dir: Path, override: Path | None) -> pd.DataFrame:
    """Genes of the database whose NCBI Gene ID and whose own symbol lead to different outcomes on one target."""
    config = resolve_build_config(PRESET, overrides=[override] if override else [], source_dir=source_dir)
    cache = make_cache(config, PRESET, {"offline": True})
    hgnc = build_hgnc_maps(load_hgnc_table(cache, config.hgnc), _withdrawn(config, cache))
    ncbi = load_ncbi_maps(config.ncbi_gene, cache)
    (target,) = prepare_targets(config.targets, cache, [])
    context = target_context(target, config, hgnc, ncbi, None)
    with sqlite3.connect(f"{database.resolve().as_uri()}?mode=ro&immutable=1", uri=True) as connection:
        genes = pd.read_sql_query("SELECT geneId, geneName FROM geneAttributes ORDER BY geneId", connection)
    used = read_tables(ROOT / DATA_DIRECTORY / PAIRS_FILE, ROOT / DATA_DIRECTORY / DISEASES_FILE).pairs["gene_id"]
    genes = genes[genes["geneId"].astype(str).isin(set(used))]
    rows = []
    for gene_id, name in genes.itertuples(index=False):
        by_id = resolve((ncbi_gene_token(str(gene_id)), "", False), context)
        by_name = resolve((str(name), "", False), context)
        rows.append(
            {
                "gene_id": gene_id,
                "database_symbol": name,
                "id_symbol": by_id.current_symbol,
                "id_status": by_id.status.value if by_id.status.is_mapped else by_id.failure,
                "id_target": by_id.ensembl_id,
                "symbol_status": by_name.status.value if by_name.status.is_mapped else by_name.failure,
                "symbol_target": by_name.ensembl_id,
            }
        )
    return pd.DataFrame(rows)


def id_summary(table: pd.DataFrame) -> dict[str, int]:
    has_id, has_symbol = table["id_target"] != "", table["symbol_target"] != ""
    same = table["id_target"] == table["symbol_target"]
    return {
        "genes": len(table),
        "same_target_gene": int((has_id & same).sum()),
        "different_target_gene": int((has_id & has_symbol & ~same).sum()),
        "only_by_id": int((has_id & ~has_symbol).sum()),
        "only_by_symbol": int((has_symbol & ~has_id).sum()),
        "neither": int((~has_symbol & ~has_id).sum()),
    }


def kept_names(outdir: Path) -> set[str]:
    manifest = read_build(outdir)[0]
    kept = manifest[(manifest["source_tag"] == "DISGENET") & (manifest["kept"] == "True")]
    return set(kept["original_name"].str.lower())


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("--source-dir", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True, help="Directory for the builds")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--override", action="append", default=[], help="LABEL=target overlay YAML")
    parser.add_argument("--database", type=Path, default=None)
    parser.add_argument("--measure-only", action="store_true", help="reuse the builds in WORK")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    targets = {"v47": None, **{k: Path(v) for k, _, v in (o.partition("=") for o in args.override)}}
    acceptance = load_acceptance(ACCEPTANCE)
    rows, found, by_id = [], [], []
    for label, override in targets.items():
        for number, (name, rules) in enumerate({CURRENT: None, **VARIANTS}.items()):
            outdir = args.work / label / str(number)
            overrides = [{"sources": variant_sources(rules)}, *([override] if override else [])]
            if not args.measure_only:
                build(PRESET, overrides=overrides, source_dir=args.source_dir, outdir=outdir, offline=True, force=True)
            row, diseases = measure(outdir, acceptance)
            row["current_terms_kept_by_name"] = len(kept_names(args.work / label / "0") & kept_names(outdir))
            rows.append({"target": label, "variant": name, **row})
            found.append(diseases.assign(target=label, variant=name))
            print(rows[-1], flush=True)
        if args.database:
            table = id_against_symbol(args.database, args.source_dir, override)
            table.to_csv(args.work / f"id_vs_symbol_{label}.tsv", sep="\t", index=False)
            by_id.append({"target": label, **id_summary(table)})
    pd.DataFrame(rows).to_csv(args.out / "rules.tsv", sep="\t", index=False)
    if by_id:
        pd.DataFrame(by_id).to_csv(args.out / "id_vs_symbol.tsv", sep="\t", index=False)
    accepted = pd.concat(found).pivot(index=["target", "disease"], columns="variant", values="disgenet_genes")
    accepted.reset_index().to_csv(args.out / "acceptance.tsv", sep="\t", index=False)
    cap_table().to_csv(args.out / "cap_rules.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
