"""B1c: DisGeNET disease / phenotype / group terms in a disease_phenotype build, against HPO and each other.

    python b1c_disgenet_aspect.py BUILD_DIR DEST

Writes ``aspect_counts.tsv`` (kept and removed DisGeNET terms per aspect), ``phenotype_vs_hpo.tsv`` (each kept
DisGeNET phenotype term with its same-name HPO term, if any, and its best gene-set match among HPO terms) and
``group_terms.tsv`` (each kept group term with its best match among kept DisGeNET disease terms).
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

GOOD_MATCH = 0.5


def read_gmt(path: Path) -> dict[str, set[str]]:
    return {p[0]: set(p[2:]) for p in (line.split("\t") for line in path.read_text().splitlines())}


def name_key(name: str) -> str:
    return re.sub(r"[^a-z0-9]+", " ", re.sub(r"^HP_", "", name, flags=re.I).replace("_", " ").lower()).strip()


def best_matches(queries: list[str], refs: list[str], terms: dict[str, set[str]]) -> pd.DataFrame:
    """For each query term, the reference term with the highest Jaccard, and that Jaccard and overlap coefficient."""
    genes = sorted(set().union(*(terms[t] for t in queries + refs)))
    index = {g: i for i, g in enumerate(genes)}

    def matrix(ids: list[str]) -> sparse.csr_matrix:
        rows = [i for i, t in enumerate(ids) for _ in terms[t]]
        cols = [index[g] for t in ids for g in terms[t]]
        return sparse.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(ids), len(genes)))

    q, r = matrix(queries), matrix(refs)
    inter = (q @ r.T).toarray()
    qs, rs = np.asarray(q.sum(1)).ravel(), np.asarray(r.sum(1)).ravel()
    jaccard = inter / (qs[:, None] + rs[None, :] - inter)
    best = jaccard.argmax(1)
    rows = np.arange(len(queries))
    overlap = inter[rows, best] / np.minimum(qs, rs[best])
    return pd.DataFrame(
        {
            "term_id": queries,
            "best_match": [refs[b] for b in best],
            "jaccard": jaccard[rows, best].round(3),
            "overlap_coefficient": overlap.round(3),
            "size": qs.astype(int),
        }
    )


def main() -> None:
    build, dest = Path(sys.argv[1]), Path(sys.argv[2])
    dest.mkdir(parents=True, exist_ok=True)
    gmt = next(p for p in (build / "gmt").glob("*.gmt") if p.stem != "symbols")
    terms = read_gmt(gmt)
    manifest = pd.read_csv(build / "metadata/term_manifest.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    manifest = manifest[manifest["target_namespace"] == gmt.stem]
    disgenet = manifest[manifest["source_tag"] == "DISGENET"]
    counts = pd.crosstab(disgenet["aspect"], disgenet["removed_reason"].replace("", "kept"))
    counts.reset_index().to_csv(dest / "aspect_counts.tsv", sep="\t", index=False)
    kept = manifest[manifest["kept"] == "True"]
    hpo = kept[kept["source_tag"] == "HPO"]
    hpo_by_name = dict(zip(hpo["original_name"].map(name_key), hpo["term_id"], strict=True))
    phen = kept[(kept["source_tag"] == "DISGENET") & (kept["aspect"] == "phenotype")]
    table = best_matches(list(phen["term_id"]), list(hpo["term_id"]), terms)
    table.insert(1, "same_name_hpo_term", phen["original_name"].map(name_key).map(hpo_by_name).fillna("").to_list())
    table.to_csv(dest / "phenotype_vs_hpo.tsv", sep="\t", index=False)
    groups = kept[(kept["source_tag"] == "DISGENET") & (kept["aspect"] == "group")]
    diseases = kept[(kept["source_tag"] == "DISGENET") & (kept["aspect"] == "disease")]
    best_matches(list(groups["term_id"]), list(diseases["term_id"]), terms).to_csv(
        dest / "group_terms.tsv", sep="\t", index=False
    )
    print(counts.to_string())
    named = (table["same_name_hpo_term"] != "").sum()
    print(
        f"phenotype terms kept {len(table)}; same name as a kept HPO term {named}; "
        f"best HPO Jaccard >= {GOOD_MATCH}: {(table['jaccard'] >= GOOD_MATCH).sum()}; "
        f"median best Jaccard {table['jaccard'].median()}"
    )
    print(
        "same-name pairs, Jaccard quantiles:",
        table.loc[table["same_name_hpo_term"] != "", "jaccard"].quantile([0.1, 0.5, 0.9]).round(3).tolist(),
    )


if __name__ == "__main__":
    main()
