"""C9: what dropping the repeated source prefix from MSigDB term IDs would change.

`MSIGDB_GOBP__GOBP_MYELOID_CELL_DIFFERENTIATION` repeats the tag inside the name. For every kept term of the five
preset builds this writes the current ID, the shortened candidate and their lengths, and reports whether the
candidates stay unique.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

#: Upstream name prefixes per MSigDB tag (the name part after `__` starts with one of these).
NAME_PREFIXES = {
    "GOBP": "GOBP_",
    "GOMF": "GOMF_",
    "GOCC": "GOCC_",
    "HPO": "HP_",
    "REACTOME": "REACTOME_",
    "WIKIPATHWAYS": "WP_",
    "KEGG_MEDICUS": "KEGG_MEDICUS_",
    "H": "HALLMARK_",
}


def shortened(term_id: str, tag: str) -> str:
    prefix = NAME_PREFIXES.get(tag)
    head, sep, name = term_id.partition("__")
    if not prefix or not sep or not name.startswith(prefix) or not head.startswith("MSIGDB_"):
        return term_id
    return f"{head}__{name[len(prefix) :]}"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("builds", type=Path, nargs="+")
    args = parser.parse_args()
    frames = []
    for build in args.builds:
        labels = pd.read_csv(build / "metadata/term_labels.tsv", sep="\t", dtype=str).fillna("")
        frames.append(labels.assign(preset=build.name))
    labels = pd.concat(frames, ignore_index=True).drop_duplicates("term_id")
    labels["candidate_id"] = [shortened(t, s) for t, s in zip(labels["term_id"], labels["source_tag"], strict=True)]
    labels["length"] = labels["term_id"].str.len()
    labels["candidate_length"] = labels["candidate_id"].str.len()
    args.out.mkdir(parents=True, exist_ok=True)
    columns = ["preset", "source_tag", "term_id", "candidate_id", "length", "candidate_length"]
    labels[columns].to_csv(args.out / "term_ids.tsv.gz", sep="\t", index=False)
    changed = labels["candidate_id"] != labels["term_id"]
    print("terms", len(labels), "changed", int(changed.sum()), "unique candidates", labels["candidate_id"].is_unique)
    print("length quantiles now", labels["length"].quantile([0.5, 0.95, 1.0]).to_dict())
    print("length quantiles candidate", labels["candidate_length"].quantile([0.5, 0.95, 1.0]).to_dict())
    casing = labels["display_name"].map(lambda n: "upper" if n.isupper() else "lower" if n.islower() else "mixed")
    print(pd.crosstab(labels["source_tag"], casing).to_string())
    snake = labels["display_name"].str.fullmatch(r"[A-Z0-9_]+")
    print("display names in upper snake case:", int(snake.sum()))
    print(labels.loc[changed, ["term_id", "candidate_id"]].head(5).to_string(index=False))


if __name__ == "__main__":
    main()
