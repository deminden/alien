"""A1/H4: does one decision fix the term list across annotations, and what does it cost?

    python a1_term_set.py --separate DIR --decided DIR --out DEST

Each directory holds one build per preset with the same targets (GENCODE v29, v39 and v47): ``--separate`` with the
default filtering, ``--decided`` with ``filtering.decision_namespace``. Writes ``term_lists.tsv`` (terms shared and not
shared per preset), ``jaccard.tsv`` (how similar the shared terms are between two annotations) and ``exceptions.tsv``.
"""

from __future__ import annotations

import argparse
from itertools import combinations
from pathlib import Path

import pandas as pd

import alien


def term_lists(preset: str, mode: str, library: alien.Library) -> dict[str, object]:
    sets = {name: set(terms) for name, terms in library.namespaces.items()}
    shared, union = set.intersection(*sets.values()), set.union(*sets.values())
    counts = {f"terms_{name}": len(ids) for name, ids in sets.items()}
    return {"preset": preset, "mode": mode, **counts, "in_all": len(shared), "not_in_all": len(union - shared)}


def similarity(preset: str, mode: str, library: alien.Library) -> list[dict[str, object]]:
    rows = []
    for a, b in combinations(library.namespaces, 2):
        left, right = library.namespaces[a], library.namespaces[b]
        values = pd.Series(
            [
                len(set(left[t].genes) & set(right[t].genes)) / len(set(left[t].genes) | set(right[t].genes))
                for t in sorted(set(left) & set(right))
            ]
        )
        row = {"preset": preset, "mode": mode, "a": a, "b": b, "terms": len(values)}
        rows.append({**row, "below_0.95": int((values < 0.95).sum()), "minimum": round(float(values.min()), 3)})
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("--separate", type=Path, required=True)
    parser.add_argument("--decided", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    lists, jaccard, noted = [], [], []
    for mode, root in (("separate", args.separate), ("decided", args.decided)):
        for outdir in sorted(path for path in root.iterdir() if (path / "gmt").is_dir()):
            library = alien.load(outdir)
            lists.append(term_lists(outdir.name, mode, library))
            jaccard += similarity(outdir.name, mode, library)
            table = outdir / "qc" / "term_set_exceptions.tsv"
            if table.exists():
                noted.append(pd.read_csv(table, sep="\t").assign(preset=outdir.name))
    for name, frame in (
        ("term_lists", pd.DataFrame(lists)),
        ("jaccard", pd.DataFrame(jaccard)),
        ("exceptions", pd.concat(noted, ignore_index=True) if noted else pd.DataFrame()),
    ):
        frame.to_csv(args.out / f"{name}.tsv", sep="\t", index=False, lineterminator="\n")
        print(frame.to_string(index=False, max_rows=40))


if __name__ == "__main__":
    main()
