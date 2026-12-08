"""B1: what each redundancy rule would do to the size-filtered terms of each preset.

    python b1_redundancy.py --source-dir SRC --locks LOCKS --out DEST [--presets ...]

For every preset (GENCODE v47 target) the size-filtered terms of each family are compared pairwise (sparse
products, so containment is visible), and each candidate rule is simulated with ALIEN's representative order:

- ``J>t single``: Jaccard above t, single linkage (the 0.2.0 rule at t = 0.85);
- ``J>t repr``: Jaccard above t, a term removed only when similar to a kept, better-ranked term;
- ``OC>=t ratio>=r repr``: overlap coefficient |A∩B|/min(|A|,|B|) at least t and size ratio min/max at least r;
- ``... across``: the same, but only pairs from different source tags count.

Writes ``rules.tsv`` (terms kept, genes covered, remaining nested pairs and participation ratio per rule) and
``clusters_<rule>.tsv`` (the 30 largest groups of removed terms per representative, for hand checking).
"""

from __future__ import annotations

import collections
from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import sparse
from world import parser, world_for

from alien.filtering.redundancy import group_priority, redundancy_groups, representative_key
from alien.filtering.size import apply_size_filters
from alien.mapping import map_namespaces
from alien.model import TermSet

Rule = Callable[[np.ndarray, np.ndarray, np.ndarray, np.ndarray], np.ndarray]


@dataclass(frozen=True)
class Pairs:
    ids: list[str]
    a: np.ndarray
    b: np.ndarray
    jaccard: np.ndarray
    overlap: np.ndarray
    ratio: np.ndarray
    cross: np.ndarray


def pairs(terms: TermSet) -> Pairs:
    ids = sorted(terms)
    genes = sorted({g for t in ids for g in terms[t].genes})
    index = {g: i for i, g in enumerate(genes)}
    rows = [i for i, t in enumerate(ids) for _ in terms[t].genes]
    cols = [index[g] for t in ids for g in terms[t].genes]
    matrix = sparse.csr_matrix((np.ones(len(rows), dtype=np.int32), (rows, cols)), shape=(len(ids), len(genes)))
    product = (matrix @ matrix.T).tocoo()
    upper = product.row < product.col
    a, b, inter = product.row[upper], product.col[upper], product.data[upper].astype(float)
    size = np.asarray(matrix.sum(1)).ravel().astype(float)
    small, large = np.minimum(size[a], size[b]), np.maximum(size[a], size[b])
    tags = np.asarray([terms[t].source_tag for t in ids], dtype=object)
    return Pairs(ids, a, b, inter / (size[a] + size[b] - inter), inter / small, small / large, tags[a] != tags[b])


RULES: dict[str, tuple[str, Callable[[Pairs], np.ndarray]]] = {
    "J>0.85 single (0.2.0)": ("single", lambda p: p.jaccard > 0.85),
    "J>0.7 single": ("single", lambda p: p.jaccard > 0.7),
    "J>0.5 single": ("single", lambda p: p.jaccard > 0.5),
    "J>0.5 repr": ("repr", lambda p: p.jaccard > 0.5),
    "OC>=0.9 ratio>=0.5 repr": ("repr", lambda p: (p.overlap >= 0.9) & (p.ratio >= 0.5)),
    "OC>=0.9 ratio>=0.2 repr": ("repr", lambda p: (p.overlap >= 0.9) & (p.ratio >= 0.2)),
    "OC>=0.95 any ratio repr": ("repr", lambda p: p.overlap >= 0.95),
    "J>0.5 across repr": ("repr", lambda p: (p.jaccard > 0.5) & p.cross),
    "OC>=0.9 ratio>=0.5 across repr": ("repr", lambda p: (p.overlap >= 0.9) & (p.ratio >= 0.5) & p.cross),
}


def simulate(
    terms: TermSet, p: Pairs, selected: np.ndarray, linkage: str, key: Callable[[str], tuple[object, ...]]
) -> dict[str, str]:
    """Removed term -> representative."""
    neighbours: dict[int, list[int]] = collections.defaultdict(list)
    for x, y in zip(p.a[selected], p.b[selected], strict=True):
        neighbours[int(x)].append(int(y))
        neighbours[int(y)].append(int(x))
    removed: dict[str, str] = {}
    if linkage == "single":
        seen: set[int] = set()
        for start in sorted(neighbours):
            if start in seen:
                continue
            stack, component = [start], []
            seen.add(start)
            while stack:
                node = stack.pop()
                component.append(node)
                for nxt in neighbours[node]:
                    if nxt not in seen:
                        seen.add(nxt)
                        stack.append(nxt)
            members = [p.ids[i] for i in component]
            rep = min(members, key=key)
            removed.update({m: rep for m in members if m != rep})
        return removed
    position = {t: i for i, t in enumerate(p.ids)}
    kept: set[str] = set()
    for term in sorted(p.ids, key=key):
        hits = [p.ids[n] for n in neighbours.get(position[term], []) if p.ids[n] in kept]
        if hits:
            removed[term] = min(hits, key=key)
        else:
            kept.add(term)
    return removed


def participation(p: Pairs, keep: np.ndarray) -> float:
    n = int(keep.sum())
    both = keep[p.a] & keep[p.b]
    return n * n / (n + 2.0 * float(np.sum(p.jaccard[both] ** 2))) if n else 0.0


def evaluate(preset: str, family: str, terms: TermSet, priority: list[str]) -> tuple[list[dict[str, object]], dict]:
    p = pairs(terms)
    key = representative_key(terms, priority)
    rows, clusters = [], {}
    for name, (linkage, rule) in RULES.items():
        removed = simulate(terms, p, rule(p), linkage, key)
        keep = np.asarray([t not in removed for t in p.ids])
        both = keep[p.a] & keep[p.b]
        rows.append(
            {
                "preset": preset,
                "family": family,
                "rule": name,
                "terms_in": len(p.ids),
                "terms_kept": int(keep.sum()),
                "genes_covered": len({g for t, k in zip(p.ids, keep, strict=True) if k for g in terms[t].genes}),
                "kept_nested_pairs_oc1": int(np.sum(both & (p.overlap >= 1.0))),
                "kept_terms_nested": len(set(p.a[both & (p.overlap >= 1.0)]) | set(p.b[both & (p.overlap >= 1.0)])),
                "participation_ratio": round(participation(p, keep), 1),
            }
        )
        groups = collections.defaultdict(list)
        for term, rep in removed.items():
            groups[rep].append(term)
        clusters[name] = groups
    return rows, clusters


def main() -> None:
    args = parser(__doc__.split("\n", 1)[0]).parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, object]] = []
    for preset in args.presets:
        world = world_for(args, preset)
        target = world.targets[0]
        mapping = map_namespaces(
            world.memberships, world.config, [target], hgnc=world.hgnc, ncbi=world.ncbi, resolver=None
        )
        kept = apply_size_filters(mapping.terms[target.name], target.name, world.config.filtering).kept
        for family, subset in redundancy_groups(kept, world.config.redundancy.apply_per_family):
            priority = group_priority(subset, dict(world.config.source_priority), family)
            new_rows, clusters = evaluate(preset, family, subset, priority)
            rows += new_rows
            for rule, groups in clusters.items():
                top = sorted(groups.items(), key=lambda kv: (-len(kv[1]), kv[0]))[:30]
                frame = pd.DataFrame(
                    [{"representative": r, "n_removed": len(m), "removed": "; ".join(sorted(m)[:12])} for r, m in top]
                )
                slug = rule.replace(" ", "_").replace(">=", "ge").replace(">", "gt").replace("(", "").replace(")", "")
                frame.to_csv(args.out / f"clusters_{preset}_{family}_{slug}.tsv", sep="\t", index=False)
        print(pd.DataFrame([r for r in rows if r["preset"] == preset]).to_string(index=False))
    pd.DataFrame(rows).to_csv(args.out / "rules.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
