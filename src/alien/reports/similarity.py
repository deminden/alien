"""Overlap between the kept terms of a namespace, as data: similar pairs, clusters at three levels, and how many
independent terms they amount to. Nothing is removed here. The levels are measured in docs/validation/b2_clusters."""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from typing import Final

import numpy as np
import pandas as pd

from ..config.schema import AlienConfig
from ..filtering.redundancy import ALL_FAMILIES, group_priority, representative_key
from ..model import TermSet
from ..schema import MULTIPLICITY_COLUMNS, TERM_CLUSTER_COLUMNS, TERM_SIMILARITY_COLUMNS

#: Pairs below both floors are not written.
JACCARD_FLOOR: Final = 0.2
OVERLAP_FLOOR: Final = 0.8


@dataclass(frozen=True)
class Level:
    """Two terms belong together when they pass the Jaccard cutoff, or the overlap cutoff at a sufficient size ratio."""

    name: str
    jaccard: float
    overlap: float = 1.1  # above 1: the overlap coefficient is not used
    size_ratio: float = 0.0

    def __call__(self, pairs: pd.DataFrame) -> pd.Series:
        sizes = pairs[["size_a", "size_b"]]
        ratio = sizes.min(axis=1) / sizes.max(axis=1)
        nested = (pairs["overlap_coefficient"] >= self.overlap) & (ratio >= self.size_ratio)
        return (pairs["jaccard"] >= self.jaccard) | nested


#: near_copy: almost the same genes. family: also a term mostly inside one up to five times larger. theme: also a term
#: mostly inside any larger one, which folds ontology children into their kept ancestors.
LEVELS: Final = (Level("near_copy", 0.7), Level("family", 0.5, 0.9, 0.2), Level("theme", 0.5, 0.9))


def _postings(terms: TermSet, term_ids: Sequence[str]) -> tuple[list[np.ndarray], list[np.ndarray]]:
    """Per term its gene indices, and per gene the (ascending) indices of the terms that hold it."""
    index: dict[str, int] = {}
    genes = [
        np.fromiter((index.setdefault(gene, len(index)) for gene in terms[t].genes), dtype=np.int64) for t in term_ids
    ]
    holders: list[list[int]] = [[] for _ in index]
    for position, members in enumerate(genes):
        for gene in members:
            holders[gene].append(position)
    return genes, [np.asarray(h, dtype=np.int64) for h in holders]


@dataclass(frozen=True, eq=False)
class Overlaps:
    """Similar pairs, and each term's summed squared Jaccard similarity to every term: of any source, of its own."""

    pairs: pd.DataFrame
    squares: pd.DataFrame


def overlaps(terms: TermSet) -> Overlaps:
    """Every pair with a Jaccard similarity or an overlap coefficient at or above the floors, by term ID."""
    term_ids = sorted(terms)
    tags = np.asarray([terms[t].source_tag for t in term_ids], dtype=object)
    genes, holders = _postings(terms, term_ids)
    sizes = np.asarray([len(members) for members in genes], dtype=np.int64)
    found: list[tuple[np.ndarray, np.ndarray, np.ndarray]] = [(np.empty(0, dtype=np.int64),) * 3]
    squares = np.zeros((len(term_ids), 2))
    for a, members in enumerate(genes):
        shared = np.bincount(np.concatenate([holders[gene] for gene in members]), minlength=len(term_ids))
        jaccard = shared / (sizes[a] + sizes - shared)
        squares[a] = (jaccard**2).sum(), (jaccard[tags == tags[a]] ** 2).sum()
        keep = (jaccard >= JACCARD_FLOOR) | (shared / np.minimum(sizes[a], sizes) >= OVERLAP_FLOOR)
        keep[: a + 1] = False
        b = np.flatnonzero(keep)
        found.append((np.full(len(b), a), b, shared[b]))
    a_all, b_all, inter = (np.concatenate(part) for part in zip(*found, strict=True))
    names, size_a, size_b = np.asarray(term_ids, dtype=object), sizes[a_all], sizes[b_all]
    frame = pd.DataFrame({"term_a": names[a_all], "term_b": names[b_all], "size_a": size_a, "size_b": size_b})
    frame["intersection"] = inter
    frame["jaccard"] = (inter / (size_a + size_b - inter)).round(4)
    frame["overlap_coefficient"] = (inter / np.minimum(size_a, size_b)).round(4)
    return Overlaps(frame, pd.DataFrame(squares, index=term_ids, columns=["any_source", "own_source"]))


def cluster(
    term_ids: Sequence[str], pairs: pd.DataFrame, level: Level, key: Callable[[str], tuple[object, ...]]
) -> dict[str, str]:
    """Term -> representative. Terms are visited in representative order; one joins the best representative it is
    similar to, else it starts a cluster, so every member is similar to its own representative (no chaining)."""
    neighbours: dict[str, list[str]] = {}
    selected = pairs[level(pairs)]
    for a, b in zip(selected["term_a"], selected["term_b"], strict=True):
        neighbours.setdefault(a, []).append(b)
        neighbours.setdefault(b, []).append(a)
    rank = {term_id: position for position, term_id in enumerate(sorted(term_ids, key=key))}
    representative: dict[str, str] = {}
    for term_id in rank:
        heads = [n for n in neighbours.get(term_id, ()) if representative.get(n) == n]
        representative[term_id] = min(heads, key=rank.__getitem__) if heads else term_id
    return representative


def term_clusters(final: Mapping[str, TermSet], found: Mapping[str, Overlaps], config: AlienConfig) -> pd.DataFrame:
    """One row per namespace and kept term: its representative at each level."""
    frames = []
    for namespace, terms in final.items():
        key = representative_key(terms, group_priority(terms, dict(config.source_priority), ALL_FAMILIES))
        ids = sorted(terms)
        frame = pd.DataFrame({"target_namespace": namespace, "term_id": ids})
        for level in LEVELS:
            frame[level.name] = frame["term_id"].map(cluster(ids, found[namespace].pairs, level, key))
        frames.append(frame)
    return pd.concat(frames, ignore_index=True)[list(TERM_CLUSTER_COLUMNS)]


def similarity_table(found: Mapping[str, Overlaps]) -> pd.DataFrame:
    frames = [one.pairs.assign(target_namespace=namespace) for namespace, one in found.items()]
    return pd.concat(frames, ignore_index=True)[list(TERM_SIMILARITY_COLUMNS)]


def multiplicity(final: Mapping[str, TermSet], found: Mapping[str, Overlaps], clusters: pd.DataFrame) -> pd.DataFrame:
    """Terms, clusters per level and the participation ratio n² / ΣJ², per source tag and for all sources (``*``).

    The participation ratio is n when no two terms share a gene and 1 when all are the same set.
    """
    rows = []
    for namespace, terms in final.items():
        own = clusters[clusters["target_namespace"] == namespace]
        tags = own["term_id"].map({t: record.source_tag for t, record in terms.items()})
        for tag in ["*", *sorted(set(tags))]:
            chosen = own if tag == "*" else own[tags == tag]
            squares = found[namespace].squares.loc[chosen["term_id"], "any_source" if tag == "*" else "own_source"]
            effective = len(chosen) ** 2 / squares.sum() if len(chosen) else 0.0
            counts = {f"n_{level.name}": chosen[level.name].nunique() for level in LEVELS}
            rows.append({"target_namespace": namespace, "source_tag": tag, "n_terms": len(chosen), **counts})
            rows[-1]["participation_ratio"] = round(float(effective), 1)
    return pd.DataFrame(rows, columns=list(MULTIPLICITY_COLUMNS))


__all__ = ["LEVELS", "Level", "Overlaps", "cluster", "multiplicity", "overlaps", "similarity_table", "term_clusters"]
