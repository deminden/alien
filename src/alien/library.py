"""Read a finished build and restrict it to the genes a data set measured. No network and no re-mapping.

library = alien.load("results/alien_outputs/pathways")
library.terms()                    # {term_id: genes} of the only namespace
measured = library.restrict(genes)
measured.library.terms(), measured.universe
"""

from __future__ import annotations

import csv
from collections.abc import Collection, Iterable, Mapping
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Final

import pandas as pd
import yaml

from .config.schema import FilteringConfig
from .diagnostics import warn
from .errors import ConfigError, SourceError
from .io.atomic import atomic_write_json, atomic_write_text
from .io.gmt import parse_gmt
from .io.gtf import open_text
from .io.tables import read_table, write_table
from .model import ensembl_stable_id
from .outputs import MANIFEST_NAME, StagedOutput, sha256_file, write_manifest
from .schema import OUTPUT_SCHEMA_VERSION, TERM_CLUSTER_COLUMNS, TERM_UNIVERSE_COLUMNS
from .version import __version__

DEFAULT_MIN_SIZE: Final = 10
SUBSET_MODE: Final = "subset"
LABELS: Final = "metadata/term_labels.tsv"
SOURCES: Final = "metadata/source_manifest.tsv"
CLUSTERS: Final = "metadata/term_clusters.tsv.gz"
LEVEL_NAMES: Final = TERM_CLUSTER_COLUMNS[2:]


@dataclass(frozen=True)
class Term:
    description: str
    genes: tuple[str, ...]


@dataclass(frozen=True, eq=False)
class Library:
    """The kept terms of a build, per namespace, with their labels."""

    path: Path
    namespaces: Mapping[str, Mapping[str, Term]]
    labels: pd.DataFrame = field(default_factory=pd.DataFrame)
    sources: pd.DataFrame = field(default_factory=pd.DataFrame)
    min_size: int = DEFAULT_MIN_SIZE

    def namespace(self, name: str | None = None) -> str:
        """``name`` when the library has it; without a name, the only namespace."""
        if name is None and len(self.namespaces) == 1:
            return next(iter(self.namespaces))
        if name is None or name not in self.namespaces:
            asked = f"no namespace {name!r}" if name else "several namespaces"
            raise ConfigError(f"{self.path} has {asked}; choose one of: {', '.join(self.namespaces)}.")
        return name

    def terms(self, namespace: str | None = None) -> dict[str, list[str]]:
        """Term ID -> genes."""
        return {term_id: list(term.genes) for term_id, term in self.namespaces[self.namespace(namespace)].items()}

    def genes(self, namespace: str | None = None) -> frozenset[str]:
        """Every gene in at least one term."""
        return frozenset(gene for term in self.namespaces[self.namespace(namespace)].values() for gene in term.genes)

    def frame(self, namespace: str | None = None) -> pd.DataFrame:
        """One row per (term, gene), with the term's source and display name when the build has labels."""
        terms = self.namespaces[self.namespace(namespace)]
        pairs = pd.DataFrame(
            [(term_id, gene) for term_id, term in terms.items() for gene in term.genes], columns=["term_id", "gene"]
        )
        if self.labels.empty:
            return pairs
        columns = [c for c in ("term_id", "source_tag", "display_name", "external_id") if c in self.labels]
        return pairs.merge(self.labels[columns], on="term_id", how="left", validate="many_to_one")

    def representatives(self, level: str = "family", namespace: str | None = None) -> dict[str, str]:
        """Term ID -> the representative of its cluster at ``near_copy``, ``family`` or ``theme``."""
        name = self.namespace(namespace)
        path = self.path / CLUSTERS
        if not path.exists():
            raise SourceError(f"{self.path} has no {CLUSTERS}; build with output mode full or minimal.")
        table = read_table(path)
        if level not in LEVEL_NAMES:
            raise ConfigError(f"Unknown cluster level {level!r}; choose one of: {', '.join(LEVEL_NAMES)}.")
        own = table[table["target_namespace"] == name]
        return dict(zip(own["term_id"], own[level], strict=True))

    def restrict(
        self,
        genes: Iterable[str],
        *,
        namespace: str | None = None,
        min_size: int | None = None,
        keep_all_terms: bool = False,
    ) -> Restricted:
        """Keep only ``genes`` in every term, and only terms that still have ``min_size`` of them.

        ``min_size`` defaults to the build's own limit. ``keep_all_terms`` keeps the smaller terms too, so several
        data sets share one term list (a term without any gene left cannot be written to a GMT and is only listed).
        """
        minimum = self.min_size if min_size is None else min_size
        universe = frozenset(ensembl_stable_id(gene) for gene in genes) - {""}
        names = [self.namespace(namespace)] if namespace is not None else list(self.namespaces)
        matched = {name: self.genes(name) & universe for name in names}
        if not any(matched.values()):
            raise SourceError(
                f"None of the {len(universe)} listed genes is in {', '.join(names)} of {self.path}; "
                "check that the list uses the same ID type as the build."
            )
        restricted: dict[str, dict[str, Term]] = {}
        frames = []
        for name in names:
            if not matched[name]:
                warn("Namespace %s shares no gene with the list and is left out.", name)
                continue
            restricted[name], frame = _restrict(name, self.namespaces[name], universe, minimum, keep_all_terms)
            frames.append(frame)
        table = pd.concat(frames, ignore_index=True)
        kept = {term_id for terms in restricted.values() for term_id in terms}
        labels = self.labels[self.labels["term_id"].isin(kept)] if not self.labels.empty else self.labels
        library = replace(self, namespaces=restricted, labels=labels, min_size=minimum)
        return Restricted(library, table, len(universe), {name: len(found) for name, found in matched.items()})


@dataclass(frozen=True, eq=False)
class Restricted:
    """A restricted library and ``universe``: what became of every term of the full one."""

    library: Library
    universe: pd.DataFrame
    n_genes: int
    n_matched: dict[str, int]


def _restrict(
    namespace: str, terms: Mapping[str, Term], universe: Collection[str], minimum: int, keep_all: bool
) -> tuple[dict[str, Term], pd.DataFrame]:
    kept: dict[str, Term] = {}
    rows = []
    for term_id, term in terms.items():
        genes = tuple(gene for gene in term.genes if gene in universe)
        tested = len(genes) >= max(minimum, 1)
        if genes and (tested or keep_all):
            kept[term_id] = replace(term, genes=genes)
        rows.append((namespace, term_id, len(term.genes), len(genes), round(len(genes) / len(term.genes), 4), tested))
    return kept, pd.DataFrame(rows, columns=list(TERM_UNIVERSE_COLUMNS))


def _min_size(outdir: Path) -> int:
    path = outdir / "metadata" / "effective_config.yml"
    if not path.exists():
        return DEFAULT_MIN_SIZE
    config = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    return int((config.get("filtering") or {}).get("min_size_default", FilteringConfig().min_size_default))


def load(outdir: str | Path) -> Library:
    """The kept terms of a finished build (any output mode) or of an earlier ``alien subset``."""
    root = Path(outdir)
    paths = sorted((root / "gmt").glob("*.gmt"))
    if not paths:
        raise SourceError(f"{root} has no gmt/*.gmt files; pass the output directory of an ALIEN build.")
    namespaces = {
        path.name.removesuffix(".gmt"): {r.name: Term(r.description, r.genes) for r in parse_gmt(path)}
        for path in paths
    }
    labels, sources = (
        read_table(root / name) if (root / name).exists() else pd.DataFrame() for name in (LABELS, SOURCES)
    )
    return Library(root, namespaces, labels, sources, _min_size(root))


def read_gene_list(path: Path) -> list[str]:
    """Genes from a plain list, or from the first column of a tab- or comma-separated table (``.gz`` allowed).

    A header is harmless: it matches no gene.
    """
    if not path.is_file():
        raise SourceError(f"Gene list {path} does not exist.")
    with open_text(path) as handle:
        first = handle.readline()
        delimiter = "\t" if "\t" in first else ","
        rows = csv.reader([first, *handle], delimiter=delimiter)
        genes = [row[0].strip() for row in rows if row and row[0].strip() and not row[0].startswith("#")]
    if not genes:
        raise SourceError(f"Gene list {path} is empty.")
    return genes


def write_subset(result: Restricted, outdir: Path, genes_path: Path, *, keep_all: bool, force: bool = False) -> None:
    """Write a restricted library as an output directory that ``alien verify`` and :func:`load` read."""
    source = result.library.path
    if outdir.resolve() == source.resolve():
        raise ConfigError("Write the subset to another directory than the build it is made from.")
    staged = StagedOutput(outdir, force=force)
    root = staged.staging
    try:
        for name, terms in result.library.namespaces.items():
            lines = ("\t".join([term_id, term.description, *term.genes]) + "\n" for term_id, term in terms.items())
            atomic_write_text(root / "gmt" / f"{name}.gmt", "".join(lines))
        write_table(result.universe, root / "metadata" / "term_universe.tsv")
        for frame, relative in ((result.library.labels, LABELS), (result.library.sources, SOURCES)):
            if not frame.empty:
                write_table(frame, root / relative)
        manifest = source / MANIFEST_NAME
        record = {
            "build_manifest_sha256": sha256_file(manifest) if manifest.exists() else "",
            "gene_list_sha256": sha256_file(genes_path),
            "n_genes_listed": result.n_genes,
            "n_genes_matched": result.n_matched,
            "min_size": result.library.min_size,
            "keep_all_terms": keep_all,
        }
        atomic_write_json(root / "metadata" / "subset.json", record)
        write_manifest(root, mode=SUBSET_MODE, alien_version=__version__, schema_version=OUTPUT_SCHEMA_VERSION)
        staged.commit()
    except BaseException:
        staged.discard()
        raise


def subset_summary(result: Restricted) -> list[str]:
    """One line per namespace: genes matched, terms tested and terms that changed much."""
    lines = []
    for name, group in result.universe.groupby("target_namespace", sort=False):
        lost = int((group["fraction_in_universe"] < 0.8).sum())  # noqa: PLR2004 - more than a fifth of the genes gone
        lines.append(
            f"{name}: {result.n_matched[str(name)]} of {result.n_genes} listed genes are in at least one term; "
            f"{int(group['tested'].sum())} of {len(group)} terms keep {result.library.min_size} genes or more; "
            f"{lost} terms lose more than 20% of their genes"
        )
    return lines


__all__ = ["Library", "Restricted", "Term", "load", "read_gene_list", "subset_summary", "write_subset"]
