"""Ontology releases ALIEN reads for names and hierarchy, and one table layout for all of them."""

from __future__ import annotations

import re
from collections.abc import Callable, Iterator
from dataclasses import dataclass
from functools import cached_property
from pathlib import Path
from typing import Final

import pandas as pd

from ..cache import ResourceCache, derived_cache_path, file_sha256
from ..errors import SourceError
from ..io.tables import write_parquet

SEPARATOR: Final = "\t"
#: Bumped when a parser below changes what it returns.
PARSER_VERSION: Final = 1


@dataclass(frozen=True)
class ResourceFile:
    name: str
    url: str
    sha256: str


@dataclass(frozen=True)
class Release:
    """One pinned ontology release; ``files`` are read together by the parser of ``kind``."""

    key: str
    version: str
    kind: str
    files: tuple[ResourceFile, ...]
    prefix: str = ""


_GO_2025_10_10 = Release(
    "GO",
    "2025-10-10",
    "obo",
    (
        ResourceFile(
            "go-basic.2025-10-10.obo",
            "https://release.geneontology.org/2025-10-10/ontology/go-basic.obo",
            "4e3ce039a6ad3d45e2752097625330152cc8ae97d35d824c7fcb0735b45d0fc3",
        ),
    ),
    "GO:",
)
_HPO_2026_01_08 = Release(
    "HPO",
    "2026-01-08",
    "obo",
    (
        ResourceFile(
            "hp.2026-01-08.obo",
            "https://github.com/obophenotype/human-phenotype-ontology/releases/download/v2026-01-08/hp.obo",
            "a6c4852adb6402c1de7d12de8f2a4c652e2f016b6e33b0cbe647b6d35c46f86b",
        ),
    ),
    "HP:",
)
_REACTOME_95 = Release(
    "Reactome",
    "95",
    "reactome",
    (
        ResourceFile(
            "ReactomePathways.95.txt",
            "https://download.reactome.org/95/ReactomePathways.txt",
            "cc4f10eb36dee9b05b97b9aacb687b9da39a0a1204983fcb940730cf49feb7f3",
        ),
        ResourceFile(
            "ReactomePathwaysRelation.95.txt",
            "https://download.reactome.org/95/ReactomePathwaysRelation.txt",
            "fa48fa9038f98c93fd1d894c31b1a4ff992d1f88deaddd288762e70da0761e9e",
        ),
    ),
    "R-HSA-",
)
#: The ontology releases each MSigDB release was built from, as its release notes state them.
MSIGDB_ONTOLOGIES: Final = {"2026.1": {"GO": _GO_2025_10_10, "HPO": _HPO_2026_01_08, "REACTOME": _REACTOME_95}}
#: Used to match disease names from sources without identifiers.
MONDO: Final = Release(
    "MONDO",
    "2026-12-01",
    "obo",
    (
        ResourceFile(
            "mondo.2026-12-01.obo",
            "https://github.com/monarch-initiative/mondo/releases/download/v2026-12-01/mondo.obo",
            "925a531c463303ea2c00e00ba9c9b36a9651ffcea288134f0bc5c40ee50d65b9",
        ),
    ),
    "MONDO:",
)
HPO: Final = _HPO_2026_01_08
GWAS_TRAITS: Final = Release(
    "GWAS Catalog traits",
    "2026-12-08",
    "gwas_traits",
    (
        ResourceFile(
            "gwas-efo-trait-mappings.2026-12-08.tsv",
            "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/2026/12/08/gwas-efo-trait-mappings.tsv",
            "f124b50053ec48031dab88e4e1a7989426b4f2e0b9aea4258a98e398ba38fc8d",
        ),
    ),
)


def text_key(text: str) -> str:
    """Case, punctuation and apostrophes ignored: ``Alzheimer's disease`` equals ``ALZHEIMERS DISEASE``."""
    return re.sub(r"[^a-z0-9]+", " ", re.sub("['\u2019]", "", text.lower())).strip()


@dataclass(frozen=True, eq=False)
class Ontology:
    """``table`` has one row per live entry: id, name, parents and exact synonyms (tab-separated)."""

    release: Release
    table: pd.DataFrame

    @cached_property
    def names(self) -> dict[str, str]:
        return dict(zip(self.table["id"], self.table["name"], strict=True))

    @cached_property
    def parents(self) -> dict[str, tuple[str, ...]]:
        return {i: tuple(p.split(SEPARATOR)) for i, p in zip(self.table["id"], self.table["parents"], strict=True) if p}

    @cached_property
    def spellings(self) -> tuple[dict[str, dict[str, str]], dict[str, dict[str, str]]]:
        """Label and exact-synonym lookups: text key -> {id: the ontology's own spelling}."""
        labels: dict[str, dict[str, str]] = {}
        synonyms: dict[str, dict[str, str]] = {}
        for entry, name, exact in zip(self.table["id"], self.table["name"], self.table["synonyms"], strict=True):
            labels.setdefault(text_key(name), {})[entry] = name
            for synonym in filter(None, exact.split(SEPARATOR)):
                synonyms.setdefault(text_key(synonym), {}).setdefault(entry, synonym)
        return labels, synonyms


_EXACT_SYNONYM = re.compile(r'^synonym: "(.*?)(?<!\\)" EXACT')


def _stanzas(path: Path) -> Iterator[list[str]]:
    """The lines of each ``[Term]`` stanza."""
    lines: list[str] | None = None
    with path.open(encoding="utf-8") as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if line.startswith("["):
                if lines:
                    yield lines
                lines = [] if line == "[Term]" else None
            elif lines is not None and line:
                lines.append(line)
    if lines:
        yield lines


def _obo_row(lines: list[str]) -> tuple[str, str, str, str] | None:
    entry = name = ""
    parents: list[str] = []
    synonyms: list[str] = []
    for line in lines:
        field, _, value = line.partition(": ")
        if field == "id":
            entry = value
        elif field == "name":
            name = value
        elif field == "is_a":
            parents.append(value.split()[0])
        elif field == "relationship" and value.startswith("part_of "):
            parents.append(value.split()[1])
        elif field == "synonym" and (match := _EXACT_SYNONYM.match(line)):
            synonyms.append(match.group(1).replace('\\"', '"'))
        elif line == "is_obsolete: true":
            return None
    return entry, name, SEPARATOR.join(sorted(set(parents))), SEPARATOR.join(dict.fromkeys(synonyms))


def read_obo(paths: list[Path], prefix: str) -> pd.DataFrame:
    """Live entries of the ontology's own ID prefix; ``is_a`` and ``part_of`` both count as parents."""
    rows = [row for lines in _stanzas(paths[0]) if (row := _obo_row(lines)) is not None and row[0].startswith(prefix)]
    return pd.DataFrame(rows, columns=["id", "name", "parents", "synonyms"])


def read_reactome(paths: list[Path], prefix: str) -> pd.DataFrame:
    names = pd.read_csv(paths[0], sep="\t", header=None, dtype=str, keep_default_na=False, quoting=3)
    edges = pd.read_csv(paths[1], sep="\t", header=None, dtype=str, keep_default_na=False, names=["parent", "id"])
    parents = edges.sort_values("parent").groupby("id")["parent"].agg(SEPARATOR.join)
    frame = pd.DataFrame({"id": names[0], "name": names[1].str.strip()})
    frame["parents"] = frame["id"].map(parents).fillna("")
    return frame[frame["id"].str.startswith(prefix)].assign(synonyms="").reset_index(drop=True)


#: GWAS Catalog parent terms -> trait category.
_CATEGORY_WORDS: Final = (("measurement", "measurement"), ("process", "biological_process"), ("other trait", "other"))


def trait_category(parent: str) -> str:
    """``disease`` for the catalogue's disease and disorder groups, else measurement, biological_process or other."""
    text = parent.lower()
    return next((category for word, category in _CATEGORY_WORDS if word in text), "disease")


def read_gwas_traits(paths: list[Path], prefix: str) -> pd.DataFrame:
    """One row per reported trait name: its text key as ``id``, ontology ID and URL when there is exactly one, and its
    trait categories (``name``, ``parents`` and ``synonyms`` keep the shared layout: spelling, URL, categories)."""
    raw = pd.read_csv(paths[0], sep="\t", dtype=str, keep_default_na=False, quoting=3)
    raw = raw.assign(key=raw["Disease trait"].map(text_key), category=raw["Parent term"].map(trait_category))
    rows = []
    for key, group in raw.groupby("key", sort=True):
        uris = sorted(set(group["EFO URI"]) - {""})
        rows.append((key, group["Disease trait"].iloc[0], uris[0] if len(uris) == 1 else "", set(group["category"])))
    frame = pd.DataFrame(rows, columns=["id", "name", "parents", "synonyms"])
    return frame.assign(synonyms=frame["synonyms"].map(lambda values: ";".join(sorted(values))))


_PARSERS: Final[dict[str, Callable[[list[Path], str], pd.DataFrame]]] = {
    "obo": read_obo,
    "reactome": read_reactome,
    "gwas_traits": read_gwas_traits,
}


def load_ontology(release: Release, cache: ResourceCache) -> Ontology:
    """Fetch the pinned files and parse them once per machine."""
    directory = cache.root / "ontologies"
    paths = [
        cache.fetch(
            f"ontology:{file.name}",
            file.url,
            directory / file.name,
            sha256=file.sha256,
            upstream_version=f"{release.key} {release.version}",
        )
        for file in release.files
    ]
    inputs = {"sha256": [file_sha256(path) for path in paths], "parser": PARSER_VERSION}
    parsed = derived_cache_path(directory, release.kind, inputs)
    if parsed.exists() and not cache.force:
        return Ontology(release, pd.read_parquet(parsed).astype(str))
    table = _PARSERS[release.kind](paths, release.prefix)
    if table.empty:
        raise SourceError(f"{paths[0]} holds no {release.key} entries.")
    with cache.file_lock(parsed):
        write_parquet(table, parsed)
    return Ontology(release, table)
