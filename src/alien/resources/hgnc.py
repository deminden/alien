"""HGNC symbol history: current, previous and alias symbols (human only)."""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import cached_property
from pathlib import Path
from typing import Final

import pandas as pd

from ..cache import ResourceCache
from ..config.schema import HgncConfig
from ..errors import SourceError
from ..model import ensembl_stable_id

# HGNC moved its downloads to Google Cloud Storage; the EBI FTP path is kept as a fallback only.
HGNC_URL: Final = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
HGNC_FALLBACK_URLS: Final = ("https://ftp.ebi.ac.uk/pub/databases/genenames/hgnc/tsv/hgnc_complete_set.txt",)
HGNC_WITHDRAWN_URLS: Final = (
    "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/withdrawn.txt",
    "https://ftp.ebi.ac.uk/pub/databases/genenames/hgnc/tsv/withdrawn.txt",
)
#: HGNC ``location`` text for genes annotated only on alternate haplotypes (absent from primary-assembly GTFs).
ALT_LOCUS: Final = "alternate reference locus"
#: Status of a withdrawn HGNC entry that was not merged into another gene (often a phenotype or locus symbol).
ENTRY_WITHDRAWN: Final = "Entry Withdrawn"
HGNC_ARCHIVE_URLS: Final = (
    "https://storage.googleapis.com/public-download-files/hgnc/archive/archive/monthly/tsv/hgnc_complete_set_{date}.txt",
    "https://ftp.ebi.ac.uk/pub/databases/genenames/hgnc/archive/monthly/tsv/hgnc_complete_set_{date}.txt",
)


@dataclass(frozen=True)
class HgncMaps:
    """Symbol lookups. Ambiguous previous and alias symbols map to the sorted list of candidates."""

    current: frozenset[str] = frozenset()
    previous: dict[str, str] = field(default_factory=dict)
    alias: dict[str, str] = field(default_factory=dict)
    ambiguous_previous: dict[str, list[str]] = field(default_factory=dict)
    ambiguous_alias: dict[str, list[str]] = field(default_factory=dict)
    current_to_ensembl: dict[str, str] = field(default_factory=dict)
    withdrawn: frozenset[str] = frozenset()  # symbols of withdrawn entries that were not merged into a gene
    alt_locus: frozenset[str] = frozenset()  # current symbols whose gene is on an alternate reference locus only
    protein_coding: frozenset[str] = frozenset()  # current symbols with locus group "protein-coding gene"
    ncbi_gene_ids: dict[str, str] = field(default_factory=dict)  # NCBI Gene ID -> current symbol

    @property
    def current_ensembl_ids(self) -> frozenset[str]:
        return frozenset(stable for value in self.current_to_ensembl.values() if (stable := ensembl_stable_id(value)))

    @cached_property
    def withdrawn_upper(self) -> frozenset[str]:
        return frozenset(symbol.upper() for symbol in self.withdrawn)

    @cached_property
    def folded(self) -> dict[str, dict[str, tuple[str, ...]]]:
        """Per symbol kind (``current``, ``previous``, ``alias``): case-folded name -> sorted current symbols."""
        tables: dict[str, dict[str, set[str]]] = {"current": {}, "previous": {}, "alias": {}}
        for symbol in self.current:
            tables["current"].setdefault(symbol.casefold(), set()).add(symbol)
        for kind, unique, ambiguous in (
            ("previous", self.previous, self.ambiguous_previous),
            ("alias", self.alias, self.ambiguous_alias),
        ):
            for name, target in unique.items():
                tables[kind].setdefault(name.casefold(), set()).add(target)
            for name, targets in ambiguous.items():
                tables[kind].setdefault(name.casefold(), set()).update(targets)
        return {kind: {name: tuple(sorted(values)) for name, values in table.items()} for kind, table in tables.items()}


def hgnc_urls(config: HgncConfig) -> list[str]:
    if config.url:
        return [config.url]
    if config.archive_date:
        return [url.format(date=config.archive_date) for url in HGNC_ARCHIVE_URLS]
    return [HGNC_URL, *HGNC_FALLBACK_URLS]


def hgnc_path(source_dir: Path, config: HgncConfig) -> Path:
    name = f"hgnc_complete_set_{config.archive_date}.txt" if config.archive_date else "hgnc_complete_set.txt"
    return source_dir / "hgnc" / name


def load_hgnc_table(cache: ResourceCache, config: HgncConfig) -> pd.DataFrame:
    path = cache.fetch(
        "hgnc",
        hgnc_urls(config),
        hgnc_path(cache.root, config),
        upstream_version=config.archive_date or "",
    )
    table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if "symbol" not in table:
        raise SourceError(f"{path} is not an HGNC complete set (no 'symbol' column).")
    return table


def load_withdrawn_symbols(cache: ResourceCache, config: HgncConfig) -> frozenset[str]:
    """Symbols of HGNC entries withdrawn without a successor ("Entry Withdrawn"; merged or split entries excluded).

    Many are phenotype or locus symbols (IBD2, COD2, PCAP) that live on as aliases of unrelated genes.
    """
    urls = [config.withdrawn_url] if config.withdrawn_url else list(HGNC_WITHDRAWN_URLS)
    path = cache.fetch("hgnc:withdrawn", urls, cache.root / "hgnc" / "withdrawn.txt")
    table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    columns = {name.upper(): name for name in table.columns}
    status, symbol = columns.get("STATUS"), columns.get("WITHDRAWN_SYMBOL")
    if status is None or symbol is None:
        raise SourceError(f"{path} is not an HGNC withdrawn-symbol table (no STATUS / WITHDRAWN_SYMBOL columns).")
    return frozenset(table.loc[table[status] == ENTRY_WITHDRAWN, symbol].str.strip()) - {""}


def _split(value: object) -> list[str]:
    text = "" if value is None else str(value).strip()
    return [item.strip() for item in text.split("|") if item.strip()] if text else []


def _column(table: pd.DataFrame, name: str) -> pd.Series:
    return table[name] if name in table else pd.Series([""] * len(table), index=table.index)


def _split_unambiguous(lookup: dict[str, set[str]]) -> tuple[dict[str, str], dict[str, list[str]]]:
    unique = {key: next(iter(values)) for key, values in lookup.items() if len(values) == 1}
    ambiguous = {key: sorted(values) for key, values in lookup.items() if len(values) > 1}
    return unique, ambiguous


def build_hgnc_maps(table: pd.DataFrame, withdrawn: frozenset[str] = frozenset()) -> HgncMaps:
    current: set[str] = set()
    history: dict[str, dict[str, set[str]]] = {"prev_symbol": {}, "alias_symbol": {}}
    ensembl: dict[str, str] = {}
    rows = zip(*(_column(table, name) for name in ("symbol", "ensembl_gene_id", *history)), strict=True)
    for symbol_raw, ensembl_raw, *lists in rows:
        symbol = str(symbol_raw).strip()
        if not symbol:
            continue
        current.add(symbol)
        if ensembl_raw:
            ensembl[symbol] = str(ensembl_raw).strip()
        for lookup, raw in zip(history.values(), lists, strict=True):
            for name in _split(raw):
                lookup.setdefault(name, set()).add(symbol)
    previous, ambiguous_previous = _split_unambiguous(history["prev_symbol"])
    alias, ambiguous_alias = _split_unambiguous(history["alias_symbol"])
    location = _column(table, "location").astype(str)
    alt_locus = frozenset(table.loc[location.str.contains(ALT_LOCUS, regex=False), "symbol"].str.strip()) & current
    return HgncMaps(
        frozenset(current),
        previous,
        alias,
        ambiguous_previous,
        ambiguous_alias,
        ensembl,
        withdrawn - current,
        alt_locus,
        frozenset(table.loc[_column(table, "locus_group") == "protein-coding gene", "symbol"].str.strip()) & current,
        {i.strip(): s.strip() for i, s in zip(_column(table, "entrez_id"), table["symbol"], strict=True) if i.strip()},
    )
