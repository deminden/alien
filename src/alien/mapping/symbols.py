"""Symbol resolution against HGNC, shared by the symbols namespace and every target namespace."""

from __future__ import annotations

import re
import warnings
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, replace
from enum import StrEnum
from typing import Final

from ..config import defaults
from ..config.schema import GeneMappingConfig
from ..errors import ConfigError
from ..resources.hgnc import HgncMaps


class ResolutionStatus(StrEnum):
    """Every outcome of :func:`resolve_symbol`. Each is mapped (:data:`SYMBOL_STATUSES`), ambiguous
    (:data:`AMBIGUOUS_STAGES`) or a failure (:data:`FAILED_STATUSES`); a test checks that the three cover the enum."""

    EXACT_CURRENT = "exact_current_symbol"
    PREVIOUS = "hgnc_previous_symbol"
    ALIAS = "hgnc_alias_symbol"
    MANUAL_REPAIR = "manual_symbol_repair"
    CASE_INSENSITIVE = "hgnc_case_insensitive_symbol"
    MITOCHONDRIAL_LEGACY = "mitochondrial_legacy_symbol"
    EXCEL_DATE = "excel_date_symbol"
    PROTEIN_CODING_TIEBREAK = "hgnc_protein_coding_tiebreak"
    AMBIGUOUS_ALIAS = "ambiguous_alias"
    AMBIGUOUS_PREVIOUS = "ambiguous_previous"
    AMBIGUOUS_CASE_INSENSITIVE = "ambiguous_case_insensitive"
    AMBIGUOUS_EXCEL_DATE = "ambiguous_excel_date"
    AMBIGUOUS_WITHDRAWN = "ambiguous_withdrawn"
    SHORT_ALIAS = "short_alias_rejected"
    UNMAPPED = "unmapped"


R = ResolutionStatus
#: ambiguous resolution status -> mapping_stage written to ambiguous_gene_mappings
AMBIGUOUS_STAGES: Final[dict[ResolutionStatus, str]] = {
    R.AMBIGUOUS_ALIAS: "hgnc_alias_symbol",
    R.AMBIGUOUS_PREVIOUS: "hgnc_previous_symbol",
    R.AMBIGUOUS_CASE_INSENSITIVE: "hgnc_case_insensitive_symbol",
    R.AMBIGUOUS_EXCEL_DATE: "excel_date_symbol",
    R.AMBIGUOUS_WITHDRAWN: "withdrawn_phenotype_symbol",
}
#: resolution status -> MappingStatus value when the symbol maps to a target gene
SYMBOL_STATUSES: Final[dict[ResolutionStatus, str]] = {
    R.EXACT_CURRENT: "hgnc_current_symbol",
    R.PREVIOUS: "hgnc_previous_symbol",
    R.ALIAS: "hgnc_alias_symbol",
    R.MANUAL_REPAIR: "manual_symbol_repair",
    R.CASE_INSENSITIVE: "hgnc_case_insensitive_symbol",
    R.MITOCHONDRIAL_LEGACY: "mitochondrial_legacy_symbol",
    R.EXCEL_DATE: "excel_date_symbol",
    R.PROTEIN_CODING_TIEBREAK: "hgnc_protein_coding_tiebreak",
}
#: Resolution statuses that map nothing and are not ambiguous.
FAILED_STATUSES: Final = frozenset({R.SHORT_ALIAS, R.UNMAPPED})
#: Resolution status for an alias-only match of a withdrawn phenotype or locus symbol (dropped as ambiguous).
WITHDRAWN_ALIAS: Final = R.AMBIGUOUS_WITHDRAWN
#: Resolution status for an alias-only match shorter than ``min_alias_length`` (treated as unmapped).
SHORT_ALIAS: Final = R.SHORT_ALIAS
#: Legacy mitochondrial-genome gene names -> current HGNC symbols (src/alien/config/defaults/mitochondrial_legacy.yml).
MITOCHONDRIAL_LEGACY: Final[dict[str, str]] = defaults.load("mitochondrial_legacy")
_EXCEL_DATE = re.compile(r"^(?:(\d{1,2})-(SEPT?|MAR)|(SEPT?|MAR)-(\d{1,2}))$", re.IGNORECASE)
#: Month -> gene-family prefix; numbers listed in ``_EXCEL_DATE_AMBIGUOUS`` also name another family.
_EXCEL_DATE_PREFIX: Final = {"SEP": ("SEPTIN",), "SEPT": ("SEPTIN",), "MAR": ("MARCHF",)}
_EXCEL_DATE_AMBIGUOUS: Final = {("MAR", 1): "MTARC1", ("MAR", 2): "MTARC2"}


@dataclass(frozen=True, slots=True)
class SymbolOptions:
    """How far symbol resolution may go beyond exact HGNC matches."""

    use_alias: bool = True
    case_insensitive: bool = False
    min_alias_length: int = 1
    mitochondrial_legacy: bool = False
    excel_dates: bool = False
    prefer_hgnc_ensembl: bool = True
    withdrawn_guard: bool = True
    protein_coding_tiebreak: bool = True
    prefer_hgnc_over_source: bool = True

    @classmethod
    def from_config(cls, config: GeneMappingConfig, *, short_alias_guard: bool = True) -> SymbolOptions:
        """Options for one source; ``short_alias_guard`` says whether it is listed in short_alias_source_tags."""
        return cls(
            use_alias=config.use_hgnc_alias_mapping,
            case_insensitive=config.case_insensitive_symbols,
            min_alias_length=config.min_alias_length if short_alias_guard else 1,
            mitochondrial_legacy=config.mitochondrial_legacy_symbols,
            excel_dates=config.excel_date_symbols,
            prefer_hgnc_ensembl=config.prefer_hgnc_ensembl_id,
            withdrawn_guard=config.withdrawn_symbol_guard,
            protein_coding_tiebreak=config.protein_coding_tiebreak,
            prefer_hgnc_over_source=config.prefer_hgnc_over_source_ensembl,
        )


@dataclass(frozen=True, slots=True)
class SymbolResolution:
    """``symbol`` is the current HGNC symbol, or "" when unmapped or ambiguous."""

    symbol: str
    status: ResolutionStatus
    candidates: tuple[str, ...]

    @property
    def is_ambiguous(self) -> bool:
        return self.status in AMBIGUOUS_STAGES


def _history_tables(hgnc: HgncMaps, use_alias: bool) -> list[tuple[ResolutionStatus, Mapping[str, str | list[str]]]]:
    tables: list[tuple[ResolutionStatus, Mapping[str, str | list[str]]]] = [
        (R.PREVIOUS, hgnc.previous),
        (R.AMBIGUOUS_PREVIOUS, hgnc.ambiguous_previous),
    ]
    if use_alias:
        tables += [(R.AMBIGUOUS_ALIAS, hgnc.ambiguous_alias), (R.ALIAS, hgnc.alias)]
    return tables


def _withdrawn(symbol: str, hgnc: HgncMaps, options: SymbolOptions) -> bool:
    """The name is a withdrawn (not merged) HGNC symbol, compared ignoring case, and the guard is on."""
    return options.withdrawn_guard and bool(hgnc.withdrawn) and symbol.upper() in hgnc.withdrawn_upper


def _resolve_folded(symbol: str, hgnc: HgncMaps, options: SymbolOptions) -> SymbolResolution | None:
    """The same order ignoring letter case: current, previous, then alias symbols; several genes are ambiguous."""
    folded = symbol.casefold()
    for kind in ("current", "previous", "alias") if options.use_alias else ("current", "previous"):
        matches = hgnc.folded[kind].get(folded)
        if not matches:
            continue
        if kind == "alias" and _withdrawn(symbol, hgnc, options):
            return SymbolResolution("", WITHDRAWN_ALIAS, matches)
        if len(matches) == 1:
            if kind == "alias" and len(symbol) < options.min_alias_length:
                return SymbolResolution("", SHORT_ALIAS, matches)
            return SymbolResolution(matches[0], R.CASE_INSENSITIVE, matches)
        return SymbolResolution("", R.AMBIGUOUS_CASE_INSENSITIVE, matches)
    return None


def _resolve_excel_date(symbol: str, hgnc: HgncMaps) -> SymbolResolution | None:
    """``1-Sep`` -> SEPTIN1, ``MAR-6`` -> MARCHF6: gene names a spreadsheet converted to dates."""
    match = _EXCEL_DATE.match(symbol)
    if match is None:
        return None
    number_text = match.group(1) or match.group(4)
    month = (match.group(2) or match.group(3)).upper()
    number = int(number_text)
    candidates = [f"{prefix}{number}" for prefix in _EXCEL_DATE_PREFIX[month]]
    other = _EXCEL_DATE_AMBIGUOUS.get((month[:3], number))
    if other:
        candidates.append(other)
    known = tuple(sorted(c for c in candidates if c in hgnc.current))
    if not known:
        return None
    if len(known) > 1:
        return SymbolResolution("", R.AMBIGUOUS_EXCEL_DATE, known)
    return SymbolResolution(known[0], R.EXCEL_DATE, known)


def resolve_symbol(
    raw: str,
    hgnc: HgncMaps,
    repairs: Mapping[str, str] | None = None,
    *,
    options: SymbolOptions | None = None,
    use_alias: bool | None = None,
    case_insensitive: bool | None = None,
) -> SymbolResolution:
    """Exact current symbol, manual repair, mitochondrial legacy name, previous symbol, ambiguous previous,
    ambiguous alias, alias, then (when enabled) a case-insensitive lookup and an Excel-date repair.

    A manual repair outranks every history or alias lookup but never an exact current symbol. With
    ``case_insensitive``, a symbol that none of these match is looked up again ignoring letter case
    (``C1ORF112`` finds ``C1orf112``); an exact match of any kind always wins over a case-insensitive one.
    Alias-only matches shorter than ``min_alias_length`` are rejected (status ``short_alias_rejected``).
    ``use_alias`` and ``case_insensitive`` are deprecated spellings of the same fields of ``options`` (until 0.3).
    """
    if use_alias is not None or case_insensitive is not None:
        warnings.warn(
            "resolve_symbol(use_alias=..., case_insensitive=...) is deprecated; pass options=SymbolOptions(...). "
            "Removed in 0.3.",
            DeprecationWarning,
            stacklevel=2,
        )
        base = options or SymbolOptions()
        options = replace(
            base,
            use_alias=base.use_alias if use_alias is None else use_alias,
            case_insensitive=base.case_insensitive if case_insensitive is None else case_insensitive,
        )
    options = options or SymbolOptions()
    symbol = str(raw).strip()
    if not symbol:
        return SymbolResolution("", R.UNMAPPED, ())
    for rule in SYMBOL_RULES:
        if rule.option and not getattr(options, rule.option):
            continue
        if (resolution := rule.run(symbol, hgnc, repairs, options)) is not None:
            return _protein_coding_tiebreak(resolution, hgnc, options)
    return SymbolResolution("", R.UNMAPPED, ())


def _protein_coding_tiebreak(resolution: SymbolResolution, hgnc: HgncMaps, options: SymbolOptions) -> SymbolResolution:
    """An ambiguous previous, alias or case-insensitive match with exactly one protein-coding candidate maps to it."""
    if not options.protein_coding_tiebreak or resolution.status not in _TIEBREAK_STAGES:
        return resolution
    coding = [c for c in resolution.candidates if c in hgnc.protein_coding]
    if len(coding) != 1:
        return resolution
    return SymbolResolution(coding[0], R.PROTEIN_CODING_TIEBREAK, resolution.candidates)


_TIEBREAK_STAGES: Final = frozenset({R.AMBIGUOUS_PREVIOUS, R.AMBIGUOUS_ALIAS, R.AMBIGUOUS_CASE_INSENSITIVE})


def _resolve_exact(
    symbol: str, hgnc: HgncMaps, repairs: Mapping[str, str] | None, options: SymbolOptions
) -> SymbolResolution | None:
    """Exact current symbol, then a manual repair, then a legacy mitochondrial name."""
    if symbol in hgnc.current:
        return SymbolResolution(symbol, R.EXACT_CURRENT, (symbol,))
    if repairs and symbol in repairs:
        repaired = str(repairs[symbol]).strip()
        known = repaired in hgnc.current
        return SymbolResolution(repaired if known else "", R.MANUAL_REPAIR if known else R.UNMAPPED, (repaired,))
    legacy = MITOCHONDRIAL_LEGACY.get(symbol, "") if options.mitochondrial_legacy else ""
    if legacy in hgnc.current:
        return SymbolResolution(legacy, R.MITOCHONDRIAL_LEGACY, (legacy,))
    return None


def _resolve_history(symbol: str, hgnc: HgncMaps, options: SymbolOptions) -> SymbolResolution | None:
    """Previous, ambiguous previous, ambiguous alias, then alias symbols (short aliases rejected)."""
    for status, table in _history_tables(hgnc, options.use_alias):
        if symbol not in table:
            continue
        match = table[symbol]
        if status in (R.AMBIGUOUS_ALIAS, R.ALIAS) and _withdrawn(symbol, hgnc, options):
            return SymbolResolution("", WITHDRAWN_ALIAS, tuple(match) if isinstance(match, list) else (match,))
        if isinstance(match, list):
            return SymbolResolution("", status, tuple(match))
        if status == R.ALIAS and len(symbol) < options.min_alias_length:
            return SymbolResolution("", SHORT_ALIAS, (match,))
        return SymbolResolution(match, status, (match,))
    return None


def resolve_repairs(repairs: Mapping[str, str], hgnc: HgncMaps) -> dict[str, str]:
    """Manual repairs with each target resolved to a current HGNC symbol (current, previous or unambiguous alias).

    A target that HGNC renamed keeps working (``ST2: IL1RL1`` follows the rename to IL33R); one that resolves to
    nothing or to several genes is a configuration error, raised before any token is mapped.
    """
    resolved: dict[str, str] = {}
    problems: list[str] = []
    for source, target in sorted(repairs.items()):
        resolution = resolve_symbol(str(target), hgnc, options=SymbolOptions(use_alias=True))
        if resolution.symbol:
            resolved[source] = resolution.symbol
            continue
        detail = f"matches {', '.join(resolution.candidates)}" if resolution.candidates else "is not an HGNC symbol"
        problems.append(f"{source}: {target} {detail}")
    if problems:
        raise ConfigError(
            "gene_mapping.manual_symbol_repairs targets must resolve to one current HGNC symbol: " + "; ".join(problems)
        )
    return resolved


def short_alias_guarded(config: GeneMappingConfig, source_tags: Sequence[str]) -> list[bool]:
    """Per source tag: whether the short-alias rule applies to it."""
    listed = set(config.short_alias_source_tags)
    return ["*" in listed or tag in listed for tag in source_tags]


#: Audit reasons for members that are not genes.
CONFIGURED_NON_GENE: Final = "configured_non_gene_token"
MISSING_VALUE: Final = "missing_value_token"


def non_gene_matcher(config: GeneMappingConfig) -> Callable[[object], str]:
    """The reason a member name is not a gene ("" when it may be one): a missing value (``NA``, ``-``, empty) or a
    configured non-gene token or prefix (``disease``), both case-insensitive."""
    missing = {token.casefold() for token in config.missing_value_tokens}
    exact = {token.casefold() for token in config.non_gene_tokens}
    patterns = [re.compile(pattern, re.IGNORECASE) for pattern in config.non_gene_token_regex]

    def reason(value: object) -> str:
        text = str(value).strip()
        if not text or text.casefold() in missing:
            return MISSING_VALUE
        if text.casefold() in exact or any(pattern.match(text) for pattern in patterns):
            return CONFIGURED_NON_GENE
        return ""

    return reason


@dataclass(frozen=True)
class SymbolRule:
    """One step of :func:`resolve_symbol`: tried in order, skipped unless ``option`` (a SymbolOptions field) is on."""

    name: str
    statuses: tuple[ResolutionStatus, ...]
    option: str | None
    description: str
    run: Callable[[str, HgncMaps, Mapping[str, str] | None, SymbolOptions], SymbolResolution | None]


#: The resolution chain, in order. Every status a rule can return is declared, so the audit vocabulary and the
#: method note (``python scripts/generate_rules_doc.py``) follow from this table.
SYMBOL_RULES: Final = (
    SymbolRule(
        "exact",
        (R.EXACT_CURRENT, R.MANUAL_REPAIR, R.MITOCHONDRIAL_LEGACY, R.UNMAPPED),
        None,
        "Exact current HGNC symbol; then a manual repair (its target resolved when the config is loaded); then a "
        "legacy mitochondrial name when `mitochondrial_legacy_symbols` is on.",
        _resolve_exact,
    ),
    SymbolRule(
        "history",
        (R.PREVIOUS, R.AMBIGUOUS_PREVIOUS, R.AMBIGUOUS_ALIAS, R.ALIAS, R.AMBIGUOUS_WITHDRAWN, R.SHORT_ALIAS),
        None,
        "Previous symbol, ambiguous previous, ambiguous alias, then alias (aliases only with "
        "`use_hgnc_alias_mapping`). An alias-only match of a withdrawn symbol is ambiguous; one shorter than "
        "`min_alias_length` is rejected.",
        lambda symbol, hgnc, _repairs, options: _resolve_history(symbol, hgnc, options),
    ),
    SymbolRule(
        "case_insensitive",
        (R.CASE_INSENSITIVE, R.AMBIGUOUS_CASE_INSENSITIVE, R.AMBIGUOUS_WITHDRAWN, R.SHORT_ALIAS),
        "case_insensitive",
        "The same order ignoring letter case: current, previous, then alias symbols.",
        lambda symbol, hgnc, _repairs, options: _resolve_folded(symbol, hgnc, options),
    ),
    SymbolRule(
        "excel_date",
        (R.EXCEL_DATE, R.AMBIGUOUS_EXCEL_DATE),
        "excel_dates",
        "Gene names a spreadsheet turned into dates (`1-Sep` to SEPTIN1, `MAR-6` to MARCHF6).",
        lambda symbol, hgnc, _repairs, _options: _resolve_excel_date(symbol, hgnc),
    ),
)
#: Applied to the result of any rule: an ambiguous previous, alias or case-insensitive match with exactly one
#: protein-coding candidate maps to it (option ``protein_coding_tiebreak``).
TIEBREAK_STATUSES: Final = (R.PROTEIN_CODING_TIEBREAK,)
