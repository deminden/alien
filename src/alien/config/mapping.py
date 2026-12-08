"""Configuration of gene mapping and its resources (HGNC, NCBI Gene, Ensembl archive)."""

from __future__ import annotations

import re
from typing import Annotated, Any

from pydantic import Field, field_validator, model_validator

from . import defaults
from .base import Model, NonNegativeInt, PositiveInt, _reject_removed

DEFAULT_NON_GENE_TOKENS: list[str] = []
DEFAULT_MISSING_VALUE_TOKENS: list[str] = defaults.load("missing_value_tokens")
NCBI_GENE_INFO_URL = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz"
NCBI_GENE_HISTORY_URL = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_history.gz"
ENSEMBL_ARCHIVE_ENDPOINT = "https://rest.ensembl.org/archive/id"


class GeneMappingConfig(Model):
    use_hgnc_alias_mapping: bool = True
    """Resolve source symbols through HGNC alias symbols (unambiguous aliases only)."""
    min_alias_length: PositiveInt = 5
    """For sources in `short_alias_source_tags`, alias-only matches (HGNC alias, case-insensitive alias and NCBI
    synonym) need at least this many characters. In text-mined libraries short aliases are mostly abbreviations or
    disease-locus symbols (`HCC` is hepatocellular carcinoma, not HYCC1; `AAA1` is the abdominal aortic aneurysm 1
    locus, not NPSR1-AS1). Measured on DisGeNET: 4-character alias matches were right 4 times in 19, longer ones 7 in
    7 (docs/validation/a4_rescue_precision). Rejected tokens are listed in `unmapped_genes` with reason
    `short_alias_rejected` and the alias match."""
    short_alias_source_tags: list[str] = Field(default=["DISGENET", "JENSEN_DISEASES_TEXTMINING"])
    """Source tags whose alias matches must reach `min_alias_length` (text-mined libraries); `*` applies the rule to
    every source."""
    mitochondrial_legacy_symbols: bool = True
    """Map legacy mitochondrial-genome names (`ND1`, `CYTB`, `ATP6`, `TRNK`, `TRNL1`, ...) to their `MT-` genes
    before alias lookup. `COX1` and `COX2` stay ambiguous (they are also aliases of PTGS1 and PTGS2)."""
    excel_date_symbols: bool = True
    """Repair gene names that spreadsheets turned into dates (`1-Sep` -> SEPTIN1, `6-MAR` -> MARCHF6); `1-Mar` and
    `2-Mar` stay ambiguous (MARCHF1/MTARC1, MARCHF2/MTARC2)."""
    withdrawn_symbol_guard: bool = True
    """Do not map a member through an HGNC alias when its name is the symbol of a withdrawn HGNC entry that was not
    merged into a gene: such names are mostly phenotype or locus symbols (`IBD2`, `COD2`, `PCAP`) that are also
    aliases of unrelated genes. Such members are listed in `ambiguous_gene_mappings` with the stage
    `withdrawn_phenotype_symbol`. Needs the HGNC withdrawn table (downloaded and pinned like the complete set)."""
    prefer_hgnc_over_source_ensembl: bool = True
    """When a member's source Ensembl ID is a target ID but HGNC's official ID for its (exact, current) symbol is a
    different target ID, use HGNC's ID (status `hgnc_ensembl_preferred`). Such pairs are 0.04-0.24% of MSigDB
    memberships; the source ID is mostly a pseudoautosomal Y copy, a readthrough or an unnamed neighbouring gene
    (MSigDB puts CLN3 on ENSG00000261832; docs/validation/a3_source_ensembl). Every pair is listed in
    `metadata/source_ensembl_disagreements.tsv.gz`; `false` keeps the source ID."""
    protein_coding_tiebreak: bool = True
    """When a previous symbol, an alias or a case-insensitive match names several genes of which exactly one is
    protein-coding (a gene and its pseudogene: `C18ORF21` is RMP24 or RMP24P1), map it to that gene with the status
    `hgnc_protein_coding_tiebreak`."""
    prefer_hgnc_ensembl_id: bool = True
    """When the target annotation names a different gene than HGNC's official Ensembl ID for a resolved symbol (the
    symbol moved between genes, or the annotation is older or newer than the HGNC snapshot) and the official ID is a
    target ID, use HGNC's ID (status `hgnc_ensembl_preferred`); `false` keeps the annotation's gene."""
    case_insensitive_symbols: bool = True
    """When no exact current, previous or alias symbol matches, look the symbol up again ignoring letter case
    (`C1ORF112` finds `C1orf112`); such members get the mapping status `hgnc_case_insensitive_symbol`."""
    preserve_unmapped_symbols_in_symbol_gmt: bool = True
    """Keep source symbols that HGNC cannot resolve in `symbols.gmt` (they are always dropped from Ensembl
    namespaces)."""
    non_gene_tokens: list[str] = Field(default=DEFAULT_NON_GENE_TOKENS)
    """Member names that are not genes and are dropped with an audit row (reason `configured_non_gene_token`);
    `extra_non_gene_tokens` appends. Empty by default: the DisGeNET type field these used to catch is read with
    `metadata_fields`."""
    missing_value_tokens: list[str] = Field(default=DEFAULT_MISSING_VALUE_TOKENS)
    """Member names that mean "no value" (matched ignoring case; an empty name always counts). They are dropped with
    the reason `missing_value_token` before symbol lookup, because HGNC history can map them to genes (`NA` is a
    previous symbol of XK); a member that also carries a source Ensembl ID is mapped by that ID alone."""
    non_gene_token_regex: list[str] = Field(default=[])
    """Patterns for non-gene member names; `extra_non_gene_token_regex` appends."""
    manual_symbol_repairs: dict[str, str] = Field(default={})
    """Source symbol -> HGNC symbol corrections; they override previous-symbol and alias matches but never an exact
    current symbol."""

    @model_validator(mode="before")
    @classmethod
    def _removed(cls, data: Any) -> Any:
        if isinstance(data, dict) and data.get("manual_symbol_repairs") is None and "manual_symbol_repairs" in data:
            data = {**data, "manual_symbol_repairs": {}}
        return _reject_removed("gene_mapping", data)

    @field_validator("non_gene_token_regex")
    @classmethod
    def _compiles(cls, value: list[str]) -> list[str]:
        for pattern in value:
            re.compile(pattern)
        return value


class NcbiGeneConfig(Model):
    enabled: bool = True
    """Use NCBI Gene info and history to rescue symbols HGNC cannot resolve."""
    allowed_source_tags: list[str] = Field(default=["CCLE", "NCI60", "DEPMAP"])
    """Source tags whose memberships may use the NCBI rescue (legacy cell-line libraries by default)."""
    gene_info_url: str = NCBI_GENE_INFO_URL
    """NCBI `Homo_sapiens.gene_info.gz` download URL."""
    gene_history_url: str = NCBI_GENE_HISTORY_URL
    """NCBI `gene_history.gz` download URL."""
    use_gene_info_synonyms: bool = True
    """Also match NCBI gene synonyms, not only official and historical symbols."""


class EnsemblArchiveConfig(Model):
    enabled: bool = True
    """Look up retired source Ensembl IDs in the Ensembl archive to find their current replacement."""
    endpoint: str = ENSEMBL_ARCHIVE_ENDPOINT
    """Ensembl REST archive endpoint."""
    batch_size: PositiveInt = 50
    """IDs per archive request."""
    connect_timeout_seconds: PositiveInt = 30
    """Connection timeout per request."""
    timeout_seconds: PositiveInt = 120
    """Read timeout per request."""
    retry_attempts: PositiveInt = 3
    """Attempts per batch before the lookup fails."""
    retry_backoff_seconds: Annotated[float, Field(ge=0.0)] = 5
    """Base delay between retries (grows exponentially)."""
    unresolved_print_limit: NonNegativeInt = 20
    """How many unresolved archive IDs to log as examples."""

    @model_validator(mode="before")
    @classmethod
    def _removed(cls, data: Any) -> Any:
        return _reject_removed("ensembl_archive", data)


class HgncConfig(Model):
    """Where the HGNC complete set comes from. Pin ``archive_date`` (YYYY-MM-DD) for a dated monthly archive."""

    url: str | None = None
    """Override the HGNC complete-set download URL."""
    archive_date: Annotated[str, Field(pattern=r"^[0-9]{4}-[0-9]{2}-[0-9]{2}$")] | None = None
    """Use the dated monthly HGNC archive (YYYY-MM-DD) instead of the current file."""
    withdrawn_url: str | None = None
    """Override the HGNC withdrawn-symbol table URL (used by `gene_mapping.withdrawn_symbol_guard`)."""
