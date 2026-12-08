"""Typed ALIEN configuration. Defaults live here and nowhere else.

Every model forbids unknown keys, so a typo such as ``jacard_cutoff`` fails with the YAML path of the
offending key instead of being silently ignored.
"""

from __future__ import annotations

import re
import warnings
from pathlib import Path
from typing import Annotated, Any, Literal

from pydantic import Field, field_validator, model_validator

from ..model import FAMILY_RENAMES
from .base import Model, NonNegativeInt, PositiveInt, _reject_removed
from .removed import REMOVED_OPTIONS
from .sources import (
    SOURCE_TYPES,
    CanonicalTsvSource,
    EnrichrLibrary,
    EnrichrRemoteSource,
    LocalSourceBase,
    MsigdbCacheSource,
    MsigdbRelease,
    MsigdbRemoteSource,
    MsigdbTsvSource,
    PluginSource,
    SourceBase,
    SourceSpec,
    SymbolGmtSource,
)
from .targets import (
    DEFAULT_TARGETS,
    AnnotationFile,
    AnnotationSpec,
    GeneIdSpec,
    GtfAttributes,
    MetadataFallbackSpec,
    TargetSpec,
)

DEFAULT_BROAD_DISEASE_REGEX = [
    "^disease$",
    "^diseases$",
    "^cancer$",
    "^neoplasm$",
    "^neoplasms$",
    "^malignant neoplasm$",
    "^malignant neoplasms$",
    "^carcinoma$",
    "^tumor$",
    "^tumour$",
    "^genetic disease$",
    "^genetic disorder$",
    # Top-level Disease Ontology classes (Jensen DISEASES) and their DisGeNET/MeSH counterparts.
    "^(.+ )?system diseases?$",
    "^disease of (anatomical entity|cellular proliferation|metabolism|mental health)$",
    "^disease by infectious agent$",
    "^physical disorder$",
    "^syndromes?$",
    # Generic processes rather than diseases.
    "^(inflammation|hyperplasia|fibrosis|necrosis|pathologic processes|disease progression|carcinogenesis)$",
    "^(neoplasm metastasis|neoplasm invasiveness|tumor progression|cell transformation, neoplastic)$",
    "^(chronic disease|acute disease|disease susceptibility|genetic predisposition to disease)$",
    "^(congenital abnormality|congenital abnormalities)$",
    # Top-level HPO organ-system categories, as used by HPO itself and by ClinVar submissions.
    "^(hp )?(phenotypic abnormality|abnormality of (the )?(nervous system|cardiovascular system|musculoskeletal system"
    "|musculature|skeletal system|eye|ear|head or neck|integument|skin|genitourinary system|endocrine system"
    "|immune system|blood and blood forming tissues|metabolism/homeostasis|metabolism homeostasis|respiratory system"
    "|digestive system|prenatal development or birth|connective tissue|breast|voice|thoracic cavity|limbs"
    "|cellular phenotype))$",
]
#: Curated term exclusions: names that describe something other than a gene programme. Matched case-insensitively
#: with ``re.search`` against the term name with underscores read as spaces (``HP_ADULT_ONSET`` -> ``HP ADULT ONSET``).
DEFAULT_EXCLUDE_TERMS: dict[str, dict[str, Any]] = {
    "kegg_medicus_variant_and_pathogen": {
        "description": "KEGG MEDICUS mutant-variant and pathogen versions of reference pathways (host genes only, "
        "near-copies of the REFERENCE pathway).",
        "source_tags": ["KEGG_MEDICUS"],
        "patterns": ["^KEGG MEDICUS (VARIANT|PATHOGEN) "],
    },
    "pathogen_specific_pathways": {
        "description": "Pathways named after one pathogen; they list host machinery (ribosome, interferon, actin) "
        "that other terms already cover.",
        "source_tags": ["REACTOME", "WIKIPATHWAYS", "KEGG_MEDICUS", "KEGG_LEGACY", "BIOCARTA", "PID"],
        "patterns": [
            r"\b(SARS[ -]?COV[ -]?[12]?|SARSCOV2?|COVID[ -]?19|CORONAVIRUS|HIV[ -]?1?|INFLUENZA|HCMV|CYTOMEGALOVIRUS"
            r"|EPSTEIN[ -]?BARR"
            r"|EBV|KSHV|HERPES|HEPATITIS [BC]|HBV|HCV|HPV|PAPILLOMAVIRUS|EBOLA|ZIKA|DENGUE|MEASLES|LEISHMANIA"
            r"|TOXOPLASM\w*|PLASMODIUM|MALARIA|TUBERCULOSIS|MYCOBACTERI\w*|SALMONELLA|LISTERIA|LEGIONELLA|CHLAMYDIA"
            r"|HELICOBACTER|ESCHERICHIA|E COLI|SHIGELLA|YERSINIA|STAPHYLOCOCC\w*|STREPTOCOCC\w*|ANTHRAX|CLOSTRIDI\w*"
            r"|BOTULINUM|PERTUSSIS|VIBRIO|CHOLERA|PATHOGENIC|TRYPANOSOM\w*|AMOEBIASIS|SHIGELLOSIS|PROTOZOA\w*)\b",
        ],
    },
    "hpo_modifiers": {
        "description": "HPO modifier and inheritance terms (onset, course, mode of inheritance, age of death): they "
        "describe how a phenotype presents, not a phenotype.",
        "source_tags": ["HPO"],
        "patterns": [
            "^HP .*INHERITANCE( QUALIFIER)?$",
            "^HP (?!.* WITH ).*ONSET$",
            "^HP (DEATH IN [A-Z ]+|AGE OF DEATH|NEONATAL DEATH|PRENATAL DEATH|STILLBIRTH)$",
            "^HP (NONPROGRESSIVE|RAPIDLY PROGRESSIVE|SLOWLY PROGRESSIVE|PROGRESSIVE|SPORADIC|VARIABLE EXPRESSIVITY"
            "|GENETIC ANTICIPATION|EPISODIC|RECURRENT|CHRONIC|ACUTE|TRANSIENT|INCOMPLETE PENETRANCE"
            "|SOMATIC MOSAICISM|SEXUAL DIMORPHISM|CONTIGUOUS GENE SYNDROME|CLINICAL MODIFIER|CLINICAL COURSE"
            "|MORTALITY AGING|MODE OF INHERITANCE|FREQUENCY|PAST MEDICAL HISTORY)$",
            "^HP TYPIFIED BY ",
        ],
    },
    "disgenet_group_terms": {
        "enabled": False,
        "description": "DisGeNET grouping terms (the library's type field is `group`): broad MeSH classes such as "
        "Bone Diseases or Bacterial Infections that pool the genes of many diseases. Off by default.",
        "source_tags": ["DISGENET"],
        "aspects": ["group"],
    },
    "experimental_disease_models": {
        "description": "Animal-model and transplantable tumour-line terms in text-mined disease libraries.",
        "source_tags": ["DISGENET"],
        "patterns": [
            r"\bexperimental\b",
            r"^experimental organism ",
            r"^carcinoma, (ehrlich tumor|lewis lung|walker 256|krebs 2|brown-pearce)$",
            r"^(melanoma, (b16|cloudman s91|harding-passey)|hepatoma, (morris|novikoff)|leukemia (l1210|p388)"
            r"|sarcoma (180|37|yoshida)|rous sarcoma|avian [a-z ]+|erythroleukemia, friend"
            r"|mammary tumor virus, mouse)$",
            r"^(rat|mouse|murine|canine|feline|bovine|porcine|simian|equine) ",
        ],
    },
}
DEFAULT_SOURCE_PRIORITY = {
    "biology_process_pathway": ["H", "REACTOME", "WIKIPATHWAYS", "KEGG_MEDICUS", "GOBP"],
    "biology_function_location": ["GOMF", "GOCC"],
    "disease_phenotype": [
        "HPO",
        "DISGENET",
        "CLINVAR",
        "GWAS_CATALOG",
        "JENSEN_DISEASES_CURATED",
        "JENSEN_DISEASES_EXPERIMENTAL",
        "JENSEN_DISEASES_TEXTMINING",
    ],
    "cancer_program": ["3CA", "C4_3CA", "C6", "C9", "CGN", "C4_CGN", "CM", "C4_CM", "DEPMAP", "CCLE", "NCI60"],
    "cell_line_signature": ["DEPMAP", "CCLE", "NCI60"],
}
DEFAULT_NON_GENE_TOKENS: list[str] = []
DEFAULT_MISSING_VALUE_TOKENS = ["NA", "N/A", "#N/A", "NaN", "NULL", "None", "nil", "-", "--", "---", ".", "?"]
NCBI_GENE_INFO_URL = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz"
NCBI_GENE_HISTORY_URL = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_history.gz"
ENSEMBL_ARCHIVE_ENDPOINT = "https://rest.ensembl.org/archive/id"


def canonical_family(name: Any) -> Any:
    """The current name of a family, warning when a deprecated one is used."""
    if isinstance(name, str) and name in FAMILY_RENAMES:
        warnings.warn(
            f"family {name!r} is renamed {FAMILY_RENAMES[name]!r}; the old name is accepted until 0.4.",
            DeprecationWarning,
            stacklevel=3,
        )
        return FAMILY_RENAMES[name]
    return name


def _source_families(source: Any) -> Any:
    """A source entry with deprecated family names (its own and its Enrichr libraries') replaced."""
    if not isinstance(source, dict):
        return source
    renamed = {**source, "family": canonical_family(source["family"])} if "family" in source else dict(source)
    if isinstance(renamed.get("libraries"), list):
        renamed["libraries"] = [_source_families(library) for library in renamed["libraries"]]
    return renamed


def _renamed_families(data: Any) -> Any:
    """Deprecated family names in sources, Enrichr libraries and source_priority, replaced by current ones."""
    if not isinstance(data, dict):
        return data
    data = dict(data)
    if "sources" in data:
        data["sources"] = [_source_families(source) for source in data["sources"] or []]
    if isinstance(data.get("source_priority"), dict):
        data["source_priority"] = {canonical_family(k): v for k, v in data["source_priority"].items()}
    return data


class ProjectConfig(Model):
    name: str = "alien"
    """Project label recorded in provenance."""
    source_dir: Path = Path("data/alien_sources")
    """Cache directory for downloaded and derived resources (relative to the config file)."""
    outdir: Path = Path("data/alien_gmt")
    """Output directory; a build is staged beside it and swapped in atomically."""


class OutputsConfig(Model):
    include_symbols: bool = True
    """Also write `gmt/symbols.gmt` with HGNC-resolved symbols."""
    gmt_description: Literal["key_value", "name", "external_id", "url"] = "key_value"
    """What the GMT description column holds: `key_value` (source, collection, aspect, original name and version),
    `name` (the term name as written upstream), `external_id` (GO, Reactome, WikiPathways, HPO or MSigDB ID; the
    name when there is none) or `url` (the upstream page). `metadata/term_labels.tsv` has all of them."""
    mode: Literal["full", "minimal", "gmt"] = "full"
    """`full` writes every audit table, `minimal` GMTs plus reproducibility metadata, `gmt` only GMTs and
    the manifest."""


class TermIdCollisionsConfig(Model):
    action: Literal["rename", "error", "warn", "merge"] = "rename"
    """What to do when one `term_id` carries conflicting source metadata (two source terms whose names sanitize to the
    same ID): `rename` keeps both, the first in sorted identity order keeps the ID and each other one gets a stable
    `__<hash>` suffix; `error` stops; `warn` and `merge` combine the memberships. Every case is written to
    `metadata/term_id_collisions.tsv`."""


# --------------------------------------------------------------------------------------------- sections


class ExcludeTermsRule(Model):
    enabled: bool = True
    """Apply this rule; set `false` to keep the terms it would remove."""
    description: str = ""
    """Why these terms are excluded (recorded in the effective config)."""
    source_tags: list[str] = Field(default=[])
    """Source tags the rule applies to; empty applies it to every source."""
    patterns: list[str] = Field(default=[])
    """Case-insensitive regexes searched in the term name, with underscores read as spaces."""
    aspects: list[str] = Field(default=[])
    """Term aspects the rule applies to (such as DisGeNET's `group`); with no patterns the rule removes every term of
    these aspects."""

    @field_validator("patterns")
    @classmethod
    def _compiles(cls, value: list[str]) -> list[str]:
        for pattern in value:
            re.compile(pattern)
        return value


class FilteringConfig(Model):
    min_size_default: NonNegativeInt = 10
    """Remove terms with fewer mapped genes than this, per namespace."""
    max_size_default: PositiveInt = 500
    """Remove terms with more mapped genes than this (families without a limit in `max_size_by_family`). In the
    bundled presets 95% of terms have at most about 400 genes before mapping; the limit removes the broad GO, HPO and
    Reactome terms and the large text-mined disease sets (docs/validation/b5_size_limits)."""
    max_size_by_family: dict[str, PositiveInt] = Field(default={})
    """Upper size limit per family, such as `{disease_phenotype: 1000}`; families not listed use `max_size_default`.
    Replaces `max_size_disease` and `max_size_cancer`, which are still read (with a deprecation warning) until 0.4."""
    isolate_common_genes: dict[str, Annotated[float, Field(gt=0.0, le=1.0)]] = Field(default={})
    """Per source tag, a share: genes found in at least that share of the source's terms are moved out of them into one
    extra term `<SOURCE>__COMMON_GENES` (applied before the size filters, target namespaces only; the extra term is
    exempt from the upper size limit). Meant for per-cell-line dependency sets, where common essentials dominate
    (`{DEPMAP: 0.25}`)."""
    gene_biotypes: list[str] | None = None
    """Keep only genes of these annotation biotypes in target namespaces (such as `[protein_coding]` for a
    protein-coding expression matrix), before the size filters. Off by default; `term_manifest` reports each term's
    `protein_coding_fraction` either way."""
    min_mapped_fraction: Annotated[float, Field(gt=0.0, le=1.0)] | None = None
    """Remove terms that kept less than this fraction of their source members after mapping (reason
    `low_mapped_fraction`): a set that lost half its genes is a different set. Off by default; see
    `mapped_fraction` in `term_manifest` and docs/validation/a6_mapped_fraction."""
    drop_broad_disease_terms: bool = True
    """Remove disease terms whose name matches `broad_disease_regex` (such as \"cancer\" or \"disease\")."""
    broad_disease_regex: list[str] = Field(default=DEFAULT_BROAD_DISEASE_REGEX)
    """Case-insensitive patterns for broad disease term names; `extra_broad_disease_regex` appends to the defaults.
    Names are also tried with underscores read as spaces, so `^abnormality of the eye$` matches
    `HP_ABNORMALITY_OF_THE_EYE`."""
    exclude_terms: dict[str, ExcludeTermsRule] = Field(
        default_factory=lambda: {
            name: ExcludeTermsRule.model_validate(rule) for name, rule in DEFAULT_EXCLUDE_TERMS.items()
        }
    )
    """Named rules that remove terms by name before size filtering (reason `excluded_term`, rule name recorded in
    `removed_terms_size_filter`). Rules merge by name: `{rule: {enabled: false}}` turns one off, a new name adds
    one."""

    @model_validator(mode="before")
    @classmethod
    def _removed(cls, data: Any) -> Any:
        data = _reject_removed("filtering", data)
        if not isinstance(data, dict):
            return data
        data = dict(data)
        by_family = {canonical_family(k): v for k, v in dict(data.get("max_size_by_family") or {}).items()}
        for key, family in (("max_size_disease", "disease_phenotype"), ("max_size_cancer", "cancer_program")):
            if key in data:
                value = data.pop(key)
                warnings.warn(
                    f"filtering.{key} is deprecated; use filtering.max_size_by_family.{family} (removed in 0.4).",
                    DeprecationWarning,
                    stacklevel=2,
                )
                if value is not None and value != data.get("max_size_default", 500):
                    by_family.setdefault(family, value)
        if by_family or "max_size_by_family" in data:
            data["max_size_by_family"] = by_family
        return data

    @field_validator("broad_disease_regex")
    @classmethod
    def _compiles(cls, value: list[str]) -> list[str]:
        for pattern in value:
            re.compile(pattern)
        return value


class RedundancyConfig(Model):
    exact_duplicate_removal: bool = True
    """Collapse terms with identical mapped gene sets before the Jaccard pass."""
    jaccard_cutoff: Annotated[float, Field(ge=0.0, le=1.0)] = 0.85
    """Terms with Jaccard similarity strictly above this are redundant."""
    apply_per_family: bool = True
    """Compare terms only within the same family; `false` compares across all families in a namespace."""
    linkage: Literal["single", "representative"] = "single"
    """`single` clusters similar terms transitively; `representative` removes a term only when it is similar to a kept,
    better-ranked term."""
    overlap_cutoff: Annotated[float, Field(gt=0.0, le=1.0)] | None = None
    """Also treat two terms as redundant when their overlap coefficient |A∩B|/min(|A|,|B|) is at least this and their
    size ratio is at least `min_size_ratio`: Jaccard cannot see a set nested in a similar-sized one. Off by default;
    see docs/validation/b1_redundancy for what 0.9 does to each preset."""
    min_size_ratio: Annotated[float, Field(gt=0.0, le=1.0)] = 0.5
    """Smallest size ratio (smaller / larger) for the `overlap_cutoff` rule, so a small term is not removed for lying
    inside a much larger one."""
    scope: Literal["all", "across_sources"] = "all"
    """`across_sources` compares only terms from different source tags (keeps parent and child terms of one
    ontology); `all` compares every pair within the group."""

    @model_validator(mode="before")
    @classmethod
    def _removed(cls, data: Any) -> Any:
        return _reject_removed("redundancy", data)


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


class RuntimeConfig(Model):
    workers: PositiveInt = 1
    """Worker processes for redundancy filtering; `--workers` overrides."""


class AlienConfig(Model):
    """The complete, validated configuration for one build."""

    project: ProjectConfig = ProjectConfig()
    """Names and locations."""
    outputs: OutputsConfig = OutputsConfig()
    """What the build writes."""
    term_id_collisions: TermIdCollisionsConfig = TermIdCollisionsConfig()
    """Handling of conflicting term IDs."""
    sources: list[SourceSpec]
    """Gene-set sources; at least one is required. Each entry is selected by its `type`."""
    targets: list[TargetSpec] = Field(default_factory=lambda: [TargetSpec.model_validate(t) for t in DEFAULT_TARGETS])
    """Output namespaces (one GMT each)."""
    filtering: FilteringConfig = FilteringConfig()
    """Size and broad-term filters."""
    redundancy: RedundancyConfig = RedundancyConfig()
    """Duplicate and overlap removal."""
    source_priority: dict[str, list[str]] = Field(default=DEFAULT_SOURCE_PRIORITY)
    """Per family, the order in which source tags win when terms are redundant; `extra.<family>` appends."""
    gene_mapping: GeneMappingConfig = GeneMappingConfig()
    """Symbol resolution options."""
    hgnc: HgncConfig = HgncConfig()
    """HGNC resource location."""
    ncbi_gene: NcbiGeneConfig = NcbiGeneConfig()
    """NCBI Gene rescue."""
    ensembl_archive: EnsemblArchiveConfig = EnsemblArchiveConfig()
    """Ensembl archive lookups for retired IDs."""
    runtime: RuntimeConfig = RuntimeConfig()
    """Parallelism."""

    @model_validator(mode="before")
    @classmethod
    def _shorthands(cls, data: Any) -> Any:
        if isinstance(data, dict) and isinstance(data.get("term_id_collisions"), str):
            data = {**data, "term_id_collisions": {"action": data["term_id_collisions"]}}
        return _renamed_families(data)

    @field_validator("sources")
    @classmethod
    def _has_sources(cls, value: list[Any]) -> list[Any]:
        if not value:
            raise ValueError("a config must define at least one source")
        return value

    @model_validator(mode="after")
    def _namespaces(self) -> AlienConfig:
        if not self.outputs.include_symbols and not self.targets:
            raise ValueError("enable outputs.include_symbols or define at least one target namespace")
        names = [target.name for target in self.targets]
        duplicates = sorted({name for name in names if names.count(name) > 1})
        if duplicates:
            raise ValueError(f"target names must be unique; repeated: {', '.join(duplicates)}")
        if "symbols" in names and self.outputs.include_symbols:
            raise ValueError("target name 'symbols' is reserved for the symbols namespace")
        return self

    def namespaces(self) -> list[str]:
        return (["symbols"] if self.outputs.include_symbols else []) + [target.name for target in self.targets]


def default_layer() -> dict[str, Any]:
    """Defaults as a plain mapping, the bottom layer that presets, files and overrides merge onto."""
    sections = {
        "project": ProjectConfig(),
        "outputs": OutputsConfig(),
        "term_id_collisions": TermIdCollisionsConfig(),
        "filtering": FilteringConfig(),
        "redundancy": RedundancyConfig(),
        "gene_mapping": GeneMappingConfig(),
        "hgnc": HgncConfig(),
        "ncbi_gene": NcbiGeneConfig(),
        "ensembl_archive": EnsemblArchiveConfig(),
        "runtime": RuntimeConfig(),
    }
    layer: dict[str, Any] = {name: model.model_dump(mode="json") for name, model in sections.items()}
    layer["source_priority"] = {family: list(tags) for family, tags in DEFAULT_SOURCE_PRIORITY.items()}
    layer["sources"] = []
    layer["targets"] = [dict(target) for target in DEFAULT_TARGETS]
    return layer


__all__ = [
    "DEFAULT_TARGETS",
    "REMOVED_OPTIONS",
    "SOURCE_TYPES",
    "AlienConfig",
    "AnnotationFile",
    "AnnotationSpec",
    "CanonicalTsvSource",
    "EnrichrLibrary",
    "EnrichrRemoteSource",
    "EnsemblArchiveConfig",
    "ExcludeTermsRule",
    "FilteringConfig",
    "GeneIdSpec",
    "GeneMappingConfig",
    "GtfAttributes",
    "HgncConfig",
    "LocalSourceBase",
    "MetadataFallbackSpec",
    "Model",
    "MsigdbCacheSource",
    "MsigdbRelease",
    "MsigdbRemoteSource",
    "MsigdbTsvSource",
    "NcbiGeneConfig",
    "OutputsConfig",
    "PluginSource",
    "ProjectConfig",
    "RedundancyConfig",
    "RuntimeConfig",
    "SourceBase",
    "SourceSpec",
    "SymbolGmtSource",
    "TargetSpec",
    "TermIdCollisionsConfig",
    "default_layer",
]
