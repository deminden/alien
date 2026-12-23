"""Typed ALIEN configuration. Defaults live here and nowhere else.

Every model forbids unknown keys, so a typo such as ``jacard_cutoff`` fails with the YAML path of the
offending key instead of being silently ignored.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal

from pydantic import Field, field_validator, model_validator

from . import defaults
from .annotation import TermAnnotationConfig
from .base import Model, PositiveInt
from .disgenet import DisgenetRules, DisgenetSource, DisgenetSqliteSource
from .families import _renamed_families, canonical_family
from .filtering import (
    DEFAULT_BROAD_DISEASE_REGEX,
    DEFAULT_EXCLUDE_TERMS,
    ExcludeTermsRule,
    FilteringConfig,
    RedundancyConfig,
)
from .mapping import (
    DEFAULT_MISSING_VALUE_TOKENS,
    DEFAULT_NON_GENE_TOKENS,
    ENSEMBL_ARCHIVE_ENDPOINT,
    NCBI_GENE_HISTORY_URL,
    NCBI_GENE_INFO_URL,
    EnsemblArchiveConfig,
    GeneMappingConfig,
    HgncConfig,
    NcbiGeneConfig,
)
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

DEFAULT_SOURCE_PRIORITY: dict[str, list[str]] = defaults.load("source_priority")


class ProjectConfig(Model):
    name: str = "alien"
    """Project label recorded in provenance."""
    source_dir: Path = Path("data/alien_sources")
    """Cache directory for downloaded and derived resources (relative to the config file)."""
    outdir: Path = Path("results/alien_outputs")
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
    the manifest. Tables with no rows are not written; `MANIFEST.json` lists them under `empty_tables`."""
    split_by: Literal["source_tag"] | None = None
    """`source_tag` also writes one GMT per source, `gmt_by_source/<namespace>/<SOURCE_TAG>.gmt`."""
    slim: Literal["near_copy", "family", "theme"] | None = None
    """Also write `gmt_slim/<namespace>.gmt` with only the representative of each cluster at this level of
    `metadata/term_clusters.tsv.gz`. Off by default; docs/validation/b2_clusters says what each level keeps."""
    copy_resources: bool = False
    """Also write `metadata/gene_symbol_master.tsv.gz`, a copy of the HGNC table used (4 MB). Its URL and sha256
    are always recorded in `metadata/source_provenance.json` and `metadata/alien.lock.json`."""


class TermIdCollisionsConfig(Model):
    action: Literal["rename", "error", "warn", "merge"] = "rename"
    """What to do when one `term_id` carries conflicting source metadata (two source terms whose names sanitize to the
    same ID): `rename` keeps both, the first in sorted identity order keeps the ID and each other one gets a stable
    `__<hash>` suffix; `error` stops; `warn` and `merge` combine the memberships. Every case is written to
    `metadata/term_id_collisions.tsv`. Suffixes depend only on each identity, but the bare ID goes to whichever
    identity sorts first: if a source update adds one that sorts before the current holder, the bare ID changes
    meaning, so compare that table when updating sources."""


# --------------------------------------------------------------------------------------------- sections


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
    term_annotation: TermAnnotationConfig = TermAnnotationConfig()
    """Names, external IDs and relations from ontologies."""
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
        decision = self.filtering.decision_namespace
        if decision is not None and decision not in self.namespaces():
            raise ValueError(f"filtering.decision_namespace {decision!r} is not one of: {', '.join(self.namespaces())}")
        return self

    @model_validator(mode="after")
    def _ncbi_gene_ids(self) -> AlienConfig:
        by_id = [spec.type for spec in self.sources if spec.enabled and isinstance(spec, DisgenetRules)]
        if any(target.type == "ncbi_gene" for target in self.targets) and not self.ncbi_gene.enabled:
            raise ValueError("a target of type ncbi_gene needs ncbi_gene.enabled: true")
        if by_id and not self.ncbi_gene.enabled:
            raise ValueError(f"source type {by_id[0]} lists genes by NCBI Gene ID and needs ncbi_gene.enabled: true")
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
        "term_annotation": TermAnnotationConfig(),
        "runtime": RuntimeConfig(),
    }
    layer: dict[str, Any] = {name: model.model_dump(mode="json") for name, model in sections.items()}
    layer["source_priority"] = {family: list(tags) for family, tags in DEFAULT_SOURCE_PRIORITY.items()}
    layer["sources"] = []
    layer["targets"] = [dict(target) for target in DEFAULT_TARGETS]
    return layer


__all__ = [
    "DEFAULT_BROAD_DISEASE_REGEX",
    "DEFAULT_EXCLUDE_TERMS",
    "DEFAULT_MISSING_VALUE_TOKENS",
    "DEFAULT_NON_GENE_TOKENS",
    "DEFAULT_SOURCE_PRIORITY",
    "DEFAULT_TARGETS",
    "ENSEMBL_ARCHIVE_ENDPOINT",
    "NCBI_GENE_HISTORY_URL",
    "NCBI_GENE_INFO_URL",
    "REMOVED_OPTIONS",
    "SOURCE_TYPES",
    "AlienConfig",
    "AnnotationFile",
    "AnnotationSpec",
    "CanonicalTsvSource",
    "DisgenetRules",
    "DisgenetSource",
    "DisgenetSqliteSource",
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
    "TermAnnotationConfig",
    "TermIdCollisionsConfig",
    "canonical_family",
    "default_layer",
]
