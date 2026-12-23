"""Configuration of the size, exclusion and redundancy filters."""

from __future__ import annotations

import re
import warnings
from pathlib import Path
from typing import Annotated, Any, Literal

from pydantic import Field, field_validator, model_validator

from . import defaults
from .base import Model, NonNegativeInt, PositiveInt, _reject_removed
from .families import canonical_family

#: Curated defaults, kept with their reasons in src/alien/config/defaults/*.yml.
DEFAULT_BROAD_DISEASE_REGEX: list[str] = defaults.load("broad_disease_regex")
#: Term exclusions matched case-insensitively with ``re.search`` against the term name with underscores read as spaces.
DEFAULT_EXCLUDE_TERMS: dict[str, dict[str, Any]] = defaults.load("exclude_terms")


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

    trait_categories: list[str] = Field(default=[])
    """GWAS Catalog trait categories the rule applies to (`disease`, `measurement`, `biological_process`, `other`). A
    term is matched when all of its categories are listed; needs `term_annotation`."""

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

    decision_namespace: str | None = None
    """Decide size limits, exclusions and redundancy in this namespace only, and keep the same terms in every other
    one, so all namespaces of the build share one term list. Terms that another namespace's own limits would have
    removed are listed in `qc/term_set_exceptions.tsv`."""
    term_set: Path | None = None
    """Keep exactly the terms of an earlier build (its output directory, a GMT, or a table with term IDs in the first
    column) instead of filtering: `alien build --terms-from`. Fixes the term list across cohorts built separately. A
    listed term that has no genes in a namespace is an error."""

    @model_validator(mode="after")
    def _one_decision(self) -> FilteringConfig:
        if self.decision_namespace is not None and self.term_set is not None:
            raise ValueError("define only one of decision_namespace and term_set")
        return self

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
