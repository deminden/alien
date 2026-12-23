"""Target namespace specifications: annotation files and output-gene lists."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal

from pydantic import Field, field_validator, model_validator

from .base import Model, _blank_to_none, _deprecated, _rename


class GtfAttributes(Model):
    gene_id: list[str] = Field(default=["gene_id"])
    """GTF attribute(s) holding the gene ID, tried in order."""
    gene_name: list[str] = Field(default=["gene_name"])
    """GTF attribute(s) holding the gene symbol."""
    gene_biotype: list[str] = Field(default=["gene_type", "gene_biotype"])
    """GTF attribute(s) holding the biotype."""

    @field_validator("gene_id", "gene_name", "gene_biotype", mode="before")
    @classmethod
    def _listify(cls, value: Any) -> Any:
        return [value] if isinstance(value, str) else value


class AnnotationFile(Model):
    source: str | None = None
    """Annotation origin; `GENCODE` can be downloaded from `version` alone."""
    version: str | None = None
    """Annotation release, such as `47`."""
    path: Path | None = None
    """Local GTF file."""
    url: str | None = None
    """GTF download URL."""
    file_name: str | None = None
    """Local name for a downloaded `url`."""
    attributes: GtfAttributes = GtfAttributes()
    """Attribute names when the GTF does not use GENCODE's."""

    @field_validator("version", mode="before")
    @classmethod
    def _version_text(cls, value: Any) -> Any:
        return str(value) if isinstance(value, int | float) else value

    @field_validator("path", mode="before")
    @classmethod
    def _blank_path(cls, value: Any) -> Any:
        return _blank_to_none(value)


class MetadataFallbackSpec(AnnotationFile):
    mode: Literal["fill_missing_output_metadata"] = "fill_missing_output_metadata"
    """Only `fill_missing_output_metadata`: fill metadata for output genes missing from the primary annotation."""


class AnnotationSpec(AnnotationFile):
    metadata_fallbacks: list[MetadataFallbackSpec] = Field(default=[])
    """Secondary annotations, used in order, only for output genes the primary annotation lacks."""

    @model_validator(mode="before")
    @classmethod
    def _checks(cls, data: Any) -> Any:
        if isinstance(data, dict):
            if "supplements" in data:
                raise ValueError("annotation.supplements is not supported; use annotation.metadata_fallbacks")
            fallbacks = data.get("metadata_fallbacks")
            if isinstance(fallbacks, dict):
                data = {**data, "metadata_fallbacks": [fallbacks]}
            elif fallbacks is None and "metadata_fallbacks" in data:
                data = {**data, "metadata_fallbacks": []}
        return data

    @model_validator(mode="after")
    def _has_origin(self) -> AnnotationSpec:
        if not (self.path or self.url or self.version):
            raise ValueError("annotation must define path, url, or version")
        if not (self.path or self.url) and (self.source or "").upper() != "GENCODE":
            raise ValueError(
                f"annotation source {self.source!r} needs annotation.path or annotation.url; "
                "only GENCODE annotations can be downloaded from a version alone"
            )
        return self


class GeneIdSpec(Model):
    """A list of Ensembl gene IDs, inline (ids) or read from a file column (path + id_column)."""

    path: Path | None = None
    """Table or list file with gene IDs."""
    id_column: str | None = None
    """Column with Ensembl IDs (`index` for a Parquet row index; default: guessed)."""
    symbol_column: str | None = None
    """Optional column with gene symbols, used as an extra mapping helper."""
    ids: list[str] | None = None
    """Inline Ensembl IDs instead of a file."""

    @model_validator(mode="before")
    @classmethod
    def _coerce(cls, data: Any) -> Any:
        if isinstance(data, str | Path):
            return {"path": data}
        if isinstance(data, list | tuple | set):
            return {"ids": [str(item) for item in data]}
        data = _rename(
            data,
            {
                "file": "path",
                "column": "id_column",
                "gene_column": "id_column",
                "field": "id_column",
                "gene_symbol_column": "symbol_column",
                "genes": "ids",
            },
            "output_genes/gene_filter",
        )
        if isinstance(data, dict) and isinstance(data.get("ids"), str):
            data["ids"] = [data["ids"]]
        return data

    @model_validator(mode="after")
    def _path_or_ids(self) -> GeneIdSpec:
        if self.path is None and self.ids is None:
            raise ValueError("define either path or ids")
        return self


class TargetSpec(Model):
    name: str = Field(min_length=1)
    """Namespace name; the GMT is written to `gmt/<name>.gmt`."""
    type: Literal["ensembl_gtf", "hgnc_symbol", "ncbi_gene"] = "ensembl_gtf"
    """Gene IDs of the namespace: Ensembl IDs of an annotation (`ensembl_gtf`), current HGNC symbols (`hgnc_symbol`) or
    NCBI Gene (Entrez) IDs (`ncbi_gene`, needs `ncbi_gene.enabled`). The last two take only a `name`; restrict their
    GMTs to measured genes with `alien subset`."""
    annotation: AnnotationSpec | None = None
    """Primary annotation that maps symbols to Ensembl IDs; required for `ensembl_gtf`."""
    output_genes: GeneIdSpec | None = None
    """The final ID set: only these IDs are written, and IDs absent from the annotation can still be mapped through
    `symbol_column`."""
    gene_filter: GeneIdSpec | None = None
    """Restrict annotation IDs to this list. Like `output_genes`, a file path or a list of IDs is shorthand."""
    reference_universes: dict[str, GeneIdSpec] = Field(default={})
    """Named gene lists, such as `{expressed_in_lung: lung_genes.txt}`, to measure every kept term against: each
    term's size within the list is written to `qc/universe_sensitivity.tsv.gz` and summarized in `qc/report.md`. The
    GMT is not changed; `alien subset` restricts it."""

    @model_validator(mode="before")
    @classmethod
    def _legacy(cls, data: Any) -> Any:
        if not isinstance(data, dict):
            return data
        data = dict(data)
        replacements = {
            "restrict_to": "output_genes or gene_filter",
            "gene_universe": "output_genes",
            "output_ids": "output_genes",
            "annotation_supplements": "annotation.metadata_fallbacks",
        }
        for key, replacement in replacements.items():
            if key in data:
                raise ValueError(f"target key {key!r} is not supported; use {replacement}")
        annotation = dict(data.get("annotation") or {})
        if "annotation_gtf" in data:
            _deprecated("annotation_gtf", "annotation.path")
            annotation.setdefault("path", data.pop("annotation_gtf"))
        if "gencode_version" in data:
            _deprecated("gencode_version", "annotation.version")
            annotation.setdefault("version", data.pop("gencode_version"))
            annotation.setdefault("source", "GENCODE")
        if annotation or "annotation" in data:
            data["annotation"] = annotation
        for key in ("output_genes", "gene_filter"):
            data[key] = _blank_to_none(data.get(key))
        return data

    @property
    def gtf(self) -> AnnotationSpec:
        """The annotation of an ``ensembl_gtf`` target."""
        if self.annotation is None:
            raise ValueError(f"target {self.name} of type {self.type} has no annotation")
        return self.annotation

    @model_validator(mode="after")
    def _fits_type(self) -> TargetSpec:
        if self.type == "ensembl_gtf":
            if self.annotation is None:
                raise ValueError(f"target {self.name} needs an annotation")
            return self
        given = [k for k in ("annotation", "output_genes", "gene_filter", "reference_universes") if getattr(self, k)]
        if given:
            raise ValueError(f"target {self.name} of type {self.type} does not take: {', '.join(given)}")
        return self

    @model_validator(mode="after")
    def _one_gene_list(self) -> TargetSpec:
        if self.output_genes is not None and self.gene_filter is not None:
            raise ValueError(f"target {self.name} must define only one of output_genes or gene_filter")
        return self


DEFAULT_TARGETS = [{"name": "human_gencode47", "annotation": {"source": "GENCODE", "version": "47"}}]
