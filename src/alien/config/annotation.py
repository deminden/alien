"""Configuration of the ontology lookups that name terms and link them to each other."""

from __future__ import annotations

from .base import Model


class TermAnnotationConfig(Model):
    enabled: bool = True
    """Look up readable names, missing external IDs, trait categories and parent terms in GO, HPO, Reactome, MONDO and
    the GWAS Catalog's trait table. Only the resources a build's sources need are downloaded (32 to 85 MB), at fixed
    versions with checked sha256. Gene content, term IDs and filtering do not depend on it unless a filter rule uses
    `trait_categories`. `false` keeps the upstream names."""
