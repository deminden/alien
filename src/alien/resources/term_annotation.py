"""What ontologies add to the terms of a build: readable names, external IDs, trait categories and parents.

Names are matched exactly (case and punctuation aside), never fuzzily; a name that matches nothing, or several entries
equally well, is listed in ``metadata/unmatched_term_names.tsv`` and keeps an empty external ID.
"""

from __future__ import annotations

import logging
from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Final

import pandas as pd

from ..cache import ResourceCache
from ..config.schema import AlienConfig, EnrichrRemoteSource, MsigdbRemoteSource
from ..model import Family, TermSet
from ..schema import UNMATCHED_NAME_COLUMNS
from .ontologies import GWAS_TRAITS, HPO, MONDO, MSIGDB_ONTOLOGIES, Ontology, Release, load_ontology, text_key

LOGGER = logging.getLogger("alien")
#: MSigDB source tag -> key in MSIGDB_ONTOLOGIES.
MSIGDB_TAGS: Final = {"GOBP": "GO", "GOMF": "GO", "GOCC": "GO", "HPO": "HPO", "REACTOME": "REACTOME"}
#: What a whole MSigDB collection, taken without a subcollection, needs.
_COLLECTION_KEYS: Final = {"": ["GO", "HPO", "REACTOME"], "C2": ["REACTOME"], "C5": ["GO", "HPO"]}
GWAS_COLLECTION: Final = "GWAS_Catalog"
#: Collections without a published name list: the source prefix goes, underscores read as spaces, case stays.
_PREFIXED: Final = {"HALLMARK_": "H", "KEGG_MEDICUS_": "KEGG_MEDICUS"}
_URLS: Final = {
    "MONDO": "https://monarchinitiative.org/{id}",
    "HPO": "https://hpo.jax.org/browse/term/{id}",
}


@dataclass
class TermAnnotations:
    """Per term ID the fields to add; ``parents`` holds direct parents by external ID."""

    fields: dict[str, dict[str, str]] = field(default_factory=dict)
    parents: dict[str, tuple[str, ...]] = field(default_factory=dict)
    ontology_of: dict[str, str] = field(default_factory=dict)
    unmatched: list[tuple[str, ...]] = field(default_factory=list)

    def unmatched_table(self) -> pd.DataFrame:
        return pd.DataFrame(sorted(self.unmatched), columns=list(UNMATCHED_NAME_COLUMNS))

    def apply(self, mapped: Mapping[str, TermSet]) -> None:
        """Give the term records the category and external ID, for filter rules and GMT descriptions."""
        for terms in mapped.values():
            for term_id, record in terms.items():
                extra = self.fields.get(term_id, {})
                record.meta.update({k: v for k, v in extra.items() if k != "display_name"})


def _named(terms: pd.DataFrame, ontology: Ontology, out: TermAnnotations) -> None:
    """Names and parents for terms that carry the ontology's own identifier."""
    for term_id, external in zip(terms["term_id"], terms["external_id"], strict=True):
        if name := ontology.names.get(external):
            out.fields.setdefault(term_id, {})["display_name"] = name
    out.parents.update(ontology.parents)
    out.ontology_of.update(dict.fromkeys(ontology.names, f"{ontology.release.key} {ontology.release.version}"))


def _msigdb(terms: pd.DataFrame, cache: ResourceCache, out: TermAnnotations) -> None:
    titles = terms[(terms["source_tag"] == "WIKIPATHWAYS") & (terms["description"] != "")]
    for term_id, title in zip(titles["term_id"], titles["description"], strict=True):
        out.fields.setdefault(term_id, {})["display_name"] = title  # MSigDB keeps the WikiPathways title there
    for prefix, tag in _PREFIXED.items():
        for term_id, name in terms.loc[terms["source_tag"] == tag, ["term_id", "original_name"]].itertuples(
            index=False
        ):
            out.fields.setdefault(term_id, {})["display_name"] = str(name).removeprefix(prefix).replace("_", " ")
    keys = terms["source_tag"].map(MSIGDB_TAGS)
    versions = terms["db_version"].str.rsplit(".", n=1).str[0]
    for (version, key), group in terms.groupby([versions, keys], sort=True):
        release = MSIGDB_ONTOLOGIES.get(str(version), {}).get(str(key))
        if release is None:
            LOGGER.info("No %s release is recorded for MSigDB %r; its upstream names are kept.", key, version)
            continue
        _named(group, load_ontology(release, cache), out)


def _curie(uri: str) -> str:
    """``http://www.ebi.ac.uk/efo/EFO_0004305`` -> ``EFO:0004305``."""
    return uri.rsplit("/", 1)[-1].replace("_", ":", 1)


def match_name(name: str, ontologies: list[Ontology]) -> tuple[Ontology | None, dict[str, str]]:
    """The first of MONDO labels, MONDO exact synonyms, HPO labels, ... that knows the name, with its entries."""
    key = text_key(name)
    for ontology in ontologies:
        for lookup in ontology.spellings:
            if key in lookup:
                return ontology, lookup[key]
    return None, {}


def _diseases(terms: pd.DataFrame, cache: ResourceCache, out: TermAnnotations) -> None:
    """External IDs for disease terms known only by name, and trait categories for GWAS Catalog traits."""
    ontologies = [load_ontology(release, cache) for release in (MONDO, HPO)]
    is_gwas = terms["collection"].str.startswith(GWAS_COLLECTION)
    traits = load_ontology(GWAS_TRAITS, cache).table.set_index("id") if is_gwas.any() else pd.DataFrame()
    for row, gwas in zip(terms.to_dict("records"), is_gwas, strict=True):
        term_id, name = str(row["term_id"]), str(row["original_name"])
        fields = out.fields.setdefault(term_id, {})
        if gwas and text_key(name) in traits.index:
            trait = traits.loc[text_key(name)]
            fields["trait_category"] = str(trait["synonyms"])
            if trait["parents"]:
                fields.update(external_id=_curie(str(trait["parents"])), external_url=str(trait["parents"]))
                continue
        ontology, entries = match_name(name, ontologies)
        if ontology is None or len(entries) != 1:
            reason = "ambiguous" if entries else "several_traits" if fields else "no_exact_match"
            out.unmatched.append((term_id, str(row["source_tag"]), name, reason, ";".join(sorted(entries))))
            continue
        external, spelling = next(iter(entries.items()))
        fields.update(external_id=external, external_url=_URLS[ontology.release.key].format(id=external))
        if name.isupper():
            fields["display_name"] = spelling


def expected_releases(config: AlienConfig) -> list[Release]:
    """The releases a build of this config will read, as far as the config shows it (for dry runs)."""
    if not config.term_annotation.enabled:
        return []
    found: dict[str, Release] = {}
    for spec in config.sources:
        if isinstance(spec, MsigdbRemoteSource) and spec.enabled:
            releases = MSIGDB_ONTOLOGIES.get(spec.version, {})
            key = (spec.subcollection or "").upper().removeprefix("CP:").partition(":")[0]
            keys = [key] if spec.subcollection else _COLLECTION_KEYS.get((spec.collection or "").upper(), [])
            found.update({releases[k].key: releases[k] for k in keys if k in releases})
        elif (
            isinstance(spec, EnrichrRemoteSource)
            and spec.enabled
            and any((lib.family or spec.family) == Family.DISEASE_PHENOTYPE for lib in spec.libraries)
        ):
            found.update({release.key: release for release in (MONDO, HPO, GWAS_TRAITS)})
    return list(found.values())


def annotate_terms(memberships: pd.DataFrame, config: AlienConfig, cache: ResourceCache) -> TermAnnotations:
    """Load only the ontologies the build's terms can use, and look every term up."""
    out = TermAnnotations()
    if not config.term_annotation.enabled:
        return out
    terms = memberships.drop_duplicates("term_id").fillna("")
    msigdb = terms[terms["source"] == "MSigDB"]
    if not msigdb.empty:
        _msigdb(msigdb, cache, out)
    unnamed = terms[
        (terms["source"] == "Enrichr") & (terms["family"] == Family.DISEASE_PHENOTYPE) & (terms["external_id"] == "")
    ]
    if not unnamed.empty:
        _diseases(unnamed, cache, out)
    return out


__all__ = ["Release", "TermAnnotations", "annotate_terms", "expected_releases", "match_name"]
