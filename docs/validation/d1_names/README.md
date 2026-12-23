# Names, identifiers and relations from ontologies

Kept terms of the default presets on GENCODE v47. The ontology releases are the ones the
[MSigDB 2026.1 release notes](https://docs.gsea-msigdb.org/MSigDB/Release_Notes/MSigDB_2026.1.Hs) name: GO 2025-10-10,
HPO 2026-01-08, Reactome 95. Every identifier MSigDB gives was found in them, and every name agrees with MSigDB's
upper-case spelling except 19 GO names where MSigDB writes `+` as `PLUS`. Newer releases lose terms: GO of 2026-07-26 lacks
99 of 7,072 and renames 56 more, HPO of 2026-12-09 lacks 10 of 4,098 and renames 65.

| Source | Terms | Readable name | External ID | Distinct IDs |
|---|---|---|---|---|
| GO BP, MF, CC | 7,072 | 7,072 | 7,072 | 7,072 |
| Reactome | 1,386 | 1,386 | 1,386 | 1,386 |
| WikiPathways | 764 | 764 | 764 | 764 |
| HPO | 4,098 | 4,098 | 4,098 | 4,098 |
| Hallmark, KEGG MEDICUS | 304 | prefix removed, still upper case | 304 | 304 |
| ClinVar (Enrichr) | 274 | 235 | 235 | 223 |
| Jensen curated (Enrichr) | 223 | 187 | 187 | 187 |
| Jensen experimental (Enrichr) | 213 | 179 | 179 | 179 |
| GWAS Catalog (Enrichr) | 1,365 | as written by Enrichr | 898 | 675 |

**Matching.** Enrichr names are compared with MONDO 2026-12-01 labels, then its exact synonyms, then HPO's, ignoring case,
punctuation and apostrophes. Nothing is matched approximately. GWAS Catalog names go through the catalogue's own trait
table (2026-12-08); a trait it links to several ontology entries keeps its categories and gets no identifier. What
stays unmatched is listed in each build's `metadata/unmatched_term_names.tsv`, for example "BREAST-OVARIAN CANCER" and
"AORTIC DISEASE". Several terms can share one identifier, so join GWAS and ClinVar terms on it as many-to-one.

**GWAS Catalog traits.** Of 1,365 terms, 1,262 get a category: 315 are only diseases, 679 only measurements, 55 only
biological processes, 49 only other traits, and 164 combine several. Half of the terms the preset labels
`aspect=disease` are measurements. They stay in the preset until the author decides; `exclude_terms` rules can select on
`trait_categories`.

**Relations.** `metadata/term_relations.tsv.gz` links a kept term to its nearest kept ancestors (`is_a` and `part_of`):

| Preset | Edges | Direct | Kept terms with an edge |
|---|---|---|---|
| pathways | 7,916 | 6,331 | 6,172 of 6,620 GO and Reactome terms |
| function_location | 1,520 | 1,298 | 1,489 of 1,838 |
| disease_phenotype | 3,561 | 2,910 | 3,607 of 4,098 HPO terms |

**Licences.** GO and MONDO are CC BY 4.0, Reactome's data are CC0, and HPO may be used with citation and its version stated.
Every version used is recorded in the lock file and in `source_provenance.json`.
