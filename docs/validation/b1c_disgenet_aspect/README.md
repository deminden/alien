# B1c: the DisGeNET type field

**Question.** Every line of Enrichr's DisGeNET library starts with a field that is `disease` (6,194 terms), `phenotype`
(2,956), `group` (678) or, once, empty. 0.2.0 read it as a gene, dropped it as a non-gene token and counted it in
`original_size_symbols`. What is it worth as metadata, and should `group` or `phenotype` terms be handled differently?

**Other libraries.** No other bundled Enrichr library has such a field: their first members are ordinary genes with
hundreds of distinct values ([script output](../CHANGES.md#b1c-the-disgenet-type-field-is-term-metadata)).

**Method.** `scripts/validation/b1c_disgenet_aspect.py` on a disease_phenotype build with the field parsed:
[aspect_counts.tsv](aspect_counts.tsv), [phenotype_vs_hpo.tsv](phenotype_vs_hpo.tsv), [group_terms.tsv](group_terms.tsv).

**Result.**

| Aspect | Kept | Too small | Too large | Exact or Jaccard duplicate | Broad or excluded |
|---|---|---|---|---|---|
| disease | 3,741 | 1,997 | 127 | 312 | 17 |
| phenotype | 1,449 | 1,057 | 16 | 419 | 15 |
| group | 469 | 144 | 34 | 20 | 11 |

- *Phenotype terms against HPO.* 529 of the 1,449 kept DisGeNET phenotype terms have the same name as a kept HPO
  term, but their gene sets differ: Jaccard of the same-name pairs has median 0.35 (10th to 90th percentile 0.15 to
  0.58). Only 203 phenotype terms reach Jaccard 0.5 with any HPO term (median best match 0.25). The two sources are
  not copies of each other (DisGeNET adds text-mined and older HPO associations), so HPO cannot simply stand in for
  them; B1d links the same-name pairs instead.
- *Group terms.* The 469 kept group terms are MeSH grouping classes (Bone Diseases, Bacterial Infections, Anxiety
  Disorders, Mitochondrial Diseases). Their best match among kept DisGeNET disease terms has median Jaccard 0.17
  (overlap coefficient typically 0.3 to 0.4): they are not near-copies of one disease but unions of many, close to
  the size cap (the largest have 400 to 490 genes).

**Decision.**
- The field is read as the term's `aspect` (`metadata_fields: [aspect]` on the DisGeNET library in the
  disease_phenotype preset; available for any Enrichr library or local GMT). `disease`, `phenotype` and `group` are
  no longer default non-gene tokens.
- Group terms stay by default. A rule `filtering.exclude_terms.disgenet_group_terms` (off by default; `enabled: true`
  removes the 469) is available, and exclusion rules can now select by `aspects`. Whether broad grouping classes
  belong in a default disease collection is for the author to decide; the evidence says they are distinct from
  their member diseases, not redundant with them.
- Phenotype terms stay alongside HPO.

**Effect on disease_phenotype.** GMT gene content is unchanged on both targets. The GMT description of 1,922
DisGeNET terms now says `aspect=phenotype` or `aspect=group` instead of `aspect=disease`. DisGeNET memberships drop
from 613,747 to 603,919 (the 9,828 type fields), `dropped_non_gene_tokens` loses 9,828 rows, and the mapped fraction
over unique (term, gene) pairs reads 0.987 instead of 0.971.
