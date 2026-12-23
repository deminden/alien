# DisGeNET v7.0 gene-disease pairs

This directory is **not** covered by ALIEN's MIT licence. The data are a derivative of the DisGeNET database and are
licensed under the [Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International licence](LICENSE)
(`CC-BY-NC-SA-4.0`), the licence DisGeNET v7.0 was released under. Gene sets built from them carry the same terms:
non-commercial use, attribution, and sharing under the same licence.

## Source

- DisGeNET v7.0, SQLite release (`disgenet_2020.db`), <https://www.disgenet.org>, by the Integrative Biomedical
  Informatics Group (Hospital del Mar Research Institute and Universitat Pompeu Fabra).
- sha256 of the database: `a20f1b4084cac6335104c69455a84b78f5a85ffc31ace7e94eee8bc6a217bc7e`
- Please cite: Piñero J, Ramírez-Anguita JM, Saüch-Pitarch J, Ronzano F, Centeno E, Sanz F, Furlong LI. The DisGeNET
  knowledge platform for disease genomics: 2019 update. *Nucleic Acids Research* 2020;48(D1):D845-D855.
  <https://doi.org/10.1093/nar/gkz1021>, and state the version, DisGeNET v7.0.

## Files

| File | Content |
|---|---|
| `disgenet_v7_gene_disease.tsv.gz` | One row per gene-disease pair (1,125,165): `disease_id` (UMLS CUI), `gene_id` (NCBI Gene ID), `score`, `ei` (evidence index), `el` (ClinGen or Genomics England evidence level), `n_pmids`, `sources` (supporting databases), `curated` (1 when CGI, CLINGEN, CTD_human, GENOMICS_ENGLAND, ORPHANET, PSYGENET or UNIPROT supports the pair). |
| `disgenet_v7_diseases.tsv` | One row per disease with at least one pair (29,821): `disease_id`, `name`, `type` (disease, phenotype or group), `mesh_classes`. |
| `enrichr_term_ids.tsv` | For the 9,828 terms of Enrichr's DisGeNET library, the old ALIEN term ID and the new one (`DISGENET__<CUI>`), matched by disease name: 8,979 ignoring case, 6 also ignoring punctuation, 843 without a match (empty). A new ID is in a build only if its gene set passes the preset's rules. Made by `scripts/map_disgenet_ids.py`. |

## Changes made to the original

- 3,261,324 evidence rows were aggregated to gene-disease pairs. The score is DisGeNET's own and was not recomputed.
- 9,880 pairs supported only by animal-model databases (CTD_mouse, CTD_rat, MGD, RGD) were removed, with the
  diseases left without a pair.
- The evidence index was rounded to four decimals.
- Evidence sentences, PubMed IDs, association types, years, gene attributes and all variant tables were left out.

Regenerate both files from the database (the script checks its sha256):

```bash
python scripts/derive_disgenet.py data/disgenet_2020.db
```

## UMLS

Disease identifiers and names come from the UMLS Metathesaurus through DisGeNET. Some material in the UMLS
Metathesaurus is from copyrighted sources of the respective copyright holders. Users of the UMLS Metathesaurus are
solely responsible for compliance with any copyright, patent or trademark restrictions and are referred to the
copyright, patent or trademark notices appearing in the original sources, all of which are hereby incorporated by
reference.
