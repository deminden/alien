# Validation

Measurements on real builds that back ALIEN's scientific defaults. Every change that alters outputs re-runs
`scripts/review_outputs.py` on fresh builds of all five presets and commits the diff of the tables below with a short
interpretation in [CHANGES.md](CHANGES.md).

[DEFAULT_CHANGES.md](DEFAULT_CHANGES.md) lists every default that changed GMT contents since 0.2.0, with before
and after counts. [current/](current/) and [current_v29/](current_v29/) are the review tables of this tree's builds,
the reference for the nightly drift check.

## How the baseline was made

- ALIEN 0.2.0 (`1abee1c`), all five bundled presets, two targets:
  - `gtex_v11_gencode47`: the preset default (GENCODE v47, all annotation genes);
  - `tcga_recount3_gencode29`: GENCODE v29 with the recount3 G029 gene list as `output_genes` (the TCGA example
    target in `examples/*.yml`; the overlay is [targets/tcga_recount3_gencode29.yml](targets/tcga_recount3_gencode29.yml)).
- Sources: MSigDB 2026.1 (Zenodo msigdbr release), Enrichr libraries resolved on 2026-12-08 (`DisGeNET`,
  `ClinVar_2025`, `GWAS_Catalog_2025`, `Jensen_DISEASES_Curated_2025`, `Jensen_DISEASES_Experimental_2025`,
  `DepMap_CRISPR_GeneDependency_CellLines_2023`, `Cancer_Cell_Line_Encyclopedia`, `NCI-60_Cancer_Cell_Lines`), HGNC
  complete set of 2026-12-08.
- For each preset and target: `alien fetch`, then `alien build --frozen` twice into different directories, then
  `alien verify`. Both builds verified and were identical apart from `created_at` in `source_provenance.json` (and
  therefore that file's hash in `MANIFEST.json`). The GENCODE v47 GMTs are byte-identical to the online builds of the
  same day.

```bash
alien fetch PRESET --source-dir SRC --lock locks/PRESET.lock.json
alien build PRESET --source-dir SRC --outdir out/a/PRESET --frozen --lock locks/PRESET.lock.json
python scripts/review_outputs.py --all out/a docs/validation/baseline
```

## Tables written by `scripts/review_outputs.py` (one directory per preset)

| File | Content |
|---|---|
| `invariants.tsv` | The output contract checked on the files: GMT IDs in the target ID set, no duplicate term IDs or duplicate genes in a term, sizes inside the configured limits, GMT terms equal the `kept` rows of `term_manifest`, every removed row has a reason and appears once, `mapping_status_summary` sums to the source membership count per source tag. |
| `source_summary.tsv` | Per source tag: memberships, distinct tokens, terms, unique (term, gene) pairs in and mapped, mapped fraction over unique pairs, terms kept and removed per reason. |
| `status_counts.tsv` | Memberships per mapping status and source tag. |
| `unmapped_top.tsv` | The 200 most frequent unmapped tokens with reason, memberships and terms. |
| `ambiguous.tsv` | Every ambiguous token with its stage and candidates. |
| `rescues_top.tsv` | `symbol_rescues` grouped by status, top 50 tokens each. |
| `term_loss_distribution.tsv`, `term_loss_below_0.8.tsv` | Quantiles of `size_after_mapping / original_size_symbols` per source; kept terms that lost more than 20% of their members. |
| `redundancy_cluster_sizes.tsv`, `redundancy_removed.tsv` | Redundancy cluster sizes; every removed term with its representative (and its Jaccard and overlap coefficient to it, once the build writes them). |
| `overlap_structure.tsv` | Among kept terms: pairs and terms involved at Jaccard 0.5/0.7/0.85 and overlap coefficient 0.8/0.9/1.0, clusters at each threshold, and the participation ratio of the Jaccard matrix (an effective number of independent sets). |
| `gmt_summary.tsv`, `gene_frequency_top.tsv` | Terms, genes, size quantiles, biotypes; the 50 most frequent genes. |
| `same_name_groups.tsv` | Normalized term names kept from two or more sources. |

## Studies

| Directory | Item | Question |
|---|---|---|
| [a1_term_set](a1_term_set/) | A1 (2026-12-23 plan) | Do builds for several annotations keep the same terms? |
| [b2_clusters](b2_clusters/) | B1, B3 | How much of a preset is distinct, and what do the clusters contain? |
| [b4_calibration](b4_calibration/) | B4 | What do the sets give when the labels are random, and which test holds the error rate? |
| [tcga_sex_immune](tcga_sex_immune/) | B4 follow-up | Is the immune difference between female and male lung tumours explained by smoking, stage or tumour content? |
| [d1_names](d1_names/) | D1 | Where do readable names and categories come from, and how complete are they? |
| [e1_gene_ids](e1_gene_ids/) | E1 | Do symbol and NCBI Gene ID outputs match MSigDB? |
| [h2_reproducibility](h2_reproducibility/) | H2 | Do two cohorts agree more on a shared universe? |
| [h3_geo2kegg](h3_geo2kegg/) | H3 | Do NCBI Gene IDs or cluster representatives change the GEO2KEGG benchmark? |
| [f_candidate_collections](f_candidate_collections/) | F | Which collections could be added? |
| [decisions](decisions/) | open decisions | Size limits, DisGeNET phenotypes against HPO, consensus disease sets. |
| [c1_disgenet](c1_disgenet/) | C1 (2026-12-23 plan) | Which gene sets of the scored DisGeNET v7.0 release should the disease preset carry? |
| [a1_annotation_hgnc](a1_annotation_hgnc/) | A1 | How often do the annotation's gene names and HGNC's Ensembl IDs disagree, and which is right? |
