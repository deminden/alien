# Changelog

All notable changes to ALIEN are documented here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses [Semantic Versioning](https://semver.org/).

## [0.3.0] - Unreleased

### Added (large-scale use)

- `alien subset BUILD --genes LIST --outdir DIR` restricts a finished build to the genes a data set measured, in under a second and without the network. `metadata/term_universe.tsv` gives each term's size before and after; `--keep-all-terms` keeps one term list across cohorts. In Python: `alien.load(outdir)` and `.restrict(genes)`.
- Fragile terms are named: `qc/universe_sensitivity.tsv.gz` has each kept term's size among protein-coding genes and in any gene list given as `targets[].reference_universes`; `qc/universe_summary.tsv` and `qc/report.md` count the terms that fall below the minimum. `term_manifest` and `term_labels.tsv` gain `size_protein_coding`, and `term_labels.tsv` gains `size_after_mapping`. Output schema version 5.

- One term list for several annotations: `filtering.decision_namespace` decides which terms are kept in one namespace and applies that to all, and `alien build --terms-from OUTDIR` (config: `filtering.term_set`) keeps exactly the terms of an earlier build, pinned in the lock. Terms that a namespace's own limits would have removed are listed in `qc/term_set_exceptions.tsv`. Off by default.

- `name_group` ignores apostrophes, so "Alzheimer's Disease" and "Alzheimers Disease" from different sources are joined.
- `term_manifest` and `term_labels.tsv` gain `evidence_type` (curated, experimental, computed, association_study, text_mined; per source in `config/defaults/evidence_types.yml`, per term for DisGeNET). `term_labels.tsv` gains `direction` and `pair_id` for `_UP`/`_DN` halves, and `name_group`, `name_group_n_sources` and `name_group_min_jaccard` for names that several sources share. `term_manifest` gains `hub_fraction`, the share of a term's genes among the 1% of genes with the most terms in its source.

- Overlap between terms is shipped as data: `metadata/term_similarity.parquet` (pairs with Jaccard ≥ 0.2 or overlap coefficient ≥ 0.8), `metadata/term_clusters.tsv.gz` (a representative per term at the levels `near_copy`, `family` and `theme`) and `qc/multiplicity.tsv` (terms, clusters and effective number of terms per source). No term is removed by them.

- Forms a pipeline can load: `metadata/memberships.parquet` (every kept term-gene pair), `metadata/universe_<target>.txt` and `metadata/genes_in_terms_<namespace>.txt`; `outputs.split_by: source_tag` writes one GMT per source, `outputs.slim` one GMT with cluster representatives only. `alien.load(outdir).representatives(level)` returns the clusters.

- Readable names and links from ontologies. `display_name` is the GO, HPO, Reactome or WikiPathways name behind a term's identifier, taken from the releases MSigDB 2026.1 was built from (GO 2025-10-10, HPO 2026-01-08, Reactome 95). Enrichr disease terms get a MONDO, HPO or EFO identifier when their name matches exactly; the rest are listed in `metadata/unmatched_term_names.tsv`. GWAS Catalog terms get a `trait_category` (disease, measurement, biological_process, other), which `exclude_terms` rules can use. `metadata/term_relations.tsv.gz` links kept terms to their nearest kept ancestors. The files are pinned by sha256 and read through the lock, so lock files made before this change need `alien fetch` once. `term_annotation.enabled: false` turns it off. GMT gene content and term IDs do not change.

- Targets of type `hgnc_symbol` and `ncbi_gene` write GMTs with current HGNC symbols or NCBI Gene (Entrez) IDs, mapped, filtered and audited like an annotation target. Symbols whose NCBI Gene ID differs between HGNC and NCBI are listed in `metadata/ncbi_gene_id_disagreements.tsv`.

- `alien build-all [PRESET...] --targets FILE... --outdir DIR` builds several presets for several namespaces in one command.
- A build from a development tree says so: `qc/report.md` and `MANIFEST.json` (`source_revision`) give `git describe`.

### Changed (disease preset)

- `disease_phenotype` takes DisGeNET from the scored v7.0 release instead of Enrichr's unscored library: score at least 0.05 (five text-mined publications, or stronger evidence), at most 300 genes per disease, without pairs that rest only on animal models or on HPO, ClinVar and GWAS Catalog, which the preset has as sources of their own. On GENCODE v47 it goes from 11,829 to 7,940 terms; type 2 diabetes, Huntington disease and atherosclerosis are back. See docs/validation/c1_disgenet.
- **DisGeNET term IDs change** from `ENRICHR_DisGeNET__<name>` to `DISGENET__<UMLS CUI>`. The disease name is in `display_name`, `term_labels.tsv` and the GMT description; `third_party/disgenet/enrichr_term_ids.tsv` maps old IDs to new ones. Covered by the output schema version of this release.
- **Licence:** GMTs with these DisGeNET terms are CC BY-NC-SA 4.0 (non-commercial, attribution, share alike).
- The earlier configuration stays available as the preset `disease_phenotype_enrichr`; its GMTs are unchanged.

### Changed (plugins)

- Source plugins are checked against the full contract (`alien.sources.registry.SourcePlugin`): canonical columns only, string values, and `term_id`, `gene_symbol`, `source_tag` and `family` filled. A plugin source config can set `source_tag` and `family` for rows that leave them empty. A plugin that returned only `term_id` and `gene_symbol` now needs those two config keys. `examples/plugin` is a minimal installable plugin, tested in CI.

### Changed (outputs)

- One story for defaults: the default target for configs that define none is GENCODE v47 (`human_gencode47`, was v49), the version every preset uses and the one validated; the default `project.outdir` is `results/alien_outputs` (was `data/alien_gmt`), as the presets use; presets no longer set `runtime.workers: 16` (parallelism is a property of the machine: pass `--workers`; the measured disease_phenotype build takes the same 11.5 s with 1 or 8 workers).
- Paths under the config or source directory are written as `${config_dir}/...` and `${source_dir}/...` in `effective_config.yml`, `gene_mapping_<target>.tsv.gz`, `target_*` tables and `source_provenance.json`, which records the roots once (`path_roots`). Two builds of one configuration in different directories now differ only in `source_provenance.json` (and the manifest's hash of it). `config_sha256` is computed on the portable text.
- Full outputs no longer copy the HGNC table (`metadata/gene_symbol_master.tsv.gz`, 4 MB); `outputs.copy_resources: true` restores it. Its URL and sha256 stay in `source_provenance.json` and `alien.lock.json`.
- Audit tables with no rows are not written; `MANIFEST.json` lists them under `empty_tables`.
- New mapping status `hgnc_ensembl_preferred`: when the target annotation names a different gene than HGNC's official Ensembl ID for a resolved symbol and that ID is a target ID, HGNC's ID is used (previously the annotation's gene, labelled `hgnc_current_symbol`). On the bundled presets this changes 14 memberships on GENCODE v47 (MYH16) and 197 on GENCODE v29 (25 symbols such as LRTOMT, CCL3L1/CCL3L3, DGCR5); see `docs/validation/a1_annotation_hgnc`. `gene_mapping.prefer_hgnc_ensembl_id: false` restores the old behaviour.
- The first member field of Enrichr's DisGeNET library (`disease`, `phenotype` or `group`) is read as the term's `aspect` instead of a member: `metadata_fields: [aspect]` on the library in the disease_phenotype preset, available for any Enrichr library or local GMT. GMT gene content is unchanged; the description of 1,922 DisGeNET terms now says `aspect=phenotype` or `aspect=group`, `original_size_symbols` no longer counts the field, and `dropped_non_gene_tokens` loses 9,828 rows.
- Output schema version 4. `qc/mapping_summary.tsv` gains `n_unique_pairs_considered` (distinct term-member pairs, a member being its symbol), and `mapping_rate_unique` divides distinct mapped (term, gene) pairs by it: several source IDs of one gene no longer read as loss (Reactome 0.90 → 1.00 on GENCODE v47). In the symbols rows `n_gene_members_mapped_raw` counts only members HGNC resolved.
- New mapping status `not_in_target` for a resolved gene the target lacks when no `output_genes` or `gene_filter` is the reason; `not_in_output_genes` now means only that. `unmapped_genes` gives the reason: `not_in_primary_assembly` (HGNC places the gene only on an alternate reference locus: GSTT1, HLA-DRB3/4, KIR genes, LILRA3, CCL4L1), `locus_without_gene_id` (an HGNC cluster or region symbol without an Ensembl gene: IGH, TRA, TRG, UGT1A, ERVK loci), `not_in_output_genes` or `not_in_target`. Ensembl archive audit labels end with the same reasons.
- Build warnings reach `qc/warnings.txt` and `BuildResult.warnings` wherever they arise (a term name repeated in one GMT, Ensembl IDs left unchecked offline, output-gene rows without Ensembl IDs, unresolved archive IDs). Source Ensembl IDs of alternate-haplotype genes are reported as one informational log line instead of a warning with 20 example lines; only IDs that stay unexplained are a warning (2 IDs, 21 memberships in pathways on GENCODE v47, both PRAMEF22, a gene newer than the annotation).
- `gene_mapping.non_gene_tokens` is empty by default (it held `disease`, `phenotype`, `group` and their plurals for the DisGeNET field).

- `gene_mapping.min_alias_length` defaults to 5 (was 4) for the text-mined `short_alias_source_tags`: measured on DisGeNET, 4-character alias matches were right 4 times in 19 (AAA1, the abdominal aortic aneurysm 1 locus, went to NPSR1-AS1), longer ones 7 in 7. disease_phenotype loses 109 DisGeNET alias memberships.
- `TRNA` is no longer read as MT-TA: in text-mined terms it is mostly the word tRNA (−15 DisGeNET memberships).

- A source Ensembl ID that is a target ID but differs from HGNC's ID for the member's exact current symbol now yields to HGNC's ID (status `hgnc_ensembl_preferred`; `gene_mapping.prefer_hgnc_over_source_ensembl: false` restores the old rule). MSigDB puts CLN3 on an unnamed neighbouring gene and six pseudoautosomal genes on their chrY copy; 0.04-0.24% of MSigDB memberships are affected. Every such pair is listed in the new `metadata/source_ensembl_disagreements.tsv.gz`.

### Deprecated

- `resolve_symbol(use_alias=..., case_insensitive=...)`: pass `options=SymbolOptions(...)`. `MappingContext` takes `options` only (its `use_alias`, `case_insensitive` and `symbol_options` fields are gone).
- `filtering.max_size_disease` and `filtering.max_size_cancer`: use `filtering.max_size_by_family` (read with a warning until 0.4).
- Family `cancer_dependency_state`: renamed `cancer_program` (MSigDB C4, C6, C9); DepMap, CCLE and NCI-60 use `cell_line_signature`. The old name is accepted in configs, `source_priority` and local inputs with a warning until 0.4; `term_manifest.family` of the cancer_programs preset now reads `cancer_program`.

### Added

- Source type `disgenet`: DisGeNET v7.0 gene-disease pairs with scores, evidence and UMLS identifiers, with rules for entry type, supporting databases, score (optionally per disease) and a deterministic cap. The pairs are a derived table in `third_party/disgenet`, licensed CC BY-NC-SA 4.0 and not part of the PyPI package; installed users get it through `alien fetch`, pinned by sha256. `disgenet_sqlite` applies the same rules to DisGeNET's SQLite release. docs/validation/c1_disgenet compares the rules.
- Members can be listed by NCBI Gene ID (`NCBIGene:<GeneID>`): they are looked up by ID, named by HGNC, and reported with the new mapping status `direct_ncbi_gene_id`. IDs without a gene are listed in `unmapped_genes` with the reason `ncbi_gene_id_withdrawn` or `ncbi_gene_id_unknown`.
- `qc/report.md` states the licence of sources that restrict use of the GMTs (DisGeNET: non-commercial, share alike).
- Interrupted downloads resume: a transfer that breaks off is continued up to three times within the same run with an HTTP Range request; if it still fails, the partial file is kept and the next run continues it.
- Windows is supported and tested in CI (and in the release workflow) next to Linux and macOS. Portable paths in outputs use forward slashes on every platform, so a Windows build writes the same bytes as a Linux one.
- MSigDB's RDS files are read by a streaming reader of ALIEN's own (`alien.io.rds`): the largest collection (C5) takes 10 s and 1.2 GB of memory, where rdata took 2 to 4 minutes and ran out of memory at 14 GB on Linux. The tables are identical. rdata remains the fallback for RDS files with another layout.
- `alien fetch` prints one table of the pinned resources: key, upstream version, size, sha256 prefix and source URL.
- `qc/report.md` (full and minimal modes): a one-page summary of the build assembled from its tables (sources and versions, terms through each filter, mapping per source, rescues per status, top unmapped and ambiguous tokens, redundancy, warnings).
- Builds without `--frozen` warn when an Enrichr library is chosen by pattern, and update the file given with `--lock`.
- Every build writes `metadata/alien.lock.json`: the resources (with sha256) and choices it used, so any output can be rebuilt with `--frozen --lock`.
- `docs/sources.md`, generated from the presets: every bundled source, its release or library selection, checksums and licence terms, and how to add an MSigDB release.
- Enrichr libraries take an optional `sha256` pin; builds that are not frozen warn about libraries with no year in their name (such as `DisGeNET`, `DepMap`), whose contents Enrichr does not version.
- The bundled MSigDB 2026.1 release is verified by sha256 as well as MD5.
- `filtering.max_size_by_family`: upper size limit per family. The 10–500 defaults are measured in docs/validation/b5_size_limits.
- `qc/gene_frequency.tsv.gz`: per gene and source, how many kept terms hold it and their share of the source's terms.
- `term_manifest` reports `protein_coding_fraction`; `filtering.gene_biotypes` keeps only genes of the listed biotypes in target namespaces.
- `filtering.isolate_common_genes`: per source tag, genes in at least the given share of the source's terms are moved into one term `<SOURCE>__COMMON_GENES` (exempt from the upper size limit). The opt-in cell_line_signatures preset sets `DEPMAP: 0.25`: DepMap keeps 1,081 terms instead of 829, and the 552 common genes form one term.
- `term_manifest` reports `name_group`, a normalized name shared by terms of different sources ("Abdominal Pain" from DisGeNET and `HP_ABDOMINAL_PAIN`), so they can be read together.
- `term_manifest` reports `mapped_fraction`; `filtering.min_mapped_fraction` (off by default) removes terms that kept less than that fraction of their source members, with the reason `low_mapped_fraction`.
- Upstream identifiers: the canonical table, `term_manifest` and the new `metadata/term_labels.tsv` (written in `full` and `minimal` mode) carry `external_id` (GO, HPO, Reactome, WikiPathways or KEGG ID from MSigDB's `gs_exact_source`, else the MSigDB M-number), `external_url`, `description` and `pmid`. Every MSigDB term in the bundled presets gets an ID; Enrichr libraries carry none. `metadata_json` records the MSigDB M-number.
- `outputs.gmt_description`: `key_value` (default, as before), `name`, `external_id` or `url`.
- `redundancy.overlap_cutoff` and `redundancy.min_size_ratio`: treat two terms as redundant when their overlap coefficient and size ratio reach these values (Jaccard cannot see a set nested in a similar-sized one); `redundancy.scope: across_sources` compares only terms from different sources. Both off by default; docs/validation/b1_redundancy shows what each does to the presets.
- `removed_terms_redundancy` reports `jaccard_to_representative` and `overlap_to_representative`.
- `gene_mapping.protein_coding_tiebreak` (default on): an ambiguous previous, alias or case-insensitive match with exactly one protein-coding candidate maps to it, status `hgnc_protein_coding_tiebreak` (C18ORF21 to RMP24 rather than its pseudogene: +455 DepMap memberships; one DepMap term then exceeds 500 genes and is removed).
- `filtering.exclude_terms` rules can select terms by `aspects`. A rule `disgenet_group_terms` (off by default) removes DisGeNET's grouping terms (469 kept terms in disease_phenotype).

### Fixed

- The example reports lead with a label-permutation test (`examples/analysis/label_permutation.py`, rsdeseq2). Preranked FDR alone called 14% (GTEx thyroid) and 6% (TCGA lung) of pathway terms significant for shuffled labels.
- The TCGA lung example counted 16 patients two or three times. It uses one sample per patient and adjusts for smoking, stage and tumour nuclei.
- The example sex contrasts centre and scale numeric covariates. DESeq2 misfitted several hundred genes on the raw values without reporting it; reports and figures are regenerated.
- A build holds a lock on its output directory (`.<outdir>.lock` beside it), so a second build targeting the same directory fails at once, and removes staging directories older than an hour left by killed builds.
- Frozen builds verify the extracted MSigDB files they read (pinned in the lock), also when the archive has been deleted.
- Term-ID collision renames no longer depend on the audit table's index and scale linearly with the number of colliding identities.
- The pre-v25 `ENSGR…` spelling of pseudoautosomal chrY genes is normalized to the gene's stable ID.
- Withdrawn phenotype and locus symbols were mapped through HGNC aliases to unrelated genes (DisGeNET's `IBD2` to SEL1L in colitis terms, `COD2` to COG6 in cone dystrophy, `PCAP` to CSAD in prostatic hyperplasia). ALIEN now downloads and pins HGNC's withdrawn-symbol table (`hgnc.withdrawn_url` overrides the location), and a member named after an entry withdrawn without a successor is not mapped through an alias; it is listed in `ambiguous_gene_mappings` with the stage `withdrawn_phenotype_symbol` (`gene_mapping.withdrawn_symbol_guard`, default `true`). disease_phenotype loses 99 DisGeNET memberships; no term changes its kept status.
- Missing-value member names were resolved as symbols: CCLE's `NA` (227 terms) became XK through an HGNC previous symbol. `NA`, `N/A`, `NaN`, `NULL`, `None`, `-`, `.` and similar (`gene_mapping.missing_value_tokens`, case-insensitive) and empty names are now dropped with the reason `missing_value_token` in `dropped_non_gene_tokens`; a member that also carries a source Ensembl ID is mapped by the ID alone.
- A `manual_symbol_repairs` target that was not a current HGNC symbol silently unmapped the token. Targets are now resolved through current, previous and unambiguous alias symbols when resources load (so `ST2: IL1RL1` follows HGNC's rename to IL33R), and a target that resolves to nothing or to several genes stops the build with a configuration error naming the repair.
- R examples: a cached enrichment table is no longer reused after its GMT was rebuilt, and figure themes search readable term names as well as IDs, which DisGeNET's `DISGENET__<CUI>` IDs need. The reports state licences that restrict use, and both were regenerated with the new disease collection.
- R examples: a download that timed out (R's 60 s default against the 2 GB GTEx gene reads) left a partial file that the next run used as input; `_PAR_Y` Ensembl IDs were not stripped. Reports now state the tested universe, add a table of terms significant after one BH correction across all collections, and name terms from `term_labels.tsv` instead of acronym tables. Both reports were regenerated.

### Documentation

- `docs/validation/g1_benefit`: on 38 GEO2KEGG benchmark datasets the target KEGG pathway ranks the same with ALIEN's GMTs as with msigdbr or raw Enrichr; ALIEN keeps a few more target genes, with no measurable effect on the rank.

## [0.2.0] - 2026-11-26

Hardening release: correct audit trail, reproducible and pinnable builds, typed configuration, and a modular code base. GMT contents are unchanged except where a fix below says so.

### Changed (outputs)

- Output schema version 2, recorded in `MANIFEST.json` and provenance.
- `metadata/term_manifest.tsv.gz` is long format: one row per (term, namespace) with `size_after_mapping`, `kept`, `removed_reason`, `representative_term_id` and `redundancy_cluster_id`. The per-row `created_at` column is gone.
- `removed_terms_*` tables: `mapped_size_before_output_genes` and `mapped_size_after_output_genes` (always equal) are replaced by `mapped_size`.
- `qc/mapping_summary.tsv` counts terms lost to size filters per source tag instead of repeating the family total.
- `metadata/source_provenance.json` is assembled from the run: ALIEN version, git describe, all package versions, platform, config sha256, every input file and remote resource with sha256, redundancy settings, worker count, cache mode. Hard-coded release and URL fields are gone.
- `metadata/effective_config.yml` lists every validated option and omits `project.outdir`.
- New `MANIFEST.json` in every output directory.
- `symbols.gmt` applies `manual_symbol_repairs` (previously only Ensembl namespaces did).
- Previous symbols shared by several genes are reported in `ambiguous_gene_mappings.tsv.gz` (stage `hgnc_previous_symbol`) instead of `unmapped_genes.tsv.gz`.
- Output-gene rows that are not Ensembl IDs keep an empty `ensembl_gene_id` in `target_output_genes.tsv.gz`.

### Fixed

- The term manifest attributed one namespace's removal reason to every namespace (5.1).
- Fourteen documented options had no effect: `exact_duplicate_removal`, `apply_per_family` and `use_hgnc_alias_mapping` now work; the rest are rejected with a message naming the replacement (5.2).
- Typos in configuration keys were silently ignored (5.3).
- Manual symbol repairs were skipped for the symbols namespace and could not override an alias (5.4).
- Ambiguous previous symbols were missing from the ambiguity audit (5.5).
- Provenance contained constants that did not describe the build (5.6).
- Relative paths resolved against the working directory instead of the config file (5.7).
- Failed `minimal`/`gmt` builds deleted the diagnostics the error message pointed to (5.8).
- Rebuilding left stale outputs and a crash could leave a half-written output directory (5.9).
- `--dry-run` validated nothing (5.10).
- Outputs were not byte-for-byte reproducible (gzip timestamps, per-row timestamps) (5.11).
- Duplicated and misleading QC columns (5.12).
- The Ensembl archive cache defaulted to `data/gmt_sources` (5.13).
- A custom MSigDB `release.zip_url` inherited the built-in archive name and checksum.
- Extracting a release archive could write outside its directory (zip-slip).

### Fixed (output review)

- GMT and Enrichr term names were sanitized before they were stored, so `original_name` and `display_name` held the term ID instead of the source spelling, two names that differ only in punctuation or non-ASCII letters were merged without a collision report, and multi-word `broad_disease_regex` patterns never matched. Names are now kept as written; names that sanitize to one `term_id` go through `term_id_collisions` (kept apart by renaming by default, see below). A name listed twice in one GMT is logged.
- Symbols that differ from HGNC only in letter case (`C1ORF112` for `C1orf112`) were unmapped. They are now resolved after every exact match fails and reported with the new mapping status `hgnc_case_insensitive_symbol`; ties are written to `ambiguous_gene_mappings.tsv.gz`. Set `gene_mapping.case_insensitive_symbols: false` for the old behaviour.
- GMT members with a numeric weight (`TP53,1.0`) were unmapped; the weight is now dropped.
- `--frozen` failed after any other build added lookups to the shared Ensembl archive cache. The lock now pins, per target, a digest of the lookups that target reads (`ensembl_archive:lookups:<target>`); lock files written before this change need one `alien fetch`.
- Refusing to overwrite a directory that is not an ALIEN build exits with code 2 instead of reporting an unexpected error.
- Derived Parquet caches (GTF gene tables, MSigDB summaries and memberships) are written atomically.
- A `;` inside a GMT description value is written as `,` so the `key=value;...` format stays parseable.

### Changed (gene-set lists)

From the 2026-11-26 review of real builds (GENCODE v47, all presets).

- **Presets.** `cancer_dependency` is replaced by `cancer_programs` (MSigDB C6, C4 3CA, C9; aliases `cancer` and
  `cancer_dependency`) and the opt-in `cell_line_signatures` (DepMap, CCLE, NCI-60; alias `cell_lines`). The old preset
  was 70% per-cell-line terms (85% with C4:CGN); in the TCGA lung example 72% of its terms were significant and the
  top hits were haematopoietic cell lines (immune infiltration) and GNF2 proliferation neighbourhoods. C4:CGN is no
  longer bundled. `pathways` now starts with MSigDB Hallmark, which also leads its source priority.
- **Collisions.** `term_id_collisions.action` defaults to `rename`: when two source names sanitize to one term ID, the
  first keeps it and the other gets a stable `__<hash>` suffix; `term_id_collisions.tsv` gains `resolved_term_id`. With
  the previous `error` default the bundled `disease_phenotype` preset failed (DisGeNET `beta Thalassemia` and
  `beta^+^ Thalassemia`).
- **Term exclusions.** New `filtering.exclude_terms`: named rules remove terms by name before size filtering, with
  reason `excluded_term` and the rule in the new `exclusion_rule` column of `removed_terms_size_filter`. Bundled rules:
  KEGG MEDICUS `VARIANT`/`PATHOGEN` pathways (254 terms), pathways named after one pathogen (Reactome 55,
  WikiPathways 41), HPO onset/inheritance/course modifiers (45), DisGeNET animal-model terms (22).
- **Broad disease terms.** The default `broad_disease_regex` also removes top-level Disease Ontology classes
  ("immune system disease", "disease of cellular proliferation"), generic processes ("inflammation", "neoplasm
  metastasis") and top-level HPO organ-system categories; names are also matched with underscores read as spaces, so
  the patterns reach MSigDB HPO names. The `disease_phenotype` preset no longer overrides the list (95 terms removed
  instead of 13).
- **Short aliases.** For text-mined sources (`gene_mapping.short_alias_source_tags`, default DISGENET and Jensen
  text-mining) alias-only matches shorter than `gene_mapping.min_alias_length` (4) are rejected with reason
  `short_alias_rejected`: `HCC` in liver-cancer terms had become HYCC1, `CCT` FLVCR2, `NT3` SORT1. The disease preset
  keeps the two checked exceptions `HRX` and `ST2` as manual repairs.
- **Legacy mitochondrial names.** `ND1`..`ND6`, `ND4L`, `CYTB`, `ATP6`, `ATP8`, `COX3`, `RNR1/2` and the tRNA codes
  (`TRNK`, `TRNL1`, ...) map to their `MT-` genes (status `mitochondrial_legacy_symbol`, option
  `gene_mapping.mitochondrial_legacy_symbols`). `TRNP` was mapped to the unrelated alias target TRNP1 and `ND1` was
  ambiguous; `COX1`/`COX2` stay ambiguous (PTGS1/PTGS2).
- **Spreadsheet dates.** `1-Sep`, `MAR-6` and similar are repaired to SEPTIN/MARCHF genes (status `excel_date_symbol`,
  option `gene_mapping.excel_date_symbols`); `1-Mar`/`2-Mar` stay ambiguous with MTARC1/MTARC2.
- **`LOC<GeneID>` tokens** are resolved through the NCBI Gene ID they encode, following replaced IDs (status
  `ncbi_gene_id`, for every source because it is an ID lookup). CCLE mapping rises from 91.3% to 96.7%.
- **Audit.** New `metadata/symbol_rescues.tsv.gz`: each distinct token mapped by anything other than a source Ensembl
  ID or an exact current symbol, with its status, symbol, Ensembl ID and how many memberships and terms it reached.
- C4 3CA/CGN/CM and Hallmark sets loaded with `msigdb_remote` get their family and aspect without an explicit
  `family:`; the default `source_priority` lists the tags the remote loader produces (`3CA`, `CGN`, `CM`, `H`).
- Output schema version 3.

### Changed (resources)

- HGNC downloads come from HGNC's Google Cloud Storage bucket first; the EBI FTP path, which now returns 404, is a fallback.

### Added

- Typed configuration (pydantic v2) with `extends:`, `outputs.mode`, `redundancy.linkage` (`single` or `representative`), `hgnc.url` and `hgnc.archive_date`; errors name the YAML path; JSON Schema in `docs/config.schema.json`.
- `alien fetch`, `alien build --frozen/--offline/--lock`, and `alien.lock.json` pinning every remote resource and Enrichr library resolution.
- `alien validate`, `alien verify`, `alien config show|schema`, `alien --version`, `python -m alien`, `-v/-q/--log-file`, `--force`; exit codes 2/3/4/1 by error class.
- Plugin source types through the `alien.sources` entry-point group (`type: plugin`).
- `BuildResult.gmt_paths`, `manifest_path`, `term_counts` and `mapping_summary`; `alien.fetch()`.
- `py.typed`, `docs/config.md` and `docs/outputs.md` (generated from the code), descriptions for every option in the JSON Schema, `docs/architecture.md`, `CONTRIBUTING.md`, `CITATION.cff`.

### Performance

- Redundancy candidate pairs come from a prefix-filter similarity join: 50,000 terms in about 7 s and 0.5 GB (0.1.x: 10,000 terms took 99 s and 3.4 GB). Results are identical.
- Mapping resolves each distinct (symbol, source Ensembl ID) key once per target; the mapping process pool is gone.
- Parsed MSigDB collection files (`.rds`) are cached by content hash, so sources that share a collection (for example several C2 subcollections) parse it once; a first pathways fetch is several minutes faster.
- Parsed GTF gene tables are cached by content hash; NCBI maps and normalized MSigDB memberships are keyed by input hashes and options.

### Removed / deprecated

- `default_config.yml`, `alien.defaults` and the implicit default sources (MSigDB C2 and a `local_symbolic_libraries/*.gmt` glob); a config without sources is an error.
- The fourteen inert options listed above (now rejected) and `mapping.map_ensembl`/`map_symbols` (use `map_namespaces`).
- Deprecated, removed in 0.3: `alien.presets` (use `alien.config`), `alien.sources.build_hgnc_maps` and other moved helpers, `alien.mapping.resolve_current_symbol`, the target keys `annotation_gtf` and `gencode_version`, and the gene-list key spellings `file`, `column`, `gene_column`, `field`, `gene_symbol_column` and `genes`.
- `load_config()` and `load_preset_config()` return an `AlienConfig` instead of a dict.
- The library no longer configures the root logger; the CLI does.
- Dependency floors lowered to pandas 2.2, pyarrow 15, requests 2.31 and urllib3 2.0; new dependencies pydantic (2.7 or later) and filelock.
- The R analysis scripts and reports moved to `examples/analysis/` and are excluded from the sdist.

## [0.1.6]

- Bundled presets and output modes.

## [0.1.5]

- First PyPI release.
