# Validation log

One entry per work item: what was measured, what changed in code and outputs, what was left alone and why, and what
is still uncertain. Counts are memberships (term-gene pairs) unless stated otherwise. "v47" is the preset target
`gtex_v11_gencode47`, "v29" is `tcga_recount3_gencode29` (see [README.md](README.md)).

## Phase 0: baseline

- **Measured.** All five presets on both targets, built frozen twice into different directories and verified:
  [baseline/](baseline/) (v47) and [baseline_v29/](baseline_v29/). Every invariant in `invariants.tsv` holds for all
  ten builds. The two builds of each pair differ only in `created_at`. The v47 GMTs equal the online builds of the
  same day byte for byte.
- **Numbers that matched the review.** pathways keeps 7,690 terms, 72 removed as redundant; 86.2% of kept pathway
  terms are fully nested in or contain another (overlap coefficient 1.0); one component of 6,371 terms at overlap
  coefficient 0.9; participation ratio 2,341 (an effective number of independent sets roughly a third of the kept
  terms). disease_phenotype keeps 11,831 terms.
- **Changed.** `scripts/review_outputs.py` (from the review script, plus invariants and saved TSVs);
  `scripts/validation/world.py` (loads a preset's memberships and mapping contexts for measurements); `scipy` added
  to the `dev` extra for the overlap statistics. No package code changed.
- **Uncertain.** The review tables are computed from output files only; the per-source "distinct tokens" sums
  `n_unique_symbols` over collections of one tag, so a token in two collections of the same tag is counted twice
  (only C4 subcollections share a tag family, and they are separate tags).

## A1: HGNC's Ensembl ID wins over a disagreeing annotation gene name

- **Measured.** [a1_annotation_hgnc/](a1_annotation_hgnc/): 1 symbol (MYH16, 14 memberships) on v47 and 25 symbols
  (197 memberships: pathways 10, function_location 8, disease_phenotype 80, cell_line_signatures 99) on v29. All 26
  hand-checked; in every case HGNC's ID is the gene the symbol now names, and in 13 the old mapping put the token on
  a gene with a different official symbol (LRTOMT on LRRC51, CCL3L1 and CCL3L3 swapped, DGCR5 on CELSR1P1).
- **Changed.** New status `hgnc_ensembl_preferred`; option `gene_mapping.prefer_hgnc_ensembl_id` (default `true`).
  Regression test `tests/regressions/test_r522_annotation_hgnc_disagreement.py`; the golden fixture gains MMM13,
  whose HGNC ID differs from the GTF gene of that name. The equivalence test against the 0.1.x algorithm switches
  the rule off. Outputs: the memberships above move to HGNC's gene.
- **Not changed.** Precedence of a source Ensembl ID (A3) and the GTF fallback when HGNC has no target ID.
- **Uncertain.** None for these 26 symbols; the rule depends on the HGNC snapshot being newer than the annotation,
  which is the normal case.

## A2: manual repair targets are resolved, not trusted

- **Measured.** The bundled repairs (`HRX: KMT2A`, `ST2: IL33R`, disease_phenotype) resolve today and map 21 and
  17 memberships. HGNC lists `IL1RL1` as a previous symbol of `IL33R`, so a repair written as `ST2: IL1RL1` before
  the rename would have unmapped `ST2` without a message.
- **Changed.** `mapping.symbols.resolve_repairs` resolves each target through current, previous and unambiguous
  alias symbols when mapping starts and raises `ConfigError` naming every repair that resolves to nothing or to
  several genes. Tests: `test_r523_repair_targets.py`; `tests/config/test_preset_repairs.py` checks every bundled
  preset against a pinned slice of real HGNC rows (`tests/fixtures/real/hgnc_slice.tsv`) and, in the nightly
  network job, against live HGNC. The 0.1.x equivalence test no longer draws unresolvable repair targets.
- **Outputs.** None on the bundled presets.

## A2b: missing-value tokens

- **Measured.** [a2b_missing_tokens/](a2b_missing_tokens/missing_value_tokens.tsv): across all five presets the only
  missing-value token reaching symbol resolution is CCLE's `NA` (227 memberships, 227 terms, mapped to XK through the
  HGNC previous symbol `NA`). No `NAN`, `NULL`, `-` or empty members occur in the current libraries.
- **Changed.** `gene_mapping.missing_value_tokens` (default `NA`, `N/A`, `#N/A`, `NaN`, `NULL`, `None`, `nil`, `-`,
  `--`, `---`, `.`, `?`; matched ignoring case; empty names always count) are dropped before symbol lookup with the
  audit reason `missing_value_token`; with a source Ensembl ID the ID alone decides. Test:
  `test_r524_missing_value_tokens.py`. The 0.1.x equivalence test no longer draws empty names.
- **Outputs.** cell_line_signatures: XK leaves 227 CCLE terms (227 memberships move from `hgnc_previous_symbol` to
  `non_gene_token_drop`).

## A2c: withdrawn phenotype and locus symbols are not alias-mapped

- **Measured.** [a2c_withdrawn/](a2c_withdrawn/README.md): 17 of DisGeNET's 35 alias-mapped tokens (99 memberships)
  are HGNC "Entry Withdrawn" symbols; none in any other source. Of the 10 decidable, 2 are right (precision 0.20,
  95% CI 0.06 to 0.51). The guard catches IBD2, COD2, PCAP and PKD3 from the review list but not AAA1, AAT1, SMA4 or
  HPC3, which HGNC never withdrew.
- **Changed.** HGNC `withdrawn.txt` is a pinned resource (lock key `hgnc:withdrawn`); `HgncMaps.withdrawn`;
  `gene_mapping.withdrawn_symbol_guard` (default `true`). New ambiguity stage `withdrawn_phenotype_symbol`. Test
  `test_r525_withdrawn_symbols.py`; golden fixture gains WRONGLOC (an alias of FFF6 and a withdrawn symbol).
- **Outputs.** disease_phenotype v47: DisGeNET −99 mapped memberships (−30 correct, −23 wrong, −40 undecidable,
  −6 mixed); 48 members previously rejected as short aliases are reported under the new stage instead. Kept terms
  unchanged.
- **Not changed.** `min_alias_length` stays at 4 until A4 measures alias precision by length.
- **Uncertain.** The guard costs HPP1 → TMEFF2 (29 correct memberships in colorectal terms). A per-token allow list
  would recover it; not added without a second case.

## B1c: the DisGeNET type field is term metadata

- **Measured.** [b1c_disgenet_aspect/](b1c_disgenet_aspect/README.md). Only DisGeNET has a leading type field (first
  member of the other seven Enrichr libraries takes 66 to 1,322 distinct gene values). Kept DisGeNET terms: 3,741
  disease, 1,449 phenotype, 469 group. Phenotype terms with an HPO namesake agree only moderately (median Jaccard
  0.35); group terms are unions of many diseases (median best Jaccard to one disease 0.17).
- **Changed.** `metadata_fields` on Enrichr libraries and local GMT sources; the disease_phenotype preset reads
  DisGeNET's field into `aspect`; default `non_gene_tokens` is empty; exclusion rules accept `aspects`; rule
  `disgenet_group_terms` added, off. Test `test_r526_disgenet_type_field.py`. Golden fixture: its config now lists
  `non_gene_tokens: [disease, groups]` explicitly, outputs unchanged apart from the effective config.
- **Outputs.** disease_phenotype: GMT genes unchanged on v47 and v29; 1,922 DisGeNET GMT descriptions change aspect;
  DisGeNET mapped fraction over unique pairs 0.971 → 0.987.
- **Not changed (author's decision).** Group terms stay in by default; phenotype terms stay alongside HPO.

## B1b: the disease preset and common diseases

- **Measured.** [b1b_disease_acceptance/](b1b_disease_acceptance/README.md): an acceptance list of 56 common diseases
  (`tests/fixtures/disease_acceptance.yml`). 53 have a kept term named for the disease; the review's claim that the
  preset lacks Alzheimer's disease, asthma or schizophrenia is refuted (ClinVar, Jensen and HPO terms remain), but
  their large DisGeNET versions are removed. Type 2 diabetes, Huntington disease and atherosclerosis have no kept
  term. A cap of 1,000 would give 55, 2,000 gives 56. The JensenLab DISEASES filtered downloads are not a substitute
  (non-redundant, assigned to the most specific disease). Three Jensen experimental depression terms have exactly
  1,001 genes, probably an upstream cap; all three are removed as too large.
- **Changed.** Acceptance list, its unit test (`tests/config/test_disease_acceptance.py`) and the measurement
  scripts. No package code, no output change.
- **For the author.** Whether to raise the disease size limit (option comes with B5).
- **Not evaluated.** Open Targets, the DISEASES full downloads, GWAS Catalog with a p-value rule, OMIM, Orphanet.

## C2, C3, C4, C10: QC that says what happened

- **Measured.** All five presets on both targets rebuilt with A1 to C10
  ([changes_a1_to_c10/](changes_a1_to_c10/): `status_changes.tsv` and `kept_changes.tsv` against the baseline). All
  invariants hold. On v47, the members previously called `not_in_output_genes` split into
  `not_in_primary_assembly` (pathways 910, disease_phenotype 745), `locus_without_gene_id` (disease_phenotype 2,176:
  IGH, TRA, UGT1A, ERVK loci) and `not_in_target` (pathways 37, disease_phenotype 34). Warnings files were empty in
  all ten baseline builds; now pathways v47 has one real warning (PRAMEF22, ENSG00000293551, newer than GENCODE v47)
  and the alternate-haplotype IDs behind the old 709-line warning are one informational log line.
- **Changed.** `MappingStatus.NOT_IN_TARGET`; `resolver.target_miss_reason`; `HgncMaps.alt_locus` from HGNC's
  `location`; `mapping_summary` counts unique pairs (schema 4); `alien.diagnostics` (`warn`, `collect`) used by
  sources, resources and reports. Test `test_r527_qc_honesty.py`; golden fixture gains ALTL1 and CLUS1. The 0.1.x
  equivalence test maps the new reasons back to `not_in_output_genes`.
- **Outputs.** GMTs unchanged by these items (the GMT changes in `changes_a1_to_c10` come from A1, A2b and A2c).
- **Not changed.** `ensembl_archive.unresolved_print_limit` still exists; the examples now log at debug level.

## A4: rescue precision

- **Measured.** [a4_rescue_precision/](a4_rescue_precision/README.md): 608 sampled tokens across 11 statuses, 237
  judged by hand. Every status has precision 1.00 (lower bound 0.84 or better where at least 20 tokens) except HGNC
  aliases in DisGeNET: 4-character alias matches 4 right in 19, longer ones 7 in 7.
- **Changed.** `min_alias_length` 4 → 5 (text-mined tags only); `TRNA` removed from the mitochondrial table; new
  `protein_coding_tiebreak` with status `hgnc_protein_coding_tiebreak`. Test `test_r528_rescue_precision.py`.
- **Outputs (v47).** disease_phenotype: DisGeNET −109 alias, −15 mitochondrial, +7 tie-break memberships.
  cell_line_signatures: +455 DepMap and +23 CCLE tie-break memberships; one DepMap term passes 500 genes and is
  removed (1,871 → 1,870 terms).
- **Not changed.** NCBI synonym rescue (20/20 right); no new spreadsheet-date forms (`1-Dec` would map to the wrong
  gene); `short_alias_source_tags` (ClinVar and GWAS Catalog have no alias matches, CCLE and NCI-60 aliases are
  right).
- **Uncertain.** Hand judgements rest on term names; ALL1 → KMT2A and ZASP → LDB3 (41 right memberships) are lost
  with the 5-character rule; a curated allow list would recover them.

## B1: redundancy

- **Measured.** [b1_redundancy/](b1_redundancy/README.md): nine rules on every preset. The effective number of
  independent pathway sets (participation ratio) moves only from 2,341 to at most 2,616 under any rule that keeps
  specific terms; overlap ≥ 0.9 with size ratio ≥ 0.5 keeps 5,573 of 7,762 pathway terms and 27 of its 30 largest
  clusters are sensible parent/child merges; Jaccard 0.5 single linkage chains unrelated pathways.
- **Changed.** Options `overlap_cutoff`, `min_size_ratio`, `scope`; columns `jaccard_to_representative`,
  `overlap_to_representative` in `removed_terms_redundancy`; method note states what the step guarantees and points
  to test-time decorrelation. Tests `tests/filtering/test_overlap_rule.py`; the 0.1.x redundancy equivalence test
  ignores the two new columns. Benchmark: 50,000 terms in 2.4 s, 0.52 GB.
- **Outputs.** Only the two new columns (defaults unchanged).
- **For the author.** Whether a bundled preset should use the overlap rule (pathways would keep 5,573 terms instead
  of 7,690).

## C8 and C6: upstream identifiers and a labels table

- **Measured.** All presets rebuilt (v47): every kept MSigDB term has an upstream ID: GOBP 5,236, GOMF 1,148 and
  GOCC 691 GO IDs; HPO 4,098 HP IDs; Reactome 1,386 R-HSA IDs; WikiPathways 763 WP IDs (one uses its M-number);
  KEGG MEDICUS 254 N-numbers; Hallmark, C6, C9 and 3CA their M-numbers. Enrichr terms have none (Enrichr does not
  publish them). GMT contents unchanged.
- **Changed.** Canonical columns `external_id`, `external_url`, `pmid`; `term_manifest` gains them and
  `description`; `metadata/term_labels.tsv`; `outputs.gmt_description`. MSigDB normalized caches carry a
  `normalize_version` key so they are rebuilt from the parsed RDS caches without re-reading RDS files. Golden
  fixture: its MSigDB-like table has `gs_id`, `gs_exact_source` and `gs_pmid`.
- **For the author.** The default GMT description stays `key_value`; `name` or `external_id` may suit downstream
  tools better.

## A3: source Ensembl IDs against HGNC

- **Measured.** [a3_source_ensembl/](a3_source_ensembl/README.md): 78 symbol/source-ID pairs, 1,617 memberships
  (0.04-0.24% of directly mapped MSigDB memberships per collection). In every pair checked the source ID is a chrY
  pseudoautosomal copy, a readthrough or a neighbouring gene; HGNC's ID is the measured gene. The review's
  *suspected* precedence risk is confirmed, but small.
- **Changed.** `prefer_hgnc_over_source_ensembl` (default `true`); `metadata/source_ensembl_disagreements.tsv.gz`.
  Test `test_r529_source_ensembl_disagreement.py`; the 0.1.x equivalence test switches the rule off.
- **Outputs (v47).** pathways 7,690 → 7,688 terms, −456 memberships, −31 genes; function_location 1,839 → 1,838;
  disease_phenotype 11,831 → 11,829; cancer_programs 60 memberships move.
- **Outputs (v29), found in the full rebuild.** Much larger: pathways 7,723 → 7,690 terms and 18,594 → 17,365 genes,
  because MSigDB Reactome lists alternate-haplotype copies that the recount3 v29 list contains; those memberships now
  map to the primary gene. See the addendum in [a3_source_ensembl/](a3_source_ensembl/README.md). This was missed when
  A3 was first recorded.

## A5: pseudoautosomal ID spellings

- **Changed.** `ensembl_stable_id` maps the pre-v25 `ENSGR…` spelling to the gene's `ENSG0…` ID; the usage guide
  states how PAR copies collapse. Test `test_r530_par_ids.py`. No output change on the bundled presets.

## A6: mapped fraction per term

- **Measured.** [a6_mapped_fraction/](a6_mapped_fraction/README.md): 13 kept terms on v47 and 12 on v29 below 0.8,
  none below 0.5.
- **Changed.** `mapped_fraction` in `term_manifest`; `filtering.min_mapped_fraction` (off) with removal reason
  `low_mapped_fraction`. Test `test_r531_mapped_fraction.py`.
- **Outputs.** One new column.

## A7: namespace symmetry

- **Measured.** [a7_namespace_symmetry/](a7_namespace_symmetry/README.md): between the v47 and v29 namespaces of one
  build at most 5 kept terms and 5 redundancy decisions differ (pathways, disease_phenotype).
- **Not changed.** No `reference_namespace` option: divergence is rare.

## B1d: name groups

- **Measured.** [b1d_name_groups/](b1d_name_groups/README.md): 2,218 name groups among kept disease terms, median
  cross-source Jaccard 0.18; pathways 100 groups, 0.14; the 16 cell lines named in both CCLE and NCI-60, 0.01.
- **Changed.** `name_group` in `term_manifest`; `model.name_key`. Test `test_r532_name_groups.py`.
- **Not changed.** No per-name deduplication: same-named terms are different sets.

## B1e and B4: hubs, biotypes, common essentials, cell-line content

- **Measured.** [b1e_gene_views/](b1e_gene_views/README.md): hub genes per source; protein-coding share (CCLE median
  0.90, a few dozen miRNA-heavy GO and Reactome terms below 0.5); in DepMap 462 genes in ≥ 25% of kept lines carry
  45% of memberships. Lineage-level dependency sets are unstable (0 genes for lung from 87 lines, 347 for salivary
  gland from 2) and are not adopted.
- **Changed.** `qc/gene_frequency.tsv.gz`, `protein_coding_fraction`, `filtering.gene_biotypes`,
  `filtering.isolate_common_genes` (common-gene term exempt from the upper size limit); cell_line_signatures preset
  isolates DepMap genes in ≥ 25% of lines. Tests `test_r533_gene_views.py`. Review script exempts common-gene terms
  from the size invariant.
- **Outputs.** cell_line_signatures (opt-in): 1,870 → 2,122 terms, 478,525 → 410,400 memberships. Other presets: new
  columns and table only.

## B5: size limits per family, family names

- **Measured.** [b5_size_limits/](b5_size_limits/README.md): 95% of terms have ≤ 407 genes before mapping; the
  upper limit 500 removes 1,220 of 36,187 terms (3.4%), the lower limit 10 removes 9,892 (27%).
- **Changed.** `filtering.max_size_by_family` replaces `max_size_disease`/`max_size_cancer` (deprecated aliases);
  family `cancer_dependency_state` renamed `cancer_program` (deprecated alias); `Family.CELL_LINE_SIGNATURE`.
  Test `test_r534_family_size_limits.py`.
- **Outputs.** GMT contents unchanged (cancer_programs and disease_phenotype rebuilt and compared);
  `term_manifest.family` reads `cancer_program` in cancer_programs. Defaults 10 and 500 kept.

## B2: source documentation and pinning

- **Changed.** `docs/sources.md` generated from the presets (test fails when stale), with MSigDB licence terms
  (CC BY 4.0; KEGG MEDICUS CC BY-SA 4.0, per the MSigDB licence page) and Enrichr libraries marked as unverified
  upstream licences. MSigDB 2026.1 sha256 added. Enrichr `sha256` pin and an unversioned-library warning
  (DisGeNET, DepMap in the bundled presets). Test `test_r535_enrichr_pinning.py`.
- **Outputs.** None.
- **For the author.** The licence of each Enrichr upstream (DisGeNET in particular) is not verified here.

## B3: curated lists

- **Changed.** Broad-disease patterns, exclusion rules, source priority, missing-value tokens and legacy
  mitochondrial symbols moved to `src/alien/config/defaults/*.yml` (values identical). Exclusion records in
  [exclusions/](exclusions/README.md); `tests/config/test_curated_lists.py` fails on dead patterns and on recorded
  terms a rule no longer removes. One shadowed pattern (`^experimental organism `) removed.
- **Measured.** 512 terms excluded (pathways 350, disease_phenotype 162); pathogen pattern reviewed, two borderline
  WikiPathways terms left for the author.
- **Outputs.** None (exclusions unchanged on all presets).
- **Not done here.** Drift detection on new upstream names needs the nightly all-preset build (F).

## C7: collision renames

- **Measured.** One term-ID collision in the bundled presets (DisGeNET `beta Thalassemia` and `beta^+^ Thalassemia`),
  renamed as before.
- **Fixed.** `_renamed_ids` looked up hashes by index label and compared all identities pairwise; it now groups by
  term ID. Same IDs on a randomized 100-identity check. Test `test_r536_collision_renames.py`.
- **Not changed.** Suffixing every member of a colliding group would rename the one bundled collision; the rule is
  kept, its limit (an upstream identity that sorts first takes the bare ID) documented and tested.
- **Outputs.** None.

## C11: builds write their lock

- **Changed.** `metadata/alien.lock.json` in every output (full and minimal modes): resources and resolutions the
  build used. Test `test_r537_build_writes_lock.py`.
- **Checked.** disease_phenotype built offline without a lock, rebuilt `--frozen` from its own output lock: GMTs
  identical to each other and to the B5 build (13 resources, 5 Enrichr resolutions).
- **Also.** An unfrozen build given `--lock` writes that file; an unfrozen build that chooses an Enrichr library by
  pattern warns, naming it (qc/warnings.txt).
- **Outputs.** One new file; GMTs unchanged.

## C5: slimmer full mode

- **Measured.** pathways full output: 31 files, 18.1 MB before; 24 files, 14.4 MB after (8 header-only tables now
  listed in `MANIFEST.json` `empty_tables`, HGNC copy no longer written). GMTs identical; `alien verify` and the
  review invariants pass.
- **Changed.** `outputs.copy_resources` (default false) for `gene_symbol_master.tsv.gz`; header-only tables left out
  in every mode. Test `test_r538_slim_full_mode.py`.
- **Not changed.** `gene_mapping_<target>.tsv.gz` (1.7 MB) stays: it carries derived fallback and output-gene rows and
  is the target ID universe the invariants check GMT IDs against.

## C1: build report

- **Changed.** `qc/report.md` in full and minimal outputs, rendered by `alien.reports.report_md` from the tables the
  build already wrote; each section names its table. disease_phenotype: 105 lines. Test `tests/reports/test_report_md.py`.
- **Outputs.** One new file; nothing else changes.

## C9: term IDs and display names (evaluated, not changed)

- **Measured.** [c9_term_ids/](c9_term_ids/README.md): dropping the repeated MSigDB prefix changes 13,622 IDs, keeps
  them unique, and shortens the median ID by 3 characters (48 → 45).
- **Not changed.** IDs stay as they are: the gain is small and every downstream join would break. Needs the author's
  decision; display names in sentence case need upstream ontology names that MSigDB does not ship.

## D1: location-independent outputs

- **Changed.** `alien.paths.PathRoots` rewrites paths under the config and source directories as `${config_dir}/…`
  and `${source_dir}/…` in the effective config, path columns (`source_gtf`, `source_path`) and provenance; roots
  recorded once in provenance (`path_roots`). Test `test_r539_location_independent.py`: the golden fixture built in
  two directories differs only in `source_provenance.json` and its manifest entry.
- **Outputs.** Path strings in metadata change form; GMTs unchanged.

## D2: frozen builds verify extracted MSigDB files

- **Changed.** Builds pin the extracted RDS files they read (`msigdb:<archive>:<file>`, scope `extracted`); a frozen
  build verifies them even when the archive was deleted. Locks written before this are accepted while the archive is
  present. Test `test_r540_frozen_msigdb.py`.
- **Checked.** function_location: `alien fetch` adds the pins; a frozen build with the archive moved away passes and
  gives identical GMTs.
- **Outputs.** Lock files gain entries; GMTs unchanged.

## D3: stale staging and concurrent builds

- **Changed.** `outputs.output_lock` holds `.<outdir>.lock` for the whole build (a second build fails at once) and
  removes `.<outdir>.staging-*` directories older than an hour. `.previous-*` directories are left alone: they can
  hold the only copy of an earlier output after a crash mid-swap. Test `test_r541_output_lock.py`.
- **Outputs.** None.

## D4: downloads

- **Changed.** `alien fetch` prints a summary table of every pinned resource (function_location: 9 resources,
  including HGNC 17.1 MB, NCBI gene history 165 MB, GENCODE v47 GTF 59 MB, MSigDB 44 MB). Test
  `tests/project/test_fetch_summary.py`.
- **Resumable downloads.** An interrupted download keeps a partial file (one per URL, beside the destination) and
  the next attempt asks for the rest with an HTTP Range request, starting over when the server sends the whole file;
  a checksum failure deletes the partial file. Test `test_interrupted_download_resumes_with_a_range_request`; checked
  against the live HGNC server (resumed after 100,000 bytes, identical to the cached copy).
- **Not added: a second GENCODE location.** Checked from the Mac: the EBI host answers (and supports ranges), the
  former Sanger path returns 404, and Ensembl's own GTF is a different file. With no verified mirror, the list stays
  one URL; `annotation.url` lets a user point at an institutional copy.

## D4b: first-build time

- **Measured.** [d4b_first_build/](d4b_first_build/README.md): MSigDB C2 54 s and C5 144 s to parse with `rdata`
  (once per release); NCBI gene history 15 s.
- **Changed.** NCBI gene history is streamed once with a human-row filter: 4–5 s, identical maps.
- **Faster reader.** pyreadr reads every MSigDB file identically and 25-27 times faster (C5: 4 s instead of 109 s);
  used when installed via the optional `fast` extra, rdata otherwise. Test `tests/sources/test_rds_readers.py`.

## D5: lock-file semantics

- **Documented and tested** (`tests/pipeline/test_lock_semantics.py`, docs/usage.md): configs sharing one lock
  accumulate pins and each builds frozen from it; separate locks over one `source_dir` detect a cached file refreshed
  by another project and name the resource.
- **Outputs.** None.

## D6: nightly drift alarm

- **Changed.** `.github/workflows/nightly.yml` builds all five presets from live sources each night (fetch, frozen
  build, verify, review invariants, disease acceptance ≥ 53 of 56 for disease_phenotype) and compares each with the
  committed reference tables in [current/](current/) using `scripts/drift_check.py` (kept terms or memberships of a
  source moving more than 5%, a source appearing or disappearing, more than 10 new tokens among the 50 most frequent
  unmapped). A failed or drifting scheduled run opens or comments on one issue. Tests `tests/project/test_drift_check.py`.
- **Reference.** [current/](current/) and [current_v29/](current_v29/) are the review tables of all five presets built
  from this tree (every invariant holds on both targets); [current_vs_baseline/](current_vs_baseline/) compares them
  with the 0.2.0 baseline.
- **Not checked here.** The workflow has not run on GitHub yet (nothing is pushed).

## E3, E5, E6: structure, dead code, defaults

- **E3.** Modules over 400 lines split by pure moves: `config/schema.py` 487 → 235 (+ `config/filtering.py`,
  `config/mapping.py`, `config/families.py`), `schema.py` 475 → 301 (+ `output_files.py`), `mapping/project.py`
  433 → 339 (+ `mapping/rescues.py`), `mapping/resolver.py` 427 → 292 (+ `mapping/candidates.py`,
  `mapping/ncbi_rescue.py`). Generated docs unchanged; moved functions textually identical. Largest module now 372.
- **E5.** Unused `TABLES`/`ARCHIVE_COLUMNS` removed; [docs/deprecations.md](../deprecations.md) lists what goes in 0.3 and 0.4.
- **E6.** Default target GENCODE v49 → v47 (configs with no targets; presets unaffected); default outdir
  `results/alien_outputs`; presets drop `workers: 16` (disease_phenotype: 11.5 s with 1 or 8 workers).
- **For the author.** The default-target change alters the GMTs of user configs that relied on the v49 default.

## E1, E2, E4, E7, E9

- **E1.** `ResolutionStatus` enum for symbol resolution; a test checks every status is mapped, ambiguous or failed
  exactly once. NCBI rescue outcomes are an `NcbiStatus` enum built through one constructor that rejects any
  combination it does not list; a test checks that stages and outcomes cover it.
- **E2.** `SymbolOptions` is the only carrier of symbol options; `resolve_symbol(use_alias=, case_insensitive=)`
  warns until 0.3.
- **E4.** `SYMBOL_RULES` declares the chain (name, statuses, option, description); `docs/symbol_rules.md` is
  generated from it.
- **E7.** Plugin contract checked in full; `SourcePlugin` protocol; `examples/plugin` installed and tested in CI.
- **E9.** rdata's glue-constructor warning filtered at the call site.
- **Outputs.** None (golden outputs unchanged).

## E8: end-to-end benchmark

- **Measured.** [e8_benchmark/](e8_benchmark/README.md): 5 M synthetic memberships build in 60 s with 7.5 GB peak;
  redundancy (20 s) and report writing (14 s) are the largest stages; projection doubles memory.
- **Not changed.** No optimization: the presets are 10–100 times smaller.

## F: tests and CI

- **Property tests** (`tests/mapping/test_symbol_properties.py`): exact current symbol wins; later rescues never
  change a resolved token; idempotence; case-insensitive lookup of an upper-cased symbol. They found one real
  exception, kept on purpose: `TRNP` is an HGNC alias of TRNP1 but the legacy mitochondrial rule (which runs first)
  maps it to MT-TP, judged correct in A4.
- **Coverage.** Branch coverage on (94% overall, floor 90%); `scripts/check_module_coverage.py` holds every module in
  `mapping/` and `filtering/` at 98% or more, the plan's target (`tests/mapping/test_project_units.py` closed the
  last gaps in `project.py`).
- **CI.** Actions pinned by commit SHA; Dependabot for actions and pip; `pip-audit` job; release tests on the CI
  matrix; pre-commit ruff 0.17.6; example plugin installed and tested; every preset dry-runs in the unit suite and
  builds nightly (D6).
- **Mutation testing** (mutmut 3.10, once, in a scratch copy, not in CI) on `mapping/symbols.py` and
  `filtering/redundancy.py`: 955 mutants, 919 killed, 2 timeouts, 34 survived. The survivors showed untested
  results: a withdrawn-alias result whose symbol was never checked to be empty, the inclusive short-alias limit in
  case-insensitive lookup, candidates of case-insensitive and date results, the overlap rule's two thresholds, and the
  representative recorded by representative linkage. `tests/mapping/test_symbol_results.py` and
  `tests/filtering/test_redundancy_boundaries.py` kill 30 of them; the 4 left change only when `run_tasks` uses a
  process pool and its start method, not the result.
  Windows: supported (author's decision). `windows-latest` joins the CI and release test matrices, classifiers name
  Linux, macOS and Windows, and `PathRoots` writes forward slashes for Windows paths too (`tests/io/test_path_roots.py`).
  The first Windows run failed on test assumptions, not on ALIEN: a CRLF checkout of the golden fixtures (fixed with
  `.gitattributes`) and tests comparing machine paths with forward slashes. CI passes on Linux, macOS and Windows.

## G1: validation study

- **Equivalence** ([g1_equivalence/](g1_equivalence/README.md)): MSigDB collections match their source sets up to
  renames (all 81 one-for-one symbol swaps are HGNC successors) and the target annotation (1,588 of 1,620 missing
  Reactome IDs are alternate-haplotype copies).
- **Version sensitivity** ([g1_version_sensitivity/](g1_version_sensitivity/README.md)): pathways on v29/v39/v47:
  7,238 and 7,475 of 7,688 terms identical to v47.
- **Benefit** ([g1_benefit/](g1_benefit/README.md)): GSEABenchmarkeR GEO2KEGG, 38 datasets, 16 target KEGG
  pathways, fgsea on limma t. Target relative rank: msigdbr 0.345 (mean), ALIEN 0.343, raw Enrichr 0.386, ALIEN
  Enrichr 0.384; no pair differs more than two runs on identical sets (Wilcoxon p 0.25-0.92). ALIEN recovers 2-8
  renamed target genes in four pathways, without effect on rank. No measurable benefit.

## G2: examples (part)

- **Changed.** `strip_ensembl_version` in `examples/analysis/sex_contrast_common.R` also strips `_PAR_Y` (those IDs
  never matched the GMTs); the ranking already keeps one row per ID. Plot titles and leading-term labels come from
  `metadata/term_labels.tsv` when it is present (`load_term_labels`), with the old ID-parsing as the fallback.
- **Smoke test.** `tests/r/test_examples_smoke.R` sources the shared helpers and checks `_PAR_Y` stripping, GMT
  reading and labels from `term_labels.tsv` on the golden fixture's output; `tests/project/test_r_examples.py` runs it
  and parses every example script (skipped without Rscript; `ALIEN_RSCRIPT` points to one). It passes with R 4.6.2
  (miniforge env `r462`); CI installs R from apt for it.
- **Labels, universe, family-wise view.** Term names in tables and plots come from `term_labels.tsv` (source tag and
  upstream name); the acronym table, the HGNC gene-symbol restoration and their stop-word list are deleted (about 110
  lines). Each report states the tested universe (genes with at least `--min-count` reads in total and a finite Wald
  statistic) and adds a table of terms at FDR 0.05 within each collection and after one BH correction over all
  collections' tests. The smoke test covers both.
- **Reports regenerated** on this tree's builds (GENCODE v47 for GTEx thyroid, the recount3 v29 target for TCGA lung;
  R 4.4 with DESeq2, recount3, arrow and rsfgsea). Terms at FDR 0.05, 0.2.0 GMTs -> now: GTEx pathways 278 -> 247,
  disease/phenotype 394 -> 290, function/location 25 -> 26; TCGA pathways 1,186 -> 1,184, disease/phenotype 606 -> 599,
  function/location 224 -> 270, cancer programmes 184 -> 162. The leading immune (female) and E2F, cilium and Y-linked
  (male) signals are unchanged; the drop in GTEx disease terms follows the smaller disease preset (B1, B3).
- **Two more fixes found by running them.** A 2 GB download timed out under R's 60 s default and the partial file was
  reused as input on the next run; downloads now go through a `.part` file with a one-hour timeout. Without the
  acronym tables MSigDB terms showed raw names (`GOBP_...`) and no source; names now come from `term_labels.tsv`
  (the upstream description where it is the same name properly cased, else the name without its collection prefix).

## G3, G4, G5: method note, citation, README

- **G3.** The method note gives the mapping chain as a table (order, status, measured precision, link) and a
  limitations section.
- **G4.** docs/usage.md explains how to cite a build (ALIEN version, lock sha256, manifest sha256). The Zenodo DOI
  and ORCID for `CITATION.cff` are not added: they must come from the author.
- **G5.** README: exact reproducibility statement, Python 3.12+ at the install line, link to docs/sources.md, and a
  Validation section with the conclusions, including what was not shown.

## Large-scale plan, C1: DisGeNET from the scored v7.0 release

- **Baseline.** All five presets rebuilt on both targets from `1b1b22a`: the ten GMTs equal the reviewed builds byte for
  byte.
- **Measured.** [c1_disgenet/](c1_disgenet/): twelve rules against the earlier preset on both targets, the tie rules at
  the cap, and gene IDs against symbols. Every rule covers 56 of 56 acceptance-list diseases (53 before).
- **Changed.** Source types `disgenet` and `disgenet_sqlite`; members listed by NCBI Gene ID (status
  `direct_ncbi_gene_id`); the derived pair table in `third_party/disgenet` under CC BY-NC-SA 4.0, kept out of the
  wheel and the sdist; a licence notice in `qc/report.md` for builds with DisGeNET terms.
- **Decision (author).** `disease_phenotype` uses score ≥ 0.05 with at most 300 genes per disease, keeps group terms, and
  takes the `DISGENET__<CUI>` IDs. The old configuration is the preset `disease_phenotype_enrichr`; its GMTs equal the
  former default byte for byte on both targets. [current/](current/) and [current_v29/](current_v29/) hold both. The
  nightly check now asks for 56 of 56 diseases.
- **Term IDs.** 8,985 of the 9,828 old DisGeNET IDs have a new one by name (`third_party/disgenet/enrichr_term_ids.tsv`).
- **Example reports** regenerated with the new disease collection (same samples, ranks and seed; the other collections
  are unchanged). Disease terms at FDR 0.05: GTEx thyroid 290 of 11,795 -> 270 of 7,929; TCGA lung 599 of 11,820 -> 411
  of 7,936. Among the DisGeNET terms: 127 of 5,628 -> 58 of 1,759 and 274 of 5,652 -> 112 of 1,765. Large sets for common
  autoimmune diseases, which the size limit used to remove, now lead (rheumatoid arthritis, multiple sclerosis, type 1
  diabetes). This shows what the new sets do in two contrasts; it does not show that they are better.
- **Licence.** DisGeNET v7.0 is CC BY-NC-SA 4.0. The author confirmed that disease identifiers and names can be
  redistributed; the directory's README carries the UMLS notice.
- **Uncertain.** Effect on enrichment results; the data end in early 2020.

## Nightly builds: memory of the MSigDB reader

- **Measured.** Every nightly since the first (2026-12-09) lost pathways, function_location and disease_phenotype in
  `alien fetch` when the runner shut down. rdata runs out of memory at 14 GB on MSigDB's C5 file on Linux; the runner
  has 16 GB ([d4b_first_build](d4b_first_build/README.md)).
- **Changed.** `alien.io.rds`, a streaming reader for MSigDB's layout: 10 s and 1.2 GB for C5. Tables are identical for
  all 18 files of the release. The unreleased `fast` extra is removed. A download that breaks off is now resumed in the
  same run: the first nightly with the new reader lost function_location to a dropped GENCODE transfer.
- **Outputs.** None.

## A measured universe, and one term list for several cohorts

- **Measured.** On the TCGA lung example, 305 of 7,690 pathway terms and 307 of 7,938 disease terms fall below 10 genes
  among the genes with baseMean ≥ 10. Between GENCODE v29, v39 and v47 up to 6 terms per preset are not shared
  ([a1_term_set](a1_term_set/README.md)).
- **Changed.** `alien subset` and `alien.load().restrict()`; `qc/universe_sensitivity.tsv.gz` and a summary in the
  report; `filtering.decision_namespace` and `--terms-from`. With one decision all 17,865 terms are shared by the three
  annotations, four of them with 9 genes in v29.
- **Not changed.** Default filtering: each namespace still decides for itself, and GMTs are byte-identical.

## Overlap between terms shipped as data

- **Measured.** Eight cluster rules with five representative orders on the four default presets
  ([b2_clusters](b2_clusters/README.md)). Effective number of terms (participation ratio): 2,339 of 7,688 in pathways,
  2,173 of 7,940 in disease_phenotype.
- **Changed.** `metadata/term_similarity.parquet` (0.7 MB for pathways), `metadata/term_clusters.tsv.gz` and
  `qc/multiplicity.tsv`, under a second per preset.
- **Not changed.** No term is removed. A slim list is not a default: the only level that is small enough groups terms
  by gene overlap that their names do not reflect.

## Forms a pipeline can load

- **Changed.** `metadata/memberships.parquet`, `universe_<target>.txt` and `genes_in_terms_<namespace>.txt` in every full
  build; opt-in `outputs.split_by` and `outputs.slim`; `alien.load()` with `terms()`, `frame()`, `representatives()`.
- **Not changed.** The combined GMTs, and what `--output-mode minimal` and `gmt` leave out.

## Names, identifiers and relations

- **Measured.** Coverage per source and the split of GWAS Catalog traits ([d1_names](d1_names/README.md)).
- **Changed.** `display_name`, `external_id` and `trait_category` from pinned ontology releases;
  `metadata/term_relations.tsv.gz` and `metadata/unmatched_term_names.tsv`; `trait_categories` in `exclude_terms` rules;
  `evidence_type`, `direction`, `pair_id`, `name_group_min_jaccard` and `hub_fraction` columns.
- **Not changed.** GMTs (byte-identical on all presets) and term IDs. The 855 GWAS terms that are not about a disease
  alone or in part stay in the preset, pending the author. No separate compact-identifier column: `external_id` already is
  one, unique within each MSigDB source.
- **Uncertain.** Names are only as current as the releases MSigDB used.

## Symbol and NCBI Gene ID namespaces

- **Measured.** Against MSigDB's own columns ([e1_gene_ids](e1_gene_ids/README.md)): 99.98% of NCBI Gene ID memberships
  and 99.8% of symbol memberships are shared; the symbol differences are renames.
- **Changed.** `targets[].type: hgnc_symbol | ncbi_gene`, using the existing mapping chain.
- **Not changed.** Presets still write GENCODE v47 only; whether they write all three is the author's choice.

## Presets and namespaces in one command; version of development builds

- **Measured.** `alien build-all` for the four default presets by GENCODE v47, HGNC symbols and NCBI Gene IDs: 53 s and
  5.5 GB peak resident memory on an M-series Mac with a warm source cache. All three namespaces keep the same 17,865
  terms.
- **Changed.** The command, `builds.tsv`, and the revision of a development tree in `qc/report.md` and `MANIFEST.json`.
- **Not changed.** Projection memory: it stays well under what the benchmark reached at 5 million memberships. The layout
  is `<preset>/gmt/<namespace>.gmt`, not one directory per namespace, so tables shared by the namespaces are written once.

## Evidence for open decisions

- **Measured.** DisGeNET phenotypes against HPO, consensus disease sets and size limits ([decisions](decisions/README.md));
  candidate collections ([f_candidate_collections](f_candidate_collections/README.md)); the same contrast in two cohorts
  ([h2_reproducibility](h2_reproducibility/README.md)); the GEO2KEGG benchmark for NCBI Gene IDs and cluster
  representatives ([h3_geo2kegg](h3_geo2kegg/README.md)).
- **Changed.** Nothing in the outputs. `name_group` now joins possessive names spelled with and without an apostrophe.
- **Not changed.** Minimum size 10, both DisGeNET phenotypes and HPO, no consensus collection, no new collection. Further
  scored disease sources (Open Targets, DISEASES, Orphanet) were not evaluated: the acceptance list is already complete.

## Covariate scaling in the example contrasts

- **Bug.** The examples gave DESeq2 numeric covariates in their own units (ischemic time up to 1,655 minutes, RNA
  integrity, age). DESeq2 1.46.0 misfits genes on such a design and reports convergence. XIST in GTEx thyroid got a
  log2 change of 8.06 with a statistic of 19.9, instead of 10.88 and 105.9.
- **Measured.** After centring and scaling, 301 GTEx genes and 702 TCGA genes change their Wald statistic by more than 1.
  Genes at FDR 0.05: GTEx 4,866 -> 5,128, TCGA lung 7,677 -> 8,174. rsdeseq2 0.10.1, an independent implementation, now
  gives the same 5,128 GTEx genes and 8,158 of the 8,174 TCGA genes. Terms at FDR 0.05: GTEx pathways 247 -> 177, disease
  270 -> 170, function 26 -> 18; TCGA pathways 1,184 -> 1,059, disease 411 -> 385, function 270 -> 235, cancer
  programmes 162 -> 183.
- **Changed.** Both scripts scale numeric covariates (`standardize`), record it in the run summary, so older cached
  tables are refitted, and the reports are regenerated. The two-cohort comparison
  ([h2_reproducibility](h2_reproducibility/README.md)) was rerun; its reading is the same.
- **Not changed.** No GMT, no package code. The counts of terms given for these examples in earlier sections used the
  unscaled covariates.

## Label permutation in the example contrasts

- **Measured.** 200 shuffles of the sex labels per cohort, each refitted with rsdeseq2
  ([b4_calibration](b4_calibration/README.md)). Preranked FDR 0.05 is passed by 14.5% of pathway terms in GTEx thyroid
  and 6.5% in TCGA lung when labels are random. Tested against its own shuffled scores, a preset gives any term in 3.5 to
  6.5% of shuffles.
- **Bug.** The TCGA example treated 998 samples of 971 patients as independent.
- **Changed.** Both reports lead with the label-permutation result. Terms at FDR 0.05, preranked -> label permutation:
  GTEx pathways 175 -> 0, disease 167 -> 3, function 17 -> 0; TCGA pathways 1,191 -> 0, disease 482 -> 1, function
  230 -> 0, cancer programmes 206 -> 0. The TCGA example uses 930 patients and adjusts for smoking, stage and tumour nuclei.
  Immune genes as a group remain higher in female lung tumours, p 0.02
  ([tcga_sex_immune](tcga_sex_immune/README.md)); [h2_reproducibility](h2_reproducibility/README.md) was rerun.
- **Not changed.** No GMT, no package code, no default. The test needs sample-level data, so it is an example script and
  not part of `alien`.

## Summary of GMT-changing defaults

See [DEFAULT_CHANGES.md](DEFAULT_CHANGES.md): ten defaults, with before and after counts per preset and target.
