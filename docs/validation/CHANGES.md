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
