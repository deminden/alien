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
