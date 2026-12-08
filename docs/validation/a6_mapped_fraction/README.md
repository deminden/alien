# A6: term-level completeness

**Question.** A term keeps its place however many members it lost in mapping. How many kept terms are incomplete,
and should incomplete ones be removed?

**Method.** `term_loss_below_0.8.tsv` from `scripts/review_outputs.py` on all presets after A1 to A3, both targets.

**Result.** Mapping loses little: 13 kept terms on GENCODE v47 and 12 on v29 kept less than 80% of their source
members (12 DisGeNET terms, one GO BP term on v47), and none less than 50%. The DisGeNET ones lost text-mined
locus and withdrawn symbols (A2c, A4).

**Decision.** `term_manifest` reports `mapped_fraction` (mapped genes / distinct source members; above 1 when one
member yields several genes). `filtering.min_mapped_fraction` removes terms below a threshold with the reason
`low_mapped_fraction`; it is off by default because no term in the bundled presets falls below 0.5 and the
handful below 0.8 are small text-mined sets whose loss is audited.
