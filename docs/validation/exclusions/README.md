# B3: exclusion records

**Method.** `scripts/validation/b3_exclusions.py` on the five GENCODE v47 preset builds. The curated lists live in
`src/alien/config/defaults/*.yml`, each entry beside its reason.

- [excluded_terms.tsv](excluded_terms.tsv): the 512 terms removed by an exclusion rule or a broad-disease pattern,
  with the rule and the first pattern matching the name.
- [patterns.tsv](patterns.tsv): terms removed per pattern.
- [pathogen_terms.tsv](pathogen_terms.tsv): the pathogen rule's matches with the matched word.

**Per rule.** pathways: `kegg_medicus_variant_and_pathogen` 254, `pathogen_specific_pathways` 96.
disease_phenotype: broad-disease patterns 95, `hpo_modifiers` 45, `experimental_disease_models` 22.
function_location, cancer_programs and cell_line_signatures: none. `disgenet_group_terms` is off by default.

**Dead patterns.** Six broad-disease patterns remove nothing from the bundled presets; all are spelling or number
variants of patterns that do (`^diseases$`, `^malignant neoplasm$`, `^tumor$`, `^tumour$`, `^genetic disorder$`,
and the chronic/acute/susceptibility group). They stay for user libraries and are listed as variants in
`tests/config/test_curated_lists.py`. `^experimental organism ` was shadowed by `\bexperimental\b` and is removed
(no change in what is excluded).

**Pathogen pattern review.** 96 Reactome and WikiPathways terms; the matched words are SARS-CoV-1/2 and COVID-19
(50), HIV (15), dengue (7), Listeria, HCMV (3 each), Leishmania, influenza, coronavirus (2 each) and single terms for
12 others. Every match names a pathogen or its toxin; no word matched inside an unrelated name. Two matches describe
mostly host biology and are borderline: `WP_HEPATITIS_C_AND_HEPATOCELLULAR_CARCINOMA` (HCV-driven liver cancer) and
`WP_INTERFERON_SIGNALING_IN_TUBERCULOSIS`. They are kept excluded, consistent with the rule's description, and left
for the author to judge. 19 of the 49 alternatives in the pattern match no term name in the pathways build (for
example ZIKA, MALARIA, LEGIONELLA, HELICOBACTER); they name pathogens with pathways in other releases and in KEGG, and are kept.

**Tests.** `tests/config/test_curated_lists.py` checks every pattern against the recorded names
(`tests/fixtures/real/excluded_names.tsv`): a pattern that removes nothing fails unless it is a listed variant, and
a recorded term its rule no longer removes fails. New upstream names matching a rule (drift) need fresh builds and
are left to the nightly all-preset build (F).
