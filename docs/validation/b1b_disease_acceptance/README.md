# B1b: does the disease preset contain the diseases people look for?

**Acceptance list.** [tests/fixtures/disease_acceptance.yml](../../../tests/fixtures/disease_acceptance.yml): 56 common
diseases in seven areas (metabolic, neurological, psychiatric, immune, cardiovascular, cancer, other), each with the
names a term for the disease itself may carry (for example "Diabetes Mellitus, Non-Insulin-Dependent" or "Type 2
Diabetes"). Subtypes do not count.

**Method.** `scripts/validation/b1b_acceptance.py` on the disease_phenotype build (GENCODE v47, after A1 to B1c):
[acceptance.tsv](acceptance.tsv) lists, per disease, the kept terms that name it and every removed one with its
size and reason. [alternatives.tsv](alternatives.tsv) simulates other size rules on the term manifest (a term
removed only as too large counts as kept when the rule allows its size; redundancy is not re-run, so the counts are
upper bounds). `scripts/validation/b1b_scored_sources.py` reads the scored JensenLab DISEASES downloads.

**Result: the review's claim (O2) is partly refuted.** 53 of 56 diseases have a kept term named for the disease.
The large text-mined DisGeNET terms for Alzheimer's disease, Parkinson disease, schizophrenia, asthma, rheumatoid
arthritis, Crohn disease, multiple sclerosis, obesity, breast and colorectal cancer are removed as too large, but
each of these diseases is still present through ClinVar, GWAS Catalog, Jensen or HPO (for example Alzheimer
disease: ClinVar 12 genes, HPO 10; asthma: Jensen experimental 114, HPO 176; schizophrenia: ClinVar 14, Jensen
curated 16, HPO 60). What the preset loses is the large evidence-rich version of a common disease, not the disease.

Three diseases have no kept term at all, each because every candidate is too large:

| Disease | Candidates (genes after mapping) |
|---|---|
| type 2 diabetes | DisGeNET 1,645; GWAS Catalog 588 |
| Huntington disease | DisGeNET 618 |
| atherosclerosis | DisGeNET 1,116 (Jensen curated has 8, below the minimum of 10) |

| Size rule | Diseases with a term (of 56) |
|---|---|
| current: 500 for every family | 53 |
| 1,000 | 55 |
| 2,000 | 56 |
| 2,000 except DisGeNET (500) | 54 |
| no upper limit (for example a separate GMT of too-large terms) | 56 |

**Scored sources.** The JensenLab DISEASES "filtered" downloads (CC BY 4.0) keep only non-redundant associations,
assigned to the most specific disease: type 2 diabetes has 2 text-mined genes there, Huntington disease 44 at
confidence 2 and 4 at confidence 3. Their per-disease sets are tiny at useful confidence (text mining at confidence
3: median 2 genes, 165 diseases between 10 and 500 genes; [scored_size_by_threshold.tsv](scored_size_by_threshold.tsv)).
They do not represent parent diseases and are no replacement for the large flattened sets. The "full" downloads
(propagated to parent diseases) and Open Targets associations were not evaluated here: they are several hundred MB
to several GB and were not fetched. GWAS Catalog with a p-value rule and OMIM or Orphanet were not evaluated either.

**Jensen terms of exactly 1,001 genes.** In `Jensen_DISEASES_Experimental_2025` exactly three terms have 1,001
genes: MAJOR DEPRESSIVE DISORDER, DEPRESSIVE DISORDER and MELANCHOLIC DEPRESSION; no other term has between 990 and
1,010 ([enrichr_size_caps.tsv](enrichr_size_caps.tsv)). The experiments channel is TIGA (GWAS-derived), and a parent,
a child and a subtype sharing one round size points to an upstream cap: these lists are probably truncated. All
three are removed as too large, so nothing truncated reaches the GMT.

**Decision.** No default changes. The size limit decides what the disease collection is, so it is the author's
call; the numbers above are the evidence. `filtering.max_size_by_family` (B5) lets a project raise the disease
limit without touching the other families. A nightly check compares the acceptance count with this baseline (53).

**Uncertain.** The name patterns decide what counts as "the disease itself"; a term named "Depression" is accepted
for major depressive disorder. The simulated alternatives ignore redundancy removal.
