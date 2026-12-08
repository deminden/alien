# B1: what the redundancy step is for

**Question.** At Jaccard 0.85 with single linkage, 0.2.0 removes 72 of 7,762 pathway terms while 86% of the kept
terms are nested in or contain another kept term. What do other rules do, and which should a user rely on?

**Method.** `scripts/validation/b1_redundancy.py` takes the size-filtered terms of each preset (GENCODE v47, after
A1 to A4), computes every overlapping pair with sparse products (so containment is visible) and simulates each rule
with ALIEN's representative order (source priority, then larger size, then names without a generic prefix, then
shorter name). [rules.tsv](rules.tsv) has, per preset and rule: terms kept, genes still covered, kept pairs and
terms still fully nested (overlap coefficient 1), and the participation ratio (sum λ)² / sum λ² of the kept terms'
Jaccard matrix, an effective number of independent sets. `clusters_<preset>_<family>_<rule>.tsv` lists the 30
largest groups of removed terms per representative.

**Result (pathways; the other presets follow the same pattern, cell-line and cancer sets hardly overlap).**

| Rule | Kept (of 7,762) | Genes covered | Kept terms still nested | Participation ratio |
|---|---|---|---|---|
| Jaccard > 0.85, single linkage (default) | 7,690 | 17,376 | 6,626 | 2,341 |
| Jaccard > 0.7, single | 6,515 | 17,368 | 5,405 | 2,616 |
| Jaccard > 0.5, single | 4,535 | 17,323 | 3,323 | 2,541 |
| Jaccard > 0.5, representative | 5,355 | 17,359 | 4,211 | 2,616 |
| overlap ≥ 0.9 and size ratio ≥ 0.5, representative | 5,573 | 17,371 | 4,400 | 2,504 |
| overlap ≥ 0.9 and size ratio ≥ 0.2, representative | 3,918 | 17,363 | 2,531 | 2,180 |
| overlap ≥ 0.95, any size ratio, representative | 2,193 | 17,321 | 0 | 1,280 |
| Jaccard > 0.5, across sources only, representative | 7,565 | 17,371 | 6,534 | 2,321 |

- *Effective number of sets.* Removing up to 2,200 near-copies barely moves the participation ratio (2,341 →
  2,616): the dependence among pathway terms is spread through the whole collection, not concentrated in duplicate
  pairs. Only removing every nested term (overlap ≥ 0.95) lowers it, to 1,280, and that rule keeps the larger parent
  and drops the specific child (the representative order prefers the larger term), which loses most of GO's
  specific terms.
- *Hand check of the 30 largest clusters.* Single linkage at Jaccard 0.5 chains unrelated pathways (Transcriptional
  regulation by RUNX1 absorbs ABC transporters and the 26S proteasome through shared histone and proteasome genes).
  Representative linkage at Jaccard 0.5 is mostly sensible but merges RNA polymerase I transcription with
  androgen-receptor-regulated KLK2/KLK3 transcription, and on the disease side retinal hamartoma with elevated
  urinary catecholamines. The overlap rule at 0.9 with size ratio 0.5 gave 27 of 30 clusters that are a parent
  with its near-identical children or regulators (cytokinesis ← mitotic cytokinesis, regulation of cytokinesis);
  the 3 questionable ones join FGFR3 signalling under FGFR4 (identical downstream genes) and translation elongation
  and cytoplasmic ribosomal proteins under cellular response to starvation (shared ribosomal genes).
- *Across sources only.* Restricting comparison to different sources removes very little (197 terms): most of the
  redundancy is within GO and within Reactome.

**Decision.** The default stays Jaccard > 0.85 with single linkage: every alternative removes thousands of terms
from the bundled presets, which changes what the collections are, and is the author's call. Three options make
the alternatives available: `redundancy.overlap_cutoff` with `redundancy.min_size_ratio` (the overlap rule above),
`redundancy.scope: across_sources`, and the existing `redundancy.linkage: representative`. `removed_terms_redundancy`
now reports each removed term's Jaccard and overlap coefficient to its representative.

**What the step guarantees.** Within one namespace and family, no two kept terms have the same gene set, and no
two kept terms have Jaccard similarity above the cutoff (with either linkage). It does not remove nested terms, it
does not make terms independent, and it does not compare terms across families. A user who tests every term
should account for overlap at test time (for example with rsfgsea-decor's decorrelation, or by reading results
cluster by cluster); build-time pruning only removes near-copies under different names.
