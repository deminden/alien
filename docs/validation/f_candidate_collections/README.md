# Candidate collections for large-scale use

An evaluation only; no source was added. MSigDB collections were built from release 2026.1 for GENCODE v47 with the default
10–500 limits and Jaccard 0.85 ([msigdb.tsv](msigdb.tsv)). "New genes" are in no default preset. "Effective" is the
participation ratio. The last column is what the collections are described as, not a measurement.

| Collection | Upstream sets | Kept | Median size | New genes | Protein-coding members | `family` clusters | Effective | From cell lines |
|---|---|---|---|---|---|---|---|---|
| C3 TFT:GTRD | 506 | 265 | 86 | 3,401 | 80% | 259 | 241 | mostly (ChIP-seq) |
| C3 TFT legacy (motifs) | 610 | 562 | 246 | 233 | 98% | 534 | 366 | no |
| C3 MIR:MIRDB | 2,377 | 1,884 | 99 | 422 | 100% | 1,770 | 1,516 | no (predicted) |
| C8 cell types | 866 | 780 | 114 | 3,480 | 93% | 759 | 576 | no (tissue) |
| C7 ImmuneSigDB | 4,872 | 4,870 | 199 | 1,781 | 98% | 4,833 | 3,003 | partly |
| C7 VAX | 347 | 253 | 38 | 335 | 97% | 237 | 212 | no (blood) |
| C2 CGP | 3,555 | 3,094 | 49 | 1,975 | 98% | 2,949 | 2,408 | largely |

Outside MSigDB:

| Source | Size | Licence as stated upstream |
|---|---|---|
| CollecTRI (TF regulons) | 1,178 TFs in the copy at Zenodo 8222799, 555 with 10–500 targets, 6,627 genes; signed | "freely available", with the licences of 12 underlying resources applying |
| Complex Portal (human) | 2,533 complexes, 3,697 proteins; 156 have 10 or more members | CC0 |
| CORUM 4.0 | 5,204 mammalian complexes | not confirmed |
| ENCODE eCLIP (RBP targets) | needs peak-to-gene rules of our own | unrestricted use, citation requested; the experiments are in cell lines |
| POSTAR3 | as above | not confirmed |

**Reading.** GTRD loses 202 of its 506 sets to the upper size limit, so a binding-based collection needs its own limit or a
score. C8 brings the most new genes without cell lines, and its sets barely overlap. Complexes are too small for a minimum
of 10. **Suggestion:** if one collection is added, C8 as an opt-in preset; for transcription factors CollecTRI rather than
GTRD, once the licences of its sources are checked.
