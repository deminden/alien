# One term list across annotations

Four default presets built for GENCODE v29, v39 and v47 in one configuration, with the default filtering (each
namespace on its own) and with `filtering.decision_namespace: gencode47`. Script: `scripts/validation/a1_term_set.py`.

| Preset | Default: kept in all three | Default: not in all | Decided once: kept in all three | Not in all |
|---|---|---|---|---|
| pathways | 7,685 | 6 | 7,688 | 0 |
| function_location | 1,837 | 1 | 1,838 | 0 |
| disease_phenotype | 7,937 | 3 | 7,940 | 0 |
| cancer_programs | 399 | 0 | 399 | 0 |

**Cost.** Four of the 17,865 terms are kept in v29 with 9 genes, one below the minimum ([exceptions.tsv](exceptions.tsv)). No
term exceeds the upper limit, and none is without genes.

**What it does not change.** The genes of a term still follow the annotation. Between v29 and v47, 57 of 7,685 shared
pathway terms have a Jaccard similarity below 0.95, the lowest 0.67 ([jaccard.tsv](jaccard.tsv)).

The option is off by default. `alien build --terms-from` gives the same term list to a build made separately.
