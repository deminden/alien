# A7: do namespaces keep the same terms?

**Method.** pathways and disease_phenotype built once with three namespaces (`symbols`, GENCODE v47 and the TCGA
GENCODE v29 target with `output_genes`; overlay [targets/multi_namespace.yml](../targets/multi_namespace.yml), after A1 to A6), then the kept terms and the
redundancy removals of each namespace compared from `term_manifest`.

**Result.**

| Preset | Kept (symbols / v47 / v29) | Kept in one namespace only, per pair | Redundancy removals that differ, per pair |
|---|---|---|---|
| pathways | 7,690 / 7,688 / 7,690 | 0-5 | 1-4 |
| disease_phenotype | 11,875 / 11,829 / 11,826 | 2-55 | 5-14 |

The larger differences involve `symbols`, which keeps unresolved tokens (`preserve_unmapped_symbols_in_symbol_gmt`)
and so keeps terms the Ensembl namespaces lose to the size filter. Between the two Ensembl targets at most 5 terms
and 5 redundancy decisions differ.

**Decision.** Divergence is rare, so no `redundancy.reference_namespace` option was added. A study that compares
results across namespaces should join on `term_id` and check `kept` per namespace in `term_manifest`.
