# E8: end-to-end benchmark

`python benchmarks/end_to_end_benchmark.py --memberships 5000000` builds a synthetic library offline (20,000 genes
with a Zipf-like popularity, log-normal term sizes, one target namespace plus symbols) and reports the time between
stage log messages and the peak resident memory at each. Apple-silicon laptop, 1 worker:

| Stage | 1.34 M memberships | 5.0 M memberships |
|---|---|---|
| Load the canonical table | 3.3 s | 13.8 s |
| Project onto the target and audit | 2.8 s | 10.6 s |
| Size filter | 0.1 s | 0.2 s |
| Redundancy (exact and Jaccard, two namespaces) | 2.3 s | 20.1 s |
| Write metadata and QC tables | 3.8 s | 13.8 s |
| **Total** | **12.8 s** | **60.3 s** |
| Peak memory | 2.3 GB | 7.5 GB |

Memory roughly doubles during projection (3.0 → 6.4 GB at 5 M) and stays there. The real presets hold 0.04–0.75 M
memberships, so neither time nor memory limits them; a user combining many large libraries would meet the memory
first. Not optimized here: `Memberships` keeps several full-length arrays per namespace, which is the first place to
look if a larger library is needed. The row-wise loops named in the plan (`collect_terms`, `rescue_table`,
`build_term_manifest`, `target_gene_id_table`) sit in stages that take 10–14 s at 5 M and are not worth changing for
the bundled presets.
