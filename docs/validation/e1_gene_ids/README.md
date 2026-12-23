# Symbol and NCBI Gene ID namespaces against MSigDB

The four default presets built for GENCODE v47, `hgnc_symbol` and `ncbi_gene` in one configuration, with kept terms decided
on GENCODE v47. For the 14,023 kept MSigDB terms, ALIEN's genes are compared with the symbol and NCBI Gene ID columns of
MSigDB 2026.1 itself. Script: `scripts/validation/e1_gene_ids.py`; [summary.tsv](summary.tsv) per source,
[differences.tsv](differences.tsv) per gene.

| Namespace | Terms with identical genes | Memberships shared | Only ALIEN | Only MSigDB |
|---|---|---|---|---|
| `ncbi_gene` | 13,819 of 14,023 | 940,306 of 940,535 (99.98%) | 59 | 229 |
| `hgnc_symbol` | 12,733 of 14,023 | 938,670 of 940,535 (99.80%) | 1,685 | 1,865 |

- **Symbols.** Nearly every difference is a rename: HGNC now calls TRAF3IP1 IFT54, GAS8 DRC4 and NDUFA4 COXFA4, and
  MSigDB still has the older name. The two sides differ by the same number of memberships for most genes.
- **NCBI Gene IDs.** HPO, C9 and 3CA are identical. The rest is IDs that HGNC has no gene for (102724560, listed by MSigDB
  for a gene without a symbol, in 64 terms) and merged genes (RSC1A1, 6248, is now part of DDI2, 84301, in 34 terms).
- **Term lists.** With one deciding namespace all three hold the same terms. At most 2 terms per preset have 9 genes in the
  new namespaces.
- **HGNC against NCBI Gene.** 7 symbols have different IDs in the two resources, all of them non-coding or
  read-through loci except SLCO1B7. HGNC's ID is live in NCBI Gene in each case and is used.
