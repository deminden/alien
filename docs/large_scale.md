# Large-scale enrichment analysis

How to use ALIEN's gene sets over many contrasts and several cohorts. Each recommendation names the measurement behind it.

## 1. Build every namespace your cohorts use from one term list

```bash
alien build-all --targets gtex_v47.yml tcga_v29.yml --decide gtex_v11_gencode47 --outdir results/alien
```

Filtered separately, up to six terms per preset are kept on one GENCODE release and not on another. Decided once, the
four default presets share all 17,865 terms on v29, v39 and v47
([a1_term_set](validation/a1_term_set/README.md)). For cohorts built on different days use
`alien build PRESET --terms-from FIRST_BUILD`. Targets of type `hgnc_symbol` and `ncbi_gene` cover tools that need those
IDs ([e1_gene_ids](validation/e1_gene_ids/README.md)).

## 2. Restrict the sets to what each cohort measured

```bash
alien subset results/alien/pathways --namespace gtex_v11_gencode47 --genes expressed.txt \
      --keep-all-terms --outdir results/pathways_thyroid
```

Rank or test the same genes you pass here. At a mean count of 10 or more in TCGA lung, 305 of 7,690 pathway terms fall
below 10 genes and 657 lose more than a fifth. `metadata/term_universe.tsv` says which. In two cohorts restricted to
the genes measured in both, the terms tested differed by 2 instead of 41; the agreement of the scores did not improve
([h2_reproducibility](validation/h2_reproducibility/README.md)).

If you rank genes with DESeq2, centre and scale numeric covariates first: on raw ischemic time or age it misfitted several
hundred genes and reported convergence ([changes](validation/CHANGES.md#covariate-scaling-in-the-example-contrasts)).

## 3. Decide which terms to test

- Test the full list by default. `qc/multiplicity.tsv` tells how much of it is distinct: 7,688 pathway terms amount to
  about 2,340 independent ones ([b2_clusters](validation/b2_clusters/README.md)).
- `outputs.slim: family` writes one representative per cluster, 49% of the pathway terms with 99.9% of the genes.
- The disease preset mixes evidence. Select on `evidence_type` and, for GWAS Catalog terms, `trait_category` in
  `metadata/term_labels.tsv`: about half of the GWAS terms are measurements, not diseases
  ([d1_names](validation/d1_names/README.md)).

## 4. Correct for multiple testing

Correct over every term you tested, in all collections you report together, not over the clusters: a cluster is a way to
read results, not a test.

**Do not rely on preranked FDR alone.** It treats genes as independent. With randomly shuffled sex labels, 14% of
pathway terms in GTEx thyroid and 6% in TCGA lung passed FDR 0.05, and every shuffle gave some
([b4_calibration](validation/b4_calibration/README.md)). If you have enough samples, refit the contrast with shuffled
labels and compare each term with itself: about 5% of shuffles then give any term, as they should.
[label_permutation.py](../examples/analysis/label_permutation.py) does this with rsdeseq2, and both
[example reports](../examples/analysis/README.md) use it. rsfgsea's `--method decor` reduces the problem but does not
remove it. Keep one sample per patient, and shuffle within groups that differ in the outcome (centre, project, smoking).

## 5. Read and report the results

- Join `metadata/term_labels.tsv` for names, identifiers and links.
- Collapse with `metadata/term_clusters.tsv.gz`: report the best term of each `family`, and count `theme`s. Do not name a
  finding after a `theme`; its members can share genes without sharing a subject.
- `metadata/term_relations.tsv.gz` gives the parents of GO, HPO and Reactome terms.
- The same disease from two sources can hold different genes. `name_group_min_jaccard` shows how different.
- Terms full of frequently listed genes (`hub_fraction` in `term_manifest`) turn up in many contrasts.

An example in R is in [usage.md](usage.md#loading-a-build-elsewhere).

## 6. Cite and archive

Keep the output directory's `MANIFEST.json` and `metadata/alien.lock.json`: `alien verify` checks the first and
`alien build --frozen --lock` rebuilds from the second. State the ALIEN version, the preset and the target. GMTs with
DisGeNET terms are CC BY-NC-SA 4.0 and need DisGeNET v7.0 cited.

ALIEN covers human genes only.
