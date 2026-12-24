<!-- Generated from README.md by scripts/generate_pypi_readme.py. Do not edit directly. -->

# ALIEN

**ALIEN: Audited Library Integration for External Namespaces** is a fully Python-based tool for building namespace-specific GMT libraries for human gene-set workflows.

ALIEN is centered on one job: take configured source libraries, normalize their gene memberships into a canonical table, project them into configured target namespaces, and write combined GMT files with audit metadata.

## Install

Install ALIEN from PyPI (Python 3.12 or newer; Linux, macOS and Windows, all tested in CI):

```bash
pip install bioalien
```

The PyPI distribution name is `bioalien`; the Python import and command-line tool are `alien`.

## Quick Start

Run ALIEN with a YAML config:

```bash
alien build config.yml --workers 16
```

The config controls which source libraries are used, which target namespace is written, where downloaded resources are cached (`project.source_dir`), and where outputs are written (`project.outdir`). Check a config before a long build with `alien validate config.yml` or `alien build config.yml --dry-run`. The main outputs are:

- `gmt/<target_namespace>.gmt`: combined GMT for each configured target namespace.
- `metadata/`: source manifests, term manifests, gene mapping audits, filtering logs, and provenance.
- `qc/`: collection, mapping, redundancy, target coverage, and warning summaries.
- `MANIFEST.json`: every output file with its sha256; `alien verify OUTDIR` checks it.

Every configuration option is listed in [docs/config.md](https://github.com/deminden/alien/blob/v0.3.0/docs/config.md), every output file and column in [docs/outputs.md](https://github.com/deminden/alien/blob/v0.3.0/docs/outputs.md), and every bundled source, with its pinning and licence, in [docs/sources.md](https://github.com/deminden/alien/blob/v0.3.0/docs/sources.md).

For many contrasts or several cohorts, see [docs/large_scale.md](https://github.com/deminden/alien/blob/v0.3.0/docs/large_scale.md): one term list on every annotation,
`alien subset` to restrict a build to the genes you measured, cluster and relation tables to collapse results, and
GMTs with HGNC symbols or NCBI Gene IDs.

## Reproducible builds

Remote resources (HGNC, NCBI Gene, GENCODE, MSigDB, Enrichr) change over time. Pin them once and rebuild without network access:

```bash
alien fetch config.yml           # downloads what the config needs and writes alien.lock.json beside it
alien build config.yml --frozen  # offline; fails if any cached file differs from the lock
```

Two builds from one lock are byte-for-byte identical, also in different directories, except `metadata/source_provenance.json` (its timestamp, which honours `SOURCE_DATE_EPOCH`, and the absolute path roots) and that file's entry in `MANIFEST.json`. Every build also writes the lock of what it used to `metadata/alien.lock.json`, and caches are safe to share between concurrent builds.

## Presets

For a quick GENCODE v47 build without writing a YAML first, use a bundled preset:

```bash
alien build pathways --workers 16
alien build cancer --output-mode minimal  # keep only GMTs plus minimal reproducibility metadata
```

Available preset aliases:

- `pathways`: MSigDB Hallmark, Reactome, WikiPathways, KEGG MEDICUS reference pathways, and GO biological process terms.
- `function`: GO molecular function and cellular component terms.
- `disease`: HPO, DisGeNET v7.0, ClinVar, GWAS Catalog, and Jensen disease libraries. Its DisGeNET terms make the GMT
  non-commercial and share alike (see [Licences](#licences)). `disease_phenotype_enrichr` is the earlier version, with
  DisGeNET from Enrichr's unscored library.
- `cancer` (`cancer_programs`): MSigDB C6 oncogenic signatures, C4 3CA tumour programmes and C9, for tumour data.
- `cell_lines` (`cell_line_signatures`): opt-in per-cell-line sets (DepMap CRISPR dependencies, CCLE, NCI-60). No
  default collection contains cell-line terms: in bulk tissue they mostly re-detect immune infiltration and
  proliferation.

Presets drop terms that describe something other than a gene programme: KEGG MEDICUS mutant-variant and pathogen
copies of reference pathways, pathways named after one pathogen, HPO onset/inheritance/course modifiers, animal-model
disease terms, and broad categories such as "immune system disease". Each removal is listed with its rule in
`metadata/removed_terms_size_filter.tsv.gz`; `filtering.exclude_terms` turns rules on or off (see
[docs/config.md](https://github.com/deminden/alien/blob/v0.3.0/docs/config.md)).

By default they write against the full GENCODE v47, the annotation GTEx v11 is quantified on. Use the GENCODE version that matches your own expression data (see [docs/usage.md](https://github.com/deminden/alien/blob/v0.3.0/docs/usage.md)).

Override any part of a preset with an overlay YAML, or start your own config with `extends: pathways` (see `alien config show pathways` for everything a preset sets):

```bash
alien build cancer --override tcga-recount3.yml  # see examples/cancer_programs.yml
```

Overlay mappings deep-merge; lists such as `targets` and `sources` replace the previous list. For TCGA-restricted output, the key input is an output-gene list such as `data/recount3/tcga_gencode_v29_output_genes.tsv.gz` and `data/recount3/human.gene_sums.G029.gtf.gz` as a metadata fallback.

Examples with hardcoded study paths are in [examples/](https://github.com/deminden/alien/tree/v0.3.0/examples/). Report walkthroughs are in [examples/analysis/sex_contrast/gtex_thyroid/analysis.md](https://github.com/deminden/alien/blob/v0.3.0/examples/analysis/sex_contrast/gtex_thyroid/analysis.md) and [examples/analysis/sex_contrast/tcga_lung/analysis.md](https://github.com/deminden/alien/blob/v0.3.0/examples/analysis/sex_contrast/tcga_lung/analysis.md).

See [docs/usage.md](https://github.com/deminden/alien/blob/v0.3.0/docs/usage.md) for overlay examples, output modes, and the full configuration reference.

## How It Works

ALIEN builds one canonical membership table from configured sources, audits source gene symbols against human mapping resources, then projects each term into the requested output namespaces.

The target namespace is defined in the config. For an Ensembl-style namespace, provide a target name and a GTF annotation:

```yaml
targets:
  - name: human_gencode47
    type: ensembl_gtf
    annotation:
      source: GENCODE
      version: "47"
```

This writes `gmt/human_gencode47.gmt`.

For human GENCODE releases, any numeric `version` is enough; ALIEN builds the official FTP URL and caches the GTF under `data/alien_sources/gencode/` if it is missing. You can still provide `annotation.path` to pin a local file explicitly.

`source: GENCODE` is not special to the config shape; other Ensembl-style GTF origins can use the same adapter by providing a local path or URL. Fully different target ID systems, such as Entrez or UniProt GMT output, are planned as future target adapters.

Targets separate the output gene set from the annotation helper. By default the GTF supplies both. Use `output_genes` when a dataset file supplies the final Ensembl ID namespace, or `gene_filter` when the annotation namespace should be intersected with a file/list of allowed IDs. In `output_genes` builds, `id_column` contains Ensembl IDs and the optional `symbol_column` adds dataset-provided symbol metadata for IDs absent from the GTF. `annotation.metadata_fallbacks` can add secondary GTF metadata only for output genes missing from the primary annotation; primary annotation mappings keep priority.

The build keeps audit outputs beside the GMTs so each namespace projection can be traced back to source terms, symbol repairs, unmapped genes, filters, redundancy decisions, and provenance. The compact `metadata/source_manifest.tsv` table is the main record of the exact source collections used in a build; for regex-matched Enrichr libraries it records the resolved library, match method, and candidate names.

`term_id` values must identify one source term unambiguously. If two source terms end up with the same `term_id` (two libraries reuse an ID, or two names differ only in punctuation), ALIEN keeps them apart by default: the first keeps the ID, the other gets a stable `__<hash>` suffix, and every case is listed in `metadata/term_id_collisions.tsv`. `term_id_collisions.action` can instead stop the build (`error`) or combine them (`merge`).

Redundancy filtering removes exact duplicate terms and then clusters highly overlapping terms by Jaccard similarity within each namespace and family. The default cutoff is `0.85`:

```yaml
redundancy:
  jaccard_cutoff: 0.85
```

Within each redundant cluster, ALIEN keeps one representative using the configured source priority, then term size and name-based tie-breaks. `redundancy.linkage: representative` avoids chaining (A~B~C) by removing a term only when it is similar to a kept, better-ranked term.

Source priority is configured per term family and controls which library wins when redundant terms overlap. For example, pathway terms can prefer `REACTOME` over broader ontology-derived terms:

```yaml
source_priority:
  biology_process_pathway: [REACTOME, WIKIPATHWAYS, KEGG_MEDICUS, GOBP]
```

See [docs/usage.md](https://github.com/deminden/alien/blob/v0.3.0/docs/usage.md) for the full configuration reference.

## Source Inputs

ALIEN supports managed MSigDB and Enrichr download/cache sources and local file sources:

- `msigdb_remote`: a Python downloader/reader for configured MSigDB release archives, with normalized Parquet caches for repeated builds.
- `enrichr_remote`: a Python downloader/reader for Enrichr libraries by public library name.
- `disgenet`: DisGeNET v7.0 gene-disease pairs with their scores, from the table in [third_party/disgenet](https://github.com/deminden/alien/blob/v0.3.0/third_party/disgenet/README.md) (CC BY-NC-SA 4.0); `disgenet_sqlite` reads DisGeNET's own SQLite release.
- `symbol_gmt`: a GMT file whose members are gene symbols.
- `msigdb_tsv` and `canonical_tsv`: local tables.
- `plugin`: a source type provided by another installed package through the `alien.sources` entry-point group.

Additional source metadata fields are documented in [docs/usage.md](https://github.com/deminden/alien/blob/v0.3.0/docs/usage.md).

## Python usage

```python
from alien import build

result = build("config.yml", workers=16)
print(result.namespaces, result.term_counts)
print(result.gmt_paths["human_gencode47"])
```

Preset names and config dictionaries work too:

```python
result = build("pathways", outdir="results/pathways", output_mode="minimal")
```

## MSigDB

```yaml
sources:
  - type: msigdb_remote
    version: "2026.1"
    db_species: HS
    collection: C2
```

This stores the configured MSigDB release archive under `project.source_dir/msigdb_remote/` by default, or a source-level `cache_dir` override when provided. ALIEN verifies the archive checksum, extracts the RDS files, and caches both the parsed collections and the normalized Parquet memberships for later builds.

Remote caches are reused by default. ALIEN also caches normalized MSigDB memberships and prepared NCBI rescue maps, so repeated large builds avoid expensive source-format conversion. Use `alien build --force-download` or per-source `force: true` to refresh managed downloads such as MSigDB, Enrichr, GENCODE, HGNC, and NCBI resources. For publication configs, prefer exact Enrichr library names and keep `metadata/source_manifest.tsv` with the released GMTs. Enabled sources are always required; use `enabled: false` to exclude a source deliberately.

## Validation

Measured on the five presets, with tables under [docs/validation](https://github.com/deminden/alien/blob/v0.3.0/docs/validation/README.md) and a summary of every
change in [CHANGES.md](https://github.com/deminden/alien/blob/v0.3.0/docs/validation/CHANGES.md):

- MSigDB collections built by ALIEN equal their source sets except for symbol renames to current HGNC names and the
  restriction to genes of the target annotation; every difference is listed in the audit tables.
- Each rescue rule has a measured precision ([docs/symbol_rules.md](https://github.com/deminden/alien/blob/v0.3.0/docs/symbol_rules.md), [method note](https://github.com/deminden/alien/blob/v0.3.0/docs/method_note.md));
  short aliases in text-mined sources were wrong most of the time and are now rejected.
- Against GENCODE v29, v39 and v47 the pathways preset keeps 94-97% of its terms identical.
- On 38 GEO2KEGG benchmark datasets the known target KEGG pathway ranks the same with ALIEN's GMTs as with msigdbr or
  raw Enrichr ([g1_benefit](https://github.com/deminden/alien/blob/v0.3.0/docs/validation/g1_benefit/README.md)): ALIEN keeps a few more target genes, with no
  measurable effect on the rank.
- The disease preset has a term for each of 56 common diseases on the acceptance list
  ([c1_disgenet](https://github.com/deminden/alien/blob/v0.3.0/docs/validation/c1_disgenet/README.md)).
- Preranked enrichment overstates significance: with shuffled sex labels, 6-14% of pathway terms pass FDR 0.05.
  Comparing each term with its own shuffled scores holds the error rate
  ([b4_calibration](https://github.com/deminden/alien/blob/v0.3.0/docs/validation/b4_calibration/README.md)).

## Scope

ALIEN supports human genes only, with Ensembl gene IDs of any GENCODE-style annotation, HGNC symbols or NCBI Gene IDs as output namespaces. Other species are not planned. The code is organized so broader namespace integrations can be added later without tying the package to any single downstream analysis project.

## Licences

- ALIEN's code and documentation: MIT ([LICENSE](https://github.com/deminden/alien/blob/v0.3.0/LICENSE)).
- [third_party/disgenet](https://github.com/deminden/alien/blob/v0.3.0/third_party/disgenet/README.md): data derived from DisGeNET v7.0, **CC BY-NC-SA 4.0**. The PyPI package does not contain it. GMTs with DisGeNET terms built from it carry the same terms: non-commercial, attribution, share alike.
- Other sources are downloaded from their providers under their own terms, listed in [docs/sources.md](https://github.com/deminden/alien/blob/v0.3.0/docs/sources.md); they apply to anyone who shares the GMTs.

## Contributing

Contributions are welcome. Useful areas include additional tests, documentation, source adapters, target namespace adapters, mapping-audit improvements, curated filtering/source-priority defaults, and validation against established gene-set resources. See [CONTRIBUTING.md](https://github.com/deminden/alien/blob/v0.3.0/CONTRIBUTING.md), [docs/development.md](https://github.com/deminden/alien/blob/v0.3.0/docs/development.md) and [docs/architecture.md](https://github.com/deminden/alien/blob/v0.3.0/docs/architecture.md).
