# Usage

ALIEN builds combined GMT files from configured source libraries and projects them into configured target namespaces. A build can start from a bundled preset or from one YAML file.

## Run

```bash
alien build examples/pathways.yml --workers 4
alien build --config examples/pathways.yml --workers 4
```

The Python API is equivalent:

```python
from alien import build, load_preset_config

result = build("examples/pathways.yml", workers=4)
print(result.namespaces)
cfg = load_preset_config("cancer")
```

Use a bundled preset when you want ALIEN's packaged default for a common library family:

```bash
alien build pathways
alien build function
alien build disease
alien build cancer
```

The bundled preset names are `pathways`, `function_location`, `disease_phenotype`, `disease_phenotype_enrichr`, `cancer_programs` and `cell_line_signatures`. Short aliases are `function`, `disease`, `cancer` (also the old name `cancer_dependency`) and `cell_lines`. The cell-line preset is opt-in: no other preset contains per-cell-line terms. `alien presets` lists the installed presets and their package paths. Presets are packaged with ALIEN for offline config resolution and are GTEx/Gencode47-only by default.

Choose the GENCODE version your expression data was quantified on, not the newest release. GTEx v11 uses GENCODE v47, which is why the presets target it. A newer annotation adds gene IDs that can never appear in older data: they drop out of enrichment and shift the effective gene universe. If your counts use another release, override the target's `annotation.version` (and its `name`).

Use [examples/](../examples/) when you want the editable, study-specific YAMLs used by the included report scripts:

```bash
alien build examples/cancer_programs.yml
alien build --config examples/cancer_programs.yml
```

`--config` always treats its value as a filesystem path. Positional build input is resolved as a preset name/alias first and otherwise as a YAML path.

The bundled targets use full GENCODE v47 annotations, so they do not require a local GTEx expression/count matrix just to build the GMT. The example YAMLs intentionally keep hardcoded `data/gtex/...` output-gene paths for reproducing the included analyses.

TCGA-restricted targets need an output-gene list. The recount3 GTF is optional unless you configure it as a metadata fallback for measured IDs missing from the primary GENCODE annotation. Put these under `data/recount3/` or override their paths:

```text
data/recount3/tcga_gencode_v29_output_genes.tsv.gz
data/recount3/human.gene_sums.G029.gtf.gz
```

Overlay YAMLs are applied after the preset/config and before CLI overrides:

```bash
alien build pathways --override my-study.yml --source-dir scratch/alien_sources --outdir results/my_gmt
```

Mappings merge recursively. Lists replace, so overriding one target means supplying the full `targets` list you want to use:

```yaml
project:
  source_dir: scratch/alien_sources
  outdir: results/my_gmt

targets:
  - name: my_study_gencode47
    type: ensembl_gtf
    annotation:
      source: GENCODE
      version: "47"
    output_genes:
      path: data/my_study/expression.tsv.gz
      id_column: feature_id
```

For TCGA/recount3 cancer output, save this as `tcga-recount3.yml` and run `alien build cancer --override tcga-recount3.yml`:

```yaml
targets:
  - name: tcga_recount3_gencode29
    type: ensembl_gtf
    annotation:
      source: GENCODE
      version: "29"
      metadata_fallbacks:
        - source: recount3
          version: G029
          path: data/recount3/human.gene_sums.G029.gtf.gz
    output_genes:
      path: data/recount3/tcga_gencode_v29_output_genes.tsv.gz
      id_column: Ensembl_gene_ID
```

## Configuration Layers, Validation and Migration

A build's configuration is assembled from layers, lowest first:

1. Built-in defaults (defined once, on the typed configuration models).
2. The `extends:` chain of the config file. `extends:` names a bundled preset or another YAML file (relative to the declaring file); chains may be nested and loops are rejected.
3. The config file or preset itself.
4. Each `--override` file (or `overrides=[...]` entry) in order.
5. Explicit arguments: `--source-dir`, `--outdir`, `--workers`, `--output-mode`.

Mappings merge recursively and lists replace. Four keys extend a list instead of replacing it and are applied after merging: `gene_mapping.extra_non_gene_tokens`, `gene_mapping.extra_non_gene_token_regex`, `filtering.extra_broad_disease_regex`, and `source_priority.extra.<family>`.

Every option, with its type and default, is listed in [config.md](config.md), which is generated from the code. Every option is validated. Unknown keys and out-of-range values fail with the YAML path of the offending entry, for example `targets[1].annotation.versoin: unknown option (check the spelling)`. A config must define at least one source. `alien config show [PRESET|FILE] [--override FILE ...]` prints the effective configuration; `alien config schema` prints the JSON Schema, which is also committed as [config.schema.json](config.schema.json) for editor completion (for example with the YAML language server: `# yaml-language-server: $schema=https://raw.githubusercontent.com/deminden/alien/main/docs/config.schema.json`).

`outputs.mode` (`full`, `minimal` or `gmt`) sets the output mode; `--output-mode` overrides it.

### Migration from 0.1.x

| Old key | New key | Status |
|---|---|---|
| `targets[].annotation_gtf` | `targets[].annotation.path` | deprecated, accepted with a warning; removed in 0.3 |
| `targets[].gencode_version` | `targets[].annotation.source: GENCODE` + `annotation.version` | deprecated, accepted with a warning; removed in 0.3 |
| `output_genes.file` / `gene_filter.file` | `.path` | deprecated; removed in 0.3 |
| `output_genes.column` / `.gene_column` / `.field` | `.id_column` | deprecated; removed in 0.3 |
| `output_genes.gene_symbol_column` | `.symbol_column` | deprecated; removed in 0.3 |
| `output_genes.genes` | `.ids` | deprecated; removed in 0.3 |
| `redundancy.apply_after_output_gene_projection` | none (always true) | removed, rejected |
| `redundancy.nested_overlap_filter` | none (never implemented) | removed, rejected |
| `filtering.remove_empty_after_output_gene_projection` | `filtering.min_size_default` | removed, rejected |
| `gene_mapping.strip_ensembl_version` | none (always stripped) | removed, rejected |
| `gene_mapping.allow_ambiguous_alias_mapping` | none (ambiguous aliases are always dropped and audited) | removed, rejected |
| `gene_mapping.prefer_gencode_exact_gene_name` | none (always preferred) | removed, rejected |
| `gene_mapping.prefer_current_hgnc_symbol` | none (always preferred) | removed, rejected |
| `gene_mapping.drop_unmapped_from_ensg_gmt` | none (always dropped) | removed, rejected |
| `ensembl_archive.unresolved_example_threshold` | `ensembl_archive.unresolved_print_limit` | removed, rejected |
| default MSigDB C2 source and `local_symbolic_libraries/*.gmt` glob | explicit `sources:` | removed; a config with no sources is an error |
| `--output-mode` only | `outputs.mode` | new; the flag still overrides |
| none | `extends:` | new |
| none | `redundancy.linkage` (`single` or `representative`) | new; default `single` keeps 0.1.x results |
| preset `cancer_dependency` | presets `cancer_programs` (C6, 3CA, C9) and `cell_line_signatures` (DepMap, CCLE, NCI-60) | the old name and `cancer` now load `cancer_programs`; C4:CGN is no longer bundled |
| `term_id_collisions.action: error` (default) | default `rename` | colliding source terms are kept apart instead of failing |
| none | `filtering.exclude_terms`, `gene_mapping.min_alias_length`, `short_alias_source_tags`, `mitochondrial_legacy_symbols`, `excel_date_symbols` | new; on by default, each can be switched off |

To reproduce 0.1.x term lists more closely, set `filtering.exclude_terms` rules to `enabled: false`, `gene_mapping.short_alias_source_tags: []`, `mitochondrial_legacy_symbols: false` and `excel_date_symbols: false`.

`load_config()` and `load_preset_config()` now return a typed `AlienConfig` (attribute access, `model_dump()` for a dict) instead of a plain dict.

## Minimal Config

```yaml
project:
  # Download/cache root for source libraries and mapping resources.
  source_dir: data/alien_sources
  # Output root. ALIEN creates gmt/, metadata/, and qc/ below this folder.
  outdir: results/alien_outputs

outputs:
  include_symbols: true

sources:
  - type: msigdb_remote
    version: "2026.1"
    db_species: HS
    collection: C2

targets:
  - name: human_gencode47
    type: ensembl_gtf
    annotation:
      source: GENCODE
      version: "47"
```

This downloads/caches the configured MSigDB release archive and the GENCODE v47 annotation if they are missing, then writes:

```text
results/alien_outputs/
  gmt/
    symbols.gmt
    human_gencode47.gmt
  metadata/
  qc/
```

Those are the two normal filesystem locations in an ALIEN config. `project.source_dir` stores downloaded source GMTs, MSigDB/Enrichr caches, annotation files, HGNC/NCBI mapping resources, and other conversion inputs. `project.outdir` is the result root; ALIEN creates `gmt/`, `metadata/`, and `qc/` inside it. The CLI `--outdir` option is only an override for `project.outdir`.

Relative paths written in a YAML config file or `--override` file (`project.source_dir`, `project.outdir`, source `path`/`paths`/`cache_dir`, target `annotation.path`, `metadata_fallbacks[].path`, `output_genes` and `gene_filter` paths) resolve against the directory of the file that declares them, so a config works no matter where `alien` is started. Bundled presets are the exception: their `data/alien_sources` and `results/...` paths stay relative to the working directory. Paths passed on the command line or as Python dicts resolve against the working directory.

`--source-dir` is a convenience override for `project.source_dir`. Use it to redirect managed downloads and caches to a scratch or shared cache location without editing the YAML.

## Output Modes

`outputs.mode` in the config (or `--output-mode`) selects which files are kept:

- `full` (default): the complete `gmt/`, `metadata/` and `qc/` tree.
- `minimal`: the GMTs plus the compact reproducibility record (effective config, provenance, source and term manifests, target gene lists, mapping, redundancy and target summaries, warnings). The exact list is in [outputs.md](outputs.md).
- `gmt`: only `gmt/*.gmt`. Use it only when the reproducibility record is preserved elsewhere.

Every mode builds in a hidden staging directory next to `project.outdir`, prunes it to the mode, writes `MANIFEST.json` (every file with sha256 and size) last, and then swaps it into place with an atomic rename, so a crash never leaves a half-updated output directory and outputs of removed targets never linger. If the build fails, the previous output is left untouched and the staging tree, including any `metadata/term_id_collisions.tsv`, is kept under `<outdir>/failed/`; error messages point there. ALIEN refuses to replace a non-empty directory that is not an earlier ALIEN build unless you pass `--force` (`force=True` in Python).

`alien verify OUTDIR` re-hashes an output directory against its `MANIFEST.json` and reports missing, changed and unexpected files.

Outputs are reproducible byte for byte: tables are written with a fixed column order and gzip members carry no timestamp. The only time-dependent value is `created_at` in `metadata/source_provenance.json`, which honours `SOURCE_DATE_EPOCH`.

## Dry Runs, Lock Files and Offline Builds

`alien build CONFIG --dry-run` validates the configuration, checks that every local input exists, lists which remote resources are cached and which would be downloaded, and prints the planned outputs. It writes nothing.

HGNC, NCBI Gene, GENCODE, MSigDB and Enrichr are remote resources that change over time. To pin them:

```bash
alien fetch my-study.yml            # download everything the config needs; write my-study's alien.lock.json
alien build my-study.yml --frozen   # no network; every cached file must match the lock byte for byte
alien build my-study.yml --offline  # no network; use whatever is cached, lock optional
```

`alien.lock.json` is written next to the config file (in the working directory for presets and Python dicts); `--lock PATH` chooses another location. For every remote resource it records the URL, sha256, size, retrieval time, ETag and Last-Modified where available, and the upstream version (MSigDB release, GENCODE version, HGNC archive date, Enrichr library name). Enrichr libraries selected by `match:` are pinned by name, so a frozen build keeps using the library chosen when the lock was written even if a newer one appears. A frozen build fails with a clear message when a cached file is missing or differs from the lock. Ensembl archive lookups are pinned too: `alien fetch` performs them and records the lookup cache.

Several configurations can share one lock file (for example all presets built from one working directory): each `alien fetch` adds its resources and choices to it, and entries with the same key (such as `hgnc`) are shared, so a frozen build of any of them works as long as the shared files are unchanged. Configurations with separate lock files can share one `source_dir`; each lock pins the bytes it was written with, so if one project refreshes a cached file (`--force-download`), a frozen build of another project stops with a message naming the resource instead of silently using the new file. Run `alien fetch` for that project to accept the new version.

Paths in outputs are portable: anything under the config directory or `source_dir` is written as `${config_dir}/...` or `${source_dir}/...`, and `source_provenance.json` records both roots under `path_roots`. Two builds of one configuration in different directories are byte-identical apart from `source_provenance.json` (its timestamp and roots) and the manifest entry for it.

Every build also writes `metadata/alien.lock.json` into its output: the resources and choices that build used, in the same format. An output built without `alien fetch` can be rebuilt from the same bytes with `alien build CONFIG --frozen --lock OUTDIR/metadata/alien.lock.json` (given the same source directory).

To pin HGNC to a monthly archive instead of the current release, set `hgnc.archive_date` (for example `"2025-01-01"`), or point `hgnc.url` at any complete-set file.

Caches are safe to share between concurrent builds (Snakemake, Nextflow, SLURM arrays): every download and derived cache is written through a per-file lock and an atomic rename. Derived caches (normalized MSigDB memberships, NCBI rescue maps, parsed GTF gene tables) are keyed by the sha256 of their inputs, the options that shape them and a cache schema version, so changing an option such as `ncbi_gene.use_gene_info_synonyms` never reuses a stale cache. Ensembl archive "not found" answers are stamped with the Ensembl release that gave them and are re-checked after a new release.

Output modes only stage `project.outdir`; `project.source_dir` is always the shared cache. Point it at scratch with `--source-dir` to make downloads temporary too.

## Source Types

`msigdb_remote` reads a managed `msigdbr` release archive from Zenodo and keeps normalized ALIEN Parquet caches for repeated builds:

```yaml
sources:
  - type: msigdb_remote
    version: "2026.1"
    db_species: HS
    collection: C5
    subcollection: GO:MF
```

`msigdb_cache` reads local TSV files named like `msigdbr_REACTOME.tsv.gz`:

```yaml
sources:
  - type: msigdb_cache
    path: data/alien_sources/msigdb
    include_c4_cm: false
```

`enrichr_remote` downloads and caches Enrichr libraries by public library name:

```yaml
sources:
  - type: enrichr_remote
    libraries:
      - name: KEGG_2021_Human
        source_tag: KEGG
        family: biology_process_pathway
        aspect: pathway
      - name: ClinVar_2019
        source_tag: CLINVAR
        family: disease_phenotype
        aspect: disease
```

For versioned library names, exact names are tried first. If an exact library name is not present, provide `match` to select the latest matching library deterministically:

```yaml
sources:
  - type: enrichr_remote
    libraries:
      - name: ClinVar
        match: "^ClinVar_[0-9]{4}$"
        source_tag: CLINVAR
        family: disease_phenotype
        aspect: disease
```

Downloaded Enrichr metadata is cached at `data/alien_sources/enrichr/datasetStatistics.json`; GMT files are cached as `data/alien_sources/enrichr/<library>.gmt`. The resolved library name, match method, and regex candidate names are written to `metadata/source_manifest.tsv`.

For MSigDB remote sources, ALIEN keeps two cache layers under `project.source_dir`: the verified upstream release archive/extracted files and a derived `alien_cache/` directory with parsed RDS collections (keyed by file sha256) and normalized Parquet memberships (keyed by the archive checksum and the source filters). Each RDS file is parsed once, even when several sources read the same collection; later builds read the Parquet caches directly.

Cached remote resources are reused by default. To refresh MSigDB archives, Enrichr metadata/GMTs, GENCODE annotations, HGNC/NCBI resources, and Ensembl archive caches, run:

```bash
alien build --config examples/pathways.yml --force-download
```

For a single remote source, set `force: true` on that source:

```yaml
sources:
  - type: enrichr_remote
    force: true
    libraries:
      - name: ClinVar
        match: "^ClinVar_[0-9]{4}$"
        source_tag: CLINVAR
        family: disease_phenotype
        aspect: disease
```

This matters for regex-matched Enrichr libraries: ALIEN chooses the latest matching library from the cached `datasetStatistics` file unless the cache is refreshed. For publication or protocol configs, exact Enrichr library names are preferable; when regex matching is used, keep `metadata/source_manifest.tsv` with the released outputs.

Every enabled source is required. If a configured remote library cannot be resolved/downloaded, or a configured cache file is missing, the build fails rather than silently weakening the output. Use `enabled: false` to keep a source in a config file without including it in a particular build.

```yaml
sources:
  - type: enrichr_remote
    enabled: false
    libraries:
      - name: ClinVar_2019
```

NCBI rescue maps are prepared once into a JSON cache after the raw NCBI files are read. Mapping resolves each distinct symbol once per target, so it runs in a single process; `--workers` parallelises redundancy filtering.

`disgenet` builds gene sets from DisGeNET v7.0's scored gene-disease pairs. The data are licensed CC BY-NC-SA 4.0 and so are the GMTs that include them:

```yaml
sources:
  - type: disgenet
    min_score: 0.05
    max_genes_per_term: 300
    # Leave out pairs that rest only on animal models, or only on databases loaded as sources of their own.
    exclude_pairs_only_from: [CTD_mouse, CTD_rat, MGD, RGD, HPO, CLINVAR, GWASCAT]
```

Terms are named by UMLS concept (`DISGENET__C0011860`); the disease name is in `display_name`, `term_labels.tsv` and the GMT description. These are the settings of the `disease_phenotype` preset. Below 0.1 the score is 0.01 per text-mined publication, so 0.05 means at least five publications or stronger evidence, and a score of 0.3 or more means in practice that a curated database supports the pair. [c1_disgenet](validation/c1_disgenet/README.md) compares thresholds. `disgenet_sqlite` applies the same rules to DisGeNET's own SQLite release (`path: disgenet_2020.db`), including the pairs from animal models only.

`msigdb_tsv` reads one or more MSigDB-like tables with term names and symbols:

```yaml
sources:
  - type: msigdb_tsv
    path: data/custom/reactome.tsv
    source_tag: REACTOME
    collection: C2
    family: biology_process_pathway
    aspect: pathway
```

`symbol_gmt` and `enrichr_gmt` read GMT files whose members are gene symbols:

```yaml
sources:
  - type: symbol_gmt
    paths:
      - data/custom/library.gmt
    source: Local library
    source_tag: LOCAL
    family: biology_process_pathway
    aspect: pathway
```

`canonical_tsv` reads ALIEN's normalized table format. Required columns are `term_id` and `gene_symbol`; additional metadata columns include `source`, `source_tag`, `collection`, `family`, `aspect`, `gene_id`, and `gene_id_namespace`.

## Term ID Collisions

`term_id` values are the stable identifiers used for merging, filtering, auditing, and GMT writing. Multiple gene rows for the same term are expected, but the same `term_id` must not describe two different source terms.

A collision happens when two source terms produce the same `term_id`: two libraries reuse an ID, or two names differ only in characters that sanitizing drops (DisGeNET has both `beta Thalassemia` and `beta^+^ Thalassemia`). By default ALIEN keeps both:

```yaml
term_id_collisions:
  action: rename
```

The identities of a colliding ID are sorted; the first keeps the ID and each other one gets `__` plus the first 8 hex digits of the SHA-1 of its source tag and original name (all identity fields if those two tie), so the new ID is stable between builds. `metadata/term_id_collisions.tsv` lists each identity with its source metadata, row counts, sample genes and `resolved_term_id`.

With `action: error` the build stops and the audit table is kept at `<outdir>/failed/metadata/term_id_collisions.tsv` (the error message prints the path).

For legacy inputs where intentional merging is acceptable, the guard can be relaxed:

```yaml
term_id_collisions:
  action: merge
```

`merge` (and `warn`) keep the previous behavior: memberships with the same `term_id` are combined and, in each namespace, the metadata of the term's first mapped membership is used downstream. ALIEN still writes the collision audit table and adds a warning.

## Targets

A target is one gene namespace, and a config can list several; each gets its own GMT:

```yaml
targets:
  - {name: gencode47, annotation: {source: GENCODE, version: "47"}}   # Ensembl gene IDs
  - {name: symbols_hgnc, type: hgnc_symbol}                            # current HGNC symbols
  - {name: entrez, type: ncbi_gene}                                    # NCBI Gene (Entrez) IDs
```

`hgnc_symbol` and `ncbi_gene` need nothing but a name and hold every gene HGNC lists (`ncbi_gene` also those that only
NCBI Gene names). NCBI Gene IDs come from HGNC; where NCBI Gene has another live ID for the symbol, the pair is listed
in `metadata/ncbi_gene_id_disagreements.tsv`. To limit these GMTs to measured genes, use `alien subset`. The older
`outputs.include_symbols` writes a similar symbols GMT without audit rows per mapping status.

The rest of this section is about the default type, `ensembl_gtf`. It projects source terms into Ensembl stable gene IDs using a target annotation GTF. The GTF must contain `gene` records with `gene_id` and `gene_name` attributes.

Each target has two separate roles:

- output gene set: the Ensembl IDs allowed in the final GMT;
- annotation helper: the GTF used to map source gene symbols to Ensembl IDs and supply audit metadata.

By default, the annotation GTF supplies both. When `output_genes` is configured, the output gene file/list supplies the final target ID set and the GTF is only a mapping/metadata helper. The `id_column` must contain Ensembl gene IDs; `symbol_column` is optional metadata, not a symbol-only target namespace. When `gene_filter` is configured, the final target ID set is the intersection of annotation IDs and the configured filter IDs.

The primary annotation is always the first mapping authority. If a dataset-specific output namespace contains Ensembl IDs absent from that primary annotation, `annotation.metadata_fallbacks` can add metadata from another GTF only for those missing output genes. Fallback IDs participate in mapping/auditing, but duplicate symbols already present in the primary annotation keep the primary mapping.

For human GENCODE releases, `source` and any numeric `version` are enough. ALIEN builds the official FTP URL as `release_<version>/gencode.v<version>.annotation.gtf.gz`:

```yaml
targets:
  - name: human_gencode47
    type: ensembl_gtf
    annotation:
      source: GENCODE
      version: "47"
```

For another Ensembl-style GTF origin, provide a local path:

```yaml
targets:
  - name: my_annotation
    type: ensembl_gtf
    annotation:
      source: MyProvider
      version: "2026-05"
      path: data/annotations/my_provider.gtf.gz
```

or a URL:

```yaml
targets:
  - name: my_remote_annotation
    type: ensembl_gtf
    annotation:
      source: MyProvider
      version: "2026-05"
      url: https://example.org/annotations/my_provider.gtf.gz
```

ALIEN caches URL-based target annotations under `data/alien_sources/targets/<target_name>/`.

If a GTF uses different attribute names, map them with `annotation.attributes`:

```yaml
targets:
  - name: custom_annotation
    type: ensembl_gtf
    annotation:
      source: MyProvider
      path: data/annotations/custom.gtf.gz
      attributes:
        gene_id: ID
        gene_name: Name
        gene_biotype: biotype
```

These keys refer to attributes in the ninth GTF field, not the fixed positional GTF columns.

Non-Ensembl target ID systems, such as Entrez, UniProt, or RefSeq output GMTs, are not supported by this adapter yet.

`output_genes` defines the Ensembl IDs that belong to a target output namespace when the downstream dataset has its own measured-gene output gene set. Normal whole-annotation builds can omit it.

Target ID set rules:

- no `output_genes` and no `gene_filter`: use all IDs from the annotation GTF.
- `output_genes`: use IDs from the configured output gene file/list.
- `gene_filter`: use IDs present in both the annotation GTF and the configured filter file/list.

```yaml
targets:
  - name: human_gencode47_study_only
    type: ensembl_gtf
    annotation:
      source: GENCODE
      version: "47"
    output_genes: data/study/count_matrix.tsv
```

If the matrix is tabular and the output gene ID column is known, use the explicit form:

```yaml
targets:
  - name: human_gencode47_study_only
    type: ensembl_gtf
    annotation:
      source: GENCODE
      version: "47"
    output_genes:
      path: data/study/expression.tsv.gz
      id_column: feature_id
```

Without `id_column`, ALIEN tries common gene-ID column names and then falls back to the first tabular column. For Parquet files, `id_column: index` reads the row index.

If the output-gene file also contains gene symbols, provide `symbol_column`. ALIEN uses those symbols as an additional mapping helper for output genes absent from the annotation GTF, and records the metadata source in `metadata/gene_mapping_<target>.tsv.gz`:

```yaml
targets:
  - name: study_expression_ids
    type: ensembl_gtf
    annotation:
      source: GENCODE
      version: "47"
    output_genes:
      path: data/study/expression.tsv.gz
      id_column: Ensembl_gene_ID
      symbol_column: gene_symbol
```

For dataset-specific annotations, add a metadata fallback instead of replacing the primary annotation. This is useful when the final output IDs come from a measured matrix, but the preferred biological mapping helper is still an official release such as GENCODE:

```yaml
targets:
  - name: tcga_recount3_gencode29
    type: ensembl_gtf
    annotation:
      source: GENCODE
      version: "29"
      metadata_fallbacks:
        - source: recount3
          version: G029
          path: data/recount3/human.gene_sums.G029.gtf.gz
    output_genes:
      path: data/recount3/tcga_gencode_v29_output_genes.tsv.gz
      id_column: Ensembl_gene_ID
```

The default fallback mode is deliberately conservative: ALIEN loads the fallback GTF, selects only output IDs missing from the primary annotation, and records the selected rows as `metadata_fallback` in `metadata/gene_mapping_<target>.tsv.gz`. The audit table `metadata/target_metadata_fallbacks.tsv` records how many output IDs were missing before and after each fallback.

`gene_filter` is the stricter alternative for true restriction behavior. It keeps only IDs present in both the annotation and the configured file/list:

```yaml
targets:
  - name: human_gencode47_filtered
    type: ensembl_gtf
    annotation:
      source: GENCODE
      version: "47"
    gene_filter:
      path: data/study/allowed_genes.tsv
      id_column: ensembl_gene_id
```

Use only one of `output_genes` or `gene_filter` for a target. ALIEN rejects configs that define both because they mean different set operations.

The same shape works from Python because `alien.build()` accepts a config dictionary:

```python
from alien import build

cfg = {
    "sources": [{"type": "symbol_gmt", "path": "data/source.gmt"}],
    "targets": [
        {
            "name": "human_gencode47_study_only",
            "type": "ensembl_gtf",
            "annotation": {"source": "GENCODE", "version": "47"},
            "output_genes": {
                "path": "data/study/expression.tsv.gz",
                "id_column": "feature_id",
                "symbol_column": "gene_symbol",
            },
        }
    ],
}

result = build(cfg, outdir="results/alien_outputs", workers=4)
```

For code-only workflows, `output_genes` can also carry inline Ensembl IDs:

```python
"output_genes": {"ids": ["ENSG00000141510.18", "ENSG000002"]}
```

## Filtering

Size filters remove terms outside configured minimum and maximum mapped sizes:

```yaml
filtering:
  min_size_default: 10
  max_size_default: 500
  max_size_by_family:
    disease_phenotype: 1000   # example: a wider limit for one family
  drop_broad_disease_terms: true
```

`max_size_by_family` sets the upper limit per family; families not listed use `max_size_default`. The 10–500
defaults are measured in [docs/validation/b5_size_limits](validation/b5_size_limits/README.md). The 0.2 options
`max_size_disease` and `max_size_cancer` are still read, with a deprecation warning, until 0.4.

Families of the bundled sources: `biology_process_pathway`, `biology_function_location`, `disease_phenotype`,
`cancer_program` (MSigDB C4, C6, C9; named `cancer_dependency_state` before 0.3, a name still accepted with a
deprecation warning until 0.4) and `cell_line_signature` (DepMap, CCLE, NCI-60).

`broad_disease_regex` and `extra_broad_disease_regex` control broad disease-term removal (`disease_phenotype` family only). The defaults remove generic names ("disease", "cancer", "neoplasms"), top-level Disease Ontology classes ("immune system disease", "disease of cellular proliferation"), generic processes ("inflammation", "neoplasm metastasis") and top-level HPO organ-system categories ("abnormality of the eye"). Patterns are matched against the source name and against the name with underscores read as spaces, so they also reach MSigDB names such as `HP_ABNORMALITY_OF_THE_EYE`. Setting `broad_disease_regex` replaces the defaults; `extra_broad_disease_regex` adds to them.

`exclude_terms` holds named rules that remove terms by name, for any family, before size filtering:

```yaml
filtering:
  exclude_terms:
    hpo_modifiers: {enabled: false}            # keep HPO onset/inheritance terms
    my_rule:                                   # add a rule
      source_tags: [REACTOME]
      patterns: ["^REACTOME DISEASES OF "]
```

Rules merge by name with the bundled ones: `kegg_medicus_variant_and_pathogen`, `pathogen_specific_pathways`, `hpo_modifiers` and `experimental_disease_models` (listed in [config.md](config.md)). Patterns are case-insensitive regexes searched in the name with underscores read as spaces; `source_tags` limits a rule to those sources (empty means all). Removed terms get the reason `excluded_term` and the rule name in the `exclusion_rule` column of `metadata/removed_terms_size_filter.tsv.gz`.

## Redundancy

Redundancy filtering is configurable. ALIEN first collapses exact duplicate memberships, then clusters highly overlapping terms by Jaccard similarity within each namespace and family:

```yaml
redundancy:
  exact_duplicate_removal: true
  jaccard_cutoff: 0.85
  apply_per_family: true
```

`exact_duplicate_removal: false` skips the exact-membership pass, and `apply_per_family: false` compares terms across all families in a namespace (the per-family `source_priority` lists are concatenated in family order). Terms with Jaccard similarity strictly greater than `jaccard_cutoff` are treated as redundant. Representatives are chosen by `source_priority`, then larger mapped size, then names that do not start with a generic prefix ("regulation of", "process", ...), then shorter name, then term ID.

`redundancy.linkage` controls how similar pairs become clusters:

- `single` (default, the 0.1.x behaviour): similar terms are joined transitively. If A~B and B~C, all three form one cluster and one representative is kept, even when A and C are not similar to each other.
- `representative`: terms are visited in representative order; a term is removed only when it is above the cutoff against a term that was already kept, which is recorded as its `representative_term_id`. No chaining, so more terms survive.

The choice is recorded in provenance. Candidate pairs are found with a prefix-filter similarity join, so large families (tens of thousands of terms) filter in seconds.

Source priority is configured by family:

```yaml
source_priority:
  biology_process_pathway: [H, REACTOME, WIKIPATHWAYS, KEGG_MEDICUS, GOBP]
  biology_function_location: [GOMF, GOCC]
```

## Several Presets and Namespaces at Once

```bash
alien build-all pathways function_location disease_phenotype cancer_programs \
      --targets gencode47.yml gencode29.yml entrez.yml --outdir results/alien
```

Each targets file is YAML with a `targets:` list; the lists are joined. The result has one build directory per preset,
`results/alien/<preset>/gmt/<namespace>.gmt`, and `builds.tsv` with every GMT, its terms, genes and sha256. Without preset
names the four default presets are built, and without `--targets` each preset's own. `--decide NAME` keeps one term list
per preset, decided in that namespace. Lock files are read from and written to `--lock-dir` (default
`OUTDIR/locks/<preset>.lock.json`), so `--frozen` rebuilds everything.

## Names and Identifiers

`metadata/term_labels.tsv` gives each term a readable name and, where one exists, an identifier to join on. Names come
from the ontology releases MSigDB itself used; Enrichr disease terms are matched to MONDO and HPO by exact label or
exact synonym, never fuzzily, and what does not match is listed in `metadata/unmatched_term_names.tsv`.
`metadata/term_relations.tsv.gz` holds the parent-child links between kept terms.

GWAS Catalog libraries mix diseases with measurements such as "Hip Index". To keep only terms that are about diseases:

```yaml
filtering:
  exclude_terms:
    gwas_measurements:
      source_tags: [GWAS_CATALOG]
      trait_categories: [measurement, biological_process, other]
```

A term is removed when all of its categories are listed. `term_annotation: {enabled: false}` skips the downloads.

## Loading a Build Elsewhere

`metadata/memberships.parquet` holds every kept term-gene pair and loads faster than a GMT. In R:

```r
library(arrow); library(data.table)
members <- as.data.table(read_parquet("results/pathways/metadata/memberships.parquet"))
labels  <- fread("results/pathways/metadata/term_labels.tsv")
clusters <- fread("results/pathways/metadata/term_clusters.tsv.gz")

pathways <- split(as.character(members$gene), as.character(members$term_id))
result <- fgsea::fgsea(pathways, ranks)
result <- merge(result, labels, by.x = "pathway", by.y = "term_id")
result <- merge(result, clusters[, .(term_id, family)], by.x = "pathway", by.y = "term_id")
result[order(pval), .SD[1], by = family]     # the best term of each cluster
```

`metadata/universe_<target>.txt` lists every gene the target can hold, for tests that need a background.
`outputs.split_by: source_tag` adds one GMT per source under `gmt_by_source/`; `outputs.slim: family` adds
`gmt_slim/<namespace>.gmt` with one representative per cluster.

## One Term List for Several Cohorts

Each namespace is filtered on its own by default, so a term near a size limit can be kept on one annotation and lost on
another. To test the same terms everywhere, decide once:

```yaml
filtering:
  decision_namespace: gencode47     # one build with several targets: every target keeps the terms gencode47 keeps
```

or build each cohort separately from the term list of the first:

```bash
alien build pathways --override tcga.yml --terms-from results/gtex_pathways --outdir results/tcga_pathways
```

`--terms-from` takes an output directory, a GMT or a table with term IDs in the first column. The list is pinned in the
lock file. A listed term that has no genes in the new build stops it. `qc/term_set_exceptions.tsv` lists the kept terms
that are outside the size limits in a namespace.

## Restricting a Build to Measured Genes

A term is only as large as the part of it your experiment measured. `alien subset` applies a gene list to a finished
build, without the network and without mapping anything again:

```bash
alien subset results/alien_outputs/pathways --genes expressed_genes.txt --outdir results/pathways_expressed
```

The list holds one gene per line, or is a table whose first column holds the genes; it must use the ID type of the
build. Ensembl version suffixes and `_PAR_Y` are ignored. The new directory has the restricted GMT and
`metadata/term_universe.tsv`: for every term of the full build, its size, its size among your genes, the fraction left
and `tested`, which says whether it still has the minimum number of genes (the build's `min_size_default`, or
`--min-size`). `--keep-all-terms` writes the smaller terms too, so several cohorts can share one term list.

```python
import alien

library = alien.load("results/alien_outputs/pathways")
library.terms()                       # {term_id: genes}
library.frame()                       # one row per term and gene, with labels
library.representatives("family")     # {term_id: representative of its cluster}
result = library.restrict(genes)
result.library.terms(), result.universe
```

To see before testing which terms are fragile, name the gene lists in the config. Every kept term is then measured
against them, and `qc/report.md` counts the terms that would fall below the minimum:

```yaml
targets:
  - name: tcga_gencode29
    annotation: {source: GENCODE, version: "29"}
    reference_universes:
      expressed_in_lung: lung_genes.txt
```

## Mapping

ALIEN maps source symbols through audited human mapping resources:

- HGNC current symbols.
- HGNC previous and alias symbols.
- NCBI Gene history/info rescue, enabled by default for configured legacy source tags.
- Ensembl archive lookup, enabled by default for source Ensembl IDs absent from the target annotation, any configured target output genes/filter, and HGNC's current Ensembl IDs.

For each membership and target the decision order is: configured non-gene token; source Ensembl ID already in the target; Ensembl archive replacement (for retired source IDs only); HGNC symbol resolution; annotation candidates for the resolved symbol (preferring output genes, then the primary annotation over fallbacks and output-gene symbol rows, then a unique protein-coding gene); the official HGNC Ensembl ID as a tie-breaker; for `LOC<GeneID>` tokens, the gene that NCBI GeneID is now (following replaced IDs; every source, status `ncbi_gene_id`); NCBI Gene symbol rescue (only for `ncbi_gene.allowed_source_tags`); otherwise the membership is classified as ambiguous, unmapped or not in the output genes.

HGNC symbol resolution tries, in order: an exact current symbol, `gene_mapping.manual_symbol_repairs` (a repair never overrides an exact current symbol, but does override previous-symbol and alias matches), a legacy mitochondrial-genome name, an unambiguous previous symbol, an ambiguous previous symbol, an ambiguous alias, an unambiguous alias (`use_hgnc_alias_mapping: false` skips both alias steps), the same lookups ignoring letter case, and finally an Excel-date repair. Repairs apply to the `symbols` namespace too.

The extra rules, each with its own mapping status and switch:

| Rule | Example | Status | Option |
|---|---|---|---|
| Letter case | `C1ORF112` → C1orf112 | `hgnc_case_insensitive_symbol` | `case_insensitive_symbols` |
| Mitochondrial names | `ND1` → MT-ND1, `TRNK` → MT-TK (`COX1`/`COX2` stay ambiguous with PTGS1/PTGS2) | `mitochondrial_legacy_symbol` | `mitochondrial_legacy_symbols` |
| Spreadsheet dates | `1-Sep` → SEPTIN1, `6-MAR` → MARCHF6 (`1-Mar`/`2-Mar` stay ambiguous with MTARC1/MTARC2) | `excel_date_symbol` | `excel_date_symbols` |
| Short aliases | `HCC` in DisGeNET is not taken as HYCC1 | unmapped, reason `short_alias_rejected` | `min_alias_length` (4), `short_alias_source_tags` (DISGENET, JENSEN_DISEASES_TEXTMINING; `*` for all) |

All options sit under `gene_mapping`. Every membership mapped by anything other than a source Ensembl ID or an exact current symbol is listed once per token in `metadata/symbol_rescues.tsv.gz`, with how many memberships and terms it reached, so rescues can be spot-checked.

Ambiguous mappings (previous symbols and aliases shared by several genes included) are dropped rather than guessed and are written to `metadata/ambiguous_gene_mappings.tsv.gz`.

Disable these fallback layers explicitly when a build must avoid managed remote mapping resources:

```yaml
ncbi_gene:
  enabled: false

ensembl_archive:
  enabled: false
```

### Ensembl IDs, versions and pseudoautosomal genes

Every Ensembl ID ALIEN reads (source IDs, `output_genes`, annotation GTFs) is reduced to its stable ID: the version
is dropped, and the chrY copy of a pseudoautosomal gene collapses onto the gene's ID, whether it is written
`ENSG00000182378.15_PAR_Y` (GENCODE v25 and later, before v44) or `ENSGR0000182378.5` (earlier releases). A GMT
therefore lists a pseudoautosomal gene once. Expression matrices keyed by versioned IDs from those releases have
two rows for such a gene (X and Y); strip the version and the `_PAR_Y` suffix, and sum or pick one row, before
matching them to a GMT. From GENCODE v44 the chrY copies have IDs of their own and stay separate genes.

## Outputs

Every file and column is listed in [outputs.md](outputs.md), which is generated from the code. The most useful ones:

- `gmt/<namespace>.gmt`: one GMT per namespace (`symbols` plus each target).
- `metadata/source_manifest.tsv`: one row per resolved source collection with source tag, collection, URL and license note, term and member counts, and Enrichr resolution fields.
- `metadata/term_manifest.tsv.gz`: one row per term and namespace with `size_after_mapping`, `kept`, `removed_reason` (`excluded_term`, `broad_disease_term`, `too_small`, `too_large`, `exact_duplicate`, `jaccard_duplicate` or `no_mapped_genes`), `representative_term_id` and `redundancy_cluster_id`. A term can be kept in one namespace and removed in another.
- `metadata/source_provenance.json`: what the build read and how (versions, hashes, resources, settings).
- `metadata/symbol_rescues.tsv.gz`, `unmapped_genes.tsv.gz`, `ambiguous_gene_mappings.tsv.gz`, `dropped_non_gene_tokens.tsv.gz`, `ensembl_archive_audit.tsv.gz`, `ncbi_gene_rescue_audit.tsv.gz`: the mapping audit.
- `qc/mapping_summary.tsv`, `qc/mapping_status_summary.tsv`, `qc/redundancy_summary.tsv`, `qc/target_namespace_summary.tsv`, `qc/warnings.txt`.

`metadata/target_output_genes.tsv.gz` audits configured `output_genes`, including the input ID, stripped Ensembl ID, optional dataset-provided symbol, ID type, and whether the ID had annotation-helper metadata after primary annotation and metadata fallback rows were applied. Rows whose ID is not an Ensembl gene ID are kept with an empty `ensembl_gene_id` and counted in a warning. `metadata/target_metadata_fallbacks.tsv` audits fallback use per target. `qc/target_namespace_summary.tsv` summarizes `output_gene_source`, primary/fallback annotation helper sizes, annotation metadata coverage, and the number of target IDs missing annotation metadata.

## Command-Line Reference

```text
alien build CONFIG_OR_PRESET [--override FILE]... [--source-dir DIR] [--outdir DIR] [--workers N]
            [--output-mode full|minimal|gmt] [--dry-run] [--force] [--force-download]
            [--offline | --frozen] [--lock FILE] [--terms-from OUTDIR]
alien fetch CONFIG_OR_PRESET [--override FILE]... [--source-dir DIR] [--lock FILE] [--force-download]
alien validate CONFIG_OR_PRESET [--override FILE]...
alien build-all [PRESET]... [--targets FILE]... --outdir DIR [--decide NAMESPACE] [--lock-dir DIR]
            [--source-dir DIR] [--workers N] [--output-mode full|minimal|gmt] [--frozen]
alien verify OUTDIR
alien subset OUTDIR --genes LIST --outdir SUBSET_DIR
alien config show [CONFIG_OR_PRESET] [--override FILE]...
alien config schema
alien presets
alien --version
```

Global options: `-v/--verbose` (debug logging and full tracebacks), `-q/--quiet` (warnings and errors only), `--log-file FILE`. `python -m alien` is equivalent to `alien`.

Exit codes: `0` success, `2` invalid configuration, `3` input data problem (missing or malformed source files, term-ID collisions, `alien verify` mismatches), `4` network or cache problem (download failed, offline resource missing, lock mismatch), `1` anything unexpected. Errors print one line; add `--verbose` for the traceback.

## Python API

```python
from alien import build, fetch, load_config

config = load_config("my-study.yml")  # a validated AlienConfig
fetch("my-study.yml")  # writes alien.lock.json
result = build("my-study.yml", frozen=True, workers=8, output_mode="minimal")
result.gmt_paths["gtex_v11_gencode47"]  # Path to the GMT
result.term_counts  # terms per namespace
result.mapping_summary  # qc/mapping_summary.tsv as a DataFrame
```

`build()` accepts a preset name, a YAML path, a dict or an `AlienConfig`, plus keyword options `outdir`, `source_dir`, `workers`, `output_mode`, `overrides`, `dry_run`, `force`, `force_download`, `offline`, `frozen` and `lock`. The library logs to the `alien` logger and never configures logging itself.

## Custom Source Types

A project can add its own source type without forking ALIEN. Publish a function `load(options: dict, cache) -> pandas.DataFrame` that returns the canonical membership columns (at least `term_id` and `gene_symbol`) under the `alien.sources` entry-point group:

```toml
[project.entry-points."alien.sources"]
internal_db = "my_package.alien_source:load"
```

and configure it:

```yaml
sources:
  - type: plugin
    plugin: internal_db
    options: {release: "2026-03"}
```

## Citing a build

Cite ALIEN itself through `CITATION.cff`, and identify the gene sets you used by three values from the output
directory, which together pin every input byte and every output byte:

- the ALIEN version (`alien_version` in `MANIFEST.json`);
- the sha256 of `metadata/alien.lock.json` (the remote resources and choices the build used);
- the sha256 of `MANIFEST.json` (every output file's hash).

For example: "GMTs built with ALIEN 0.3.0, preset pathways, lock sha256 `9f2c…`, manifest sha256 `41ab…`".
`shasum -a 256 OUTDIR/metadata/alien.lock.json OUTDIR/MANIFEST.json` prints both. Anyone holding the same source
directory can rebuild with `alien build pathways --frozen --lock OUTDIR/metadata/alien.lock.json` and check the result
with `alien verify`.

