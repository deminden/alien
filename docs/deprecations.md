# Deprecations

Everything below still works and warns. Each group is removed together in the release named.

## Removed in 0.3

| What | Use instead | Where |
|---|---|---|
| `import alien.presets` | `alien.config` (`list_presets`, `load_preset_config`, ...) | `src/alien/presets.py` |
| `alien.sources.build_hgnc_maps`, `read_output_genes`, `gencode_annotation_url`, `resolve_enrichr_library`, `read_symbol_gmt_source`, `read_canonical_memberships`, `read_msigdb_like_table` | the modules named in `alien.sources._MOVED` | `src/alien/sources/__init__.py` |
| `alien.mapping.resolve_current_symbol` | `alien.mapping.resolve_symbol` | `src/alien/mapping/__init__.py` |
| `resolve_symbol(..., use_alias=, case_insensitive=)` | `resolve_symbol(..., options=SymbolOptions(...))` | `src/alien/mapping/symbols.py` |
| Config keys `annotation_gtf`, `gencode_version` in a target | `annotation.path`, `annotation.version` | `src/alien/config/targets.py` |
| Other 0.1.x key spellings mapped by `_rename` | the canonical names in docs/config.md | `src/alien/config/base.py` |

## Removed in 0.4

| What | Use instead | Where |
|---|---|---|
| `filtering.max_size_disease`, `filtering.max_size_cancer` | `filtering.max_size_by_family` | `src/alien/config/filtering.py` |
| Family name `cancer_dependency_state` (configs, `source_priority`, local inputs, `Family.CANCER_DEPENDENCY_STATE`) | `cancer_program` | `src/alien/model.py`, `src/alien/config/families.py` |
