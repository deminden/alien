# Example source plugin

The smallest useful ALIEN source plugin. `src/alien_example_plugin/__init__.py` reads a two-column TSV (`term`,
`gene`) and returns canonical memberships; `pyproject.toml` publishes it under the `alien.sources` entry-point
group as `example_tsv`. The contract a plugin must meet is `alien.sources.registry.SourcePlugin`: string columns
from `alien.schema.CANONICAL_COLUMNS` only, `term_id` and `gene_symbol` filled, and `source_tag` and `family`
filled or set in the source config. CI installs this package and runs `tests/sources/test_example_plugin.py`.
