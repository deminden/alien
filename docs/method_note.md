# ALIEN Method Note

ALIEN builds gene-set GMT files when source libraries and analysis namespaces do not line up cleanly. Source collections often mix current symbols, retired symbols, aliases, source Ensembl IDs, and occasional non-gene tokens. Downstream workflows, meanwhile, may require a specific target annotation release.

ALIEN treats integration as an audited projection problem. Every input source is normalized into one membership table, mapped through deterministic human gene resources, filtered, deduplicated, and written with QC records that explain what happened.

## Design

ALIEN accepts these source styles:

- Managed MSigDB release archives through the Python `msigdb_remote` reader.
- Managed Enrichr libraries through the Python `enrichr_remote` reader.
- Local MSigDB-like tables with symbols and additional source identifiers.
- Symbol-only GMT libraries, including local Enrichr-style exports.
- Tables already in ALIEN's canonical membership layout, and source types provided by other packages through the `alien.sources` entry-point group.

The builder creates a current-symbol namespace for display/review and any number of configured target namespaces. The implemented target adapter is `ensembl_gtf`: each target separates the output gene set from the annotation helper. By default, one Ensembl-style annotation GTF provides both; with `output_genes`, a dataset file/list defines the final output gene namespace and the GTF is primarily a symbol/metadata helper; with `gene_filter`, the final namespace is the intersection of annotation IDs and configured filter IDs. The GTF can come from GENCODE by version or from another annotation origin via a local path or URL, as long as gene ID and symbol attributes are present or mapped in config. In `output_genes`, `id_column` must contain Ensembl IDs; `symbol_column` is optional helper metadata for output genes absent from the GTF.

For dataset-specific output namespaces, the primary annotation can receive metadata fallbacks without being replaced. `annotation.metadata_fallbacks` loads a secondary GTF, adds only output IDs missing from the primary annotation, and records those rows as fallback metadata. When the same symbol is present in both primary and fallback annotations, the primary annotation remains the preferred mapping candidate. This keeps official releases such as GENCODE as the mapping authority while allowing resources such as recount3 to explain measured IDs absent from the official release file.

## Mapping: the decision chain

Each distinct (symbol, source Ensembl ID, NCBI-allowed) key is resolved once per target namespace. The first step
that decides wins. Every step has an audit status written to `qc/mapping_status_summary.tsv`, and every member mapped
by anything other than a source Ensembl ID or an exact current symbol is listed once per token in
`metadata/symbol_rescues.tsv.gz`. Measured precision is from hand- and NCBI-judged samples of the five presets
([a4_rescue_precision](validation/a4_rescue_precision/README.md); Wilson 95% lower bounds).

| # | Step | Status (or table) | Evidence |
|---|---|---|---|
| 0 | A member listed by NCBI Gene ID (`NCBIGene:<GeneID>`, the DisGeNET sources) is looked up by ID, following one replacement; HGNC's NCBI Gene ID column names the gene, and steps 5 and 6 choose its target ID as for that current symbol | `direct_ncbi_gene_id`; else `unmapped_drop` with `ncbi_gene_id_withdrawn` or `ncbi_gene_id_unknown` | [c1_disgenet](validation/c1_disgenet/README.md): same target gene as the database's symbol for 20,678 genes, another for 2 (v47) |
| 1 | Missing-value tokens (`NA`, `-`, empty, ...) and configured non-gene tokens are dropped | `non_gene_token_drop` (`dropped_non_gene_tokens`) | [a2b_missing_tokens](validation/a2b_missing_tokens/README.md): `NA` was mapped to XK in 227 CCLE terms |
| 2 | A source Ensembl ID in the target is kept, unless HGNC's ID for the exact current symbol is another target gene | `direct_source_ensembl`; else `hgnc_ensembl_preferred` (`source_ensembl_disagreements`) | [a3_source_ensembl](validation/a3_source_ensembl/README.md): 78 pairs on v47, all HGNC right; large on recount3 v29 (alternate-haplotype copies) |
| 3 | A retired source Ensembl ID with exactly one archive replacement in the target is rescued | `ensembl_archive_*` (`ensembl_archive_audit`) | archive replacements are unique by construction |
| 4 | HGNC symbol rules, in the order of [symbol_rules.md](symbol_rules.md): exact, manual repair, legacy mitochondrial name; previous, alias (withdrawn symbols and short aliases of text-mined sources guarded); case-insensitive; spreadsheet dates; protein-coding tie-break | `hgnc_current_symbol`, `hgnc_previous_symbol` (≥ 0.96), `hgnc_alias_symbol` (≥ 0.96 in cell-line libraries; 4-character DisGeNET aliases 0.21, hence the 5-character minimum), `hgnc_case_insensitive_symbol` (≥ 0.96), `mitochondrial_legacy_symbol` (≥ 0.88), `excel_date_symbol` (≥ 0.92), `hgnc_protein_coding_tiebreak` (all 5 tokens right); ambiguous matches are dropped (`ambiguous_gene_mappings`) | [a4_rescue_precision](validation/a4_rescue_precision/README.md), [a2c_withdrawn](validation/a2c_withdrawn/README.md) |
| 5 | When HGNC's Ensembl ID for the resolved symbol is in the target and no annotation gene of that name is, HGNC's ID wins | `hgnc_ensembl_preferred` | [a1_annotation_hgnc](validation/a1_annotation_hgnc/README.md): 1 symbol on v47, 25 on v29, all hand-checked |
| 6 | Otherwise annotation candidates are ranked: output genes, primary annotation over fallbacks, a unique protein-coding gene; HGNC's ID breaks remaining ties | `hgnc_current_symbol`, `hgnc_ensembl_tiebreak` (≥ 0.96) | [a4_rescue_precision](validation/a4_rescue_precision/README.md) |
| 7 | `LOC<GeneID>` tokens through the NCBI Gene ID they encode | `ncbi_gene_id` (≥ 0.96) | idem |
| 8 | NCBI Gene history, then gene_info synonyms, for the configured legacy source tags | `ncbi_gene_history` (≥ 0.74, 11 of 11), `ncbi_gene_info_synonym` (≥ 0.84, 20 of 20) | idem |
| 9 | Anything left is unmapped, with a reason: `not_in_primary_assembly`, `locus_without_gene_id`, `not_in_target`, `not_in_output_genes`, `unmapped_symbol` | `unmapped_drop`, `not_in_target` (`unmapped_genes`) | [changes_a1_to_c10](validation/changes_a1_to_c10/) |

Pseudoautosomal genes: `_PAR_Y` and the older `ENSGR` spelling are reduced to the stable X-copy ID, so a GMT holds one
ID per PAR gene; expression matrices keyed by versioned IDs keep both rows and must collapse them the same way
([A5 in CHANGES](validation/CHANGES.md)).

## Term identity, filters and redundancy

Before mapping, ALIEN checks that each `term_id` refers to one source-term identity. Merging two source terms under one identifier would silently union their genes while one term's metadata wins, so by default the colliding identities are kept apart: the first keeps the ID and each other one gets a stable hash suffix. `metadata/term_id_collisions.tsv` records every case; the build can instead be configured to stop or to merge.

Filtering records dropped non-gene tokens, curated name exclusions (`filtering.exclude_terms`: for example KEGG MEDICUS mutant-variant and pathogen copies of reference pathways, pathways named after one pathogen, HPO onset and inheritance modifiers, and animal-model disease terms), broad disease categories, size-filtered terms, and redundancy removals; each excluded term names the rule that removed it. Redundancy filtering first collapses exact duplicate memberships, then clusters terms whose Jaccard similarity is above the configured cutoff within each namespace and family. Comparisons use Jaccard similarity strictly greater than the cutoff. A representative term is chosen by source priority first (unlisted sources last), then larger mapped size, then names that do not start with a generic prefix such as "regulation of", then the shorter name, then the term ID. By default clusters use single linkage (similar terms are joined transitively, so a chain A~B~C becomes one cluster); `redundancy.linkage: representative` instead removes a term only when it is above the cutoff against an already kept, better-ranked term. Candidate pairs come from a prefix-filter similarity join: genes are ranked from rarest to most common, and two terms can only exceed the cutoff if they share a gene among the first |S| - ceil(t|S|) + 1 genes of each, so ubiquitous genes no longer make the comparison quadratic. The result is identical to comparing every pair. The step guarantees that, within one namespace and family, no two kept terms share a gene set or exceed the Jaccard cutoff against each other. It does not remove nested terms or make the kept terms independent: in the pathways preset 86% of kept terms are nested in or contain another, and pruning up to 2,200 more near-copies changes the effective number of independent sets (participation ratio of the Jaccard matrix) only from 2,341 to at most 2,616 (docs/validation/b1_redundancy). Every full build ships the overlap as data: `metadata/term_clusters.tsv.gz` groups the kept terms at three levels and `qc/multiplicity.tsv` gives the effective number of terms per source, 2,339 for the 7,688 pathway terms; false discovery rates are still computed over the terms tested, and the clusters serve to count and report findings (docs/validation/b2_clusters). Overlap between tested terms is better handled at test time, for example by decorrelated enrichment as in rsfgsea-decor, or by reading results cluster by cluster. `redundancy.overlap_cutoff` (with `min_size_ratio`) and `redundancy.scope: across_sources` are available for stronger pruning.

DisGeNET's scored sources (`disgenet`, `disgenet_sqlite`) choose members before mapping: entry types, pairs supported only by excluded databases, a score threshold (optionally relaxed per disease), and a cap with a fixed order for tied scores (publications, evidence index, NCBI Gene ID). DisGeNET's score is an aggregate over its databases and cannot be recomputed for a subset, so excluding a database removes pairs that rest on it alone; it does not rescore the others.

Source priority is configured per term family because different biological domains have different preferred authorities. For example, pathway outputs can prefer Reactome over broader ontology-derived terms, while disease outputs can prefer curated disease sources over noisier text-mined libraries. Priority only decides between redundant alternatives; it does not remove non-overlapping terms from lower-priority sources.

The primary GMT output is intentionally simple: one combined GMT per namespace. The surrounding metadata explains how each term reached that output.

## Reproducibility

ALIEN writes a compact source manifest, source provenance, package versions, target coverage summaries, mapping summaries, and warning logs. Provenance is assembled from what the build actually read: the ALIEN version, every package version, the sha256 of the effective configuration and of every input file, and every remote resource with its URL, hash and upstream version. `alien fetch` pins remote resources in `alien.lock.json`, and `alien build --frozen` reproduces a build from that lock without network access. Outputs are byte-for-byte reproducible, also when built in different directories, apart from `source_provenance.json` (its timestamp, which honours `SOURCE_DATE_EPOCH`, and the absolute path roots); paths under the config or source directory are written as `${config_dir}/...` and `${source_dir}/...`. Every build also writes the lock of what it used (`metadata/alien.lock.json`); each output directory carries a `MANIFEST.json` that `alien verify` checks. `metadata/source_manifest.tsv` is the main article/protocol record for exact source collections: it lists each resolved source collection once, with term/member counts and Enrichr exact/regex resolution details when relevant. `metadata/target_metadata_fallbacks.tsv` records any secondary annotation files used to add metadata for missing output IDs. Enabled sources are required; missing source libraries stop the build rather than silently weakening the output. The source cache remains outside the package so license-sensitive resources can be managed by each user.

## Cache And Performance

Managed downloads are treated as reproducible source artifacts, while ALIEN keeps its own derived caches for repeated builds. MSigDB remote releases are checksum-verified and unpacked from the configured release archive; each RDS collection file is parsed once (cached by its sha256) and the matching rows are normalized into Parquet membership caches. Parsed GENCODE gene tables are cached by GTF sha256, and NCBI Gene rescue maps are stored in a prepared form keyed by the input hashes.

Large builds reuse those derived caches unless `--force-download` or source-level `force: true` is requested. Mapping resolves each distinct key once per target and joins the outcomes back to memberships, so it needs no process pool. Redundancy filtering runs per (namespace, family) group, in parallel when workers are available, using the prefix-filter join and union-find clustering. These optimizations are intended to change runtime, not output semantics; audit tables and GMT outputs remain deterministic for the same inputs and configuration.

## Limitations

What ALIEN does is measured on its own presets; what it does not do, or what was not validated:

- **No shown benefit for enrichment.** Equivalence with the MSigDB sources and annotation-version sensitivity are
  measured ([g1_equivalence](validation/g1_equivalence/README.md), [g1_version_sensitivity](validation/g1_version_sensitivity/README.md)).
  On 38 GEO2KEGG microarray datasets the target KEGG pathway ranks the same with ALIEN's GMTs as with msigdbr or raw
  Enrichr ([g1_benefit](validation/g1_benefit/README.md)); RNA-seq with Ensembl IDs has no such benchmark here.
- **Redundancy is not independence.** The filter removes near-copies only; nested terms remain (86% of kept pathway
  terms), and correlated tests must be handled at analysis time. Preranked FDR
  does not do that: random labels pass it for 6-14% of pathway terms ([b4_calibration](validation/b4_calibration/README.md)).
- **Text-mined evidence.** DisGeNET pairs below a score of 0.1 rest on text mining alone (0.01 per publication); the
  preset asks for at least five publications or stronger evidence. Studied genes stay over-represented: TNF is in a
  third of the DisGeNET terms ([c1_disgenet](validation/c1_disgenet/README.md)). DisGeNET v7.0 ends in early 2020. Jensen
  experimental sets are unscored.
- **Small samples for rare statuses.** Precision of NCBI history, NCBI synonyms, manual repairs and
  `hgnc_ensembl_preferred` rests on 2 to 20 tokens each.
- **recount3 alternate-haplotype IDs.** Whether recount3 quantifies the alternate copies that ALIEN now maps to the
  primary gene was not checked ([a3 addendum](validation/a3_source_ensembl/README.md)).
- **Scope.** Human genes, HGNC symbols and Ensembl-style target namespaces only; Entrez or UniProt targets are future
  adapters. Licences of Enrichr upstream libraries are recorded but not verified ([sources.md](sources.md)).
