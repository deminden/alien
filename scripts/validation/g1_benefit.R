#!/usr/bin/env Rscript
# G1 benefit study: rank of the known target KEGG pathway in the GEO2KEGG compendium (GSEABenchmarkeR) when the same
# pathways come from msigdbr as is, from raw Enrichr, or from ALIEN builds of the same libraries.
#
# Usage: g1_benefit.R ALIEN_MAPPING_DIR ALIEN_DEFAULT_DIR ENRICHR_KEGG_GMT HGNC_TABLE KEGG_LIST OUT_DIR
#   ALIEN_MAPPING_DIR  build of KEGG_LEGACY + Enrichr KEGG_2021_Human with size and redundancy filters off
#   ALIEN_DEFAULT_DIR  build of KEGG_LEGACY with the default size (10-500) and redundancy (Jaccard 0.85) filters
#   ENRICHR_KEGG_GMT   the Enrichr KEGG_2021_Human library as downloaded
#   HGNC_TABLE         hgnc_complete_set.txt used for the dataset's Entrez -> symbol conversion
#   KEGG_LIST          https://rest.kegg.jp/list/pathway/hsa, for the target pathway names in Enrichr
suppressPackageStartupMessages({
  library(GSEABenchmarkeR)
  library(fgsea)
  library(msigdbr)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 6)
names(args) <- c("mapping", "default", "enrichr", "hgnc", "kegg", "out")
dir.create(args[["out"]], recursive = TRUE, showWarnings = FALSE)
set.seed(1)

# Targets given as disease names in the compendium, mapped to their KEGG pathway; diseases without a KEGG disease
# pathway (ovarian neoplasms, COPD) are left out.
NAMED_TARGETS <- c(
  "Diabetes Mellitus Type2" = "04930",
  "Lupus Erythematosus Systemic" = "05322",
  "Parkinson disease" = "05012",
  "Pancreatic Neoplasms" = "05212"
)

read_gmt <- function(path) {
  lines <- strsplit(readLines(path), "\t", fixed = TRUE)
  sets <- lapply(lines, function(x) unique(x[-(1:2)][nzchar(x[-(1:2)])]))
  names(sets) <- vapply(lines, `[[`, character(1), 1)
  sets
}

hgnc <- fread(args[["hgnc"]], select = c("symbol", "entrez_id"), colClasses = "character")[nzchar(entrez_id)]
entrez_to_symbol <- setNames(hgnc$symbol, hgnc$entrez_id)
kegg_names <- fread(args[["kegg"]], header = FALSE, col.names = c("id", "name"))
kegg_names[, name := sub(" - Homo sapiens \\(human\\)$", "", name)]

msig <- as.data.table(msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:KEGG_LEGACY"))
kegg_term <- unique(msig[, .(gs_name, kegg = gs_exact_source)])

alien_labels <- fread(file.path(args[["mapping"]], "metadata", "term_labels.tsv"))
alien_map <- read_gmt(file.path(args[["mapping"]], "gmt", "symbols.gmt"))
alien_default <- read_gmt(file.path(args[["default"]], "gmt", "symbols.gmt"))
raw_enrichr <- read_gmt(args[["enrichr"]])

# Every library is keyed by KEGG pathway ID, so the target is found the same way in each.
key_by <- function(sets, keys) {
  keep <- !is.na(keys)
  setNames(sets[keep], keys[keep])
}
legacy_key <- function(term_ids) alien_labels$external_id[match(term_ids, alien_labels$term_id)]
enrichr_key <- function(names) kegg_names$id[match(names, kegg_names$name)]
alien_enrichr_key <- function(term_ids) enrichr_key(alien_labels$display_name[match(term_ids, alien_labels$term_id)])

legacy_ids <- grep("^MSIGDB_KEGG_LEGACY__", names(alien_map), value = TRUE)
enrichr_ids <- grep("^ENRICHR_KEGG_2021", names(alien_map), value = TRUE)
libraries <- list(
  msigdbr_entrez = list(universe = "entrez", sets = key_by(
    split(msig$ncbi_gene, msig$gs_name)[kegg_term$gs_name], kegg_term$kegg
  )),
  msigdbr_symbol = list(universe = "symbol", sets = key_by(
    split(msig$gene_symbol, msig$gs_name)[kegg_term$gs_name], kegg_term$kegg
  )),
  alien_legacy = list(universe = "symbol", sets = key_by(alien_map[legacy_ids], legacy_key(legacy_ids))),
  alien_legacy_default = list(universe = "symbol", sets = key_by(alien_default, legacy_key(names(alien_default)))),
  enrichr_raw = list(universe = "symbol", sets = key_by(raw_enrichr, enrichr_key(names(raw_enrichr)))),
  alien_enrichr = list(universe = "symbol", sets = key_by(alien_map[enrichr_ids], alien_enrichr_key(enrichr_ids)))
)
# H3: the ncbi_gene namespace needs no conversion of the datasets' Entrez IDs; and the representatives of the `family`
# clusters of the default build, where a target that is not a representative is read at its representative's rank.
represented_by <- list()
ncbi_path <- file.path(args[["mapping"]], "gmt", "entrez.gmt")
if (file.exists(ncbi_path)) {
  alien_ncbi <- read_gmt(ncbi_path)
  ncbi_ids <- grep("^MSIGDB_KEGG_LEGACY__", names(alien_ncbi), value = TRUE)
  libraries$alien_ncbi <- list(universe = "entrez", sets = key_by(alien_ncbi[ncbi_ids], legacy_key(ncbi_ids)))
}
clusters_path <- file.path(args[["default"]], "metadata", "term_clusters.tsv.gz")
if (file.exists(clusters_path)) {
  clusters <- fread(clusters_path)[target_namespace == "symbols"]
  heads <- unique(clusters$family)
  libraries$alien_family <- list(universe = "symbol", sets = key_by(alien_default[heads], legacy_key(heads)))
  represented_by$alien_family <- setNames(legacy_key(clusters$family), legacy_key(clusters$term_id))
}
# The same msigdbr sets a second time: fgsea p-values are permutation-based, so this pair shows how far two runs on
# identical gene sets differ, the noise floor for every other comparison.
libraries$msigdbr_symbol_rerun <- libraries$msigdbr_symbol
libraries <- lapply(libraries, function(lib) {
  lib$sets <- lapply(lib$sets, function(s) unique(as.character(s)))
  lib
})
cat(sprintf("%s: %d pathways\n", names(libraries), vapply(libraries, function(l) length(l$sets), integer(1))), sep = "")

compendium <- loadEData("geo2kegg", preproc = FALSE)
targets <- vapply(compendium, function(x) {
  t <- paste(notes(x)$targetGeneSets, collapse = ";")
  if (t %in% names(NAMED_TARGETS)) t <- NAMED_TARGETS[[t]]
  if (grepl("^[0-9]{5}$", t)) paste0("hsa", t) else NA_character_
}, character(1))
compendium <- compendium[!is.na(targets)]
targets <- targets[!is.na(targets)]
compendium <- runDE(maPreproc(compendium), de.method = "limma")

rows <- list()
for (dataset in names(compendium)) {
  stat <- rowData(compendium[[dataset]])$limma.STAT
  names(stat) <- rownames(compendium[[dataset]])
  stat <- stat[is.finite(stat)]
  symbol_stat <- stat[names(stat) %in% names(entrez_to_symbol)]
  names(symbol_stat) <- entrez_to_symbol[names(symbol_stat)]
  symbol_stat <- symbol_stat[!duplicated(names(symbol_stat))]
  for (label in names(libraries)) {
    lib <- libraries[[label]]
    ranks <- if (identical(lib$universe, "entrez")) stat else symbol_stat
    target <- targets[[dataset]]
    if (!is.null(represented_by[[label]]) && target %in% names(represented_by[[label]])) {
      target <- represented_by[[label]][[target]]
    }
    res <- as.data.table(fgsea(lib$sets, ranks, minSize = 10, maxSize = 500, eps = 0))
    res[, rank := frank(pval, ties.method = "average")]
    hit <- res[pathway == target]
    target_set <- lib$sets[[target]]
    rows[[length(rows) + 1]] <- data.table(
      dataset = dataset, target = target, library = label,
      universe = length(ranks), tested_terms = nrow(res),
      target_size = if (is.null(target_set)) NA_integer_ else length(target_set),
      target_in_universe = if (is.null(target_set)) NA_integer_ else sum(target_set %in% names(ranks)),
      target_tested = nrow(hit) == 1,
      target_rank = if (nrow(hit) == 1) hit$rank else NA_real_,
      target_relative_rank = if (nrow(hit) == 1) hit$rank / nrow(res) else NA_real_,
      target_pval = if (nrow(hit) == 1) hit$pval else NA_real_,
      target_nes = if (nrow(hit) == 1) hit$NES else NA_real_
    )
  }
}
per_dataset <- rbindlist(rows)
per_dataset[, target_retention := target_in_universe / target_size]
fwrite(per_dataset, file.path(args[["out"]], "per_dataset.tsv"), sep = "\t")

summary <- per_dataset[, .(
  datasets = .N,
  target_tested = sum(target_tested),
  median_universe = median(universe),
  median_target_retention = round(median(target_retention, na.rm = TRUE), 4),
  min_target_retention = round(min(target_retention, na.rm = TRUE), 4),
  median_relative_rank = round(median(target_relative_rank, na.rm = TRUE), 4),
  mean_relative_rank = round(mean(target_relative_rank, na.rm = TRUE), 4),
  target_p_below_0.05 = sum(target_pval < 0.05, na.rm = TRUE)
), by = library]
fwrite(summary, file.path(args[["out"]], "summary.tsv"), sep = "\t")

# Paired comparisons on datasets where both libraries tested the target; Wilcoxon signed-rank on relative ranks.
pairs <- list(
  c("msigdbr_symbol_rerun", "msigdbr_symbol"),
  c("alien_legacy", "msigdbr_symbol"), c("alien_legacy", "msigdbr_entrez"),
  c("alien_legacy_default", "alien_legacy"), c("alien_enrichr", "enrichr_raw"),
  c("alien_ncbi", "msigdbr_entrez"), c("alien_family", "alien_legacy_default")
)
pairs <- Filter(function(p) all(p %in% names(libraries)), pairs)
paired <- rbindlist(lapply(pairs, function(p) {
  a <- per_dataset[library == p[[1]], .(dataset, a = target_relative_rank)]
  b <- per_dataset[library == p[[2]], .(dataset, b = target_relative_rank)]
  m <- merge(a, b, by = "dataset")[!is.na(a) & !is.na(b)]
  d <- m$a - m$b
  data.table(
    comparison = paste(p, collapse = " vs "), datasets = nrow(m),
    better = sum(d < 0), worse = sum(d > 0), same = sum(d == 0),
    median_difference = round(median(d), 4),
    wilcoxon_p = if (any(d != 0)) signif(suppressWarnings(wilcox.test(d)$p.value), 3) else NA_real_
  )
}))
fwrite(paired, file.path(args[["out"]], "paired.tsv"), sep = "\t")
writeLines(c(
  sprintf("msigdbr %s (%s), fgsea %s, GSEABenchmarkeR %s, R %s", packageVersion("msigdbr"), unique(msig$db_version),
          packageVersion("fgsea"), packageVersion("GSEABenchmarkeR"), getRversion())
), file.path(args[["out"]], "versions.txt"))
print(summary)
print(paired)
