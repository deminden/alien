# Smoke test for the helpers in examples/analysis/sex_contrast_common.R, on the golden fixture's build output.
# Needs only data.table and ggplot2. Run: Rscript tests/r/test_examples_smoke.R REPO_ROOT

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[[1]] else "."
source(file.path(root, "examples", "analysis", "sex_contrast_common.R"))

check <- function(condition, message) {
  if (!isTRUE(condition)) stop(message, call. = FALSE)
}

# Ensembl IDs: version and the pseudoautosomal Y suffix are both removed.
ids <- strip_ensembl_version(c("ENSG00000141510.18", "ENSG00000002586.20_PAR_Y", "ENSG00000002586.20", "ENSG000002"))
check(identical(ids, c("ENSG00000141510", "ENSG00000002586", "ENSG00000002586", "ENSG000002")), "strip_ensembl_version")

# GMTs read as the examples read them.
build <- file.path(root, "tests", "golden", "expected", "full")
gmt_path <- file.path(build, "gmt", "fixture_annotation.gmt")
gmt <- read_gmt(gmt_path)
check(length(gmt) > 0, "read_gmt returned no terms")

# Labels: without term_labels.tsv the ID is parsed; with it, the upstream name is used.
term <- names(gmt)[[1]]
parsed <- pretty_term(term)
check(is.character(parsed) && nzchar(parsed), "pretty_term without labels")
loaded <- load_term_labels(gmt_path)
check(loaded > 0, "load_term_labels found no labels")
labels <- fread(file.path(build, "metadata", "term_labels.tsv"), sep = "\t", quote = "", na.strings = NULL)
row <- labels[term_id == term]
expected <- paste(format_collection_name(row$source_tag), readable_term_name(row$display_name, row$description, row$source), sep = ": ")
check(identical(pretty_term(term), expected), sprintf("pretty_term with labels: %s vs %s", pretty_term(term), expected))
check(identical(plot_term_title(term), shorten_label(expected, width = 105)), "plot_term_title with labels")
check(is.na(term_label("NOT_A_TERM")), "term_label of an unknown term")
check(identical(split_term_id(term)$source_type, row$source), "split_term_id source from labels")
check(identical(
  readable_term_name("REACTOME_ABC_TRANSPORTERS_IN_LIPID_HOMEOSTASIS", "ABC transporters in lipid homeostasis", "MSigDB"),
  "ABC transporters in lipid homeostasis"
), "readable_term_name uses a matching description")
check(identical(
  readable_term_name("HP_ABNORMAL_T_CELL_MORPHOLOGY", "Abnormal T cell morphology", "MSigDB"), "Abnormal T cell morphology"
), "readable_term_name HPO")
check(identical(
  readable_term_name("GOBP_T_CELL_RECEPTOR_SIGNALING_PATHWAY", "The series of molecular signals initiated by ...", "MSigDB"),
  "T CELL RECEPTOR SIGNALING PATHWAY"
), "readable_term_name keeps the upstream name when the description is a definition")
check(identical(readable_term_name("Alzheimer disease", "", "Enrichr"), "Alzheimer disease"), "readable_term_name Enrichr")



# Figure themes find a term by its readable name when its ID is a bare identifier.
assign("DISGENET__C0018213", c("DISGENET", "Graves Disease", "DisGeNET"), envir = TERM_LABELS)
themed <- select_biological_terms(
  data.table(pathway = c("DISGENET__C0018213", "DISGENET__C0000001"), nes = c(1.5, 2.5), padj = c(0.01, 0.001)),
  list(theme_spec("thyroid", "GRAVES")), 1
)
check(identical(themed$pathway, "DISGENET__C0018213"), "select_biological_terms searches readable names")
check(identical(pretty_term("DISGENET__C0018213"), "DisGeNET: Graves Disease"), "pretty_term of a UMLS-keyed term")

# A cached enrichment table is stale once its GMT is rebuilt.
cached <- tempfile("enrichment")
rebuilt <- tempfile("gmt")
check(!enrichment_is_current(cached, rebuilt), "a missing table is not current")
file.create(cached, rebuilt)
Sys.setFileTime(cached, Sys.time() - 60)
check(!enrichment_is_current(cached, rebuilt), "a table older than its GMT is not current")
Sys.setFileTime(rebuilt, Sys.time() - 120)
check(enrichment_is_current(cached, rebuilt), "a table newer than its GMT is current")

# Only licences that restrict use are reported.
check(length(restricted_licence_lines(gmt_path)) == 0, "no licence line for unrestricted sources")
licensed <- file.path(tempfile("build"), c("gmt", "metadata"))
for (directory in licensed) dir.create(directory, recursive = TRUE)
fwrite(data.table(source = c("DisGeNET", "DisGeNET", "MSigDB"), source_license_note = c("CC BY-NC-SA 4.0", "CC BY-NC-SA 4.0", "CC BY 4.0")),
  file.path(licensed[[2]], "source_manifest.tsv"), sep = "\t")
check(identical(restricted_licence_lines(file.path(licensed[[1]], "x.gmt")), "- Licence of the DisGeNET terms: CC BY-NC-SA 4.0"), "licence line")

# Family-wise view: one BH correction over all collections can only keep or lose terms, never add them.
runs <- list(
  pathways = list(enrichment = data.table(pathway = c("A", "B", "C"), pval = c(0.001, 0.01, 0.2), padj = c(0.003, 0.015, 0.2), nes = c(2, -1.5, 0.3))),
  disease_phenotype = list(enrichment = data.table(pathway = c("D", "E"), pval = c(0.04, 0.5), padj = c(0.04, 0.5), nes = c(1.8, 0.1)))
)
table <- across_collections_table(runs)
check(identical(table$tests, c(3L, 2L)), "across_collections_table tests")
check(identical(table$fdr_within, c(2L, 1L)), "across_collections_table within")
check(all(table$fdr_across <= table$fdr_within), "pooled correction never adds terms")
check(identical(table$fdr_across, c(2L, 0L)), "across_collections_table across")
check(any(grepl("FDR across collections", across_collections_summary(runs))), "across_collections_summary")
# Downloads land under the final name only when complete; a failed one leaves nothing behind.
scratch <- tempfile("download")
dir.create(scratch)
source_file <- file.path(scratch, "source.txt")
writeLines("payload", source_file)
target <- file.path(scratch, "out", "copy.txt")
download_if_missing(paste0("file://", source_file), target)
check(identical(readLines(target), "payload"), "download_if_missing copies the file")
missing_target <- file.path(scratch, "out", "missing.txt")
failed <- tryCatch(download_if_missing(paste0("file://", file.path(scratch, "absent.txt")), missing_target), error = function(e) "error")
check(identical(failed, "error"), "download_if_missing fails on a missing source")
check(!file.exists(missing_target) && !file.exists(paste0(missing_target, ".part")), "failed download leaves no file")
# A transfer cut off after writing part of the file (R's timeout) must not leave that part under the final name.
interrupted_target <- file.path(scratch, "out", "interrupted.txt")
download.file <- function(url, destfile, ...) {
  writeLines("half", destfile)
  stop("Timeout of 60 seconds was reached")
}
failed <- tryCatch(download_if_missing("https://example.org/big.parquet", interrupted_target), error = function(e) "error")
rm(download.file)
check(identical(failed, "error"), "download_if_missing reports an interrupted download")
check(!file.exists(interrupted_target) && !file.exists(paste0(interrupted_target, ".part")), "interrupted download leaves no file")
# DESeq2 misfits genes without a message when a numeric covariate is far from unit scale.
scaled <- standardize(c("0", "600", "1655"))
check(abs(mean(scaled)) < 1e-12 && abs(stats::sd(scaled) - 1) < 1e-12, "standardize centres and scales")

kept <- one_sample_per_patient(c("a", "a", "b", "b"), c(TRUE, FALSE, FALSE, FALSE), c(9, 1, 2, 5))
check(identical(kept, c(2L, 4L)), "one sample per patient, frozen before FFPE, then the most reads")
runs <- list(pathways = list(enrichment = data.table(pathway = "S__T", nes = 2, padj = 0.01, size = 10L)))
check(any(grepl("not calibrated", permutation_summary(runs, 0, "centre"))), "a report without shuffles says so")
shuffles <- data.table(pathway = "S__T", size = 10L, z = 1.2, p_permutation = 0.3, fdr_permutation = 0.9, gmt = "x.gmt")
runs$pathways$enrichment <- add_permutation(runs$pathways$enrichment, shuffles, "x.gmt")
check(any(grepl("| 1 | 1 | 0 |", permutation_summary(runs, 200, "centre"), fixed = TRUE)), "report compares both tests")

cat("R example helpers: all checks passed\n")
