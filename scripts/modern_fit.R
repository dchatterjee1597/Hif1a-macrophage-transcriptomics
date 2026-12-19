# Fit one controlled profile per clean R process; retain ordinary and threshold hypotheses.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) stop("Usage: modern_fit.R REPO INPUT OUT PROFILE ENVIRONMENT")
repo <- normalizePath(args[1], winslash = "/")
input_file <- args[2]
out <- args[3]
profile <- args[4]
environment <- args[5]
.libPaths(c(file.path(repo, "environments", environment, "library"), .Library))
suppressPackageStartupMessages(library(DESeq2))
source(file.path(repo, "R/count_import.R"))
source(file.path(repo, "R/workflow_schema.R"))
source(file.path(repo, "R/modern_methods.R"))
for (d in c(out, file.path(out, "tables"))) dir.create(d, recursive = TRUE, showWarnings = FALSE)
write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = TRUE, row.names = FALSE)
checks <- list()
warnings <- list()
log <- file.path(out, "events.jsonl")
event <- function(type, message) cat(jsonlite::toJSON(list(time_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ",
  tz = "UTC"), profile = profile, event = type, message = message), auto_unbox = TRUE), "\n",
  file = log, append = TRUE)
check <- function(n, ok, detail = "") {
  checks[[length(checks) + 1L]] <<- data.frame(check = n, status = if (isTRUE(ok))
    "PASS" else "FAIL", detail = detail)
  event(if (isTRUE(ok))
    "check_pass" else "check_fail", paste(n, detail))
  if (!isTRUE(ok))
    stop(n)
}
status <- tryCatch(withCallingHandlers({
  samples <- read.delim(file.path(repo, "metadata/samples.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
  meta <- modern_metadata(samples)
  recipe <- jsonlite::fromJSON(file.path(repo, "config/modern-analysis.json"), simplifyVector = FALSE)
  stopifnot(profile == "modern_factorial", environment == "modern")
  input <- readRDS(input_file)
  counts <- input$counts
  design <- as.formula(recipe$design)
  stopifnot(identical(design[[2]], quote(genotype * treatment)))
  dds <- DESeqDataSetFromMatrix(counts, meta$coldata, design = design)
  check("unfitted_model", is.null(sizeFactors(dds)) && is.null(dispersions(dds)), "No historical fit values initialized")
  dds <- do.call(DESeq, c(list(object = dds), recipe$fit))
  source_kind <- "fresh model fit"
  # Add independent genotype/treatment identity metadata to the comparison DDS if absent.
  colData(dds)$genotype <- meta$coldata$genotype
  colData(dds)$treatment <- meta$coldata$treatment
  check("sample_order_matches_manifest", identical(colnames(dds), rownames(meta$coldata)), "Original fitted order mapped independently")
  check("environment_R", as.character(getRversion()) == if (environment == "historical")
    "4.1.1" else "4.6.1", R.version.string)
  check("environment_DESeq2", as.character(packageVersion("DESeq2")) == if (environment == "historical")
    "1.34.0" else "1.52.0", as.character(packageVersion("DESeq2")))
  check("saturated_four_group_rank", qr(model.matrix(design(dds), as.data.frame(colData(dds))))$rank ==
    4L, "Four estimable group means")
  saveRDS(dds, file.path(out, "dds.rds"))
  write.csv(counts(dds, normalized = TRUE), file.path(out, "tables/normalized_counts.csv"))
  vectors <- modern_contrast_vectors(as.data.frame(colData(dds)), design(dds))
  result_objects <- list()
  parameters <- list()
  summary <- list()
  for (label in names(vectors)) for (kind in names(recipe$tests)) {
    spec <- recipe$tests[[kind]]
    contrast <- unname(vectors[[label]])
    res <- results(dds, contrast = contrast, alpha = spec$alpha, lfcThreshold = spec$lfcThreshold,
      altHypothesis = spec$altHypothesis)
    tab <- data.frame(gene = rownames(res), as.data.frame(res), row.names = NULL, check.names = FALSE)
    name <- paste(label, kind, sep = "__")
    result_objects[[name]] <- res
    parameters[[name]] <- list(contrast = contrast, linear_vector = unname(vectors[[label]]),
      coefficient_names = resultsNames(dds), alpha = spec$alpha, lfcThreshold = spec$lfcThreshold,
      altHypothesis = spec$altHypothesis)
    if (kind == "ordinary") {
      sh <- lfcShrink(dds, res = res, type = "ashr", svalue = FALSE)
      check(paste0(label, "_shrinkage_preserves_inference"), identical(as.numeric(sh$pvalue),
        as.numeric(res$pvalue)) && identical(as.numeric(sh$padj), as.numeric(res$padj)),
        "Wald p-values and BH values unchanged")
      tab$log2FoldChange_shrunken <- sh$log2FoldChange
      tab$lfcSE_posterior <- sh$lfcSE
    }
    write.csv(tab, file.path(out, "tables", paste0(name, ".csv")), row.names = FALSE)
    sig <- !is.na(tab$padj) & tab$padj < 0.05
    summary[[length(summary) + 1L]] <- data.frame(profile = profile, contrast = label, hypothesis = kind,
      retained_genes = nrow(dds), pvalue_eligible = sum(!is.na(tab$pvalue)), BH_eligible = sum(!is.na(tab$padj)),
      significant = sum(sig), lower = sum(sig & tab$log2FoldChange < 0), higher = sum(sig &
        tab$log2FoldChange > 0))
  }
  saveRDS(result_objects, file.path(out, "results.rds"))
  write_tsv(do.call(rbind, summary), file.path(out, "summary.tsv"))
  jsonlite::write_json(parameters, file.path(out, "parameters.json"), auto_unbox = TRUE, pretty = TRUE)
  jsonlite::write_json(list(profile = profile, environment = environment, R = as.character(getRversion()),
    DESeq2 = as.character(packageVersion("DESeq2")), genes = nrow(dds), source = source_kind,
    design = deparse(design(dds)), references = list(genotype = "WT", treatment = "control"),
    coefficient_names = resultsNames(dds)), file.path(out, "profile.json"), auto_unbox = TRUE,
    pretty = TRUE)
  if (profile == "modern_factorial") {
    vstdata <- vst(dds, blind = FALSE)
    mat <- assay(vstdata)
    variance <- apply(mat, 1, var)
    ids <- rownames(mat)[order(-variance, rownames(mat))][seq_len(min(500, nrow(mat)))]
    pc <- prcomp(t(mat[ids, , drop = FALSE]))
    scores <- data.frame(sample = rownames(pc$x), sample_id = meta$samples$sample_id, genotype = meta$samples$genotype,
      treatment = meta$samples$treatment, PC1 = pc$x[, 1], PC2 = pc$x[, 2])
    write.csv(scores, file.path(out, "tables/PCA_VST_top500.csv"), row.names = FALSE)
    write_tsv(data.frame(component = paste0("PC", seq_along(pc$sdev)), percent_variance = 100 *
      pc$sdev^2/sum(pc$sdev^2)), file.path(out, "tables/PCA_variance.tsv"))
    write_tsv(data.frame(position = seq_along(ids), gene = ids, variance = variance[ids]), file.path(out,
      "tables/PCA_selected_genes.tsv"))
    saveRDS(list(vst = vstdata, pca = pc, scores = scores, metadata = meta$coldata), file.path(out,
      "exploratory.rds"))
    write.csv(mat, file.path(out, "tables/VST_blind_false.csv"))
    for (label in names(vectors)) {
      tab <- read.csv(file.path(out, "tables", paste0(label, "__ordinary.csv")), check.names = FALSE)
      genes <- modern_rank_genes(tab)
      write_tsv(data.frame(position = seq_along(genes), gene = genes), file.path(out, "tables",
        paste0(label, "_heatmap_selection.tsv")))
    }
  }
  event("complete", source_kind)
  0L
}, warning = function(w) {
  warnings[[length(warnings) + 1L]] <<- data.frame(profile = profile, warning = conditionMessage(w))
  event("warning", conditionMessage(w))
  invokeRestart("muffleWarning")
}), error = function(e) {
  event("error", conditionMessage(e))
  writeLines(conditionMessage(e), file.path(out, "exception.txt"))
  1L
})
write_tsv(if (length(checks)) do.call(rbind, checks) else data.frame(check = character(), status = character(),
  detail = character()), file.path(out, "checks.tsv"))
write_tsv(if (length(warnings)) do.call(rbind, warnings) else data.frame(profile = character(),
  warning = character()), file.path(out, "warnings.tsv"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
quit(status = status)
