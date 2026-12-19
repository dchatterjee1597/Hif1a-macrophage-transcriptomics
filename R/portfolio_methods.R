# Base-R validators and deterministic helpers for the bounded portfolio extensions.
portfolio_read_gmt <- function(path) {
  lines <- strsplit(readLines(path, warn = FALSE), "\t", fixed = TRUE)
  if (!length(lines) || any(lengths(lines) < 3L))
    stop("Malformed GMT rows")
  ids <- vapply(lines, `[[`, character(1), 1L)
  if (anyDuplicated(ids) || any(!nzchar(ids)))
    stop("Duplicate/empty GMT set identity")
  sets <- lapply(lines, function(x) {
    g <- x[-c(1, 2)]
    if (any(!nzchar(g)))
      stop("Empty GMT member")
    unique(g)
  })
  names(sets) <- ids
  list(sets = sets, descriptions = setNames(vapply(lines, `[[`, character(1), 2L), ids), raw_sizes = setNames(lengths(lines) -
    2L, ids))
}
portfolio_ranks <- function(tab) {
  if (!all(c("gene", "stat", "pvalue") %in% names(tab)) || anyDuplicated(tab$gene) || anyNA(tab$gene) ||
    any(!nzchar(tab$gene)))
    stop("Invalid gene/rank schema")
  x <- tab[is.finite(tab$stat) & !is.na(tab$pvalue), , drop = FALSE]
  x <- x[order(-x$stat, x$gene), , drop = FALSE]
  setNames(x$stat, x$gene)
}
portfolio_interaction <- function(tables) {
  needed <- c("genotype_control", "genotype_LPS", "LPS_WT", "LPS_KO", "interaction")
  if (!all(needed %in% names(tables)))
    stop("Missing contrast")
  ids <- tables$interaction$gene
  for (x in tables) if (anyDuplicated(x$gene) || !setequal(ids, x$gene))
    stop("Inconsistent contrast gene identities")
  result <- tables$interaction
  for (label in needed[-5L]) {
    x <- tables[[label]][match(ids, tables[[label]]$gene), ]
    result[[paste0(label, "_MLE_LFC")]] <- x$log2FoldChange
    result[[paste0(label, "_padj")]] <- x$padj
  }
  result$significant_interaction <- !is.na(result$padj) & result$padj < 0.05
  result$response_pattern <- ifelse(result$LPS_WT_MLE_LFC >= 0, ifelse(result$LPS_KO_MLE_LFC >=
    0, "both_increase", "WT_increase_KO_decrease"), ifelse(result$LPS_KO_MLE_LFC >= 0, "WT_decrease_KO_increase",
    "both_decrease"))
  result$interaction_direction <- ifelse(result$log2FoldChange >= 0, "KO_response_more_positive",
    "KO_response_more_negative")
  result
}
portfolio_panel_genes <- function(tab, maximum = 8L) {
  if (maximum < 1L || !all(c("gene", "padj", "log2FoldChange_shrunken") %in% names(tab)) || anyDuplicated(tab$gene))
    stop("Invalid panel schema")
  x <- tab[!is.na(tab$padj) & tab$padj < 0.05, , drop = FALSE]
  x <- x[order(x$padj, -abs(x$log2FoldChange_shrunken), x$gene), , drop = FALSE]
  head(x$gene, maximum)
}
portfolio_hallmarks <- function(tab, sets, parameters) {
  ranks <- portfolio_ranks(tab)
  set.seed(parameters$seed)
  result <- fgsea::fgseaMultilevel(pathways = sets, stats = ranks, minSize = parameters$minSize,
    maxSize = parameters$maxSize, eps = parameters$eps, sampleSize = parameters$sampleSize,
    nPermSimple = parameters$nPermSimple, nproc = parameters$nproc)
  result <- as.data.frame(result)
  result <- result[order(result$pathway), , drop = FALSE]
  result$leadingEdge <- vapply(result$leadingEdge, function(x) paste(x, collapse = "/"), character(1))
  result$pvalue_at_eps_floor <- is.finite(result$pval) & result$pval <= parameters$eps
  result
}
