# Descriptive pathway drivers from accepted inference; no new model or tests.
thesis_validate_table <- function(x) {
  required <- c("gene", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")
  if (!all(required %in% names(x)) || anyNA(x$gene) || any(!nzchar(x$gene)) || anyDuplicated(x$gene))
    stop("Invalid inference identity/schema")
  if (any(x$lfcSE < 0, na.rm = TRUE))
    stop("Negative standard error")
  x
}
thesis_overlap <- function(a, b) {
  a <- unique(a)
  b <- unique(b)
  u <- union(a, b)
  c(shared = length(intersect(a, b)), union = length(u), Jaccard = if (length(u)) length(intersect(a,
    b))/length(u) else NA_real_)
}
thesis_driver_ledger <- function(focus, tables, sets) {
  result <- list()
  if (anyDuplicated(paste(focus$contrast, focus$pathway)))
    stop("Duplicate pathway/contrast")
  for (i in seq_len(nrow(focus))) {
    f <- focus[i, ]
    if (!f$contrast %in% names(tables) || !f$pathway %in% names(sets))
      stop("Missing contrast or set")
    tab <- thesis_validate_table(tables[[f$contrast]])
    genes <- strsplit(f$leadingEdge, "/", fixed = TRUE)[[1]]
    if (anyDuplicated(genes) || any(!nzchar(genes)))
      stop("Invalid leading-edge identity")
    if (!all(genes %in% sets[[f$pathway]]))
      stop("Leading edge outside signature")
    if (!all(genes %in% tab$gene))
      stop("Missing leading-edge gene")
    x <- tab[match(genes, tab$gene), ]
    if (any(!is.finite(x$stat)) || anyNA(x$pvalue))
      stop("Ineligible leading-edge gene")
    x$pathway <- f$pathway
    x$contrast <- f$contrast
    x$leading_edge_position <- seq_along(genes)
    x$Wald_lower_95 <- x$log2FoldChange - 1.96 * x$lfcSE
    x$Wald_upper_95 <- x$log2FoldChange + 1.96 * x$lfcSE
    result[[length(result) + 1L]] <- x
  }
  do.call(rbind, result)
}
thesis_driver_selection <- function(ledger, focus_sets, maximum = 6L, tables = NULL) {
  if (maximum < 1L)
    stop("Invalid panel size")
  result <- list()
  for (set in focus_sets) {
    x <- ledger[ledger$pathway == set & ledger$contrast %in% c("genotype_LPS", "interaction"),
      ]
    if (!nrow(x))
      stop("No focal drivers")
    if (!is.null(tables)) {
      genes <- unique(x$gene)
      values <- sapply(c("genotype_LPS", "interaction"), function(c) {
        tab <- thesis_validate_table(tables[[c]])
        if (!all(genes %in% tab$gene))
          stop("Missing selection gene")
        abs(tab$stat[match(genes, tab$gene)])
      })
      if (any(!is.finite(values)))
        stop("Missing selection statistic")
      score <- data.frame(gene = genes, maximum_absolute_Wald = apply(values, 1, max))
    } else {
      score <- aggregate(abs(x$stat), list(gene = x$gene), max)
      names(score)[2] <- "maximum_absolute_Wald"
    }
    score <- score[order(-score$maximum_absolute_Wald, score$gene), ]
    score <- head(score, maximum)
    score$pathway <- set
    score$display_position <- seq_len(nrow(score))
    result[[length(result) + 1L]] <- score
  }
  do.call(rbind, result)
}
