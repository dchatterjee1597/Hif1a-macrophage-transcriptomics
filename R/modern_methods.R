# Pure helpers for validated factorial contrasts, explicit filtering and GO statistics.
modern_prefilter <- function(x, minimum_count = 10L, minimum_samples = 3L) {
  validate_counts(x)
  if (minimum_count < 1 || minimum_samples < 1 || minimum_samples > ncol(x))
    stop("Invalid prefilter")
  x[rowSums(x >= minimum_count) >= minimum_samples, , drop = FALSE]
}
modern_metadata <- function(samples) {
  m <- workflow_sample_metadata(samples, c("ko_c", "ko_s", "wt_c", "wt_s"))
  m$coldata$genotype <- factor(m$samples$genotype, levels = c("WT", "KO"))
  m$coldata$treatment <- factor(m$samples$treatment, levels = c("control", "LPS"))
  m
}
modern_contrast_vectors <- function(metadata, design) {
  x <- model.matrix(design, metadata)
  row <- function(g, t) x[which(metadata$genotype == g & metadata$treatment == t)[1], ]
  c0 <- row("WT", "control")
  c1 <- row("KO", "control")
  s0 <- row("WT", "LPS")
  s1 <- row("KO", "LPS")
  list(genotype_control = c1 - c0, genotype_LPS = s1 - s0, LPS_WT = s0 - c0, LPS_KO = s1 - c1,
    interaction = (s1 - c1) - (s0 - c0))
}
modern_rank_genes <- function(tab, maximum = 50L) {
  if (!all(c("gene", "padj", "log2FoldChange_shrunken") %in% names(tab)) || anyDuplicated(tab$gene))
    stop("Invalid heatmap ranking schema")
  x <- tab[!is.na(tab$padj) & tab$padj < 0.05, , drop = FALSE]
  x <- x[order(x$padj, -abs(x$log2FoldChange_shrunken), x$gene, na.last = TRUE), , drop = FALSE]
  head(x$gene, maximum)
}
modern_ora <- function(genes, universe, sets, descriptions = NULL, min_size = 10L, max_size = 500L,
  overlap_only = FALSE) {
  universe <- unique(universe)
  genes <- intersect(unique(genes), universe)
  rows <- lapply(names(sets), function(id) {
    members <- intersect(unique(sets[[id]]), universe)
    m <- length(members)
    k <- length(intersect(genes, members))
    if (m < min_size || m > max_size || (overlap_only && k == 0L))
      return(NULL)
    data.frame(ID = id, Description = if (is.null(descriptions) || is.na(descriptions[id]))
      id else unname(descriptions[id]), Count = k, set_size = m, input_size = length(genes), universe_size = length(universe),
      pvalue = if (length(genes))
        phyper(k - 1, m, length(universe) - m, length(genes), lower.tail = FALSE) else 1, geneID = paste(sort(intersect(genes, members)), collapse = "/"), stringsAsFactors = FALSE)
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows))
    return(data.frame(ID = character(), Description = character(), Count = integer(), set_size = integer(),
      input_size = integer(), universe_size = integer(), pvalue = numeric(), geneID = character(),
      padj = numeric()))
  tab <- do.call(rbind, rows)
  tab$padj <- p.adjust(tab$pvalue, "BH")
  tab[order(tab$padj, tab$pvalue, tab$ID), , drop = FALSE]
}
modern_signed_ranks <- function(tab, mappable) {
  if (!all(c("gene", "stat", "pvalue") %in% names(tab)) || anyDuplicated(tab$gene))
    stop("Invalid ranked-enrichment schema")
  x <- tab[is.finite(tab$stat) & !is.na(tab$pvalue) & tab$gene %in% mappable, , drop = FALSE]
  x <- x[order(-x$stat, x$gene), , drop = FALSE]
  setNames(x$stat, x$gene)
}
