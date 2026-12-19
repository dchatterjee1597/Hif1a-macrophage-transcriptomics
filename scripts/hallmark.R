args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) stop("Usage: portfolio_extensions.R REPO MODERN_ROOT OUT DETAILS")
repo <- normalizePath(args[1], winslash = "/")
core <- args[2]
out <- args[3]
details <- args[4]
.libPaths(c(file.path(repo, "environments/modern/library"), .Library))
suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(fgsea))
suppressPackageStartupMessages(library(ggplot2))
source(file.path(repo, "R/portfolio_methods.R"))
for (d in c(out, file.path(out, "tables"), file.path(out, "figures"))) dir.create(d, recursive = TRUE,
  showWarnings = FALSE)
recipe <- jsonlite::fromJSON(file.path(repo, "config/portfolio-analysis.json"))
checks <- list()
warnings <- list()
figures <- list()
write_tsv <- function(x, p) write.table(x, p, sep = "\t", quote = TRUE, row.names = FALSE)
check <- function(n, ok, detail = "") {
  checks[[length(checks) + 1L]] <<- data.frame(check = n, status = if (isTRUE(ok))
    "PASS" else "FAIL", detail = detail)
  if (!isTRUE(ok))
    stop(n)
}
status <- tryCatch(withCallingHandlers({
  check("pinned_R_and_fgsea", as.character(getRversion()) == "4.6.1" && as.character(packageVersion("fgsea")) ==
    "1.38.0", "Isolated modern library")
  gmt <- portfolio_read_gmt(file.path(repo, recipe$gene_sets$path))
  check("complete_MH_collection", length(gmt$sets) == 50L && all(recipe$focus_sets %in% names(gmt$sets)),
    "Fixed source recipe before inference")
  tables <- setNames(lapply(recipe$contrasts, function(label) read.csv(file.path(core, "profiles/modern_factorial/tables",
    paste0(label, "__ordinary.csv")), check.names = FALSE)), recipe$contrasts)
  check("all_contrasts_same_gene_family", all(vapply(tables, nrow, integer(1)) == 16142L), "Five ordinary contrasts; historical unstranded input unchanged")
  joint <- portfolio_interaction(tables)
  check("interaction_from_treatment_differences", max(abs(joint$log2FoldChange - (joint$LPS_KO_MLE_LFC -
    joint$LPS_WT_MLE_LFC)), na.rm = TRUE) < 1e-08, "Explicit numeric factorial contrasts")
  check("interaction_from_genotype_differences", max(abs(joint$log2FoldChange - (joint$genotype_LPS_MLE_LFC -
    joint$genotype_control_MLE_LFC)), na.rm = TRUE) < 1e-08, "Equivalent difference-in-differences")
  check("accepted_interaction_discoveries", sum(joint$significant_interaction) == 3926L, "Ordinary factorial interaction")
  write.csv(joint, file.path(out, "tables/interaction_gene_ledger.csv"), row.names = FALSE)
  patterns <- as.data.frame(with(joint[joint$significant_interaction, ], table(response_pattern,
    interaction_direction)))
  patterns <- patterns[patterns$Freq > 0, , drop = FALSE]
  write_tsv(patterns, file.path(out, "tables/interaction_response_patterns.tsv"))
  all <- list()
  eligible <- list()
  mapping <- list()
  for (label in recipe$contrasts) {
    ranks <- portfolio_ranks(tables[[label]])
    check(paste0(label, "_all_inferential_genes_ranked"), length(ranks) == 16138L, "No GO mapping restriction; exact symbols")
    write_tsv(data.frame(gene = names(ranks), signed_Wald_stat = unname(ranks)), file.path(out,
      "tables", paste0(label, "_hallmark_ranks.tsv")))
    result <- portfolio_hallmarks(tables[[label]], gmt$sets, recipe$fgsea)
    result$contrast <- label
    all[[label]] <- result
    sizes <- vapply(gmt$sets, function(x) length(intersect(x, names(ranks))), integer(1))
    eligible[[label]] <- data.frame(contrast = label, pathway = names(gmt$sets), raw_size = lengths(gmt$sets),
      ranked_size = sizes, eligible = sizes >= recipe$fgsea$minSize & sizes <= recipe$fgsea$maxSize)
    check(paste0(label, "_complete_eligible_family"), setequal(result$pathway, names(sizes)[sizes >=
      recipe$fgsea$minSize & sizes <= recipe$fgsea$maxSize]), paste(nrow(result), "tested sets"))
    check(paste0(label, "_finite_probabilities"), all(is.finite(result$pval)) && all(is.finite(result$padj)),
      "No failed estimates interpreted as discoveries")
    check(paste0(label, "_BH_recalculation"), max(abs(result$padj - p.adjust(result$pval, "BH"))) <
      1e-12, "All eligible MH sets, not three focus sets")
    for (id in names(gmt$sets)) mapping[[length(mapping) + 1L]] <- data.frame(contrast = label,
      pathway = id, gene = gmt$sets[[id]], rank_eligible = gmt$sets[[id]] %in% names(ranks))
    cat("Completed", label, ":", length(ranks), "ranks and", nrow(result), "Hallmark sets\n")
  }
  combined <- do.call(rbind, all)
  combined$padj_across_contrasts <- p.adjust(combined$pval, "BH")
  write.csv(combined, file.path(out, "tables/hallmark_all_contrasts.csv"), row.names = FALSE)
  write_tsv(do.call(rbind, eligible), file.path(out, "tables/hallmark_eligibility.tsv"))
  write_tsv(do.call(rbind, mapping), file.path(out, "tables/hallmark_mapping_ledger.tsv"))
  summary <- do.call(rbind, lapply(recipe$contrasts, function(label) {
    x <- combined[combined$contrast == label, ]
    data.frame(contrast = label, tested_sets = nrow(x), FDR_sets = sum(x$padj < 0.05), negative_NES = sum(x$padj <
      0.05 & x$NES < 0), positive_NES = sum(x$padj < 0.05 & x$NES > 0))
  }))
  write_tsv(summary, file.path(out, "tables/hallmark_summary.tsv"))
  focus <- combined[combined$pathway %in% recipe$focus_sets, ]
  write_tsv(focus, file.path(out, "tables/hallmark_focus.tsv"))
  check("all_predeclared_focus_sets_tested", nrow(focus) == 15L, "Three focus sets in each of five complete families")
  overlap <- list()
  for (i in seq_along(recipe$focus_sets)) for (j in seq_along(recipe$focus_sets)) if (j > i) {
    a <- gmt$sets[[recipe$focus_sets[i]]]
    b <- gmt$sets[[recipe$focus_sets[j]]]
    overlap[[length(overlap) + 1L]] <- data.frame(set1 = recipe$focus_sets[i], set2 = recipe$focus_sets[j],
      shared_genes = length(intersect(a, b)), Jaccard = length(intersect(a, b))/length(union(a,
        b)))
  }
  write_tsv(do.call(rbind, overlap), file.path(out, "tables/focus_signature_overlap.tsv"))
  0L
}, warning = function(w) {
  warnings[[length(warnings) + 1L]] <<- data.frame(warning = conditionMessage(w))
  invokeRestart("muffleWarning")
}), error = function(e) {
  writeLines(conditionMessage(e), file.path(details, "extension_exception.txt"))
  1L
})
write_tsv(if (length(checks)) do.call(rbind, checks) else data.frame(check = character(), status = character(),
  detail = character()), file.path(details, "extension_checks.tsv"))
write_tsv(if (length(warnings)) do.call(rbind, warnings) else data.frame(warning = character()),
  file.path(details, "extension_warnings.tsv"))
writeLines(capture.output(sessionInfo()), file.path(details, "extension_sessionInfo.txt"))
quit(status = status)
