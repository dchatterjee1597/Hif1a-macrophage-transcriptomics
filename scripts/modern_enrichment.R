# Versioned SYMBOL-to-GO mapping, controlled universe/annotation tests, and signed-rank
# enrichment.
args <- commandArgs(trailingOnly = TRUE)
repo <- normalizePath(args[1], winslash = "/")
out <- args[2]
details <- args[3]
.libPaths(c(file.path(repo, "environments/modern/library"), .Library))
suppressPackageStartupMessages(library(AnnotationDbi))
suppressPackageStartupMessages(library(fgsea))
source(file.path(repo, "R/modern_methods.R"))
source(file.path(repo, "R/modern_enrichment_methods.R"))
folder <- file.path(out, "enrichment")
dir.create(folder, recursive = TRUE, showWarnings = FALSE)
write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = TRUE, row.names = FALSE)
checks <- list()
warnings <- list()
check <- function(n, ok, detail = "") {
  checks[[length(checks) + 1L]] <<- data.frame(check = n, status = if (isTRUE(ok))
    "PASS" else "FAIL", detail = detail)
  if (!isTRUE(ok))
    stop(n)
}
recipe <- jsonlite::fromJSON(file.path(repo, "config/modern-analysis.json"), simplifyVector = FALSE)
bundle <- function(environment) {
  orgfile <- list.files(file.path(repo, "environments", environment, "library/org.Mm.eg.db/extdata"),
    pattern = "sqlite$", full.names = TRUE)[1]
  gofile <- list.files(file.path(repo, "environments", environment, "library/GO.db/extdata"),
    pattern = "sqlite$", full.names = TRUE)[1]
  org <- loadDb(orgfile)
  go <- loadDb(gofile)
  symbols <- keys(org, keytype = "SYMBOL")
  mapping <- select(org, keys = symbols, keytype = "SYMBOL", columns = c("ENTREZID", "GOALL",
    "ONTOLOGYALL"))
  bp <- unique(mapping[!is.na(mapping$GOALL) & mapping$ONTOLOGYALL == "BP", c("SYMBOL", "GOALL")])
  bp <- bp[!is.na(bp$SYMBOL), , drop = FALSE]
  sets <- lapply(split(bp$SYMBOL, bp$GOALL), function(x) sort(unique(x)))
  termkeys <- intersect(names(sets), keys(go, keytype = "GOID"))
  terms <- select(go, keys = termkeys, keytype = "GOID", columns = c("TERM", "ONTOLOGY"))
  descriptions <- setNames(terms$TERM, terms$GOID)
  saveRDS(list(sets = sets, descriptions = descriptions, mappable = sort(unique(bp$SYMBOL)), entrez = unique(mapping[,
    c("SYMBOL", "ENTREZID")]), terms = terms, org_metadata = metadata(org), go_metadata = metadata(go),
    org_file = orgfile, go_file = gofile), file.path(folder, paste0(environment, "_annotation.rds")))
  write_tsv(data.frame(ID = names(sets), Description = unname(descriptions[names(sets)]), full_annotation_size = vapply(sets,
    length, integer(1))), file.path(folder, paste0(environment, "_gene_sets.tsv")))
  con <- gzfile(file.path(folder, paste0(environment, "_gene_memberships.tsv.gz")), "wt")
  write.table(bp, con, sep = "\t", quote = FALSE, row.names = FALSE)
  close(con)
  list(sets = sets, descriptions = descriptions, mappable = sort(unique(bp$SYMBOL)), entrez = unique(mapping[,
    c("SYMBOL", "ENTREZID")]), terms = terms)
}
status <- tryCatch(withCallingHandlers({
  new <- bundle("modern")
  check("new_BP_gene_sets_available", length(new$sets) > 1000, "Current release OrgDb and GO ontology")
  go_summary <- list()
  rank_summary <- list()
  target_rows <- list()
  contrasts <- c("genotype_control", "genotype_LPS", "LPS_WT", "LPS_KO", "interaction")
  for (label in contrasts) {
    tab <- read.csv(file.path(out, "profiles/modern_factorial/tables", paste0(label, "__ordinary.csv")),
      check.names = FALSE)
    bg <- intersect(tab$gene[!is.na(tab$padj)], new$mappable)
    for (direction in c("lower", "higher")) {
      sig <- tab$gene[!is.na(tab$padj) & tab$padj < 0.05 & if (direction == "lower")
        tab$log2FoldChange < 0 else tab$log2FoldChange > 0]
      result <- modern_ora(sig, bg, new$sets, new$descriptions)
      write.csv(result, file.path(folder, paste0(label, "_", direction, "_ORA_BP.csv")), row.names = FALSE)
      check(paste(label, direction, "ORA_input_in_universe", sep = "_"), all(intersect(sig,
        new$mappable) %in% bg), "Only corresponding BH-eligible mapped symbols enter the test")
      go_summary[[length(go_summary) + 1L]] <- data.frame(contrast = label, direction = direction,
        selected_DE_genes = length(sig), BP_mapped_input = length(intersect(sig, bg)), BP_universe = length(bg),
        tested_terms = nrow(result), FDR_terms = sum(result$padj < 0.05))
    }
    ranks <- modern_signed_ranks(tab, new$mappable)
    write_tsv(data.frame(gene = names(ranks), signed_Wald_stat = unname(ranks)), file.path(folder,
      paste0(label, "_ranked_input.tsv")))
    set.seed(61007)
    result <- fgseaMultilevel(pathways = new$sets, stats = ranks, minSize = 15, maxSize = 500,
      eps = 1e-10, sampleSize = 101, nPermSimple = 10000, nproc = 1)
    result <- as.data.frame(result)
    result <- result[order(result$padj, result$pval, result$pathway, na.last = TRUE), , drop = FALSE]
    result$leadingEdge <- vapply(result$leadingEdge, function(x) paste(x, collapse = "/"), character(1))
    result$Description <- unname(new$descriptions[result$pathway])
    write.csv(result, file.path(folder, paste0(label, "_GSEA_BP.csv")), row.names = FALSE)
    check(paste0(label, "_ranked_input_unique"), !anyDuplicated(names(ranks)) && all(is.finite(ranks)),
      paste(length(ranks), "genes; original signed Wald statistic"))
    rank_summary[[length(rank_summary) + 1L]] <- data.frame(contrast = label, ranked_genes = length(ranks),
      tested_terms = nrow(result), finite_pvalues = sum(is.finite(result$pval)), FDR_terms = sum(result$padj <
        0.05, na.rm = TRUE), negative_NES = sum(result$padj < 0.05 & result$NES < 0, na.rm = TRUE),
      positive_NES = sum(result$padj < 0.05 & result$NES > 0, na.rm = TRUE))
    for (id in unlist(recipe$targeted_GO_terms)) {
      x <- result[result$pathway == id, , drop = FALSE]
      target_rows[[length(target_rows) + 1L]] <- data.frame(contrast = label, ID = id, Description = unname(new$descriptions[id]),
        tested = nrow(x) == 1L, NES = if (nrow(x))
          x$NES else NA_real_, pvalue = if (nrow(x))
          x$pval else NA_real_, padj = if (nrow(x))
          x$padj else NA_real_, mapped_set_size = length(intersect(new$sets[[id]], names(ranks))),
        reason = if (nrow(x))
          "tested in complete BP family" else "outside size/mapping eligibility or absent annotation")
    }
  }
  write_tsv(do.call(rbind, go_summary), file.path(folder, "ORA_summary.tsv"))
  write_tsv(do.call(rbind, rank_summary), file.path(folder, "GSEA_summary.tsv"))
  write_tsv(do.call(rbind, target_rows), file.path(folder, "targeted_GO_term_ledger.tsv"))
  jsonlite::write_json(list(new_package_versions = c(org.Mm.eg.db = as.character(packageVersion("org.Mm.eg.db")),
    GO.db = as.character(packageVersion("GO.db"))), ontology = "BP", modern_multiplicity = "BH across every size-eligible BP term, including zero overlaps",
    controlled_policy = "overlap-only BH matches historical clusterProfiler policy before isolated background/annotation changes",
    mapping = "exact SYMBOL; all mapped Entrez records retained in ledger; GOALL term union counts each symbol once",
    rank_seed = 61007), file.path(folder, "enrichment_parameters.json"), auto_unbox = TRUE,
    pretty = TRUE)
  0L
}, warning = function(w) {
  warnings[[length(warnings) + 1L]] <<- data.frame(profile = "enrichment", warning = conditionMessage(w))
  invokeRestart("muffleWarning")
}), error = function(e) {
  writeLines(conditionMessage(e), file.path(details, "enrichment_exception.txt"))
  1L
})
write_tsv(if (length(checks)) do.call(rbind, checks) else data.frame(check = character(), status = character(),
  detail = character()), file.path(details, "enrichment_checks.tsv"))
write_tsv(if (length(warnings)) do.call(rbind, warnings) else data.frame(profile = character(),
  warning = character()), file.path(details, "enrichment_warnings.tsv"))
writeLines(capture.output(sessionInfo()), file.path(details, "enrichment_sessionInfo.txt"))
quit(status = status)
