# Generate thesis tables/figures from accepted outputs, without fitting models.
args <- commandArgs(trailingOnly = TRUE)
repo <- normalizePath(args[1], winslash = "/")
setwd(repo)
.libPaths(c(file.path(repo, "environments/modern/library"), .Library))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(fgsea))
suppressPackageStartupMessages(library(jsonlite))
source("R/portfolio_methods.R")
source("R/thesis_drivers.R")
out <- Sys.getenv("DECEMBER_ASSETS", "manuscript/assets")
dir.create(file.path(out, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "tables"), recursive = TRUE, showWarnings = FALSE)
wt <- function(x, name) write.table(x, file.path(out, "tables", paste0(name, ".tsv")), sep = "\t",
  quote = TRUE, row.names = FALSE)
source("R/display_style.R")
theme_set(theme_bw(base_size = 14, base_family = figure_family) + theme(plot.title = element_text(size = 14, face = "bold"),
  plot.subtitle = element_text(size = 10), axis.text = element_text(size = 12), legend.position = "bottom",
  panel.grid.minor = element_blank()))
figures <- list()
render <- function(p, name, w = 8, h = 5) {
  save_figure(p, file.path(out, "figures", name), w, h)
  figures[[length(figures) + 1L]] <<- data.frame(figure = name, width = w, height = h, dpi = 300)
}
core <- "work/full"
recipe <- fromJSON("config/portfolio-analysis.json")
labs <- recipe$contrasts
tables <- setNames(lapply(labs, function(x) thesis_validate_table(read.csv(file.path(core, "profiles/modern_factorial/tables",
  paste0(x, "__ordinary.csv")), check.names = FALSE))), labs)
for (x in tables) stopifnot(setequal(x$gene, tables$interaction$gene))
focus <- read.delim("work/full/tables/hallmark_focus.tsv", check.names = FALSE)
gmt <- portfolio_read_gmt(recipe$gene_sets$path)$sets
ledger <- thesis_driver_ledger(focus, tables, gmt)
selected <- thesis_driver_selection(ledger, recipe$focus_sets, tables = tables)
wt(ledger, "pathway_driver_complete")
wt(selected, "pathway_driver_selection")
members <- list()
overlap <- list()
edge <- function(s, c) {
  f <- focus[focus$pathway == s & focus$contrast == c, ]
  strsplit(f$leadingEdge, "/", fixed = TRUE)[[1]]
}
for (c in labs) {
  ranks <- portfolio_ranks(tables[[c]])
  for (s in recipe$focus_sets) {
    g <- gmt[[s]]
    members[[length(members) + 1L]] <- data.frame(contrast = c, pathway = s, gene = g, rank_eligible = g %in%
      names(ranks), leading_edge = g %in% edge(s, c))
  }
}
wt(do.call(rbind, members), "pathway_membership_complete")
for (level in c("original_signature", "ranked_signature", "genotype_LPS_leading_edge", "interaction_leading_edge")) for (i in 1:2) for (j in (i +
  1):3) {
  a <- recipe$focus_sets[i]
  b <- recipe$focus_sets[j]
  get <- function(s) {
    if (level == "original_signature")
      gmt[[s]] else if (level == "ranked_signature")
      intersect(gmt[[s]], names(portfolio_ranks(tables$genotype_LPS))) else edge(s, sub("_leading_edge", "", level))
  }
  z <- thesis_overlap(get(a), get(b))
  overlap[[length(overlap) + 1L]] <- data.frame(level = level, set1 = a, set2 = b, shared = z["shared"],
    union = z["union"], Jaccard = z["Jaccard"])
}
ov <- do.call(rbind, overlap)
wt(ov, "pathway_overlap")
wt(focus, "hallmark_focus")
wt(read.delim("work/full/profiles/modern_factorial/summary.tsv"), "model_summary")
samples <- read.delim("metadata/samples.tsv")
norm <- read.csv(file.path(core, "profiles/modern_factorial/tables/normalized_counts.csv"), row.names = 1,
  check.names = FALSE)
stopifnot(setequal(colnames(norm), samples$saved_column))
samples <- samples[match(colnames(norm), samples$saved_column), ]
stopifnot(nrow(samples) == 12L)
wt(samples[, c("sample_id", "gsm", "srr", "biosample", "genotype", "treatment", "replicate")], "samples")
genes <- unique(selected$gene)
points <- do.call(rbind, lapply(genes, function(g) {
  if (!g %in% rownames(norm))
    stop("Missing expression driver")
  data.frame(gene = g, sample_id = samples$sample_id, genotype = samples$genotype, treatment = samples$treatment,
    normalized_count = as.numeric(norm[g, ]), log2_count = log2(as.numeric(norm[g, ]) + 1))
}))
wt(points, "driver_sample_expression")
effects <- do.call(rbind, lapply(c("genotype_control", "genotype_LPS", "interaction"), function(c) {
  x <- tables[[c]][match(genes, tables[[c]]$gene), ]
  x$contrast <- c
  x$Wald_lower_95 <- x$log2FoldChange - 1.96 * x$lfcSE
  x$Wald_upper_95 <- x$log2FoldChange + 1.96 * x$lfcSE
  x
}))
wt(effects, "driver_effects")
# Eight original thesis genes plus two critical interpretive controls.
original_genes <- c("Eno1", "Ldha", "Tpi1", "Pgk1", "Cxcl1", "Cxcl2", "Cxcl3", "Cxcl5", "Il1b",
  "Hif1a", "Pdk1", "Slc2a1")
wt(do.call(rbind, lapply(labs, function(c) {
  x <- tables[[c]][match(original_genes, tables[[c]]$gene), ]
  x$contrast <- c
  x
})), "original_gene_evidence")
align <- read.delim("metadata/thesis-audit/alignment_table_comparison.tsv")
a <- reshape(align[, c("sample", "metric", "log_value")], idvar = "sample", timevar = "metric",
  direction = "wide")
names(a) <- sub("log_value.", "", names(a), fixed = TRUE)
wt(a, "alignment_summary")
qc <- read.delim("metadata/thesis-audit/fastqc_module_statuses.tsv")
qc_summary <- as.data.frame(table(qc$module, qc$status))
names(qc_summary) <- c("module", "status", "reports")
qc_summary <- qc_summary[qc_summary$reports > 0, ]
wt(qc_summary, "fastqc_summary")
render(ggplot(a, aes(reorder(gsub("stim", "LPS", gsub("unstim", "control", gsub("Hif1a ", "", sample))),
  unique_percent), unique_percent)) + geom_col(aes(fill = grepl(" WT ", sample)), colour = "black", linewidth = 0.25) +
  scale_fill_manual(values = unname(genotype_colours[c("KO","WT")]), guide = "none") + geom_text(aes(label = sprintf("%.2f%%",
  unique_percent)), hjust = -0.1, size = 3.5) + coord_flip() + scale_y_continuous(limits = c(0,
  100)) + labs(x = NULL, y = "Uniquely mapped reads (% of input)", title = "Unique alignment by library"),
  "alignment", 8, 5.8)
pca <- read.csv(file.path(core, "profiles/modern_factorial/tables/PCA_VST_top500.csv"))
v <- read.delim(file.path(core, "profiles/modern_factorial/tables/PCA_variance.tsv"))
wt(v, "PCA_variance")
# Reuse the accepted presentation whose leader labels separate all replicates.  Observation
# coordinates and numerical PCA values are unchanged.
source("scripts/december_pca.R", local = TRUE)
figures[[length(figures) + 1L]] <- data.frame(figure = "PCA", width = 8, height = 5.6, dpi = 300)
pretty_contrast <- c(genotype_control = "KO vs WT, control", genotype_LPS = "KO vs WT, LPS", LPS_WT = "LPS in WT",
  LPS_KO = "LPS in KO", interaction = "Interaction")
pretty_set <- function(x) tools::toTitleCase(tolower(gsub("_", " ", sub("HALLMARK_", "", x))))
decision <- function(p) factor(ifelse(is.na(p), "No adjusted P", ifelse(p < 0.05, "BH < 0.05", "BH >= 0.05")),
  levels = c("BH < 0.05", "BH >= 0.05", "No adjusted P"))
palette_de <- c(`BH < 0.05` = "#153ECC", `BH >= 0.05` = "#989898", `No adjusted P` = "#ED6300")
allgenes <- sort(unique(ledger$gene))
stopifnot(length(allgenes) == 278, all(allgenes %in% rownames(norm)))
wt(data.frame(gene = allgenes, norm[allgenes, , drop = FALSE], check.names = FALSE) |>
  setNames(c("gene", samples$sample_id)), "all_driver_normalised_counts")
ranks_all <- do.call(rbind, lapply(labs, function(k) {
  r <- portfolio_ranks(tables[[k]])
  data.frame(gene = names(r), contrast = k, rank = seq_along(r), signed_Wald = unname(r))
}))
wt(ranks_all[ranks_all$gene %in% allgenes, ], "driver_ranks")
summary <- read.delim("work/full/profiles/modern_factorial/summary.tsv")
summary <- summary[summary$hypothesis %in% c("ordinary", "effect_threshold"), ]
summary$contrast <- factor(summary$contrast, levels = labs)
render(ggplot(summary, aes(contrast, significant, fill = hypothesis)) + scale_x_discrete(labels = pretty_contrast) +
  geom_col(position = "dodge", colour = "black", linewidth = 0.25) + geom_text(aes(label = significant), position = position_dodge(0.9),
  vjust = -0.3, size = 3) + scale_fill_manual(values = c(ordinary = "#00896F", effect_threshold = "#E95512"),
  labels = c("Effect threshold |LFC| > 1", "Ordinary zero effect")) + theme(axis.text.x = element_text(angle = 20,
  hjust = 1)) + labs(x = NULL, y = "Genes with BH adjusted P < 0.05", title = "Discovery counts depend on the statistical hypothesis"),
  "DE_summary", 8, 5.5)
vol <- do.call(rbind, lapply(c("genotype_control", "genotype_LPS", "interaction"), function(c) {
  x <- tables[[c]]
  x$contrast <- c
  x
}))
vol$significant <- decision(vol$padj)
vol$minuslogP <- pmin(100, -log10(pmax(vol$pvalue, 1e-300)))
render(ggplot(vol, aes(log2FoldChange, minuslogP, color = significant)) + geom_point(alpha = 0.55,
  size = 0.75) + facet_wrap(~contrast, ncol = 3, labeller = labeller(contrast = pretty_contrast)) +
  scale_color_manual(values = palette_de) + theme(strip.text = element_text(size = 12), axis.text.x = element_text(size = 12),
  legend.text = element_text(size = 13)) + labs(x = "Unshrunken log2 fold change", y = "-log10 ordinary P (capped at 100)",
  color = NULL, title = "Genotype effects and the LPS interaction"), "volcano", 8, 5.25)
joint <- portfolio_interaction(tables)
render(ggplot(joint, aes(LPS_WT_MLE_LFC, LPS_KO_MLE_LFC, color = decision(padj))) + geom_abline(slope = 1,
  intercept = 0, linetype = 2) + geom_hline(yintercept = 0, color = "grey80") + geom_vline(xintercept = 0,
  color = "grey80") + geom_point(alpha = 0.55, size = 0.72) + geom_point(data = subset(joint,
  gene %in% c("Cxcl5", "Ccrl2")), shape = 21, fill = "white", colour = "black", size = 2.7) +
  annotate("segment", x = c(6.83, 1.53), y = c(3.96, 1.52), xend = c(9, -2.5), yend = c(-1, 6)) +
  annotate("text", x = c(9, -2.5), y = c(-1.9, 6.9), label = c("Cxcl5", "Ccrl2"), size = 4.4) +
  scale_color_manual(values = palette_de) + coord_equal() + labs(x = "WT LPS response (MLE log2 fold change)",
  y = "KO LPS response (MLE log2 fold change)", color = "Interaction", title = "Difference between genotype-specific LPS responses"),
  "interaction", 7, 6)
f <- focus
f$pathway <- sub("HALLMARK_", "", f$pathway)
f$contrast <- factor(f$contrast, levels = labs)
f$displayP <- pmin(10, -log10(f$padj))
render(ggplot(f, aes(contrast, pathway, color = NES, size = displayP)) + scale_x_discrete(labels = pretty_contrast) +
  scale_y_discrete(labels = pretty_set) + geom_point() + scale_size_continuous(range = c(3, 8)) + scale_color_gradient2(low = "#6823B8",
  high = "#008566", mid = "#FFFFB0") + theme(axis.text.x = element_text(angle = 20, hjust = 1)) +
  labs(x = NULL, y = NULL, size = "-log10 BH P (cap 10)", title = "Curated signatures across all five contrasts"),
  "hallmarks", 8, 4.5)
for (c in c("genotype_LPS", "interaction")) for (s in recipe$focus_sets) {
  f <- focus[focus$contrast == c & focus$pathway == s, ]
  p <- plotEnrichment(gmt[[s]], portfolio_ranks(tables[[c]])) + labs(title = paste(pretty_set(s),
    pretty_contrast[c], sep = "  /  "), subtitle = sprintf("NES %.3f; BH P %.3g; eligible members %d",
    f$NES, f$padj, f$size))
  for (i in seq_along(p$layers)) {
    if (inherits(p$layers[[i]]$geom, "GeomLine")) {
      p$layers[[i]]$aes_params$colour <- switch(s, HALLMARK_HYPOXIA = "#6623B6", HALLMARK_GLYCOLYSIS = "#00866A", HALLMARK_INFLAMMATORY_RESPONSE = "#CF3D12")
      p$layers[[i]]$aes_params$linewidth <- 0.9
    }
  }
  render(p, paste0("curve_", c, "_", tolower(sub("HALLMARK_", "", s))), 7.5, 4.5)
}
plotov <- ov
plotov$level <- factor(plotov$level, levels = unique(ov$level), labels = c("Original", "Ranked",
  "LPS edge", "Interaction edge"))
plotov$pair <- paste(sub("HALLMARK_", "", plotov$set1), sub("HALLMARK_", "", plotov$set2), sep = " / ")
plotov$pair <- gsub("Inflammatory Response", "Inflammation", pretty_set(plotov$pair))
render(ggplot(plotov, aes(level, pair, fill = Jaccard)) + geom_tile(color = "black", linewidth = 0.35) + geom_text(aes(label = sprintf("%d shared\nJ = %.3f",
  shared, Jaccard)), size = 4) + scale_fill_gradientn(colours = c("white", "#FFEA65", "#FF9E44"), limits = c(0, 0.30)) + theme(axis.text.x = element_text(angle = 20, hjust = 1)) + labs(x = NULL, y = NULL, title = "Signature overlap and shared leading-edge genes"),
  "overlap", 8.5, 4.8)
for (s in recipe$focus_sets) {
  chosen <- selected$gene[selected$pathway == s]
  d <- effects[effects$gene %in% chosen, ]
  d$gene <- factor(d$gene, levels = rev(chosen))
  d$contrast <- factor(d$contrast, levels = c("genotype_control", "genotype_LPS", "interaction"))
  render(ggplot(d, aes(log2FoldChange, gene, color = contrast)) + scale_color_manual(values = c("#7335C6",
    "#00866A", "#D34016"), labels = pretty_contrast) + geom_vline(xintercept = 0, color = "grey60",
    linetype = 2) + geom_errorbar(aes(xmin = Wald_lower_95, xmax = Wald_upper_95), orientation = "y",
    position = position_dodge(0.6), width = 0.15) + geom_point(position = position_dodge(0.6),
    size = 2) + labs(x = "MLE log2 fold change and nominal 95% Wald interval", y = NULL, title = paste(pretty_set(s),
    "selected leading-edge effects")), paste0("effects_", tolower(sub("HALLMARK_", "", s))),
    7.6, 4.8)

  d <- points[points$gene %in% chosen, ]
  d$offset <- (samples$replicate[match(d$sample_id, samples$sample_id)] - 2) * 0.065
  d$gene <- factor(d$gene, levels = chosen)
  d$treatment <- factor(d$treatment, levels = c("control", "LPS"))
  means <- aggregate(log2_count ~ gene + genotype + treatment, d, mean)
  render(ggplot(d, aes(as.numeric(treatment) + ifelse(genotype == "KO", -0.14, 0.14), log2_count,
    color = genotype)) + geom_line(data = means, aes(group = genotype)) + geom_point(aes(x = as.numeric(treatment) +
    ifelse(genotype == "KO", -0.14, 0.14) + offset), size = 1.7) + scale_x_continuous(breaks = 1:2,
    labels = c("Control", "LPS"), limits = c(0.65, 2.35)) + facet_wrap(~gene, ncol = 3, scales = "free_y") +
    scale_color_manual(values = genotype_colours) + labs(x = NULL, y = "log2(DESeq2 normalised counts + 1)",
    title = paste(pretty_set(s), "individual samples")), paste0("samples_", tolower(sub("HALLMARK_",
    "", s))), 8, 5.8)
}
vst <- read.csv(file.path(core, "profiles/modern_factorial/tables/VST_blind_false.csv"), row.names = 1,
  check.names = FALSE)
sel <- read.delim(file.path(core, "profiles/modern_factorial/tables/genotype_LPS_heatmap_selection.tsv"))
hg <- head(sel$gene, 30)
z <- t(scale(t(as.matrix(vst[hg, samples$saved_column]))))
wt(data.frame(gene = rownames(z), z, check.names = FALSE), "heatmap_values")
long <- data.frame(gene = rep(rownames(z), ncol(z)), sample_id = rep(samples$sample_id, each = nrow(z)),
  value = as.vector(z))
long$gene <- factor(long$gene, levels = rev(hg))
long$sample_id <- factor(long$sample_id, levels = samples$sample_id)
render(ggplot(long, aes(sample_id, gene, fill = value)) + geom_tile() + scale_x_discrete(labels = function(x) gsub("_",
  " ", x)) + scale_fill_gradient2(low = "#6521BE", high = "#EE4A05", mid = "white") + theme(axis.text.x = element_text(angle = 45,
  hjust = 1, size = 11), axis.text.y = element_text(size = 11)) + labs(x = NULL, y = NULL, fill = "Row z score",
  title = "Thirty ranked LPS genotype discoveries on VST expression"), "heatmap", 8, 7.7)
go <- read.csv(file.path(core, "enrichment/genotype_LPS_lower_ORA_BP.csv"))
go <- go[order(go$padj, go$ID), ]
wt(head(go, 10), "GO_display")
wt(go, "GO_lower_LPS_complete")
top <- head(go, 10)
render(ggplot(top, aes(reorder(Description, -log10(padj)), Count, fill = -log10(padj))) + geom_col(colour = "black", linewidth = 0.25) +
  coord_flip() + scale_fill_gradientn(colours = c("#FFC033","#EA4116","#A91275","#5F1AB5")) + labs(x = NULL, y = "Selected genes annotated to term",
  fill = "-log10 BH P", title = "GO BP enrichment of genes lower in KO under LPS"), "GO", 8.5,
  6)
controlled <- read.delim("history/controlled_GO.tsv")
wt(controlled, "GO_sensitivity")
controlled$profile <- factor(controlled$profile, levels = c("new_annotation_all_terms", "new_annotation_tested_universe",
  "old_annotation_tested_universe", "old_annotation_default_universe"), labels = c("New, complete family",
  "New, overlap family", "Old, tested universe", "Old, default universe"))
render(ggplot(controlled, aes(profile, FDR_terms)) + geom_col(aes(fill = profile), colour = "black", linewidth = 0.25) +
  scale_fill_manual(values = c("#00866A", "#BE2B89", "#FFC033", "#EF5411"), guide = "none") + geom_text(aes(label = FDR_terms),
  hjust = -0.15) + coord_flip() + scale_y_continuous(limits = c(0, 600)) + labs(x = NULL, y = "BP terms with BH adjusted P < 0.05",
  title = "How GO testing policy changes discovery counts"), "GO_sensitivity", 8, 4)
wt(do.call(rbind, figures), "figure_index")
wt(read.delim("history/sensitivity_summary.tsv"), "method_sensitivity")
summary <- list(driver_rows = nrow(ledger), selected_genes = selected$gene, unique_selected_genes = genes,
  overlap = ov, focus_sizes = sapply(recipe$focus_sets, function(s) length(gmt[[s]])), leading_edge_sizes = sapply(recipe$focus_sets,
    function(s) c(LPS = length(edge(s, "genotype_LPS")), interaction = length(edge(s, "interaction")))),
  new_model_fits = 0, new_inferential_tests = 0, figures = length(figures))
write_json(summary, file.path(out, "analysis_summary.json"), pretty = TRUE, auto_unbox = TRUE)
cat("Drivers:", nrow(ledger), "rows;", length(genes), "distinct displayed genes;", length(figures),
  "figures. No model refit.\n")
