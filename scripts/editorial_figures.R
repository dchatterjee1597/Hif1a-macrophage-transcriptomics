args <- commandArgs(trailingOnly = TRUE)
repo <- normalizePath(args[1], winslash = "/")
setwd(repo)
.libPaths(c(file.path(repo, "environments/modern/library"), .Library))
suppressPackageStartupMessages({library(ggplot2); library(jsonlite)})
source("R/portfolio_methods.R")
source("R/display_style.R")
out <- "work/full/manuscript/edition"
dir.create(file.path(out,"figures"),recursive=TRUE,showWarnings=FALSE)
read <- function(x) read.delim(paste0("work/full/manuscript/assets/tables/",x,".tsv"))
focus <- read("hallmark_focus")
ov <- read("pathway_overlap")
samples <- read("samples")
points <- read("driver_sample_expression")
effects <- read("driver_effects")
selected <- read("pathway_driver_selection")
top <- read("GO_display")
controlled <- read("GO_sensitivity")
recipe <- fromJSON("config/portfolio-analysis.json")
labs <- recipe$contrasts
core <- "work/full"
tables <- setNames(lapply(labs,function(x) read.csv(file.path(core,"profiles/modern_factorial/tables",paste0(x,"__ordinary.csv")))),labs)
theme_set(theme_bw(base_size = 14, base_family = figure_family) + theme(plot.title = element_text(size = 14, face = "bold"),
  plot.subtitle = element_text(size = 10), axis.text = element_text(size = 12), legend.position = "bottom",
  panel.grid.minor = element_blank()))
figures <- list()
render <- function(p, name, w = 8, h = 5) {
  save_figure(p, file.path(out, "figures", name), w, h)
  figures[[length(figures) + 1L]] <<- data.frame(figure = name, width = w, height = h, dpi = 300)
}
pretty_contrast <- c(genotype_control = "KO vs WT, control", genotype_LPS = "KO vs WT, LPS", LPS_WT = "LPS in WT",
  LPS_KO = "LPS in KO", interaction = "Interaction")
pretty_set <- function(x) tools::toTitleCase(tolower(gsub("_", " ", sub("HALLMARK_", "", x))))
decision <- function(p) factor(ifelse(is.na(p), "No adjusted P", ifelse(p < 0.05, "BH-adjusted P < 0.05", "BH-adjusted P >= 0.05")),
  levels = c("BH-adjusted P < 0.05", "BH-adjusted P >= 0.05", "No adjusted P"))
palette_de <- c(`BH-adjusted P < 0.05` = "#153ECC", `BH-adjusted P >= 0.05` = "#989898", `No adjusted P` = "#ED6300")
vol <- do.call(rbind, lapply(c("genotype_control", "genotype_LPS", "interaction"), function(c) {
  x <- tables[[c]]
  x$contrast <- c
  x
}))
vol$significant <- decision(vol$padj)
vol$minuslogP <- pmin(100, -log10(pmax(vol$pvalue, 1e-300)))
vol <- subset(vol,is.finite(minuslogP))
stopifnot(all(table(vol$contrast)==16138))
for(single in c(FALSE,TRUE)){
d <- vol[(vol$contrast=="interaction")==single,]
render(ggplot(d, aes(log2FoldChange, minuslogP, color = significant)) + geom_point(alpha = 0.55,
  size = 0.75) + facet_wrap(~contrast, ncol = if(single) 1 else 2, labeller = labeller(contrast = pretty_contrast)) +
  scale_x_continuous(limits=range(vol$log2FoldChange),breaks=seq(-8,8,4)) + guides(color=guide_legend(nrow=if(single) 3 else 1,override.aes=list(size=4,alpha=1))) + scale_color_manual(values = palette_de) + theme(strip.text = element_text(size = 12), axis.text.x = element_text(size = 12),
  legend.text = element_text(size = 11)) + labs(x = "Unshrunken log2 fold change", y = "-log10 ordinary P (capped at 100)",
  color = NULL, title = NULL), if(single) "volcano_b" else "volcano", if(single) 4.35 else 8, if(single) 10.15 else 9.6)
}
joint <- portfolio_interaction(tables)
render(ggplot(joint, aes(LPS_WT_MLE_LFC, LPS_KO_MLE_LFC, color = decision(padj))) + geom_abline(slope = 1,
  intercept = 0, linetype = 2) + geom_hline(yintercept = 0, color = "grey80") + geom_vline(xintercept = 0,
  color = "grey80") + geom_point(alpha = 0.55, size = 0.72) + geom_point(data = subset(joint,
  gene %in% c("Cxcl5", "Ccrl2")), shape = 21, fill = "white", colour = "black", size = 2.7) +
  annotate("segment", x = c(6.83, 1.53), y = c(3.96, 1.52), xend = c(9, -2.5), yend = c(-1, 6)) +
  annotate("text", x = c(9, -2.5), y = c(-1.9, 6.9), label = c("Cxcl5", "Ccrl2"), size = 4.4) +
  guides(color=guide_legend(override.aes=list(size=4,alpha=1))) + scale_color_manual(values = palette_de) + coord_cartesian() + labs(x = "WT LPS response (MLE log2 fold change)",
  y = "KO LPS response (MLE log2 fold change)", color = "Interaction", title = "Difference between genotype-specific LPS responses"),
  "interaction", 8.5, 7.2)
f <- focus
f$pathway <- sub("HALLMARK_", "", f$pathway)
f$contrast <- factor(f$contrast, levels = labs)
f$displayP <- pmin(10, -log10(f$padj))
render(ggplot(f, aes(contrast, pathway, color = NES, size = displayP)) + scale_x_discrete(labels = pretty_contrast) +
  scale_y_discrete(labels = function(x) gsub("Inflammatory Response","Inflammatory\nResponse",pretty_set(x))) + geom_point() + scale_size_continuous(range = c(3, 8)) + scale_color_gradient2(low = "#6823B8",
  high = "#008566", mid = "#FFFFB0") + theme(axis.text.x = element_text(angle = 20, hjust = 1)) +
  labs(x = NULL, y = NULL, size = "-log10 BH-adjusted P (cap 10)", title = "Curated signatures across all five contrasts"),
  "hallmarks", 8, 4.5)
plotov <- ov
plotov$level <- factor(plotov$level, levels = unique(ov$level), labels = c("Original", "Ranked",
  "LPS edge", "Interaction edge"))
plotov$pair <- paste(sub("HALLMARK_", "", plotov$set1), sub("HALLMARK_", "", plotov$set2), sep = " / ")
plotov$pair <- gsub("Inflammatory Response", "Inflammation", pretty_set(plotov$pair))
render(ggplot(plotov, aes(level, gsub(" / ","\n/ ",pair), fill = Jaccard)) + geom_tile(color = "black", linewidth = 0.35) + geom_text(aes(label = sprintf("%d shared\nJ = %.3f",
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
    labels = c("Control", "LPS"), limits = c(0.65, 2.35)) + facet_wrap(~gene, ncol = 2, scales = "free_y") +
    scale_color_manual(values = genotype_colours) + labs(x = NULL, y = "log2(DESeq2 normalised counts + 1)",
    title = paste(pretty_set(s), "individual samples")), paste0("samples_", tolower(sub("HALLMARK_",
    "", s))), 8, 8.6)
}
render(ggplot(top, aes(reorder(Description, -log10(padj)), Count, fill = -log10(padj))) + geom_col(colour = "black", linewidth = 0.25) +
  scale_x_discrete(labels=function(x) vapply(x,function(z) paste(strwrap(z,26),collapse="\n"),"")) + coord_flip() + scale_fill_gradientn(colours = c("#FFC033","#EA4116","#A91275","#5F1AB5")) + labs(x = NULL, y = "Selected genes annotated to term",
  fill = "-log10 BH-adjusted P", title = "GO BP enrichment of genes lower in KO under LPS"), "GO", 8.5,
8)
controlled$profile <- factor(controlled$profile, levels = c("new_annotation_all_terms", "new_annotation_tested_universe",
  "old_annotation_tested_universe", "old_annotation_default_universe"), labels = c("New, complete family",
  "New, overlap family", "Old, tested universe", "Old, default universe"))
render(ggplot(controlled, aes(profile, FDR_terms)) + geom_col(aes(fill = profile), colour = "black", linewidth = 0.25) +
  scale_fill_manual(values = c("#00866A", "#BE2B89", "#FFC033", "#EF5411"), guide = "none") + geom_text(aes(label = FDR_terms),
  hjust = -0.15) + coord_flip() + scale_y_continuous(limits = c(0, 600)) + labs(x = NULL, y = "BP terms with BH-adjusted P < 0.05",
  title = "How GO testing policy changes discovery counts"), "GO_sensitivity", 8, 4.6)



summary <- subset(read("model_summary"),profile=="modern_factorial")
z <- as.matrix(read("heatmap_values")[,-1])
hg <- read("heatmap_values")$gene
long <- data.frame(gene=rep(hg,ncol(z)),sample_id=rep(samples$sample_id,each=nrow(z)),value=as.vector(z))
gmt <- portfolio_read_gmt(recipe$gene_sets$path)$sets
suppressPackageStartupMessages(library(fgsea))
summary <- summary[summary$hypothesis %in% c("ordinary", "effect_threshold"), ]
summary$contrast <- factor(summary$contrast, levels = labs)
render(ggplot(summary, aes(contrast, significant, fill = hypothesis)) + scale_x_discrete(labels = pretty_contrast) +
  geom_col(position = "dodge", colour = "black", linewidth = 0.25) + geom_text(aes(label = significant), position = position_dodge(0.9),
  vjust = -0.3, size = 3) + scale_fill_manual(values = c(ordinary = "#00896F", effect_threshold = "#E95512"),
  labels = c("Effect threshold |LFC| > 1", "Ordinary zero effect")) + theme(axis.text.x = element_text(angle = 20,
  hjust = 1)) + labs(x = NULL, y = "Genes with BH-adjusted P < 0.05", title = "Discovery counts depend on the statistical hypothesis"),
  "DE_summary", 8, 5.5)
long$gene <- factor(long$gene, levels = rev(hg))
long$sample_id <- factor(long$sample_id, levels = samples$sample_id)
render(ggplot(long, aes(sample_id, gene, fill = value)) + geom_tile() + scale_x_discrete(labels = function(x) gsub("_",
  " ", x)) + scale_fill_gradient2(low = "#6521BE", high = "#EE4A05", mid = "white") + theme(axis.text.x = element_text(angle = 45,
  hjust = 1, size = 11), axis.text.y = element_text(size = 11)) + labs(x = NULL, y = NULL, fill = "Row z score",
  title = "Thirty ranked LPS genotype discoveries on VST expression"), "heatmap", 8, 10.2)
for (c in c("genotype_LPS", "interaction")) for (s in recipe$focus_sets) {
  f <- focus[focus$contrast == c & focus$pathway == s, ]
  p <- plotEnrichment(gmt[[s]], portfolio_ranks(tables[[c]])) + labs(title = paste(pretty_set(s),
    pretty_contrast[c], sep = "  /  "), subtitle = sprintf("NES %.3f; BH-adjusted P %.3g; eligible members %d",
    f$NES, f$padj, f$size))
  for (i in seq_along(p$layers)) {
    if (inherits(p$layers[[i]]$geom, "GeomLine")) {
      p$layers[[i]]$aes_params$colour <- switch(s, HALLMARK_HYPOXIA = "#6623B6", HALLMARK_GLYCOLYSIS = "#00866A", HALLMARK_INFLAMMATORY_RESPONSE = "#CF3D12")
      p$layers[[i]]$aes_params$linewidth <- 0.9
    }
  }
  render(p, paste0("curve_", c, "_", tolower(sub("HALLMARK_", "", s))), 7.5, 4.5)
}
for (s in recipe$focus_sets) {
  d <- subset(vol, contrast=="genotype_LPS" & gene %in% gmt[[s]])
  d$score <- -(log(2)+pnorm(-abs(d$stat),log.p=TRUE))/log(10)
  k <- d[d$gene %in% selected$gene[selected$pathway==s],]
  stopifnot(nrow(k)==6,all(is.finite(d$score)))
  k <- k[order(k$score),]
  shade <- switch(s,HALLMARK_HYPOXIA="#6623B6",HALLMARK_GLYCOLYSIS="#00775F",HALLMARK_INFLAMMATORY_RESPONSE="#BC3815")
  a <- seq(0,2*pi,length.out=80)
  rim <- do.call(rbind,lapply(1:6,function(i)data.frame(
      x=k$log2FoldChange[i]+.16*cos(a),y=k$score[i]+max(d$score)*.026*sin(a))))
  rim <- rim[chull(rim),]
  k$ly <- max(d$score)*seq(.28,.99,length.out=6)
  render(ggplot(d,aes(log2FoldChange,score)) +
    geom_vline(xintercept=0,colour="grey65",linetype=2) +
    geom_polygon(data=rim,aes(x,y),inherit.aes=FALSE,fill=shade,alpha=.06,colour=shade,linewidth=.6) +
    geom_point(colour="grey52",size=1.6,alpha=.72) +
    geom_segment(data=k,aes(xend=-5.05,yend=ly),colour=shade,linewidth=.35) +
    geom_point(data=k,colour="white",fill=shade,shape=21,size=3.8) +
    geom_label(data=k,aes(x=-5.05,y=ly,label=gene),hjust=1,size=4.6,colour=shade,
               family=figure_family,linewidth=0) +
    expand_limits(x=c(-6.7,3),y=0) +
    labs(title=pretty_set(s),subtitle=paste(nrow(d),"ranked genes   |   KO vs WT after LPS"),
         x="Unshrunken log2 fold change",y="-log10 two-sided Wald P"),
         paste0("set_",tolower(sub("HALLMARK_","",s))),8,8.6)
}
