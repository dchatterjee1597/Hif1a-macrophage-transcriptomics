args <- commandArgs(trailingOnly = TRUE)
repo <- normalizePath(args[1], winslash = "/")
setwd(repo)
.libPaths(c("environments/modern/library", .Library))
suppressPackageStartupMessages(library(ggplot2))
source("R/display_style.R")
out <- file.path(Sys.getenv("DECEMBER_ASSETS", "manuscript/assets"), "figures")
p <- ggplot() + xlim(0, 10) + ylim(0, 10) + theme_void(base_family = figure_family) + annotate("rect", xmin = c(0.5, 5.2, 0.5,
  5.2), xmax = c(4.8, 9.5, 4.8, 9.5), ymin = c(6, 6, 3, 3), ymax = c(8.5, 8.5, 5.5, 5.5), fill = "white", color = "black") +
  annotate("segment", x = c(0.63, 5.33, 0.63, 5.33), xend = c(0.63, 5.33, 0.63, 5.33),
    y = c(6.12,6.12,3.12,3.12), yend = c(8.38,8.38,5.38,5.38),
    colour = rep(unname(genotype_colours), 2), linewidth = 3) + annotate("text", x = c(2.65, 7.35, 2.65,
  7.35), y = c(7.25, 7.25, 4.25, 4.25), label = c("WT control\n3 libraries", "KO control\n3 libraries",
  "WT LPS\n3 libraries", "KO LPS\n3 libraries"), size = 4.5) + annotate("text", x = 5, y = 9.4,
  label = "GSE131364 control / LPS subset", size = 6, fontface = "bold") + annotate("text", x = 5,
  y = 2, label = "LPS: 100 ng/ml for 18 hours\nNo verified animal pairing or batch covariate",
  size = 4.4) + annotate("text", x = 5, y = 0.6, label = "Interaction = (KO LPS - KO control) - (WT LPS - WT control)",
  size = 4.3)
save_figure(p, file.path(out, "design"), 8, 6, diagram = TRUE)
boxes <- data.frame(x = c(2.7, 7.3, 2.7, 7.3, 2.7, 7.3), y = c(8.5, 8.5, 5.7, 5.7, 2.8, 2.8), label = c("GEO study / archive reads\nLarge sequencing files",
  "University HPC\nSSH and SLURM execution", "Trim Galore and FastQC\nSTAR and featureCounts",
  "Integer gene counts\nHPC RStudio Server input", "DESeq2 factorial model\nFive contrasts", "Functional enrichment\nGene-level interpretation"))
p <- ggplot() + xlim(0, 10) + ylim(0, 10) + theme_void(base_family = figure_family) + geom_rect(data = boxes, aes(xmin = x -
  2, xmax = x + 2, ymin = y - 0.8, ymax = y + 0.8), fill = "white", color = "black") + geom_text(data = boxes,
  aes(x, y, label = label), size = 4) + annotate("segment", x = c(4.7, 7.3, 4.7, 7.3, 4.7), xend = c(5.3,
  2.7, 5.3, 2.7, 5.3), y = c(8.5, 7.5, 5.7, 4.7, 2.8), yend = c(8.5, 6.7, 5.7, 3.8, 2.8), arrow = grid::arrow(length = grid::unit(0.12,
  "inches")), color = "black") + annotate("text", x = 5, y = 0.9, label = "The count matrix links the alignment workflow\nto the statistical analysis.",
  size = 4.2)
save_figure(p, file.path(out, "workflow"), 8, 6.4, diagram = TRUE)
cat("Created design and HPC/downstream workflow diagrams.\n")
