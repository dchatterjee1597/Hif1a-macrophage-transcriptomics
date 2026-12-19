# Presentation-only enlargement of the accepted PCA leader-label layout.
args <- commandArgs(trailingOnly = TRUE)
setwd(args[1])
.libPaths(c("environments/modern/library", .Library))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(jsonlite))
scores <- read.csv("work/full/profiles/modern_factorial/tables/PCA_VST_top500.csv")
layout <- read.csv("metadata/PCA_label_layout.csv")
# Attach annotations by sample. Computed coordinates are checked separately
# in the PCA results and the exported display table by reproduce.py.
labels <- setdiff(names(scores), c("PC1", "PC2"))
stopifnot(identical(scores[, labels], layout[, labels]),
          all(is.finite(as.matrix(scores[, c("PC1", "PC2")]))))
scores <- cbind(scores, layout[, c("label_x", "label_hjust", "label_y")])
variance <- read.delim("work/full/profiles/modern_factorial/tables/PCA_variance.tsv")
write.table(scores, file.path(Sys.getenv("DECEMBER_ASSETS", "manuscript/assets"), "tables/PCA_label_layout.tsv"),
  sep = "\t", quote = TRUE, row.names = FALSE)
p <- ggplot(scores, aes(PC1, PC2, color = genotype, shape = treatment, label = sample_id)) + geom_point(size = 3) +
  geom_segment(aes(xend = label_x, yend = label_y), linewidth = 0.3, show.legend = FALSE) + geom_text(aes(x = label_x,
  y = label_y, hjust = label_hjust), size = 4.25, show.legend = FALSE) + scale_color_manual(values = genotype_colours) + labs(x = sprintf("PC1 (%.2f%%)", variance$percent_variance[1]), y = sprintf("PC2 (%.2f%%)",
  variance$percent_variance[2]), title = "VST PCA of the 500 most variable genes") + theme_bw(base_size = 12, base_family = figure_family) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(), plot.title = element_text(size = 14,
    face = "bold"))
save_figure(p, file.path(Sys.getenv("DECEMBER_ASSETS", "manuscript/assets"), "figures/PCA"), 8, 5.6)
