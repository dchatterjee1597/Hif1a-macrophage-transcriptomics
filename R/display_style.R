# Typography and export settings shared by all thesis plots.
figure_family <- "Times New Roman"
genotype_colours <- c(WT = "#00866A", KO = "#D34016")
figure_theme <- function() {
  theme(text = element_text(family = figure_family, colour = "black"),
    axis.text = element_text(colour = "black"),
    axis.ticks = element_line(colour = "black"),
    strip.text = element_text(colour = "black", face = "bold"),
    strip.background = element_rect(fill = "white", colour = "black"),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),
    panel.border = element_rect(colour = "black", linewidth = 0.55, fill = NA),
    panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#E0E0E0"),
    legend.key = element_rect(fill = "white", colour = NA),
    plot.margin = margin(12, 15, 12, 12))
}
save_figure <- function(p, path, width, height, diagram = FALSE) {
  if (!diagram) p <- p + figure_theme()
  for (i in seq_along(p$layers)) {
    if (inherits(p$layers[[i]]$geom, "GeomText")) {
      p$layers[[i]]$aes_params$family <- figure_family
      p$layers[[i]]$aes_params$colour <- "black"
    }
  }
  stopifnot(capabilities("cairo"))
  ggsave(paste0(path, ".png"), p, device = grDevices::png, type = "cairo",
    width = width, height = height, dpi = 300, bg = "white")
  ggsave(paste0(path, ".pdf"), p, device = grDevices::cairo_pdf, family = figure_family,
    width = width, height = height, bg = "white")
}
