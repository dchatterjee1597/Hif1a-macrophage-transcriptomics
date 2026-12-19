workflow_sample_metadata <- function(samples, levels) {
  required <- c("sample_id", "saved_column", "genotype", "treatment", "replicate", "srr")
  if (!all(required %in% names(samples)) || nrow(samples) != 12L || anyNA(samples[, required]) ||
    anyDuplicated(samples$sample_id) || anyDuplicated(samples$saved_column) || anyDuplicated(samples$srr) ||
    any(!nzchar(samples$sample_id)) || any(!nzchar(samples$saved_column)))
    stop("Invalid sample manifest identities")
  if (!setequal(samples$genotype, c("WT", "KO")) || !setequal(samples$treatment, c("control",
    "LPS")) || any(table(samples$genotype, samples$treatment) != 3L) || any(!vapply(split(samples$replicate,
    interaction(samples$genotype, samples$treatment)), function(x) setequal(x, 1:3), logical(1))))
    stop("Invalid group or replicate schema")
  condition <- paste0(ifelse(samples$genotype == "KO", "ko", "wt"), "_", ifelse(samples$treatment ==
    "LPS", "s", "c"))
  # Historical fitted order is WT control, KO control, KO LPS, WT LPS.
  order <- order(match(condition, c("wt_c", "ko_c", "ko_s", "wt_s")), samples$replicate)
  list(samples = samples[order, , drop = FALSE], coldata = data.frame(condition = factor(condition[order],
    levels = levels), row.names = samples$saved_column[order]))
}
