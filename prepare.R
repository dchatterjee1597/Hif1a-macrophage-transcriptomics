.libPaths(c("environments/modern/library", .Library))
source("R/count_import.R")
source("R/workflow_schema.R")
source("R/modern_methods.R")
meta <- modern_metadata(read.delim("metadata/samples.tsv"))
read_matrix <- function(path) {
  x <- read.delim(path, check.names = FALSE, colClasses = "character", quote = "", fill = FALSE,
    na.strings = NULL)
  stopifnot(identical(names(x), c("gene", meta$samples$sample_id)), nrow(x) == 40840L, all(grepl("^[0-9]+$",
    unlist(x[-1]))))
  m <- as.matrix(x[-1])
  storage.mode(m) <- "integer"
  rownames(m) <- x$gene
  validate_counts(m)
  m
}
x <- read_matrix("data/counts.tsv.gz")
reject <- function(expr) stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
bad <- x[1:100, ]
for (value in c(-1, NA, Inf, 0.5, 2^32)) {
  y <- bad
  y[1, 1] <- value
  reject(validate_counts(y))
}
y <- bad
y[, 2] <- y[, 1]
reject(validate_counts(y))
y <- bad
rownames(y)[2] <- rownames(y)[1]
reject(validate_counts(y))
s <- meta$samples
s$srr[2] <- s$srr[1]
reject(modern_metadata(s))
colnames(x) <- meta$samples$saved_column
filter <- jsonlite::fromJSON("config/modern-analysis.json")$prefilter
m <- modern_prefilter(x, filter$minimum_count, filter$minimum_samples)
stopifnot(nrow(m) == 16142L)
write.table(data.frame(gene = rownames(x), row_total = rowSums(x), samples_ge10 = rowSums(x >= 10),
  modern_filter = rownames(x) %in% rownames(m)), "work/full/filter.tsv", sep = "\t", quote = FALSE,
  row.names = FALSE)
saveRDS(list(counts = m), "work/full/input.rds")
