# Base-R importer: read-only external inputs, explicit sample mapping.
validate_counts <- function(x, allow_missing = FALSE, allowed_duplicate_pairs = list()) {
  if (!is.matrix(x) || !is.numeric(x))
    stop("Counts must be a numeric matrix")
  if (is.null(rownames(x)) || anyNA(rownames(x)) || any(!nzchar(rownames(x))) || anyDuplicated(rownames(x)))
    stop("Gene identifiers must be unique and nonempty")
  if (is.null(colnames(x)) || anyNA(colnames(x)) || any(!nzchar(colnames(x))) || anyDuplicated(colnames(x)))
    stop("Sample identifiers must be unique and nonempty")
  if (!allow_missing && anyNA(x))
    stop("Missing counts are forbidden")
  present <- x[!is.na(x)]
  if (any(!is.finite(present)) || any(present < 0) || any(present != floor(present)) || any(present >
    .Machine$integer.max))
    stop("Counts must be finite nonnegative integers")
  duplicates <- list()
  if (ncol(x) > 1L)
    for (i in seq_len(ncol(x) - 1L)) for (j in (i + 1L):ncol(x)) {
      if (identical(x[, i], x[, j])) {
        pair <- colnames(x)[c(i, j)]
        duplicates[[length(duplicates) + 1L]] <- pair
        allowed <- any(vapply(allowed_duplicate_pairs, function(a) setequal(pair, a), logical(1)))
        if (!allowed)
          stop(paste("Duplicate count columns:", paste(pair, collapse = ", ")))
      }
    }
  invisible(duplicates)
}
