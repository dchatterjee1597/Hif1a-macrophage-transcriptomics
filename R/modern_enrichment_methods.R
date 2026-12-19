# Vectorized equivalent of the tested hypergeometric policy; avoids rebuilding universe hashes
# per term.
modern_ora <- function(genes, universe, sets, descriptions = NULL, min_size = 10L, max_size = 500L,
  overlap_only = FALSE) {
  universe <- unique(universe)
  genes <- intersect(unique(genes), universe)
  ids <- names(sets)
  members <- unlist(sets, use.names = FALSE)
  term <- rep(seq_along(sets), lengths(sets))
  inside <- members %in% universe
  m <- tabulate(term[inside], nbins = length(sets))
  hit <- inside & members %in% genes
  k <- tabulate(term[hit], nbins = length(sets))
  eligible <- m >= min_size & m <= max_size & (!overlap_only | k > 0L)
  if (!any(eligible))
    return(data.frame(ID = character(), Description = character(), Count = integer(), set_size = integer(),
      input_size = integer(), universe_size = integer(), pvalue = numeric(), geneID = character(),
      padj = numeric()))
  index <- which(eligible)
  desc <- if (is.null(descriptions))
    ids[index] else unname(descriptions[ids[index]])
  desc[is.na(desc)] <- ids[index][is.na(desc)]
  hit_genes <- split(members[hit], term[hit])
  strings <- vapply(index, function(i) paste(sort(unique(hit_genes[[as.character(i)]])), collapse = "/"),
    character(1))
  tab <- data.frame(ID = ids[index], Description = desc, Count = k[index], set_size = m[index],
    input_size = length(genes), universe_size = length(universe), pvalue = if (length(genes))
      phyper(k[index] - 1, m[index], length(universe) - m[index], length(genes), lower.tail = FALSE) else rep(1, length(index)), geneID = strings, stringsAsFactors = FALSE)
  tab$padj <- p.adjust(tab$pvalue, "BH")
  tab[order(tab$padj, tab$pvalue, tab$ID), , drop = FALSE]
}
