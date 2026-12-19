.libPaths(c('environments/modern/library',.Library))
p <- read.delim('packages.tsv')
stopifnot(as.character(getRversion())=='4.6.1',nrow(p)==111L)
for(i in seq_len(nrow(p))) {
  path <- find.package(p$Package[i])
  stopifnot(startsWith(normalizePath(path),normalizePath('environments/modern')))
  if(read.dcf(file.path(path,'DESCRIPTION'))[1,'Version']!=p$Version[i])
    stop('Package version mismatch: ',p$Package[i])
}
cat(nrow(p),'package versions verified\n')
