# IBD-associated transcription and endometrial receptivity
# Original author: Peter Artimovič
# SPDX-License-Identifier: GPL-3.0-only

if (getRversion() != '4.4.2') stop("Expected R 4.4.2")
db <- read.delim('../R-packages.tsv', colClasses='character')
actual <- vapply(db$Package, function(p) {
  path <- find.package(p, quiet=TRUE)
  if (!length(path)) return("missing")
  read.dcf(file.path(path, 'DESCRIPTION'), fields='Version')[1,1]
}, character(1))
bad <- actual != db$Version
if (any(bad)) {
  print(cbind(db[bad,], installed=actual[bad]))
  stop("Package versions differ")
}
print(.libPaths())
cat(length(actual), "R packages checked\n")
required <- c("DESeq2", "GSVA", "BiocParallel", "AnnotationDbi", "org.Hs.eg.db",
              "clusterProfiler", "ReactomePA", "reactome.db", "GO.db",
              "limma", "Biobase", "pracma", "quadprog")
for (pkg in required) loadNamespace(pkg)
cat("Analysis namespaces loaded\n")
