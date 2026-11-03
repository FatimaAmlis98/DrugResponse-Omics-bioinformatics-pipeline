#!/usr/bin/env Rscript
# Export raw RNA counts and cell metadata from a Seurat .rds for use in Python.
# Writes <out>/counts.mtx.gz (genes x cells, raw integer UMI counts), genes.tsv.gz, cells.tsv.gz,
# cell_metadata.csv.gz, and umap.csv.gz when present. Normalised/integrated layers are NOT exported:
# all downstream normalisation is redone in the pipeline from raw counts.
# Usage: Rscript scripts/seurat_export.R <file.rds> <out_dir>
suppressMessages({ library(SeuratObject); library(Matrix) })
args <- commandArgs(trailingOnly = TRUE)
obj <- readRDS(args[1])
out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
counts <- obj@assays$RNA@counts
stopifnot(inherits(counts, "dgCMatrix"), all(counts@x %% 1 == 0), all(counts@x >= 0))
stopifnot(identical(colnames(counts), rownames(obj@meta.data)))
# writeMM needs a file path (a connection is misread as a file name), so write then gzip
mtx <- file.path(out, "counts.mtx")
writeMM(counts, mtx)
stopifnot(system2("gzip", c("-f", shQuote(mtx))) == 0)
write.table(rownames(counts), gzfile(file.path(out, "genes.tsv.gz")), row.names = FALSE, col.names = FALSE, quote = FALSE)
write.table(colnames(counts), gzfile(file.path(out, "cells.tsv.gz")), row.names = FALSE, col.names = FALSE, quote = FALSE)
md <- obj@meta.data
md$cell <- rownames(md)
write.csv(md, gzfile(file.path(out, "cell_metadata.csv.gz")), row.names = FALSE)
if ("umap" %in% names(obj@reductions)) {
  um <- as.data.frame(obj@reductions$umap@cell.embeddings); um$cell <- rownames(um)
  write.csv(um, gzfile(file.path(out, "umap.csv.gz")), row.names = FALSE)
}
cat("exported", ncol(counts), "cells x", nrow(counts), "genes to", out, "\n")
