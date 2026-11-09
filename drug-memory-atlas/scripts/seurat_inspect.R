#!/usr/bin/env Rscript
# Print the structure of a Seurat .rds object: assays, layers, dimensions and metadata columns.
# Usage: Rscript scripts/seurat_inspect.R <file.rds>
suppressMessages({ library(SeuratObject); library(Matrix) })
args <- commandArgs(trailingOnly = TRUE)
obj <- readRDS(args[1])
cat("class:", class(obj), " version:", as.character(obj@version), "\n")
cat("cells:", ncol(obj), "\n")
for (a in names(obj@assays)) {
  as <- obj@assays[[a]]
  cat("assay", a, class(as), "\n")
  for (s in c("counts", "data", "scale.data")) {
    m <- tryCatch(slot(as, s), error = function(e) NULL)
    if (!is.null(m) && length(m) > 0) cat("   ", s, paste(dim(m), collapse = " x "), class(m)[1],
                                          " integer:", if (inherits(m, "dgCMatrix")) all(m@x[seq_len(min(1e5, length(m@x)))] %% 1 == 0) else NA, "\n")
  }
}
md <- obj@meta.data
cat("meta.data columns:\n"); print(sapply(md, function(x) class(x)[1]))
for (col in intersect(c("sample_id", "orig.ident", "stage", "drug1", "drug2", "treatment_window", "batch_id", "bc44", "rep"),
                      colnames(md))) {
  tab <- table(md[[col]], useNA = "ifany")
  cat("\n==", col, "(", length(tab), "levels )\n"); print(head(sort(tab, decreasing = TRUE), 30))
}
cat("reductions:", names(obj@reductions), "\n")
