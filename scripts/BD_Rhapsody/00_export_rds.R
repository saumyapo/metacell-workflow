# Export each per-sample BD Rhapsody Seurat RDS to a 10x v3 MTX folder for 01_preprocess.py
# Output: {mtx_dir}/{sample_origin}/matrix.mtx.gz, features.tsv.gz, barcodes.tsv.gz

library(Seurat)
library(Matrix)

rds_dir <- "BD_rds"
mtx_dir <- "mtx_files"
dir.create(mtx_dir, recursive = TRUE, showWarnings = FALSE)


files <- list.files(rds_dir, pattern = "\\.rds$", full.names = TRUE)
files <- files[!basename(files) %in% EXCLUDE_RDS]
cat(length(files), "RDS files to export\n")

write_gz_tsv <- function(df, path) {
  gz <- gzfile(path, "w")
  write.table(df, gz, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  close(gz)
}

export_log <- list()
for (f in files) {
  obj <- readRDS(f)

  # sample_origin = orig.ident
  sample_origin <- unique(as.character(obj$orig.ident))
  stopifnot(length(sample_origin) == 1)

  if (length(Layers(obj[["RNA"]], search = "counts")) > 1) obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
  counts <- as(LayerData(obj, assay = "RNA", layer = "counts"), "CsparseMatrix")

  # raw integer molecule counts only
  stopifnot(all(counts@x == floor(counts@x)))
  stopifnot(!anyDuplicated(rownames(counts)), !anyDuplicated(colnames(counts)))

  out <- file.path(mtx_dir, sample_origin)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)

  mm <- file.path(out, "matrix.mtx")
  writeMM(counts, mm)
  system2("gzip", c("-f", mm))
  write_gz_tsv(data.frame(rownames(counts), rownames(counts), "Gene Expression"), file.path(out, "features.tsv.gz"))
  write_gz_tsv(data.frame(colnames(counts)), file.path(out, "barcodes.tsv.gz"))

  export_log[[sample_origin]] <- data.frame(
    rds_file      = basename(f),
    sample_origin = sample_origin,
    n_cells       = ncol(counts),
    n_genes       = nrow(counts),
    assays        = paste(Assays(obj), collapse = ","),
    n_pAbO        = sum(grepl("pAbO", rownames(counts)))   # AbSeq features, should be 0 in RNA
  )
  cat("  exported", basename(f), "->", sample_origin, "|", ncol(counts), "cells x", nrow(counts), "genes\n")
  rm(obj, counts); gc()
}

print(do.call(rbind, export_log), row.names = FALSE)
cat("Export completed\n")
