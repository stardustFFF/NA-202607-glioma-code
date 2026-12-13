#!/usr/bin/env Rscript
# 04_aucell_regulon_activity.R -- SCENIC step 3: score regulon activity per cell with AUCell.
#
# Input
#   newAnno/stage01_qc_integration/outputs/rds/scvi_gpu_final.h5ad
#       layers/counts (CSR, raw counts) -- the same source used to build the GRN input
#   newAnno/stage08_grn/outputs/regulons/regulons.tsv   (TF, target, ...; from step 03)
#
# The expression matrix handed to AUCell is CP10K + log1p of layers/counts over ALL cells
# of the object (the GRN itself was inferred on a 12,000-cell stratified subsample; the
# "25k" figure in earlier notes was a stale default), i.e. exactly the normalisation used
# for GRN inference.
#
# Outputs (newAnno/stage08_grn/outputs/aucell/)
#   aucell_regulon_activity.parquet   cells x regulons, column `barcode` first
#   regulon_auc_summary.csv           per-regulon mean/sd AUC
#   aucell_run_meta.json
#
# Usage
#   Rscript 04_aucell_regulon_activity.R [--h5ad ...] [--regulons ...] [--out-dir ...]
#                                        [--auc-max-rank 0.05] [--max-cells 0]

suppressPackageStartupMessages({
  library(hdf5r); library(Matrix); library(data.table)
  library(AUCell); library(arrow); library(jsonlite)
})

ap <- function() {
  a <- commandArgs(trailingOnly = TRUE)
  o <- list(h5ad = "newAnno/stage01_qc_integration/outputs/rds/scvi_gpu_final.h5ad",
            regulons = "newAnno/stage08_grn/outputs/regulons/regulons.tsv",
            out_dir = "newAnno/stage08_grn/outputs/aucell",
            auc_max_rank = 0.05,
            max_cells = 0)
  i <- 1
  while (i <= length(a)) {
    k <- sub("^--", "", a[i]); v <- a[i + 1]
    o[[gsub("-", "_", k)]] <- v
    i <- i + 2
  }
  o$auc_max_rank <- as.numeric(o$auc_max_rank)
  o$max_cells <- as.integer(o$max_cells)
  o
}
opt <- ap()
dir.create(opt$out_dir, showWarnings = FALSE, recursive = TRUE)
t0 <- Sys.time()
cat("=== 04_aucell_regulon_activity.R\n")
cat("h5ad     :", opt$h5ad, "\nhdf5r", as.character(packageVersion("hdf5r")),
    "| AUCell", as.character(packageVersion("AUCell")), "\n")

# ---- regulons ----------------------------------------------------------------------
reg <- fread(opt$regulons)
reg <- reg[nzchar(TF) & nzchar(target)]
gene_sets <- split(reg$target, reg$TF)
cat("regulons:", length(gene_sets), " median size:", median(lengths(gene_sets)),
    " total edges:", nrow(reg), "\n")

# ---- expression matrix (genes x cells) ---------------------------------------------
h5 <- H5File$new(opt$h5ad, "r")
on.exit(h5$close_all(), add = TRUE)
gs <- h5[["layers/counts"]]
csr_shape <- as.integer(gs$attr_open("shape")$read())
ncells <- csr_shape[1]; ngenes <- csr_shape[2]
cells <- h5[["obs/_index"]]$read()
genes <- h5[["var/_index"]]$read()
cat("object:", format(ncells, big.mark = ","), "cells x", format(ngenes, big.mark = ","), "genes\n")
indptr <- gs[["indptr"]]$read()
idx <- gs[["indices"]]$read()
val <- gs[["data"]]$read()
cat("nnz:", format(length(val), big.mark = ","), "\n")
gs$close()

# optional truncation to the first N cells (smoke runs on the full pipeline)
if (opt$max_cells > 0 && opt$max_cells < ncells) {
  keep <- seq_len(opt$max_cells)
  p <- as.numeric(indptr)
  lo <- p[keep] + 1
  lens <- p[keep + 1L] - p[keep]
  sel <- as.integer(sequence(lens, from = lo))
  val <- val[sel]; idx <- idx[sel]
  indptr <- c(0, cumsum(lens))
  cells <- cells[keep]; ncells <- length(keep)
  cat("truncated to first", ncells, "cells; nnz:", format(length(val), big.mark = ","), "\n")
}

# h5ad stores CSR as (cells x genes): reuse that layout as a row-compressed matrix and
# transpose, which avoids materialising an index vector for every nonzero.
r <- new("dgRMatrix", j = as.integer(idx), p = as.integer(indptr),
         x = as.numeric(val), Dim = c(ncells, ngenes))
rm(idx, val, indptr); invisible(gc())
expr <- as(t(r), "CsparseMatrix")
rm(r); invisible(gc())
rownames(expr) <- genes; colnames(expr) <- cells

# ---- CP10K + log1p (identical to the GRN input) -------------------------------------
tot <- Matrix::colSums(expr); tot[tot == 0] <- 1
expr <- expr %*% Diagonal(x = 1e4 / tot)
# Matrix::%*% with a Diagonal silently drops dimnames; without them AUCell ranks
# unnamed cells and getAUC() returns empty-string column names, which is how the first
# full run wrote a barcode column of 151,363 empty strings.
dimnames(expr) <- list(genes, cells)
expr@x <- log1p(expr@x)
stopifnot(identical(colnames(expr), as.character(cells)), identical(rownames(expr), as.character(genes)))
cat("normalised CP10K+log1p;", format(length(expr@x), big.mark = ","), "nonzeros\n")
invisible(gc())

# ---- AUCell ------------------------------------------------------------------------
rankings <- AUCell_buildRankings(expr, plotStats = FALSE, splitByBlocks = TRUE, verbose = FALSE)
invisible(gc())
cat("rankings built:", format(ncol(rankings), big.mark = ","), "cells x",
    format(nrow(rankings), big.mark = ","), "genes\n")

auc_max_rank <- ceiling(opt$auc_max_rank * nrow(rankings))
cat("aucMaxRank:", auc_max_rank, sprintf("(%.0f%% of genes)", 100 * opt$auc_max_rank), "\n")
auc <- AUCell_calcAUC(gene_sets, rankings, aucMaxRank = auc_max_rank,
                      nCores = 1, verbose = FALSE)
aucm <- getAUC(auc)
# guard: the AUC cell axis must be the input cell order, or every downstream join by
# barcode is silently wrong
stopifnot(identical(colnames(aucm), as.character(cells)))
cat("AUC matrix:", nrow(aucm), "regulons x", ncol(aucm), "cells\n")

# ---- write -------------------------------------------------------------------------
tbl <- as.data.frame(t(aucm), check.names = FALSE)
tbl <- cbind(barcode = colnames(aucm), tbl)
pq <- file.path(opt$out_dir, "aucell_regulon_activity.parquet")
arrow::write_parquet(tbl, pq, compression = "zstd")
cat("written ->", pq, sprintf("(%.0f MB)\n", file.size(pq) / 1e6))

summary_dt <- data.table(regulon = names(gene_sets), n_genes = lengths(gene_sets),
                         auc_mean = rowMeans(aucm), auc_sd = apply(aucm, 1, sd))
fwrite(summary_dt[order(-auc_mean)], file.path(opt$out_dir, "regulon_auc_summary.csv"), sep = "\t")

meta <- list(
  script = "newAnno/stage08_grn/scripts/04_aucell_regulon_activity.R",
  h5ad = opt$h5ad, regulons = opt$regulons,
  n_cells = ncol(rankings), n_genes = nrow(rankings), nnz = length(expr@x),
  normalisation = "normalize_total(1e4) + log1p on raw layers['counts']",
  n_regulons = length(gene_sets), regulon_size_median = as.numeric(median(lengths(gene_sets))),
  auc_max_rank = auc_max_rank, auc_max_rank_fraction = opt$auc_max_rank,
  versions = list(R = paste(R.version$major, R.version$minor, sep = "."),
                  AUCell = as.character(packageVersion("AUCell")),
                  hdf5r = as.character(packageVersion("hdf5r")),
                  Matrix = as.character(packageVersion("Matrix")),
                  arrow = as.character(packageVersion("arrow"))),
  runtime_min = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
  created = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
write_json(meta, file.path(opt$out_dir, "aucell_run_meta.json"), pretty = TRUE, auto_unbox = TRUE)
cat(sprintf("done in %.1f min\n", meta$runtime_min))
