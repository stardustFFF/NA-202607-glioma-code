# Independent check of the library-depth gradient that dominates the cell-line monocle3 pseudotime.
# The pseudotime column is not trustworthy as a covariate unless the depth difference is real in the
# count matrix itself, so this script recomputes depth from counts(cds) and compares it with the
# nCount_RNA / size-factor columns carried over from the Seurat object.
#
# Output: newAnno/results/tables/cellline_pseudotime_v1/cellline_monocle3_depth_verification_v1.csv
#         newAnno/results/tables/cellline_pseudotime_v1/cellline_monocle3_depth_percell_v1.csv

suppressPackageStartupMessages({
  library(monocle3)
  library(Matrix)
})

cds_dir <- "R:/smzy_cell_scRNA/outputs/res0.6/monocle3_wisp/04_data/monocle3_cds"
outdir  <- "newAnno/results/tables/cellline_pseudotime_v1"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

cds <- load_monocle_objects(directory_path = cds_dir)
md  <- as.data.frame(colData(cds))
pt  <- pseudotime(cds)
sf  <- size_factors(cds)

cs  <- Matrix::colSums(counts(cds))          # depth recomputed from the matrix
ng  <- Matrix::colSums(counts(cds) > 0)      # genes detected, recomputed

cat("Spearman colSums vs nCount_RNA :", round(cor(cs, md$nCount_RNA, method = "spearman"), 6), "\n")
cat("Spearman colSums vs size_factor:", round(cor(cs, sf, method = "spearman"), 6), "\n")
cat("Spearman colSums vs pseudotime :", round(cor(cs, pt, method = "spearman"), 6), "\n")
cat("Spearman genes_detected vs pseudotime:", round(cor(ng, pt, method = "spearman"), 6), "\n")
cat("max |colSums - nCount_RNA|:", max(abs(cs - md$nCount_RNA)), "\n\n")

rng <- function(x) paste(round(quantile(x, c(0.25, 0.5, 0.75)), 0), collapse = " / ")
for (t in c("WT", "CIN", "Treat", "Relapse")) {
  i <- md$time == t
  cat(sprintf("%-8s n=%5d  colSums q25/50/75 = %-24s genes q25/50/75 = %-18s min=%d\n",
              t, sum(i), rng(cs[i]), rng(ng[i]), min(cs[i])))
}

qt <- cut(pt, quantile(pt, 0:4 / 4), include.lowest = TRUE)
cat("\nper pseudotime quartile:\n")
print(data.frame(quartile = levels(qt),
                 n = as.integer(table(qt)),
                 colSums_q50 = round(tapply(cs, qt, median)),
                 genes_q50 = round(tapply(ng, qt, median)),
                 pct_cells_below_2000_counts = round(100 * tapply(cs < 2000, qt, mean), 2),
                 row.names = NULL))

ver <- data.frame(
  check = c("spearman_colSums_vs_nCount_RNA", "spearman_colSums_vs_size_factor",
            "spearman_colSums_vs_pseudotime", "spearman_genes_detected_vs_pseudotime",
            "max_abs_colSums_minus_nCount_RNA",
            "median_counts_WT", "median_counts_CIN", "median_counts_Treat", "median_counts_Relapse",
            "pct_cells_below_2000_counts_all",
            "spearman_nCount_vs_time_ordinal"),
  value = c(round(cor(cs, md$nCount_RNA, method = "spearman"), 6),
            round(cor(cs, sf, method = "spearman"), 6),
            round(cor(cs, pt, method = "spearman"), 6),
            round(cor(ng, pt, method = "spearman"), 6),
            max(abs(cs - md$nCount_RNA)),
            round(median(cs[md$time == "WT"])), round(median(cs[md$time == "CIN"])),
            round(median(cs[md$time == "Treat"])), round(median(cs[md$time == "Relapse"])),
            round(100 * mean(cs < 2000), 3),
            round(cor(cs, as.integer(factor(md$time, levels = c("WT", "CIN", "Treat", "Relapse"))),
                      method = "spearman"), 6)))
write.csv(ver, file.path(outdir, "cellline_monocle3_depth_verification_v1.csv"), row.names = FALSE)
write.csv(data.frame(cell = colnames(cds), time = as.character(md$time),
                     pseudotime = round(pt, 4), colSums_counts = as.numeric(cs),
                     genes_detected = as.numeric(ng), nCount_RNA = md$nCount_RNA,
                     size_factor = round(sf, 6)),
          file.path(outdir, "cellline_monocle3_depth_percell_v1.csv"), row.names = FALSE)
cat("\ndone\n")
