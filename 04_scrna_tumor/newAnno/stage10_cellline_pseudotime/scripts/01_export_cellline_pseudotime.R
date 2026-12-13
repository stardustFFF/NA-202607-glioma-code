# Export the cell-line (All251 / U251) monocle3 trajectory into this project so that the
# reference Figure 6c panel -- "NTRK2 expression along pseudotime" -- can be verified and
# re-rendered here.
#
# Source (read-only):
#   R:/smzy_cell_scRNA/outputs/res0.6/monocle3_wisp/04_data/monocle3_cds
#   written by R:/smzy_cell_scRNA/scripts/res0.6/res0.6_monocle3_wisp.R
#   (new_cell_data_set on the RNA counts of All251_harmony0.6.rds  ->  preprocess_cds(50) ->
#    align_cds(group) -> reduce_dimension UMAP -> cluster_cells -> learn_graph(use_partition=FALSE)
#    -> order_cells(), root = principal-graph node holding the most WT cells)
#
# Reloading the saved cell_data_set (8 s) instead of the 988 MB Seurat object gives the exact
# pseudotime AND the exact size factors that monocle3::plot_genes_in_pseudotime uses, so the panel
# can be reproduced value-for-value. In that function the plotted y is
#   round(counts / size_factor)      with values < min_expr set to min_expr, on a log10 axis.
#
# Outputs (newAnno/results/tables/cellline_pseudotime_v1/):
#   cellline_monocle3_object_structure_v1.txt   provenance + object structure
#   cellline_monocle3_percell_v1.csv            per-cell pseudotime / size factor / gene values
#   cellline_monocle3_gene_by_time_v1.csv       per gene x time: detection rate and mean expression
#   cellline_monocle3_pseudotime_bins_v1.csv    per gene x pseudotime bin: detection rate, mean
#   cellline_monocle3_pseudotime_tests_v1.csv   detection ~ pseudotime logistic fit, Spearman rho

suppressPackageStartupMessages({
  library(monocle3)
  library(Matrix)
})

cds_dir <- "R:/smzy_cell_scRNA/outputs/res0.6/monocle3_wisp/04_data/monocle3_cds"
outdir  <- "newAnno/results/tables/cellline_pseudotime_v1"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

genes <- c("NTRK2", "FOXP2", "BDNF", "CDKN1A", "MKI67", "SERPINE1")
TIMES <- c("WT", "CIN", "Treat", "Relapse")
NBIN  <- 20

cds <- load_monocle_objects(directory_path = cds_dir)
sf  <- size_factors(cds)
pt  <- pseudotime(cds)
md  <- as.data.frame(colData(cds))

src_rds <- file.path(cds_dir, "cds_object.rds")
log_con <- file(file.path(outdir, "cellline_monocle3_object_structure_v1.txt"), open = "wt")
sink(log_con)
cat("R:", R.version.string, "\n")
cat("monocle3:", as.character(packageVersion("monocle3")), "\n")
cat("source_dir:", cds_dir, "\n")
cat("source_file:", src_rds, "\n")
cat("source_bytes:", file.info(src_rds)$size, "\n")
cat("source_mtime:", format(file.info(src_rds)$mtime), "\n")
cat("source_md5:", unname(tools::md5sum(src_rds)), "\n\n")
cat("class:", paste(class(cds), collapse = ", "), "\n")
cat("dim (genes x cells):", paste(dim(cds), collapse = " x "), "\n")
cat("assays:", paste(names(assays(cds)), collapse = ", "), "\n")
cat("colData columns:", paste(colnames(md), collapse = ", "), "\n\n")
cat("pseudotime: min", round(min(pt), 3), " median", round(median(pt), 3),
    " max", round(max(pt), 3), " NA", sum(is.na(pt)), "\n")
cat("cells per time:\n"); print(table(md$time))
cat("mean pseudotime per time:\n"); print(round(tapply(pt, md$time, mean), 3))
cat("median pseudotime per time:\n"); print(round(tapply(pt, md$time, median), 3))
cat("median nCount_RNA per time:\n"); print(round(tapply(md$nCount_RNA, md$time, median), 1))
cat("Spearman pseudotime vs nCount_RNA:", round(suppressWarnings(
  cor(pt, md$nCount_RNA, method = "spearman")), 3), "\n")
cat("median nCount_RNA per pseudotime quartile:\n")
print(round(tapply(md$nCount_RNA, cut(pt, quantile(pt, 0:4 / 4), include.lowest = TRUE), median), 1))
cat("gene detection (cells with count > 0):\n")
cnt  <- as.matrix(counts(cds)[genes, , drop = FALSE])
rownames(cnt) <- genes
norm <- sweep(cnt, 2, sf, "/")
rownames(norm) <- genes
det <- data.frame(gene = genes, n_positive = rowSums(cnt > 0),
                  pct_positive = round(100 * rowMeans(cnt > 0), 3),
                  max_counts = apply(cnt, 1, max),
                  mean_norm = round(rowMeans(norm), 5))
print(det, row.names = FALSE)
sink()
close(log_con)

# ---- per-cell table ---------------------------------------------------------
percell <- data.frame(cell = colnames(cds),
                      pseudotime = round(pt, 4),
                      size_factor = round(sf, 6),
                      time = as.character(md$time),
                      seurat_clusters = as.character(md$seurat_clusters),
                      stringsAsFactors = FALSE)
for (g in genes) {
  percell[[paste0(g, "_counts")]] <- as.integer(cnt[g, ])
  percell[[paste0(g, "_norm")]]   <- round(norm[g, ], 4)
}
write.csv(percell, file.path(outdir, "cellline_monocle3_percell_v1.csv"), row.names = FALSE)
cat("per-cell rows:", nrow(percell), "\n")

# ---- per gene x time --------------------------------------------------------
by_time <- do.call(rbind, lapply(genes, function(g) {
  do.call(rbind, lapply(c(TIMES, "ALL"), function(t) {
    i <- if (t == "ALL") rep(TRUE, ncol(cds)) else md$time == t
    data.frame(gene = g, time = t, n_cells = sum(i),
               pct_detected = round(100 * mean(cnt[g, i] > 0), 3),
               mean_norm = round(mean(norm[g, i]), 5),
               median_norm = round(median(norm[g, i]), 5),
               mean_pseudotime = round(mean(pt[i]), 3))
  }))
}))
by_time$time <- factor(by_time$time, levels = c(TIMES, "ALL"))
by_time <- by_time[order(by_time$gene, by_time$time), ]
write.csv(by_time, file.path(outdir, "cellline_monocle3_gene_by_time_v1.csv"), row.names = FALSE)

# ---- per gene x pseudotime bin ---------------------------------------------
brk <- seq(min(pt), max(pt), length.out = NBIN + 1)
bin <- cut(pt, brk, include.lowest = TRUE, labels = FALSE)
by_bin <- do.call(rbind, lapply(genes, function(g) {
  do.call(rbind, lapply(seq_len(NBIN), function(b) {
    i <- !is.na(bin) & bin == b
    data.frame(gene = g, bin = b, bin_lo = round(brk[b], 2), bin_hi = round(brk[b + 1], 2),
               n_cells = sum(i),
               pct_detected = round(100 * mean(cnt[g, i] > 0), 3),
               mean_norm = round(mean(norm[g, i]), 5),
               median_nCount = median(md$nCount_RNA[i]))
  }))
}))
write.csv(by_bin, file.path(outdir, "cellline_monocle3_pseudotime_bins_v1.csv"), row.names = FALSE)

# ---- detection ~ pseudotime ------------------------------------------------
tests <- do.call(rbind, lapply(genes, function(g) {
  d <- cnt[g, ] > 0
  lc <- log10(md$nCount_RNA)
  fit  <- glm(d ~ pt, family = binomial)
  fit2 <- glm(d ~ pt + lc, family = binomial)
  co  <- summary(fit)$coefficients
  co2 <- summary(fit2)$coefficients
  rho_all <- suppressWarnings(cor(pt, norm[g, ], method = "spearman"))
  rho_pos <- suppressWarnings(cor(pt[d], norm[g, d], method = "spearman"))
  rho_late <- suppressWarnings(cor(pt[pt >= quantile(pt, 0.75)], norm[g, pt >= quantile(pt, 0.75)],
                                   method = "spearman"))
  data.frame(gene = g,
             n_positive = sum(d),
             pct_positive = round(100 * mean(d), 3),
             or_per_10_pt = round(exp(co["pt", "Estimate"] * 10), 3),
             or_p = signif(co["pt", "Pr(>|z|)"], 3),
             or_per_10_pt_adj_depth = round(exp(co2["pt", "Estimate"] * 10), 3),
             or_p_adj_depth = signif(co2["pt", "Pr(>|z|)"], 3),
             pct_positive_early_quartile = round(100 * mean(d[pt <= quantile(pt, 0.25)]), 3),
             pct_positive_late_quartile = round(100 * mean(d[pt >= quantile(pt, 0.75)]), 3),
             mean_norm_early_quartile = round(mean(norm[g, pt <= quantile(pt, 0.25)]), 5),
             mean_norm_late_quartile = round(mean(norm[g, pt >= quantile(pt, 0.75)]), 5),
             rho_spearman_all = round(rho_all, 3),
             rho_spearman_late_quartile = round(rho_late, 3),
             rho_spearman_positive_cells = round(rho_pos, 3))
}))
write.csv(tests, file.path(outdir, "cellline_monocle3_pseudotime_tests_v1.csv"), row.names = FALSE)

cat("\n--- gene x time ---\n"); print(by_time, row.names = FALSE)
cat("\n--- detection ~ pseudotime ---\n"); print(tests, row.names = FALSE)
cat("\n--- NTRK2 pseudotime bins ---\n")
print(by_bin[by_bin$gene == "NTRK2", ], row.names = FALSE)
cat("\ndone\n")
