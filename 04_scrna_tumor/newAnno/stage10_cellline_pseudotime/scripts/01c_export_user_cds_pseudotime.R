#!/usr/bin/env Rscript
# Export per-cell pseudotime data from the USER's own monocle3 object:
#   R:/smzy_cell_scRNA/resource/All251_CDS0.6
# This is the object behind the reference panel fig6c, which is
#   R:/smzy_cell_scRNA/outputs/res0.6/monocle3/N2_pseudotime.pdf
# produced by (RStudio buffer, session acf996c4):
#   cds <- load_monocle_objects(directory_path = "resource/All251_CDS0.6")
#   plot_genes_in_pseudotime(cds["NTRK2"], color_cells_by = "pseudotime")
#   graph2pdf(width = 4, height = 2)
#
# The wisp re-run CDS (outputs/res0.6/monocle3_wisp, num_dim = 50,
# learn_graph(use_partition = FALSE), seed 42) is a DIFFERENT trajectory
# inference and was exported by 01_export_cellline_pseudotime.R into
# results/tables/cellline_pseudotime_v1. Both are kept so the parameter
# sensitivity of the pseudotime axis can be stated.
#
# Outputs -> newAnno/results/tables/cellline_pseudotime_user_cds_v1/
#   cellline_user_cds_object_structure_v1.txt
#   cellline_user_cds_percell_v1.csv
#   cellline_user_cds_pseudotime_by_time_v1.csv
#   cellline_user_cds_pseudotime_by_cluster_v1.csv
#   cellline_user_cds_gene_detection_v1.csv
#   cellline_user_cds_gene_by_time_v1.csv
#   cellline_user_cds_pseudotime_bins_v1.csv
#   cellline_user_cds_depth_verification_v1.csv
#   cellline_user_cds_reference_plot_values_v1.csv
# plus the direct reproduction plots of the reference call under
#   newAnno/stage10_cellline_pseudotime/outputs/reference_probe/

suppressPackageStartupMessages({
  library(monocle3)
  library(SummarizedExperiment)
  library(ggplot2)
})

set.seed(1)
SRC_DIR <- "R:/smzy_cell_scRNA/resource/All251_CDS0.6"
SRC_RDS <- file.path(SRC_DIR, "cds_object.rds")
REF_PDF <- "R:/smzy_cell_scRNA/outputs/res0.6/monocle3/N2_pseudotime.pdf"
OUT <- "D:/wisp-sci/ScMice/newAnno/results/tables/cellline_pseudotime_user_cds_v1"
PROBE <- "D:/wisp-sci/ScMice/newAnno/stage10_cellline_pseudotime/outputs/reference_probe"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(PROBE, recursive = TRUE, showWarnings = FALSE)

cds <- load_monocle_objects(directory_path = SRC_DIR)
md <- as.data.frame(colData(cds))
pt <- pseudotime(cds)
sf <- tryCatch(size_factors(cds), error = function(e) NULL)
if (is.null(sf)) sf <- md$Size_Factor
names(sf) <- colnames(cds)

GENES <- c("NTRK2", "FOXP2", "HEY1", "BDNF", "CDKN1A", "MKI67", "SERPINE1",
           "PCSK5", "ANK3")
GENES <- intersect(GENES, rownames(cds))
cmat <- as.matrix(assay(cds, "counts")[GENES, , drop = FALSE])

df <- data.frame(
  cell            = colnames(cds),
  pseudotime      = as.numeric(pt),
  time            = as.character(md$time),
  group           = as.character(md$group),
  seurat_clusters = as.character(md$seurat_clusters),
  size_factor     = as.numeric(sf),
  nCount_RNA      = as.numeric(md$nCount_RNA),
  nFeature_RNA    = as.numeric(md$nFeature_RNA),
  percent_mt      = as.numeric(md$percent.mt),
  stringsAsFactors = FALSE)
for (g in GENES) df[[paste0(g, "_counts")]] <- as.numeric(cmat[g, ])
write.csv(df, file.path(OUT, "cellline_user_cds_percell_v1.csv"), row.names = FALSE)

# ---- pseudotime by time point -------------------------------------------
by_time <- do.call(rbind, lapply(sort(unique(df$time)), function(t) {
  s <- df[df$time == t, ]
  data.frame(time = t, n_cells = nrow(s),
             mean_pseudotime = round(mean(s$pseudotime), 3),
             median_pseudotime = round(median(s$pseudotime), 3),
             median_nCount = round(median(s$nCount_RNA), 1),
             median_size_factor = round(median(s$size_factor), 3))
}))
write.csv(by_time, file.path(OUT, "cellline_user_cds_pseudotime_by_time_v1.csv"),
          row.names = FALSE)

# ---- pseudotime by cluster ----------------------------------------------
by_cl <- do.call(rbind, lapply(sort(unique(df$seurat_clusters), method = "radix"),
  function(cl) {
    s <- df[df$seurat_clusters == cl, ]
    fin <- is.finite(s$pseudotime)
    data.frame(cluster = cl, n_cells = nrow(s),
               mean_pseudotime = round(mean(s$pseudotime[fin]), 3),
               median_pseudotime = round(median(s$pseudotime[fin]), 3),
               n_pseudotime_inf = sum(!fin),
               median_nCount = round(median(s$nCount_RNA), 1),
               dominant_time = names(sort(table(s$time), decreasing = TRUE))[1])
  }))
by_cl <- by_cl[order(by_cl$mean_pseudotime), ]
write.csv(by_cl, file.path(OUT, "cellline_user_cds_pseudotime_by_cluster_v1.csv"),
          row.names = FALSE)

# ---- detection per gene --------------------------------------------------
det <- do.call(rbind, lapply(GENES, function(g) {
  v <- df[[paste0(g, "_counts")]]
  data.frame(gene = g, n_positive = sum(v > 0),
             pct_positive = round(100 * mean(v > 0), 3),
             max_counts = max(v),
             mean_norm = round(mean(v / df$size_factor), 5))
}))
write.csv(det, file.path(OUT, "cellline_user_cds_gene_detection_v1.csv"),
          row.names = FALSE)

# ---- detection per gene per time point ----------------------------------
gbt <- do.call(rbind, lapply(GENES, function(g) {
  v <- df[[paste0(g, "_counts")]]
  do.call(rbind, lapply(sort(unique(df$time)), function(t) {
    k <- df$time == t
    data.frame(gene = g, time = t, n_cells = sum(k),
               n_positive = sum(v[k] > 0),
               pct_detected = round(100 * mean(v[k] > 0), 4),
               mean_norm_pos = round(mean(v[k] / df$size_factor[k]), 5))
  }))
}))
write.csv(gbt, file.path(OUT, "cellline_user_cds_gene_by_time_v1.csv"),
          row.names = FALSE)

# ---- pseudotime bins -----------------------------------------------------
NBIN <- 20
PTMAX <- max(df$pseudotime[is.finite(df$pseudotime)])
brk <- seq(0, PTMAX, length.out = NBIN + 1)
bidx <- cut(df$pseudotime, breaks = brk, include.lowest = TRUE,
            labels = FALSE)
bins <- do.call(rbind, lapply(seq_len(NBIN), function(b) {
  s <- df[which(bidx == b), , drop = FALSE]
  if (!nrow(s)) return(NULL)
  data.frame(bin = b, bin_lo = round(brk[b], 3), bin_hi = round(brk[b + 1], 3),
             n_cells = nrow(s),
             pct_detected_NTRK2 = round(100 * mean(s$NTRK2_counts > 0), 4),
             pct_detected_FOXP2 = round(100 * mean(s$FOXP2_counts > 0), 4),
             median_NTRK2_counts_pos = round(median(s$NTRK2_counts[s$NTRK2_counts > 0]), 2),
             mean_norm_NTRK2 = round(mean(s$NTRK2_counts / s$size_factor), 4),
             median_nCount = round(median(s$nCount_RNA), 1),
             median_size_factor = round(median(s$size_factor), 3))
}))
write.csv(bins, file.path(OUT, "cellline_user_cds_pseudotime_bins_v1.csv"),
          row.names = FALSE)

# ---- depth verification --------------------------------------------------
q <- cut(df$pseudotime, breaks = quantile(df$pseudotime[is.finite(df$pseudotime)],
                                          0:4 / 4),
         include.lowest = TRUE, labels = FALSE)
rho <- suppressWarnings(cor(df$pseudotime, df$nCount_RNA, method = "spearman",
                            use = "complete.obs"))
dv <- data.frame(
  item = c("source_dir", "source_rds", "source_bytes", "source_mtime",
           "n_cells", "n_genes", "pseudotime_min", "pseudotime_median",
           "pseudotime_max_finite", "n_pseudotime_infinite",
           "spearman_pseudotime_vs_nCount",
           "spearman_pseudotime_vs_nFeature",
           "median_nCount_quartile1", "median_nCount_quartile2",
           "median_nCount_quartile3", "median_nCount_quartile4",
           "reference_panel_pdf"),
  value = c(SRC_DIR, SRC_RDS, file.size(SRC_RDS),
            format(file.mtime(SRC_RDS), "%Y-%m-%d %H:%M:%S"),
            ncol(cds), nrow(cds),
            round(min(df$pseudotime, na.rm = TRUE), 3),
            round(median(df$pseudotime, na.rm = TRUE), 3),
            round(PTMAX, 3), sum(is.infinite(df$pseudotime)),
            round(rho, 4),
            round(suppressWarnings(cor(df$pseudotime, df$nFeature_RNA,
                                       method = "spearman",
                                       use = "complete.obs")), 4),
            round(median(df$nCount_RNA[q == 1]), 1),
            round(median(df$nCount_RNA[q == 2]), 1),
            round(median(df$nCount_RNA[q == 3]), 1),
            round(median(df$nCount_RNA[q == 4]), 1),
            REF_PDF))
write.csv(dv, file.path(OUT, "cellline_user_cds_depth_verification_v1.csv"),
          row.names = FALSE)

# ---- structure dump ------------------------------------------------------
con <- file(file.path(OUT, "cellline_user_cds_object_structure_v1.txt"), "w")
sink(con)
cat("R:", R.version.string, "\n")
cat("monocle3:", as.character(packageVersion("monocle3")), "\n")
cat("source_dir:", SRC_DIR, "\n")
cat("source_rds:", SRC_RDS, "\n")
cat("source_bytes:", file.size(SRC_RDS), "\n")
cat("source_mtime:", format(file.mtime(SRC_RDS), "%Y-%m-%d %H:%M:%S"), "\n\n")
cat("class:", class(cds), "\n")
cat("dim (genes x cells):", nrow(cds), "x", ncol(cds), "\n")
cat("assays:", assayNames(cds), "\n")
cat("colData columns:", paste(names(md), collapse = ", "), "\n\n")
cat("pseudotime: min", round(min(pt, na.rm = TRUE), 3),
    " median", round(median(pt, na.rm = TRUE), 3),
    " max(finite)", round(max(pt[is.finite(pt)]), 3),
    " NA", sum(is.na(pt)), " Inf", sum(is.infinite(pt)), "\n")
cat("cells per time:\n"); print(table(md$time))
cat("mean pseudotime per time:\n")
print(round(tapply(pt, md$time, mean, na.rm = TRUE), 3))
cat("median pseudotime per time:\n")
print(round(tapply(pt, md$time, median, na.rm = TRUE), 3))
cat("median nCount_RNA per time:\n")
print(round(tapply(df$nCount_RNA, df$time, median), 1))
cat("Spearman pseudotime vs nCount_RNA:", round(rho, 4), "\n")
cat("median nCount_RNA per pseudotime quartile:\n")
print(round(tapply(df$nCount_RNA, q, median), 1))
cat("gene detection (cells with count > 0):\n")
print(det)
sink()
close(con)

# ---- exact reproduction of the reference call ----------------------------
repro <- list()
trend <- list()
for (g in intersect(c("NTRK2", "HEY1", "FOXP2", "PCSK5"), rownames(cds))) {
  p <- plot_genes_in_pseudotime(cds[g, ], color_cells_by = "pseudotime")
  b <- ggplot_build(p)
  cat(sprintf("gene %s: %d ggplot layers, cols of layer 1: %s\n", g,
              length(b$data), paste(names(b$data[[1]]), collapse = ",")))
  d0 <- b$data[[1]]
  keep <- intersect(c("x", "y", "size_factor", "counts", "colour"), names(d0))
  d1 <- d0[, keep, drop = FALSE]
  names(d1)[names(d1) == "x"] <- "pseudotime"
  names(d1)[names(d1) == "y"] <- "expression"
  repro[[g]] <- data.frame(gene = g, d1, stringsAsFactors = FALSE)
  if (length(b$data) > 1) {
    d2 <- b$data[[2]]
    trend[[g]] <- data.frame(gene = g, pseudotime = d2$x, trend = d2$y,
                             stringsAsFactors = FALSE)
  }
  ggsave(file.path(PROBE, sprintf("repro_%s_plot_genes_in_pseudotime.png", g)),
         p, width = 4, height = 2, dpi = 300)
  ggsave(file.path(PROBE, sprintf("repro_%s_plot_genes_in_pseudotime.pdf", g)),
         p, width = 4, height = 2)
}
rv <- do.call(rbind, repro)
write.csv(rv, file.path(OUT, "cellline_user_cds_reference_plot_values_v1.csv"),
          row.names = FALSE)
tv <- do.call(rbind, trend)
write.csv(tv, file.path(OUT, "cellline_user_cds_reference_trend_v1.csv"),
          row.names = FALSE)
cat(sprintf("trend range: %.4f to %.4f\n", min(tv$trend), max(tv$trend)))
cat("DONE:", OUT, "\n")
