#!/usr/bin/env Rscript
# fig6 support: NTRK1 / NTRK2 / NTRK3 (plus ligands and processing genes) on the
# USER's own cell-line monocle3 trajectory -- the same object behind fig6c
#   R:/smzy_cell_scRNA/resource/All251_CDS0.6
#
# fig6c already showed that NTRK2 rises along this trajectory. This script asks
# the comparative question that the NTRK2-focus argument needs:
# among NTRK1 / NTRK2 / NTRK3, which receptor is actually detectable and which
# one moves with pseudotime / with relapse?
#
# Outputs -> newAnno/results/tables/ntrk2_focus_v1/
#   cellline_ntrk_family_detection_v1.csv        per gene: % cells detected
#   cellline_ntrk_family_by_time_v1.csv          per gene x time point
#   cellline_ntrk_family_by_pseudotime_bin_v1.csv 20 equal-width pseudotime bins
#   cellline_ntrk_family_by_cluster_v1.csv       per gene x seurat cluster
#   cellline_ntrk_family_trend_tests_v1.csv      Spearman vs pseudotime +
#                                                Fisher relapse-vs-rest
#   cellline_ntrk_family_trend_curves_v1.csv     monocle3 smoothed trend values
# and per-cell counts -> cellline_ntrk_family_percell_v1.csv
#
# NOTE: this does not re-render fig6c. The fig6c main figure is frozen.

suppressPackageStartupMessages({
  library(monocle3)
  library(SummarizedExperiment)
  library(ggplot2)
})

set.seed(1)
SRC_DIR <- "R:/smzy_cell_scRNA/resource/All251_CDS0.6"
SRC_RDS <- file.path(SRC_DIR, "cds_object.rds")
OUT <- "D:/wisp-sci/ScMice/newAnno/results/tables/ntrk2_focus_v1"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

GENES <- c("NTRK2", "NTRK1", "NTRK3", "BDNF", "NGF", "NTF3", "NTF4",
           "NGFR", "SORT1", "PCSK5", "FOXP2")
ROLE <- c(NTRK2 = "receptor (TrkB)", NTRK1 = "receptor (TrkA)",
          NTRK3 = "receptor (TrkC)", BDNF = "ligand", NGF = "ligand",
          NTF3 = "ligand", NTF4 = "ligand", NGFR = "co-receptor (p75NTR)",
          SORT1 = "trafficking", PCSK5 = "pro-neurotrophin convertase",
          FOXP2 = "upstream TF")

cds <- load_monocle_objects(directory_path = SRC_DIR)
md <- as.data.frame(colData(cds))
pt <- pseudotime(cds)
sf <- tryCatch(size_factors(cds), error = function(e) NULL)
if (is.null(sf)) sf <- md$Size_Factor
names(sf) <- colnames(cds)

present <- intersect(GENES, rownames(cds))
absent  <- setdiff(GENES, rownames(cds))
cat("present:", paste(present, collapse = ", "), "\n")
cat("absent :", if (length(absent)) paste(absent, collapse = ", ") else "(none)", "\n")

cmat <- as.matrix(assay(cds, "counts")[present, , drop = FALSE])

df <- data.frame(cell = colnames(cds), pseudotime = as.numeric(pt),
                 time = as.character(md$time),
                 cluster = as.character(md$seurat_clusters),
                 size_factor = as.numeric(sf),
                 nCount_RNA = as.numeric(md$nCount_RNA),
                 stringsAsFactors = FALSE)
for (g in present) df[[g]] <- as.numeric(cmat[g, ])
write.csv(df, file.path(OUT, "cellline_ntrk_family_percell_v1.csv"),
          row.names = FALSE)

# ---- overall detection ---------------------------------------------------
det <- do.call(rbind, lapply(GENES, function(g) {
  if (!g %in% present)
    return(data.frame(gene = g, role = ROLE[[g]], in_object = FALSE,
                      n_cells = ncol(cds), n_positive = NA, pct_detected = NA,
                      max_counts = NA, mean_norm = NA))
  v <- df[[g]]
  data.frame(gene = g, role = ROLE[[g]], in_object = TRUE,
             n_cells = nrow(df), n_positive = sum(v > 0),
             pct_detected = round(100 * mean(v > 0), 4),
             max_counts = max(v),
             mean_norm = round(mean(v / df$size_factor), 6))
}))
write.csv(det, file.path(OUT, "cellline_ntrk_family_detection_v1.csv"),
          row.names = FALSE)

# ---- per time point ------------------------------------------------------
times <- sort(unique(df$time))
gbt <- do.call(rbind, lapply(present, function(g) {
  v <- df[[g]]
  do.call(rbind, lapply(times, function(t) {
    k <- df$time == t
    data.frame(gene = g, role = ROLE[[g]], time = t, n_cells = sum(k),
               n_positive = sum(v[k] > 0),
               pct_detected = round(100 * mean(v[k] > 0), 4),
               mean_norm = round(mean(v[k] / df$size_factor[k]), 6))
  }))
}))
write.csv(gbt, file.path(OUT, "cellline_ntrk_family_by_time_v1.csv"),
          row.names = FALSE)

# ---- pseudotime bins -----------------------------------------------------
NBIN <- 20
PTMAX <- max(df$pseudotime[is.finite(df$pseudotime)])
brk <- seq(0, PTMAX, length.out = NBIN + 1)
bidx <- cut(df$pseudotime, breaks = brk, include.lowest = TRUE, labels = FALSE)
bins <- do.call(rbind, lapply(present, function(g) {
  v <- df[[g]]
  do.call(rbind, lapply(seq_len(NBIN), function(b) {
    s <- which(bidx == b)
    if (!length(s)) return(NULL)
    data.frame(gene = g, role = ROLE[[g]], bin = b,
               bin_lo = round(brk[b], 3), bin_hi = round(brk[b + 1], 3),
               n_cells = length(s),
               pct_detected = round(100 * mean(v[s] > 0), 4),
               mean_norm = round(mean(v[s] / df$size_factor[s]), 6),
               median_nCount = round(median(df$nCount_RNA[s]), 1))
  }))
}))
write.csv(bins, file.path(OUT, "cellline_ntrk_family_by_pseudotime_bin_v1.csv"),
          row.names = FALSE)

# ---- per cluster ---------------------------------------------------------
cl <- sort(unique(df$cluster), method = "radix")
gbc <- do.call(rbind, lapply(present, function(g) {
  v <- df[[g]]
  do.call(rbind, lapply(cl, function(c0) {
    k <- df$cluster == c0
    data.frame(gene = g, role = ROLE[[g]], cluster = c0, n_cells = sum(k),
               median_pseudotime = round(median(df$pseudotime[k], na.rm = TRUE), 3),
               dominant_time = names(sort(table(df$time[k]), decreasing = TRUE))[1],
               pct_detected = round(100 * mean(v[k] > 0), 4),
               mean_norm = round(mean(v[k] / df$size_factor[k]), 6))
  }))
}))
write.csv(gbc, file.path(OUT, "cellline_ntrk_family_by_cluster_v1.csv"),
          row.names = FALSE)

# ---- trend tests ---------------------------------------------------------
# 1. Spearman of depth-normalised expression vs pseudotime (per gene).
# 2. Fisher exact test: detection in the Relapse time point vs all others.
RELAPSE <- times[grepl("relaps|Relaps|R$", times)]
rel_lab <- if (length(RELAPSE)) RELAPSE[1] else NA_character_
cat("time levels:", paste(times, collapse = ", "), " | relapse label:", rel_lab, "\n")

tr <- do.call(rbind, lapply(present, function(g) {
  norm <- df[[g]] / df$size_factor
  rho <- suppressWarnings(cor(df$pseudotime, norm, method = "spearman",
                              use = "complete.obs"))
  n <- sum(complete.cases(df$pseudotime, norm))
  tt <- suppressWarnings(cor.test(df$pseudotime, norm, method = "spearman"))
  f <- if (!is.na(rel_lab)) {
    a <- sum(df[[g]][df$time == rel_lab] > 0)
    b <- sum(df[[g]][df$time == rel_lab] == 0)
    c0 <- sum(df[[g]][df$time != rel_lab] > 0)
    d0 <- sum(df[[g]][df$time != rel_lab] == 0)
    matrix(c(a, b, c0, d0), nrow = 2)
  } else NULL
  ft <- if (!is.null(f)) suppressWarnings(fisher.test(f)) else NULL
  data.frame(gene = g, role = ROLE[[g]], n_cells = n,
             spearman_rho_pseudotime = round(unname(rho), 4),
             spearman_p = signif(tt$p.value, 4),
             pct_detected_relapse = if (!is.null(f))
               round(100 * f[1, 1] / sum(f[, 1]), 4) else NA,
             pct_detected_other = if (!is.null(f))
               round(100 * f[1, 2] / sum(f[, 2]), 4) else NA,
             fisher_OR_relapse_vs_other = if (!is.null(ft))
               round(unname(ft$estimate), 3) else NA,
             fisher_p_relapse_vs_other = if (!is.null(ft))
               signif(ft$p.value, 4) else NA)
}))
tr$spearman_padj <- signif(p.adjust(tr$spearman_p, method = "BH"), 4)
tr$fisher_padj <- signif(p.adjust(tr$fisher_p_relapse_vs_other, method = "BH"), 4)
tr <- tr[order(tr$fisher_p_relapse_vs_other), ]
write.csv(tr, file.path(OUT, "cellline_ntrk_family_trend_tests_v1.csv"),
          row.names = FALSE)

# ---- monocle3 smoothed trend curves for the three receptors --------------
curves <- list()
for (g in intersect(c("NTRK1", "NTRK2", "NTRK3", "FOXP2"), rownames(cds))) {
  p <- plot_genes_in_pseudotime(cds[g, ], color_cells_by = "pseudotime")
  b <- ggplot_build(p)
  if (length(b$data) > 1) {
    d2 <- b$data[[2]]
    curves[[g]] <- data.frame(gene = g, pseudotime = d2$x, trend = d2$y)
  }
}
if (length(curves)) {
  cv <- do.call(rbind, curves)
  write.csv(cv, file.path(OUT, "cellline_ntrk_family_trend_curves_v1.csv"),
            row.names = FALSE)
  cat("trend curves for:", paste(names(curves), collapse = ", "), "\n")
}

cat("\n=== detection ===\n"); print(det)
cat("\n=== trend tests ===\n"); print(tr)
cat("DONE:", OUT, "\n")
