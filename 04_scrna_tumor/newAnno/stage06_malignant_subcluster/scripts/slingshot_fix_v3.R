# ============================================================
# slingshot_fix_v3.R
# Re-run Slingshot on DIFFUSION MAP coordinates (not UMAP),
# root = cell closest to WT centroid (consistent with DPT).
# Output: malig_v3_slingshot_pt_fixed.csv + plot
# ============================================================
suppressPackageStartupMessages({
  library(slingshot)
  library(Matrix)
})

set.seed(42)
out_dir <- "newAnno/stage06_malignant_subcluster/outputs"
fig_dir <- file.path(out_dir, "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# ─── Load metadata + diffusion map ───
message("Loading metadata & diffmap...")
umap_df <- read.csv(file.path(out_dir, "malig_v3_umap_meta.csv"), row.names = 1)
diffmap_df <- read.csv(file.path(out_dir, "malig_v3_diffmap.csv"), row.names = 1)
stopifnot(identical(rownames(umap_df), rownames(diffmap_df)))

# Use top 10 diffusion components (trajectory manifold)
n_dc <- min(10, ncol(diffmap_df))
rd <- as.matrix(diffmap_df[, 1:n_dc])
colnames(rd) <- paste0("DC", 1:n_dc)
cl <- as.character(umap_df$cluster)
cat(sprintf("Diffmap dims: %s (using %d DCs)\n", paste(dim(rd), collapse = " x "), n_dc))
cat(sprintf("Clusters: %s\n", paste(sort(unique(cl)), collapse = ", ")))

# ─── Root: WT cell closest to WT centroid (diffmap space) ───
wt_mask <- umap_df$stage == "WT"
cat(sprintf("WT cells: %d (%.1f%%)\n", sum(wt_mask), mean(wt_mask) * 100))
wt_centroid <- colMeans(rd[wt_mask, , drop = FALSE])
dists <- sqrt(rowSums((rd - matrix(wt_centroid, nrow = nrow(rd), ncol = ncol(rd), byrow = TRUE))^2))
# force root to be a WT cell (nearest WT cell to WT centroid)
dists_wt <- dists
dists_wt[!wt_mask] <- Inf
root_idx <- which.min(dists_wt)
root_bc <- rownames(rd)[root_idx]
cat(sprintf("Root cell: %s (dist=%.4f), stage=%s, cluster=%s\n",
            root_bc, dists[root_idx], umap_df[root_bc, "stage"], umap_df[root_bc, "cluster"]))

# ─── Run slingshot with explicit root cell (WT) ───
sds <- slingshot(rd, cl, start = root_idx, stretch = 2)
cat(sprintf("Lineages found: %d\n", length(slingLineages(sds))))

# ─── Extract pseudotime (per-lineage + global min/mean) ───
pt_all <- slingPseudotime(sds)
colnames(pt_all) <- paste0("slingshot_pt_", seq_len(ncol(pt_all)))
pt_df <- as.data.frame(pt_all)
rownames(pt_df) <- rownames(rd)
# global pseudotime = mean across lineages (distance to root along nearest lineage)
pt_df$slingshot_pt_min <- apply(pt_all, 1, function(x) min(x, na.rm = TRUE))
pt_df$slingshot_pt_mean <- rowMeans(pt_all, na.rm = TRUE)
write.csv(pt_df, file.path(out_dir, "malig_v3_slingshot_pt_fixed.csv"))
cat(sprintf("Saved: malig_v3_slingshot_pt_fixed.csv (%d x %d)\n", nrow(pt_df), ncol(pt_df)))

# ─── Stage separation check ───
cat("\n=== Stage separation (slingshot_pt_min, diffmap-based) ===\n")
for (st in c("WT", "CIN", "Treat", "Relapse")) {
  m <- umap_df$stage == st
  v <- pt_df$slingshot_pt_min[m]
  cat(sprintf("  %-8s n=%-6d median=%.2f  Q25=%.2f Q75=%.2f\n",
              st, sum(m), median(v), quantile(v, 0.25), quantile(v, 0.75)))
}

# ─── Plot curves (diffmap space) ───
pdf(file.path(fig_dir, "slingshot_v3_fixed_trajectory.pdf"), width = 8, height = 7)
plot(rd[, 1], rd[, 2], col = hcl.colors(16, "Set 3")[as.factor(cl)],
     pch = 16, cex = 0.3, asp = 1, xlab = "DC1", ylab = "DC2",
     main = "Slingshot on diffmap (root=WT cell)")
for (crv in slingCurves(sds)) {
  lines(crv$s[, 1], crv$s[, 2], lwd = 2, col = "black")
}
points(rd[root_idx, 1], rd[root_idx, 2], pch = 17, cex = 2, col = "red")
legend("topright", "root (WT)", pch = 17, col = "red", cex = 0.9)
dev.off()
cat("\nDONE\n")
