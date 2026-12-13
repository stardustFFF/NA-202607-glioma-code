# trajectory_analysis_v3.R
# Slingshot + Monocle3 on malignant_subset_v3 (C0+C6+C7, 53265 cells)
# Root: WT-stage cells

suppressPackageStartupMessages({
  library(slingshot)
  library(monocle3)
  library(Matrix)
  library(dplyr)
  library(ggplot2)
})

set.seed(42)
out_dir <- "newAnno/stage06_malignant_subcluster/outputs"
fig_dir <- file.path(out_dir, "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# ─── Load metadata ───────────────────────────────────────────
message("Loading metadata...")
meta <- read.csv(file.path(out_dir, "malig_v3_meta.csv"), row.names = 1)
cat(sprintf("Metadata: %d cells x %d cols\n", nrow(meta), ncol(meta)))

# ─── ─── ─── ─── ─── ─── ─── ─── ─── ─── ─── ─── ─── ───
# PART 1: Slingshot
# ─── ─── ─── ─── ─── ─── ─── ─── ─── ─── ─── ─── ─── ───
message("\n=== Slingshot ===")

# Load UMAP coords
umap_df <- read.csv(file.path(out_dir, "malig_v3_umap_meta.csv"), row.names = 1)
rd <- as.matrix(umap_df[, c("UMAP1", "UMAP2")])
cl <- as.character(umap_df$cluster)

cat(sprintf("UMAP dims: %s\n", paste(dim(rd), collapse = " x ")))
cat(sprintf("Clusters: %s\n", paste(sort(unique(cl)), collapse = ", ")))

# Identify WT-dominant clusters (for root)
wt_counts <- table(cl, umap_df$stage)[, "WT"]
wt_frac <- wt_counts / table(cl)
cat("\nWT fraction per subcluster:\n")
print(sort(wt_frac, decreasing = TRUE))

# Choose root cluster = highest WT fraction
root_cluster <- names(which.max(wt_frac))
cat(sprintf("\nRoot cluster (max WT): %s (%.1f%% WT)\n", root_cluster, wt_frac[root_cluster] * 100))

# Run slingshot
sds <- slingshot(rd, cl, start.clus = root_cluster, stretch = 2)
cat(sprintf("Lineages found: %d\n", length(slingLineages(sds))))

# Extract pseudotime
pt_all <- slingPseudotime(sds)
colnames(pt_all) <- paste0("slingshot_pt_", seq_len(ncol(pt_all)))

# Save pseudotime
pt_df <- as.data.frame(pt_all)
pt_df$slingshot_pt <- if (ncol(pt_all) == 1) pt_all[,1] else rowMeans(pt_all, na.rm = TRUE)
write.csv(pt_df, file.path(out_dir, "malig_v3_slingshot_pt.csv"))
cat(sprintf("Slingshot pseudotime saved: %d x %d\n", nrow(pt_df), ncol(pt_df)))

# Slingshot trajectory plot
# Helper: plot slingshot curves (works with slingshot >= 2.x where lines(sds) is unavailable)
plot_sds_curves <- function(sds) {
  curves <- slingCurves(sds)
  for (crv in curves) {
    lines(crv$s[, 1], crv$s[, 2], lwd = 2.5, col = "black")
  }
}

pdf(file.path(fig_dir, "slingshot_v3_trajectory.pdf"), width = 8, height = 7)
plot(rd, col = alpha(hcl.colors(16, "Set 3")[as.factor(cl)], 0.4), 
     pch = 16, cex = 0.3, asp = 1,
     xlab = "UMAP1", ylab = "UMAP2",
     main = "Slingshot Trajectory (malignant V3, root=WT)")
plot_sds_curves(sds)
legend("topright", legend = paste0("Lineage ", seq_len(length(slingLineages(sds)))),
       col = "black", lwd = 2.5, cex = 0.8)
dev.off()

# Slingshot pseudotime heat
pdf(file.path(fig_dir, "slingshot_v3_pseudotime.pdf"), width = 8, height = 7)
pt_col <- pt_df$slingshot_pt
pt_col[is.na(pt_col)] <- mean(pt_col, na.rm = TRUE)
plot(rd, col = colorRampPalette(c("blue", "yellow", "red"))(100)[cut(pt_col, 100)],
     pch = 16, cex = 0.3, asp = 1,
     xlab = "UMAP1", ylab = "UMAP2",
     main = "Slingshot Pseudotime (malignant V3, WT-rooted)")
plot_sds_curves(sds)
dev.off()

message("Slingshot done.")

# ─── ─── ─── ─── ─── ─── ─── ─── ─── ─── ─── ─── ─── ───
# PART 2: Monocle3
# ─── ─── ─── ─── ─── ─── ─── ─── ─── ─── ─── ─── ─── ───
message("\n=== Monocle3 ===")

# Load expression matrix
message("Loading expression matrix...")
expr_mat <- readMM(file.path(out_dir, "malig_v3_hvg.mtx"))
genes_df <- read.csv(file.path(out_dir, "malig_v3_hvg_genes.csv"))
barcodes_df <- read.csv(file.path(out_dir, "malig_v3_barcodes.csv"))
cat(sprintf("Matrix: %d x %d\n", nrow(expr_mat), ncol(expr_mat)))

# Transpose to genes x cells (required by monocle3)
expr_t <- t(expr_mat)
rownames(expr_t) <- genes_df$gene
colnames(expr_t) <- barcodes_df$barcode

# Build CDS
gene_metadata <- data.frame(
  gene_short_name = genes_df$gene,
  row.names = genes_df$gene
)

cell_metadata <- meta
cell_metadata$cell <- rownames(cell_metadata)

cds <- new_cell_data_set(
  expr_t,
  cell_metadata = cell_metadata,
  gene_metadata = gene_metadata
)
cat(sprintf("CDS: %d genes x %d cells\n", nrow(cds), ncol(cds)))

# Preprocess
message("Preprocessing...")
cds <- preprocess_cds(cds, num_dim = 50, method = "PCA")
cds <- reduce_dimension(cds, reduction_method = "UMAP", preprocess_method = "PCA")
cds <- cluster_cells(cds, resolution = 1e-3)

# Learn graph
cds <- learn_graph(cds)

# Identify WT cells as root
wt_cells <- colnames(cds)[colData(cds)$progression_stage_v4 == "WT"]
if (length(wt_cells) > 0) {
  wt_cell_sample <- sample(wt_cells, min(100, length(wt_cells)))
  cds <- order_cells(cds, root_cells = wt_cell_sample)
  cat(sprintf("Root: %d WT cells selected\n", length(wt_cell_sample)))
} else {
  cds <- order_cells(cds)
  message("No WT cells found; using default root.")
}

# Save CDS
saveRDS(cds, file.path(out_dir, "malig_v3_cds.rds"))
message("Monocle3 CDS saved: malig_v3_cds.rds")

# Extract pseudotime
monocle_pt <- pseudotime(cds)
pt_out <- data.frame(barcode = names(monocle_pt), monocle3_pseudotime = monocle_pt)
write.csv(pt_out, file.path(out_dir, "malig_v3_monocle3_pt.csv"), row.names = FALSE)

# ─── Monocle3 plots ───

# UMAP by subcluster
pdf(file.path(fig_dir, "monocle3_v3_subcluster.pdf"), width = 9, height = 7)
print(plot_cells(cds, color_cells_by = "malig_subcluster",
                 label_cell_groups = FALSE,
                 cell_size = 0.5,
                 show_trajectory_graph = TRUE) +
      ggtitle("Monocle3: Subclusters (malignant V3)"))
dev.off()

# UMAP by pseudotime
pdf(file.path(fig_dir, "monocle3_v3_pseudotime.pdf"), width = 9, height = 7)
print(plot_cells(cds, color_cells_by = "pseudotime",
                 cell_size = 0.5,
                 show_trajectory_graph = TRUE) +
      ggtitle("Monocle3: Pseudotime (malignant V3, WT-rooted)"))
dev.off()

# UMAP by stage
pdf(file.path(fig_dir, "monocle3_v3_stage.pdf"), width = 9, height = 7)
print(plot_cells(cds, color_cells_by = "progression_stage_v4",
                 cell_size = 0.5,
                 show_trajectory_graph = TRUE) +
      ggtitle("Monocle3: Progression Stage (malignant V3)"))
dev.off()

# UMAP by SenMayo
pdf(file.path(fig_dir, "monocle3_v3_senmayo.pdf"), width = 9, height = 7)
print(plot_cells(cds, color_cells_by = "SenMayo_score",
                 cell_size = 0.5,
                 show_trajectory_graph = TRUE) +
      scale_color_viridis_c(option = "plasma") +
      ggtitle("Monocle3: SenMayo Score (malignant V3)"))
dev.off()

# UMAP by Neftel state
pdf(file.path(fig_dir, "monocle3_v3_neftel.pdf"), width = 9, height = 7)
print(plot_cells(cds, color_cells_by = "Neftel_state",
                 cell_size = 0.5,
                 show_trajectory_graph = TRUE) +
      ggtitle("Monocle3: Neftel State (malignant V3)"))
dev.off()

message("Monocle3 done. All outputs saved.")
cat(sprintf("\nOutputs in: %s\n", out_dir))
cat(sprintf("Figures in: %s\n", fig_dir))

