############################
## 0. Load packages
############################
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(openxlsx)
})

############################
## 1. Read Seurat object
############################
seurat_obj <- readRDS(file = "outputs/NoGLIR/rds/seurat_harmony_NoGLIR_annotated_manual.rds")

############################
## 2. Set colors
############################
celltype_colors <- c(
  "Malignant_Cells"         = "#D73027",
  "Microglia_Macrophages"   = "#FDBF6F",
  "Endothelial_Cells"       = "#33A02C",
  "Pericytes"               = "#B2DF8A",
  "NKT_cells"               = "#1F78B4",
  "proliferative_NKT_cells" = "#6A3D9A",
  "T_cells"                 = "#A6CEE3",
  "NK_cells"                = "#984EA3",
  "B_cells"                 = "#FB9A99",
  "Neutrophils"             = "#F4A6C1",
  "Dendritic_cells"         = "#CAB2D6",
  "Astrocytes"              = "#FF7F00",
  "Radial_Glia_Cells"       = "#8DA0CB",
  "Ribo_high_state"         = "#FFD92F"
)

cluster_colors <- c(
  "0"  = "#F46D6B",
  "1"  = "#FEE08B",
  "2"  = "#FDC97A",
  "3"  = "#E34A42",
  "4"  = "#7BC87C",
  "5"  = "#1F78B4",
  "6"  = "#FDBF6F",
  "7"  = "#D73027",
  "8"  = "#FFD92F",
  "9"  = "#F4A259",
  "10" = "#A6CEE3",
  "11" = "#984EA3",
  "12" = "#CAB2D6",
  "13" = "#E08214",
  "14" = "#33A02C",
  "15" = "#B2DF8A",
  "16" = "#8DA0CB",
  "17" = "#FB9A99",
  "18" = "#6A3D9A",
  "19" = "#F4A6C1",
  "20" = "#FDAE61",
  "21" = "#E66101",
  "22" = "#B71C1C",
  "23" = "#1B7837",
  "24" = "#8E1515",
  "25" = "#B35806"
)

############################
## 3. Output directories
############################
outdir <- "outputs/NoGLIR/annotation_compact"
plot_dir <- file.path(outdir, "plots")
table_dir <- file.path(outdir, "tables")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

############################
## 4. Basic checks
############################
message("Checking metadata columns...")
print(colnames(seurat_obj@meta.data))

if (!"cell_type" %in% colnames(seurat_obj@meta.data)) {
  stop("Metadata column 'cell_type' not found in seurat_obj@meta.data")
}
if (!"seurat_clusters" %in% colnames(seurat_obj@meta.data)) {
  stop("Metadata column 'seurat_clusters' not found in seurat_obj@meta.data")
}

############################
## 5. Set factor levels
############################
celltype_levels <- c(
  "Malignant_Cells",
  "Microglia_Macrophages",
  "Endothelial_Cells",
  "Pericytes",
  "NKT_cells",
  "proliferative_NKT_cells",
  "T_cells",
  "NK_cells",
  "B_cells",
  "Neutrophils",
  "Dendritic_cells",
  "Astrocytes",
  "Radial_Glia_Cells",
  "Ribo_high_state"
)

seurat_obj$cell_type <- factor(seurat_obj$cell_type, levels = celltype_levels)
seurat_obj$seurat_clusters <- factor(seurat_obj$seurat_clusters, levels = as.character(0:25))

############################
## 6. Output summary tables
############################
celltype_count <- as.data.frame(table(seurat_obj$cell_type), stringsAsFactors = FALSE)
colnames(celltype_count) <- c("cell_type", "n_cells")

cluster_count <- as.data.frame(table(seurat_obj$seurat_clusters), stringsAsFactors = FALSE)
colnames(cluster_count) <- c("seurat_clusters", "n_cells")

cluster_celltype_table <- as.data.frame(
  table(cluster = seurat_obj$seurat_clusters, cell_type = seurat_obj$cell_type),
  stringsAsFactors = FALSE
)
cluster_celltype_table <- cluster_celltype_table %>%
  dplyr::filter(Freq > 0) %>%
  dplyr::arrange(as.numeric(as.character(cluster)), desc(Freq))

cluster_major_annotation <- cluster_celltype_table %>%
  dplyr::group_by(cluster) %>%
  dplyr::slice_max(order_by = Freq, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::rename(main_cell_type = cell_type, n_cells = Freq)

cluster_celltype_prop <- prop.table(
  table(seurat_obj$seurat_clusters, seurat_obj$cell_type),
  margin = 1
)
cluster_celltype_prop_df <- as.data.frame(cluster_celltype_prop, stringsAsFactors = FALSE)
colnames(cluster_celltype_prop_df) <- c("cluster", "cell_type", "proportion")
cluster_celltype_prop_df <- cluster_celltype_prop_df %>%
  dplyr::filter(proportion > 0) %>%
  dplyr::arrange(as.numeric(as.character(cluster)), desc(proportion))

write.xlsx(
  list(
    celltype_count = celltype_count,
    cluster_count = cluster_count,
    cluster_celltype_count = cluster_celltype_table,
    cluster_major_annotation = cluster_major_annotation,
    cluster_celltype_proportion = cluster_celltype_prop_df
  ),
  file = file.path(table_dir, "annotation_summary.xlsx"),
  rowNames = FALSE
)

write.csv(celltype_count, file.path(table_dir, "celltype_count.csv"), row.names = FALSE)
write.csv(cluster_count, file.path(table_dir, "cluster_count.csv"), row.names = FALSE)
write.csv(cluster_celltype_table, file.path(table_dir, "cluster_celltype_count.csv"), row.names = FALSE)
write.csv(cluster_major_annotation, file.path(table_dir, "cluster_major_annotation.csv"), row.names = FALSE)
write.csv(cluster_celltype_prop_df, file.path(table_dir, "cluster_celltype_proportion.csv"), row.names = FALSE)

############################
## 7. Compact marker list
############################
marker_list_compact <- list(
  Malignant_Cells = c("Sox2", "Olig2", "Pdgfra", "Egfr", "Nes"),
  Microglia_Macrophages = c("C3", "Cx3cr1", "Tmem119", "Cd68", "Fcgr3"),
  Endothelial_Cells = c("Pecam1", "Vwf", "Kdr", "Cldn5"),
  Pericytes = c("Rgs5", "Pdgfrb", "Cspg4"),
  T_NK_NKT = c("Cd3d", "Trbc1", "Cd8a", "Nkg7", "Klrd1"),
  B_cells = c("Cd79a", "Ms4a1"),
  Neutrophils = c("S100a8", "S100a9", "Fcgr3"),
  Dendritic_cells = c("Fcer1a", "Cst3", "H2-Ab1"),
  Astrocytes = c("Aqp4", "Gfap", "Aldh1l1"),
  Radial_Glia_Cells = c("Hopx", "Fabp7", "Vim"),
  Ribo_high_state = c("Rplp1", "Rps12")
)

marker_order_compact <- c(
  marker_list_compact$Malignant_Cells,
  marker_list_compact$Microglia_Macrophages,
  marker_list_compact$Endothelial_Cells,
  marker_list_compact$Pericytes,
  marker_list_compact$T_NK_NKT,
  marker_list_compact$B_cells,
  marker_list_compact$Neutrophils,
  marker_list_compact$Dendritic_cells,
  marker_list_compact$Astrocytes,
  marker_list_compact$Radial_Glia_Cells,
  marker_list_compact$Ribo_high_state
)

marker_order_compact <- unique(marker_order_compact)
marker_order_compact_exist <- intersect(marker_order_compact, rownames(seurat_obj))

marker_presence <- data.frame(
  gene = marker_order_compact,
  in_object = marker_order_compact %in% rownames(seurat_obj),
  stringsAsFactors = FALSE
)

write.csv(marker_presence, file.path(table_dir, "compact_marker_presence.csv"), row.names = FALSE)

message("Markers found in object:")
print(marker_order_compact_exist)

############################
## 8. UMAP by cell type
############################
p_umap_celltype <- DimPlot(
  seurat_obj,
  reduction = "umap",
  group.by = "cell_type",
  cols = celltype_colors,
  label = TRUE,
  repel = TRUE,
  raster = FALSE
) +
  ggtitle("UMAP by Cell Type") +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

ggsave(
  filename = file.path(plot_dir, "UMAP_by_celltype.png"),
  plot = p_umap_celltype,
  width = 10,
  height = 8,
  dpi = 300
)
ggsave(
  filename = file.path(plot_dir, "UMAP_by_celltype.pdf"),
  plot = p_umap_celltype,
  width = 10,
  height = 8
)

############################
## 9. UMAP by cluster
############################
p_umap_cluster <- DimPlot(
  seurat_obj,
  reduction = "umap",
  group.by = "seurat_clusters",
  cols = cluster_colors,
  label = TRUE,
  repel = TRUE,
  raster = FALSE
) +
  ggtitle("UMAP by Seurat Cluster") +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

ggsave(
  filename = file.path(plot_dir, "UMAP_by_cluster.png"),
  plot = p_umap_cluster,
  width = 10,
  height = 8,
  dpi = 300
)
ggsave(
  filename = file.path(plot_dir, "UMAP_by_cluster.pdf"),
  plot = p_umap_cluster,
  width = 10,
  height = 8
)

############################
## 10. Compact DotPlot by cell type
############################
p_dot_celltype <- DotPlot(
  seurat_obj,
  features = marker_order_compact_exist,
  group.by = "cell_type"
) +
  RotatedAxis() +
  scale_color_gradient2(low = "#4575B4", mid = "#F7F7F7", high = "#D73027") +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(face = "bold", color = "black"),
    panel.grid.major = element_line(linewidth = 0.2, colour = "grey90"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold")
  ) +
  labs(
    title = "Compact Marker DotPlot by Cell Type",
    x = "Markers",
    y = "Cell Type",
    color = "Avg.Exp",
    size = "Pct.Exp"
  )

ggsave(
  filename = file.path(plot_dir, "DotPlot_compact_by_celltype.png"),
  plot = p_dot_celltype,
  width = 13,
  height = 6.5,
  dpi = 300
)
ggsave(
  filename = file.path(plot_dir, "DotPlot_compact_by_celltype.pdf"),
  plot = p_dot_celltype,
  width = 13,
  height = 6.5
)

############################
## 11. Compact DotPlot by cluster
############################
p_dot_cluster <- DotPlot(
  seurat_obj,
  features = marker_order_compact_exist,
  group.by = "seurat_clusters"
) +
  RotatedAxis() +
  scale_color_gradient2(low = "#4575B4", mid = "#F7F7F7", high = "#D73027") +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(face = "bold", color = "black"),
    panel.grid.major = element_line(linewidth = 0.2, colour = "grey90"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold")
  ) +
  labs(
    title = "Compact Marker DotPlot by Cluster",
    x = "Markers",
    y = "Cluster",
    color = "Avg.Exp",
    size = "Pct.Exp"
  )

ggsave(
  filename = file.path(plot_dir, "DotPlot_compact_by_cluster.png"),
  plot = p_dot_cluster,
  width = 14,
  height = 8,
  dpi = 300
)
ggsave(
  filename = file.path(plot_dir, "DotPlot_compact_by_cluster.pdf"),
  plot = p_dot_cluster,
  width = 14,
  height = 8
)

############################
## 12. Save session info
############################
writeLines(capture.output(sessionInfo()), con = file.path(outdir, "sessionInfo.txt"))

############################
## 13. Print key summary
############################
message("Done.")
message("Output directory: ", outdir)
message("Plots saved in: ", plot_dir)
message("Tables saved in: ", table_dir)

message("Cell type counts:")
print(celltype_count)

message("Cluster major annotations:")
print(cluster_major_annotation)
