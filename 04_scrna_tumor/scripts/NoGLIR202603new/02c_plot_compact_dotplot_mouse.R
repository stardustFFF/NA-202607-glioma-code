############################
## 0. Load packages
############################
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(openxlsx)
  library(tidyr)
  library(scales)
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
outdir <- "outputs/NoGLIR/annotation_compact/mouse"
plot_dir <- file.path(outdir, "plots")
table_dir <- file.path(outdir, "tables")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

############################
## 4. Basic settings
############################
DefaultAssay(seurat_obj) <- "RNA"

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
## 5. Output summary tables
############################
celltype_count <- as.data.frame(table(seurat_obj$cell_type), stringsAsFactors = FALSE)
colnames(celltype_count) <- c("cell_type", "n_cells")

cluster_count <- as.data.frame(table(seurat_obj$seurat_clusters), stringsAsFactors = FALSE)
colnames(cluster_count) <- c("seurat_clusters", "n_cells")

cluster_celltype_table <- as.data.frame(
  table(cluster = seurat_obj$seurat_clusters, cell_type = seurat_obj$cell_type),
  stringsAsFactors = FALSE
) %>%
  dplyr::filter(Freq > 0) %>%
  dplyr::arrange(as.numeric(as.character(cluster)), desc(Freq))

cluster_major_annotation <- cluster_celltype_table %>%
  dplyr::group_by(cluster) %>%
  dplyr::slice_max(order_by = Freq, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::rename(main_cell_type = cell_type, n_cells = Freq)

write.xlsx(
  list(
    celltype_count = celltype_count,
    cluster_count = cluster_count,
    cluster_celltype_count = cluster_celltype_table,
    cluster_major_annotation = cluster_major_annotation
  ),
  file = file.path(table_dir, "annotation_summary.xlsx"),
  rowNames = FALSE
)

############################
## 6. Mouse compact marker list
############################
marker_list_mouse <- list(
  Malignant_Cells = c("Sox2", "Tubb3", "Cspg4", "Olig2", "Olig1", "Mbp", "Mog", "Nes", "Mki67"),
  Microglia_Macrophages = c("Tyrobp", "P2ry12", "Cx3cr1", "Tmem119", "C1qa", "Cd68", "Aif1", "Fcgr3", "Lyz2"),
  Endothelial_Cells = c("Kdr","Pecam1", "Vwf", "Klf2", "Pdgfb", "Rgs5"),
  Pericytes = c("Pdgfrb", "Cspg4", "Rgs5", "Acta2", "Des"),
  NKT_cells = c("Cd3d", "Cd3e", "Cd8a", "Nkg7", "Klrd1"),
  proliferative_NKT_cells = c("Cd3d", "Nkg7", "Mki67", "Top2a"),
  T_cells = c("Cd3d", "Cd3e", "Cd8a", "Trbc1", "Il7r"),
  NK_cells = c("Nkg7", "Klrd1", "Klrk1", "Gzmb", "Prf1"),
  B_cells = c("Cd79a", "Ms4a1", "Cd74", "H2-Aa"),
  Neutrophils = c("S100a8", "S100a9", "Fcgr3", "Il1b", "Cxcl2"),
  Dendritic_cells = c("Fcer1a", "Cst3", "H2-Ab1", "Cd74", "Itgax"),
  Astrocytes = c("Aqp4", "Gfap", "Aldh1l1", "Slc1a3", "Fabp7"),
  Radial_Glia_Cells = c("Hopx", "Fabp7", "Vim", "Nes", "Slc1a3"),
  Ribo_high_state = c("Rplp1", "Rps12", "Rpl32", "Rpl13", "Rps4x")
)

marker_order_mouse <- c(
  marker_list_mouse$Malignant_Cells,
  marker_list_mouse$Microglia_Macrophages,
  marker_list_mouse$Endothelial_Cells,
  marker_list_mouse$Pericytes,
  marker_list_mouse$NKT_cells,
  marker_list_mouse$proliferative_NKT_cells,
  marker_list_mouse$T_cells,
  marker_list_mouse$NK_cells,
  marker_list_mouse$B_cells,
  marker_list_mouse$Neutrophils,
  marker_list_mouse$Dendritic_cells,
  marker_list_mouse$Astrocytes,
  marker_list_mouse$Radial_Glia_Cells,
  marker_list_mouse$Ribo_high_state
)

marker_order_mouse <- unique(marker_order_mouse)

marker_found <- intersect(marker_order_mouse, rownames(seurat_obj))
marker_missing <- setdiff(marker_order_mouse, rownames(seurat_obj))

write.csv(
  data.frame(
    marker = marker_order_mouse,
    found = marker_order_mouse %in% rownames(seurat_obj),
    stringsAsFactors = FALSE
  ),
  file.path(table_dir, "marker_presence_mouse.csv"),
  row.names = FALSE
)

message("Found markers:")
print(marker_found)

message("Missing markers:")
print(marker_missing)

if (length(marker_found) < 10) {
  stop("Too few mouse markers matched. Please inspect rownames(seurat_obj).")
}

############################
## 7. UMAP plots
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
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(file.path(plot_dir, "UMAP_by_celltype.png"), p_umap_celltype, width = 10, height = 8, dpi = 300)
ggsave(file.path(plot_dir, "UMAP_by_celltype.pdf"), p_umap_celltype, width = 10, height = 8)

p_umap_cluster <- DimPlot(
  seurat_obj,
  reduction = "umap",
  group.by = "seurat_clusters",
  cols = cluster_colors,
  label = TRUE,
  repel = TRUE,
  raster = FALSE
) +
  ggtitle("UMAP by Cluster") +
  theme_classic(base_size = 13) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(file.path(plot_dir, "UMAP_by_cluster.png"), p_umap_cluster, width = 10, height = 8, dpi = 300)
ggsave(file.path(plot_dir, "UMAP_by_cluster.pdf"), p_umap_cluster, width = 10, height = 8)

############################
## 8. Build CellType|Cluster labels
############################
meta_df <- seurat_obj@meta.data %>%
  dplyr::select(cell_type, seurat_clusters)

group_df <- meta_df %>%
  dplyr::group_by(cell_type, seurat_clusters) %>%
  dplyr::summarise(n = n(), .groups = "drop") %>%
  dplyr::filter(n > 0)

group_df <- group_df %>%
  dplyr::mutate(
    group_label = paste0(cell_type, "|C", seurat_clusters)
  )

group_levels <- group_df %>%
  dplyr::arrange(factor(cell_type, levels = celltype_levels), as.numeric(as.character(seurat_clusters))) %>%
  dplyr::pull(group_label)

seurat_obj$celltype_cluster <- paste0(seurat_obj$cell_type, "|C", seurat_obj$seurat_clusters)
seurat_obj$celltype_cluster <- factor(seurat_obj$celltype_cluster, levels = group_levels)

############################
## 9. Create DotPlot data
############################
dot_raw <- DotPlot(
  object = seurat_obj,
  features = marker_found,
  group.by = "celltype_cluster",
  assay = "RNA"
)$data

## split id into cell_type and cluster
dot_raw <- dot_raw %>%
  tidyr::separate(id, into = c("cell_type", "cluster"), sep = "\\|C", remove = FALSE) %>%
  dplyr::mutate(
    cluster = paste0("C", cluster),
    cell_type = factor(cell_type, levels = celltype_levels),
    id = factor(id, levels = rev(group_levels)),
    features.plot = factor(features.plot, levels = marker_found)
  )

############################
## 10. Left annotation bar data
############################
left_anno_df <- data.frame(
  id = factor(rev(group_levels), levels = rev(group_levels)),
  cell_type = sub("\\|C.*$", "", rev(group_levels)),
  stringsAsFactors = FALSE
)

############################
## 11. DotPlot styled like your example
############################
p_dot_like <- ggplot(dot_raw, aes(x = features.plot, y = id)) +
  geom_point(aes(size = pct.exp, color = avg.exp.scaled)) +
  scale_size(range = c(0.2, 5.5), breaks = c(0, 25, 50, 75, 100), limits = c(0, 100)) +
  scale_color_gradient2(
    low = "#4575B4",
    mid = "#F7F7F7",
    high = "#D73027",
    midpoint = 0,
    limits = c(-2, 2),
    oob = scales::squish
  ) +
  theme_bw(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8),
    axis.text.y = element_text(size = 8),
    panel.grid.major = element_line(linewidth = 0.2, colour = "grey90"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title.x = element_blank(),
    axis.title.y = element_blank()
  ) +
  labs(
    title = "Marker DotPlot ordered by CellType",
    color = "Avg.Exp",
    size = "Pct.Exp"
  )

ggsave(
  file.path(plot_dir, "DotPlot_marker_ordered_by_celltype_mouse.png"),
  p_dot_like,
  width = 16,
  height = 6.5,
  dpi = 300
)
ggsave(
  file.path(plot_dir, "DotPlot_marker_ordered_by_celltype_mouse.pdf"),
  p_dot_like,
  width = 16,
  height = 6.5
)

############################
## 12. Also export a compact by cell_type plot
############################
p_dot_celltype <- DotPlot(
  seurat_obj,
  features = marker_found,
  group.by = "cell_type",
  assay = "RNA"
) +
  RotatedAxis() +
  scale_color_gradient2(
    low = "#4575B4",
    mid = "#F7F7F7",
    high = "#D73027",
    midpoint = 0,
    limits = c(-2, 2),
    oob = scales::squish
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(face = "bold"),
    panel.grid.major = element_line(linewidth = 0.2, colour = "grey90"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold")
  ) +
  labs(title = "Compact Marker DotPlot by Cell Type")

ggsave(
  file.path(plot_dir, "DotPlot_compact_by_celltype_mouse.png"),
  p_dot_celltype,
  width = 13,
  height = 6.5,
  dpi = 300
)
ggsave(
  file.path(plot_dir, "DotPlot_compact_by_celltype_mouse.pdf"),
  p_dot_celltype,
  width = 13,
  height = 6.5
)

############################
## 13. Save session info
############################
writeLines(capture.output(sessionInfo()), con = file.path(outdir, "sessionInfo.txt"))

message("Done.")
message("Output directory: ", outdir)

############################
## 14. Extra compact 3-marker version
############################

## 14.1 Define 3-marker panel
marker_list_mouse_3 <- list(
  Malignant_Cells = c("Sox2", "Olig2", "Mki67", "Top2a"),
  Microglia_Macrophages = c("Cx3cr1", "Tmem119", "C1qa"),
  Endothelial_Cells = c("Pecam1", "Vwf", "Kdr"),
  Pericytes = c("Pdgfrb", "Rgs5", "Cspg4"),
  NKT_cells = c("Cd3d", "Nkg7", "Klrd1"),
  proliferative_NKT_cells = c("Nkg7"),
  T_cells = c("Cd3d", "Cd4", "Cd8a"),
  NK_cells = c("Nkg7", "Klrd1", "Prf1"),
  B_cells = c("Cd79a", "Ms4a1", "Cd19"),
  Neutrophils = c("Csf3r", "S100a8", "S100a9"),
  Dendritic_cells = c("Itgax", "Flt3", "Zbtb46"),
  Astrocytes = c("Aqp4", "Gfap", "Slc1a3"),
  Radial_Glia_Cells = c("Hopx", "Fabp7", "Vim"),
  Ribo_high_state = c("Rplp1", "Rps12", "Rpl32")
)

marker_order_mouse_3 <- c(
  marker_list_mouse_3$Malignant_Cells,
  marker_list_mouse_3$Microglia_Macrophages,
  marker_list_mouse_3$Endothelial_Cells,
  marker_list_mouse_3$Pericytes,
  marker_list_mouse_3$NKT_cells,
  marker_list_mouse_3$proliferative_NKT_cells,
  marker_list_mouse_3$T_cells,
  marker_list_mouse_3$NK_cells,
  marker_list_mouse_3$B_cells,
  marker_list_mouse_3$Neutrophils,
  marker_list_mouse_3$Dendritic_cells,
  marker_list_mouse_3$Astrocytes,
  marker_list_mouse_3$Radial_Glia_Cells,
  marker_list_mouse_3$Ribo_high_state
)

marker_order_mouse_3 <- unique(marker_order_mouse_3)

marker_found_3 <- intersect(marker_order_mouse_3, rownames(seurat_obj))
marker_missing_3 <- setdiff(marker_order_mouse_3, rownames(seurat_obj))

write.csv(
  data.frame(
    marker = marker_order_mouse_3,
    found = marker_order_mouse_3 %in% rownames(seurat_obj),
    stringsAsFactors = FALSE
  ),
  file.path(table_dir, "marker_presence_mouse_3marker.csv"),
  row.names = FALSE
)

message("Found 3-marker panel:")
print(marker_found_3)

message("Missing 3-marker panel:")
print(marker_missing_3)

if (length(marker_found_3) < 10) {
  stop("Too few markers matched in 3-marker panel. Please inspect rownames(seurat_obj).")
}

############################
## 14.2 DotPlot data for 3-marker panel
############################
dot_raw_3 <- DotPlot(
  object = seurat_obj,
  features = marker_found_3,
  group.by = "celltype_cluster",
  assay = "RNA"
)$data

dot_raw_3 <- dot_raw_3 %>%
  tidyr::separate(id, into = c("cell_type", "cluster"), sep = "\\|C", remove = FALSE) %>%
  dplyr::mutate(
    cluster = paste0("C", cluster),
    cell_type = factor(cell_type, levels = celltype_levels),
    id = factor(id, levels = rev(group_levels)),
    features.plot = factor(features.plot, levels = marker_found_3)
  )

############################
## 14.3 Compact ordered dotplot for 3-marker panel
############################
p_dot_like_3 <- ggplot(dot_raw_3, aes(x = features.plot, y = id)) +
  geom_point(aes(size = pct.exp, color = avg.exp.scaled)) +
  scale_size(
    range = c(0.2, 5.5),
    breaks = c(0, 25, 50, 75, 100),
    limits = c(0, 100)
  ) +
  scale_color_gradient2(
    low = "#4575B4",
    mid = "#F7F7F7",
    high = "#D73027",
    midpoint = 0,
    limits = c(-2, 2),
    oob = scales::squish
  ) +
  theme_bw(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8),
    axis.text.y = element_text(size = 8),
    panel.grid.major = element_line(linewidth = 0.2, colour = "grey90"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title.x = element_blank(),
    axis.title.y = element_blank()
  ) +
  labs(
    title = "Compact 3-marker DotPlot ordered by CellType",
    color = "Avg.Exp",
    size = "Pct.Exp"
  )

ggsave(
  file.path(plot_dir, "DotPlot_marker_ordered_by_celltype_mouse_3marker.png"),
  p_dot_like_3,
  width = 12,
  height = 6.5,
  dpi = 300
)
ggsave(
  file.path(plot_dir, "DotPlot_marker_ordered_by_celltype_mouse_3marker.pdf"),
  p_dot_like_3,
  width = 12,
  height = 6.5
)

############################
## 14.4 Compact by cell_type for 3-marker panel
############################
p_dot_celltype_3 <- DotPlot(
  seurat_obj,
  features = marker_found_3,
  group.by = "cell_type",
  assay = "RNA"
) +
  RotatedAxis() +
  scale_color_gradient2(
    low = "#4575B4",
    mid = "#F7F7F7",
    high = "#D73027",
    midpoint = 0,
    limits = c(-2, 2),
    oob = scales::squish
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(face = "bold"),
    panel.grid.major = element_line(linewidth = 0.2, colour = "grey90"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold")
  ) +
  labs(title = "Compact 3-marker DotPlot by Cell Type")

ggsave(
  file.path(plot_dir, "DotPlot_compact_by_celltype_mouse_3marker.png"),
  p_dot_celltype_3,
  width = 10,
  height = 6,
  dpi = 300
)
ggsave(
  file.path(plot_dir, "DotPlot_compact_by_celltype_mouse_3marker.pdf"),
  p_dot_celltype_3,
  width = 10,
  height = 6
)

message("Extra 3-marker panel finished.")








