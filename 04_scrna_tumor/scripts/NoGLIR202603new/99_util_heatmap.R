library(Seurat)
library(dplyr)
library(ComplexHeatmap)
library(circlize)
library(grid)

## =============================
## 1. 配色
## =============================
cluster_colors <- c(
  "0"  = "#F46D6B", "1"  = "#FEE08B", "2"  = "#FDC97A", "3"  = "#E34A42",
  "4"  = "#7BC87C", "5"  = "#1F78B4", "6"  = "#FDBF6F", "7"  = "#D73027",
  "8"  = "#FFD92F", "9"  = "#F4A259", "10" = "#A6CEE3", "11" = "#984EA3",
  "12" = "#CAB2D6", "13" = "#E08214", "14" = "#33A02C", "15" = "#B2DF8A",
  "16" = "#8DA0CB", "17" = "#FB9A99", "18" = "#6A3D9A", "19" = "#F4A6C1",
  "20" = "#FDAE61", "21" = "#E66101", "22" = "#B71C1C", "23" = "#1B7837",
  "24" = "#8E1515", "25" = "#B35806"
)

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

## =============================
## 2. cluster -> celltype
## =============================
cluster2celltype <- c(
  "0"  = "Malignant_Cells",
  "1"  = "Microglia_Macrophages",
  "2"  = "Microglia_Macrophages",
  "3"  = "Malignant_Cells",
  "4"  = "Endothelial_Cells",
  "5"  = "NKT_cells",
  "6"  = "Microglia_Macrophages",
  "7"  = "Malignant_Cells",
  "8"  = "Ribo_high_state",
  "9"  = "Microglia_Macrophages",
  "10" = "T_cells",
  "11" = "NK_cells",
  "12" = "Dendritic_cells",
  "13" = "Microglia_Macrophages",
  "14" = "Endothelial_Cells",
  "15" = "Pericytes",
  "16" = "Radial_Glia_Cells",
  "17" = "B_cells",
  "18" = "proliferative_NKT_cells",
  "19" = "Neutrophils",
  "20" = "Astrocytes",
  "21" = "Astrocytes",
  "22" = "Malignant_Cells",
  "23" = "Endothelial_Cells",
  "24" = "Malignant_Cells",
  "25" = "Microglia_Macrophages"
)

## =============================
## 3. 读取对象
## =============================
seurat_obj <- readRDS("outputs/NoGLIR/rds/seurat_harmony_NoGLIR_annotated_manual.rds")
seurat_obj$seurat_clusters <- as.character(seurat_obj$seurat_clusters)
seurat_obj$cell_type <- unname(cluster2celltype[seurat_obj$seurat_clusters])

## =============================
## 4. marker genes
## =============================
Malignant_Cells_markers <- list(
  "Malignant_Cells" = c(
    "Sox2", "Nes", "Prom1", "Tubb3", "S100b", "Sox10", "Olig1", "Olig2", "Mbp", "Mog", "Plp1"
  ),
  "proliferative" = c("Mki67", "Top2a", "Pcna")
)

immune_stromal_markers <- list(
  "Microglia_Macrophages" = c("Cx3cr1", "P2ry12", "Tmem119", "Cd86", "Aif1", "Cd68", "Fcgr1", "Csf1r"),
  "T_cells" = c("Cd3d", "Cd3e", "Cd3g", "Cd4", "Cd8a", "Cd8b1"),
  "NK_cells" = c("Ncr1", "Nkg7", "Klrb1c", "Klrd1", "Gzma", "Prf1"),
  "B_cells" = c("Cd79a", "Cd79b", "Ms4a1", "Cd19"),
  "Endothelial_Cells" = c("Pecam1", "Vwf", "Kdr", "Flt1"),
  "Pericytes" = c("Pdgfrb", "Rgs5", "Cspg4", "Acta2", "Des"),
  "Neutrophils" = c("Csf3r", "S100a8", "S100a9"),
  "Dendritic_cells" = c("Itgax", "Flt3", "Zbtb46", "Ccr7"),
  "Astrocytes" = c("Aqp4", "Aldh1a1", "Gfap", "Map2", "Aqp4"),
  "Radial_Glia_Cells" = c("Sox2", "Nes", "Slc1a3", "Fabp7", "Cnp"),
  "Ribo_high_state" = c( "Rpl12", "Rps4x", "Rpl41")
)

all_cell_markers <- c(Malignant_Cells_markers, immune_stromal_markers)

marker_df <- do.call(rbind, lapply(names(all_cell_markers), function(ct) {
  data.frame(
    gene = all_cell_markers[[ct]],
    marker_group = ct,
    stringsAsFactors = FALSE
  )
}))
marker_df <- unique(marker_df)
marker_df <- marker_df[marker_df$gene %in% rownames(seurat_obj), , drop = FALSE]
marker_df <- marker_df[!duplicated(marker_df$gene), , drop = FALSE]

gene_order <- marker_df$gene

## =============================
## 5. 指定 celltype 顺序
## =============================
celltype_order <- c(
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

celltype_order <- celltype_order[celltype_order %in% unique(seurat_obj$cell_type)]

cluster_info <- data.frame(
  seurat_clusters = sort(unique(as.character(seurat_obj$seurat_clusters))),
  stringsAsFactors = FALSE
)
cluster_info$cell_type <- unname(cluster2celltype[cluster_info$seurat_clusters])

cluster_info <- cluster_info %>%
  mutate(
    cell_type = factor(cell_type, levels = celltype_order),
    cluster_num = as.numeric(seurat_clusters)
  ) %>%
  arrange(cell_type, cluster_num)

cluster_info$cluster_label <- paste0("C", cluster_info$seurat_clusters)

## =============================
## 6. Average expression matrix
## =============================
assay_use <- DefaultAssay(seurat_obj)

avg_list <- AverageExpression(
  seurat_obj,
  features = gene_order,
  group.by = "seurat_clusters",
  assays = assay_use,
  slot = "data"
)

avg_expr <- avg_list[[assay_use]]

## Seurat可能返回 g0/g1/g2...
colnames(avg_expr) <- sub("^g", "", colnames(avg_expr))

## 保留并按指定顺序排列
genes_use_ordered <- gene_order[gene_order %in% rownames(avg_expr)]
clusters_use_ordered <- cluster_info$seurat_clusters[cluster_info$seurat_clusters %in% colnames(avg_expr)]

if (length(genes_use_ordered) == 0) {
  stop("No matched genes found in avg_expr.")
}
if (length(clusters_use_ordered) == 0) {
  stop("No matched clusters found in avg_expr.")
}

avg_expr <- avg_expr[genes_use_ordered, clusters_use_ordered, drop = FALSE]

cluster_info <- cluster_info %>%
  filter(seurat_clusters %in% clusters_use_ordered)

cluster_info$cluster_label <- paste0("C", cluster_info$seurat_clusters)
colnames(avg_expr) <- cluster_info$cluster_label

gene_order <- genes_use_ordered

## =============================
## 7. z-score
## =============================
mat_scaled <- t(scale(t(avg_expr)))
mat_scaled[is.na(mat_scaled)] <- 0
mat_scaled[mat_scaled > 2] <- 2
mat_scaled[mat_scaled < -2] <- -2

## =============================
## 8. marker_df同步过滤
## =============================
marker_df2 <- marker_df %>%
  filter(gene %in% gene_order) %>%
  mutate(gene = factor(gene, levels = gene_order)) %>%
  arrange(gene)

row_split <- factor(marker_df2$marker_group, levels = unique(marker_df2$marker_group))

## =============================
## 9. 顶部注释：只保留 celltype 颜色条
## =============================
ha_top <- HeatmapAnnotation(
  CellType = cluster_info$cell_type,
  col = list(
    CellType = celltype_colors
  ),
  annotation_name_gp = gpar(fontsize = 7),
  annotation_legend_param = list(
    CellType = list(
      title_gp = gpar(fontsize = 7, fontface = "bold"),
      labels_gp = gpar(fontsize = 6)
    )
  ),
  simple_anno_size = unit(3, "mm"),
  show_annotation_name = FALSE,
  annotation_name_rot = 45
)

## =============================
## 10. 热图颜色
## =============================
col_fun <- circlize::colorRamp2(
  c(-2, 0, 2),
  c("#4A90E2", "#F7F7F7", "#D95F5F")
)

## =============================
## 11. 构建热图
## cluster标签放上方；按celltype分块
## =============================
ht <- Heatmap(
  mat_scaled,
  name = "Z-score",
  col = col_fun,
  top_annotation = ha_top,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_split = row_split,
  column_split = factor(cluster_info$cell_type, levels = unique(cluster_info$cell_type)),
  column_title_rot = 0,
  column_title_gp = gpar(fontsize = 7, fontface = "bold"),
  column_names_side = "top",
  column_names_gp = gpar(fontsize = 7, fontface = "bold"),
  row_title_rot = 0,
  row_title_gp = gpar(fontsize = 7, fontface = "bold"),
  row_names_gp = gpar(fontsize = 7, fontface = "italic"),
  rect_gp = gpar(col = "white", lwd = 0.2),
  border = TRUE,
  gap = unit(0.5, "mm"),
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = 7, fontface = "bold"),
    labels_gp = gpar(fontsize = 7),
    grid_height = unit(3, "mm"),
    grid_width = unit(3, "mm")
  )
)

print(ht)

## =============================
## 11. 保存
## =============================
dir.create("outputs/NoGLIR/markers", recursive = TRUE, showWarnings = FALSE)

## PDF: 88 x 110 mm
pdf(
  file = "outputs/NoGLIR/markers/fixed_cluster_marker_heatmap_vertical_88x110mm.pdf",
  width =  160/ 25.4,
  height = 160 / 25.4,
  useDingbats = FALSE
)
draw(
  ht,
  heatmap_legend_side = "right",
  annotation_legend_side = "right",
  merge_legends = FALSE
)
dev.off()

## PNG: 88 x 110 mm, 600 dpi
png(
  filename = "outputs/NoGLIR/markers/fixed_cluster_marker_heatmap_vertical_88x110mm.png",
  width = 120,
  height = 120,
  units = "mm",
  res = 600,
  type = "cairo"
)
draw(
  ht,
  heatmap_legend_side = "right",
  annotation_legend_side = "right",
  merge_legends = FALSE
)
dev.off()
