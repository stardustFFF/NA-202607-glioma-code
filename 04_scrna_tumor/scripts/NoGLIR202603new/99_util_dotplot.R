library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)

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
seurat_obj <- readRDS("outputs/NoGLIR/rds/seurat_harmony_NoGLIR_annotated_manual.rds")
seurat_obj$seurat_clusters <- as.character(seurat_obj$seurat_clusters)
seurat_obj$cell_type <- unname(cluster2celltype[seurat_obj$seurat_clusters])

## =============================
## 3. marker genes
## =============================
Malignant_Cells_markers <- list(
  "Malignant_Cells" = c(
    "Sox2",  "Nes", "Prom1", "Tubb3", "S100b","Sox10", "Olig1", "Olig2", "Mbp", "Mog", "Plp1"),
  proliferative=c("Mki67", "Top2a", "Pcna")
)

immune_stromal_markers <- list(
  "Microglia_Macrophages" = c( "Cx3cr1", "P2ry12", "Tmem119", "Cd86","Aif1","Cd68", "Fcgr1", "Csf1r"), 
  "T_cells" = c("Cd3d", "Cd3e", "Cd3g", "Cd4", "Cd8a", "Cd8b1"),
  "NK_cells" = c("Ncr1", "Nkg7", "Klrb1c", "Klrd1", "Gzma", "Prf1"),
  "B_cells" = c("Cd79a", "Cd79b", "Ms4a1", "Cd19"),
  "Endothelial_Cells" = c("Pecam1", "Vwf", "Kdr", "Flt1"),
  "Pericytes" = c("Pdgfrb", "Rgs5", "Cspg4", "Acta2", "Des"),
  "Neutrophils"= c("Csf3r","S100a8","S100a9"),
  "Dendritic_cells"=c("Itgax",   # CD11c
                      "Flt3","Zbtb46","Ccr7"),
  "Astrocytes"=c("Aqp4","Aldh1a1","Gfap","Map2","Aqp4"),
  "Radial_Glia_Cells" = c("Sox2", "Nes", "Vim", "Fabp7","Cnp"),
  "Ribo_high_state" = c("Rps26", "Rpl12", "Rps4x", "Rpl41", "Rps23a")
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
## 4. 指定 celltype 顺序
## =============================
celltype_order <- c(
  "Malignant_Cells" ,
  "Microglia_Macrophages",
  "Endothelial_Cells",
  "Pericytes",
  "NKT_cells" ,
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

## 如果你想让顺序自动按当前对象实际出现的类型过滤
celltype_order <- celltype_order[celltype_order %in% unique(seurat_obj$cell_type)]

## =============================
## 5. 按 celltype 顺序构建 cluster_info
## =============================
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

## 如果你想 y轴直接显示 cluster + celltype，就改成这句：
# cluster_info$cluster_label <- paste0("C", cluster_info$seurat_clusters, " | ", cluster_info$cell_type)

print(cluster_info)

## =============================
## 6. DotPlot 数据
## =============================
dp <- DotPlot(
  seurat_obj,
  features = gene_order,
  group.by = "seurat_clusters",
  dot.scale = 6
)

dot_data <- dp$data
dot_data$id <- as.character(dot_data$id)

id_to_label <- setNames(cluster_info$cluster_label, cluster_info$seurat_clusters)
dot_data$cluster_label <- unname(id_to_label[dot_data$id])

ordered_cluster_labels <- cluster_info$cluster_label

dot_data$cluster_label <- factor(
  dot_data$cluster_label,
  levels = rev(ordered_cluster_labels)
)

dot_data$features.plot <- factor(dot_data$features.plot, levels = gene_order)

cluster_info$cluster_label <- factor(
  cluster_info$cluster_label,
  levels = rev(ordered_cluster_labels)
)

## =============================
## 7. marker group 分界线
## =============================
gene_group_df <- marker_df %>%
  dplyr::select(gene, marker_group) %>%
  distinct()

group_sizes <- table(gene_group_df$marker_group)
group_ends <- cumsum(as.numeric(group_sizes))

## =============================
## 8. 主图
## =============================
p_main <- ggplot(dot_data, aes(x = features.plot, y = cluster_label)) +
  geom_point(aes(size = pct.exp, color = avg.exp.scaled)) +
  geom_vline(xintercept = group_ends + 0.5, colour = "grey80", linewidth = 0.3) +
  scale_size(range = c(0, 4), name = "Pct.Exp") +
  scale_color_gradientn(
    colors = c("#4A90E2", "#D6EAF8", "#F7F7F7", "#FADBD8", "#D95F5F"),
    name = "Avg.Exp"
  ) +
  theme_bw() +
  theme(
    panel.grid.major = element_line(color = "grey92", linewidth = 0.2),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 90, hjust = 1, size = 7),
    axis.text.y = element_text(size = 7, colour = "black"),
    axis.title = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "right"
  ) +
  labs(title = "Marker DotPlot ordered by CellType")

## =============================
## 9. 左侧 celltype 色条
## =============================
p_celltype_bar <- ggplot(cluster_info, aes(x = 1, y = cluster_label, fill = cell_type)) +
  geom_tile() +
  scale_fill_manual(values = celltype_colors, drop = FALSE, name = "CellType") +
  theme_void() +
  theme(
    legend.position = "right"
  )

## =============================
## 10. 左侧 cluster 色条（可选）
## =============================
p_cluster_bar <- ggplot(cluster_info, aes(x = 1, y = cluster_label, fill = seurat_clusters)) +
  geom_tile() +
  scale_fill_manual(values = cluster_colors, drop = FALSE, name = "Cluster") +
  theme_void() +
  theme(
    legend.position = "none"
  )

## =============================
## 11. 拼图
## =============================
combined_plot <- p_celltype_bar + p_main+
       plot_layout(widths = c(0.25 ,14.75))

print(combined_plot)

## =============================
## 12. 保存
## =============================
ggsave(
  "outputs/NoGLIR/markers/fixed_cluster_marker_dotplot_by_celltype_order.pdf",
  combined_plot,
  width = 15,
  height = 5
)

ggsave(
  "outputs/NoGLIR/markers/fixed_cluster_marker_dotplot_by_celltype_order.png",
  combined_plot,
  width = 18,
  height = 8,
  dpi = 300
)
