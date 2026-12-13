
library(circlize)
library(RColorBrewer)
library(Seurat)
library(dplyr)
library(ComplexHeatmap)
library(grid)
library(Seurat)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(grid)

seurat_obj <- readRDS( file = "outputs/NoGLIR/rds/seurat_harmony_NoGLIR_annotated_manual_new.rds")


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
  "0"  = "#F46D6B",  # Malignant_Cells_0
  "1"  = "#FEE08B",  # Microglia_Macrophages_1
  "2"  = "#FDC97A",  # Microglia_Macrophages_2
  "3"  = "#E34A42",  # Malignant_Cells_3
  "4"  = "#7BC87C",  # Endothelial_Cells_4
  "5"  = "#1F78B4",  # NKT_cells_5
  "6"  = "#FDBF6F",  # Microglia_Macrophages_6
  "7"  = "#D73027",  # Malignant_Cells_7
  "8"  = "#FFD92F",  # Ribo_high_state_8
  "9"  = "#F4A259",  # Microglia_Macrophages_9
  "10" = "#A6CEE3",  # T_cells_10
  "11" = "#984EA3",  # NK_cells_11
  "12" = "#CAB2D6",  # Dendritic_cells_12
  "13" = "#E08214",  # Microglia_Macrophages_13
  "14" = "#33A02C",  # Endothelial_Cells_14
  "15" = "#B2DF8A",  # Pericytes_15
  "16" = "#8DA0CB",  # Radial_Glia_Cells_16
  "17" = "#FB9A99",  # B_cells_17
  "18" = "#6A3D9A",  # proliferative_NKT_cells_18
  "19" = "#F4A6C1",  # Neutrophils_19
  "20" = "#FDAE61",  # Malignant_Cells
  "21" = "#E66101",  # Astrocytes_21
  "22" = "#B71C1C",  # Malignant_Cells_22
  "23" = "#1B7837",  # Endothelial_Cells_23
  "24" = "#8E1515",  # Malignant_Cells_24
  "25" = "#B35806"   # Microglia_Macrophages_25
)
Malignant_Cells_markers <- list(
  "Malignant_Cells" = c(
    "Sox2", "Sox9", "Sox11",
    "Nes", "Vim",
    "Prom1","Map2", "Tubb3",
    "Gfap", "S100b",
    "Aqp4", "Aldh1l1", "Slc1a3",
    "Cd44", "Fn1", 
    "Nfia", "Nfib",
    "Sox10", "Olig1", "Olig2",
    "Mbp", "Mog", "Plp1","Itgav",
    "Mmp2", "Mmp14"),
    proliferative=c("Mki67", "Top2a", "Pcna",
    "Ccnb1", "Cdk1",
    "Cenpf", "Cenpa","Aurkb",
    "Ube2c", "Ccna2","Cdc20")
)

immune_stromal_markers <- list(
  "Microglia_Macrophages" = c( "Cx3cr1", "P2ry12", "Tmem119","Il1b", "Tnf", "Cd86","Arg1", "Tgfb1",
                                 "Hexb", "C1qa", "C1qb", "Aif1","Cd68", "Adgre1", "Fcgr1", "Csf1r"), 
  "T_cells" = c("Cd3d", "Cd3e", "Cd3g", "Cd4", "Cd8a", "Cd8b1"),
  "NK_cells" = c("Ncr1", "Nkg7", "Klrb1c", "Klrd1", "Gzma", "Prf1"),
  "B_cells" = c("Cd79a", "Cd79b", "Ms4a1", "Cd19"),
  "Endothelial_Cells" = c("Pecam1", "Vwf", "Cdh5", "Tie1", "Kdr", "Flt1"),
  "Pericytes" = c("Pdgfrb", "Rgs5", "Cspg4", "Acta2", "Des"),
  "Neutrophils"= c("Csf3r","S100a8","S100a9"),
  "Dendritic_cells"=c("Itgax",   # CD11c
                      "Flt3","Zbtb46","Ccr7"),
  "Astrocytes"=c("Aqp4","Aldh1a1","Gfap","Ntrk2")
)



### 1. marker list 合并    ----------------------
all_cell_markers <- c(Malignant_Cells_markers, immune_stromal_markers)

marker_df <- do.call(rbind, lapply(names(all_cell_markers), function(ct) {
  data.frame(
    gene = all_cell_markers[[ct]],
    marker_group = ct,
    stringsAsFactors = FALSE
  )
}))
marker_df <- unique(marker_df)

## 只保留对象中存在的基因
marker_df <- marker_df[marker_df$gene %in% rownames(seurat_obj), ]

cat("Markers kept:", nrow(marker_df), "\n")

##   2. cluster -> celltype 映射 ------------------------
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
  "20" = "Malignant_Cells",
  "21" = "Astrocytes",
  "22" = "Malignant_Cells",
  "23" = "Endothelial_Cells",
  "24" = "Malignant_Cells",
  "25" = "Microglia_Macrophages"
)

## 固定 cluster 顺序
cluster_order <- names(cluster_colors)
####       cluster 平均 heatmap   -----------------
## 3. 计算 cluster 平均表达
avg_list <- AverageExpression(
  seurat_obj,
  assays = "RNA",
  features = unique(marker_df$gene),
  group.by = "seurat_clusters",
  slot = "data"
)

avg_expr <- avg_list[["RNA"]]

## 关键：去掉 Seurat 自动加的前缀 g
colnames(avg_expr) <- sub("^g", "", colnames(avg_expr))

## 去掉重复基因，只保留第一次出现
marker_df <- marker_df[!duplicated(marker_df$gene), ]

## 只保留在平均表达矩阵中存在的基因
genes_use <- marker_df$gene[marker_df$gene %in% rownames(avg_expr)]
marker_df <- marker_df[marker_df$gene %in% genes_use, , drop = FALSE]
avg_expr <- avg_expr[genes_use, , drop = FALSE]

## 只保留存在的 cluster，并按固定顺序排列
cluster_order_use <- cluster_order[cluster_order %in% colnames(avg_expr)]
avg_expr <- avg_expr[, cluster_order_use, drop = FALSE]

dim(avg_expr)
colnames(avg_expr)
## 4. 行标准化
mat_scaled <- t(scale(t(avg_expr)))
mat_scaled[is.na(mat_scaled)] <- 0
mat_scaled[mat_scaled > 2] <- 2
mat_scaled[mat_scaled < -2] <- -2


## 5. 行分组与颜色

row_split <- factor(marker_df$marker_group, levels = unique(marker_df$marker_group))

group_levels <- unique(marker_df$marker_group)
group_colors <- setNames(
  colorRampPalette(brewer.pal(8, "Set2"))(length(group_levels)),
  group_levels
)

## 6. 顶部 annotation

cluster_anno_df <- data.frame(
  Cluster = factor(colnames(mat_scaled), levels = cluster_order),
  CellType = factor(cluster2celltype[colnames(mat_scaled)],
                    levels = names(celltype_colors))
)
rownames(cluster_anno_df) <- colnames(mat_scaled)

top_ha <- HeatmapAnnotation(
  df = cluster_anno_df,
  col = list(
    Cluster = cluster_colors,
    CellType = celltype_colors
  ),
  annotation_name_gp = gpar(fontsize = 10, fontface = "bold"),
  simple_anno_size = unit(4, "mm"),
  gap = unit(1, "mm")
)

## 行注释
left_ha <- rowAnnotation(
  MarkerGroup = row_split,
  col = list(MarkerGroup = group_colors),
  show_annotation_name = FALSE,
  width = unit(4, "mm")
)

## 7. 配色函数

col_fun <- colorRamp2(
  c(-2, 0, 2),
  c("#3B7FB6", "white", "#D73027")
)

## 8. 作图

ht <- Heatmap(
  mat_scaled,
  name = "Z-score",
  col = col_fun,
  top_annotation = top_ha,
  left_annotation = left_ha,
  cluster_rows = FALSE,
cluster_columns = FALSE,   # 关键：固定 cluster 顺序
  row_split = row_split,
  show_row_dend = FALSE,
  show_column_dend = FALSE,
  row_title_rot = 0,
  row_title_gp = gpar(fontsize = 11, fontface = "bold"),
  row_names_side = "right",
  row_names_gp = gpar(fontsize = 8, fontface = "italic"),
  column_names_gp = gpar(fontsize = 9),
  column_names_rot = 0,
  rect_gp = gpar(col = "white", lwd = 0.8),
  border = TRUE,
  column_title = "Marker genes across fixed clusters",
  column_title_gp = gpar(fontsize = 13, fontface = "bold"),
  heatmap_legend_param = list(
    title = "Expression",
    at = c(-2, 0, 2),
    labels = c("Low", "Mid", "High")
  )
)
ht

## 9. 导出

pdf("outputs/NoGLIR/markers/fixed_cluster_marker_heatmap.pdf", width = 11, height = 15)
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()

png("outputs/NoGLIR/markers/fixed_cluster_marker_heatmap.png", width = 3200, height = 4200, res = 300)
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()

########### all cell heatmap--------------
## 1. 准备数据：提取所有细胞的表达矩阵
# 确定要画的基因
genes_use <- marker_df$gene[marker_df$gene %in% rownames(seurat_obj)]
marker_df <- marker_df[marker_df$gene %in% genes_use, ]

# 提取表达数据 (data layer)
# 注意：如果细胞数非常多（如 > 2万），建议进行抽样，否则绘图极慢
all_cells <- colnames(seurat_obj)

# --- 可选：抽样逻辑 (每组抽 100 个细胞，若组小于 100 则全取) ---
# set.seed(123)
# cells_to_plot <- unlist(lapply(unique(seurat_obj$seurat_clusters), function(x) {
#   cluster_cells <- which(seurat_obj$seurat_clusters == x)
#   sample(colnames(seurat_obj)[cluster_cells], min(length(cluster_cells), 100))
# }))
# --- 如果想画全部细胞，取消下面这行注释即可 ---
cells_to_plot <- all_cells 

# 提取矩阵
cell_expr <- GetAssayData(seurat_obj, assay = "RNA", layer = "data")[genes_use, cells_to_plot]

## 2. 准备细胞元数据 (用于顶部注释)

# 获取每个细胞对应的 Cluster 和 CellType
cell_meta <- data.frame(
  CellID = cells_to_plot,
  Cluster = factor(seurat_obj$seurat_clusters[cells_to_plot], levels = cluster_order),
  CellType = factor(cluster2celltype[as.character(seurat_obj$seurat_clusters[cells_to_plot])], 
                    levels = names(celltype_colors))
)
rownames(cell_meta) <- cell_meta$CellID

# 按照 Cluster 排序细胞，确保热图横向是按 Cluster 排列的
cell_meta <- cell_meta[order(cell_meta$Cluster), ]
cell_expr <- cell_expr[, rownames(cell_meta)]

## 3. 标准化 (Z-score)

# 对每个细胞进行行标准化
mat_scaled <- t(scale(t(as.matrix(cell_expr))))
mat_scaled[mat_scaled > 2] <- 2
mat_scaled[mat_scaled < -2] <- -2

## 4. 设置注释 (Annotation)

# 顶部注释：展示 Cluster 和 CellType
top_ha <- HeatmapAnnotation(
  Cluster = cell_meta$Cluster,
  CellType = cell_meta$CellType,
  col = list(
    Cluster = cluster_colors,
    CellType = celltype_colors
  ),
  show_legend = c(TRUE, TRUE),
  simple_anno_size = unit(4, "mm"),
  annotation_name_side = "left",
  annotation_name_gp = gpar(fontsize = 10, fontface = "bold")
)

# 行分组
row_split <- factor(marker_df$marker_group, levels = unique(marker_df$marker_group))

# 左侧注释：Marker Group
left_ha <- rowAnnotation(
  MarkerGroup = row_split,
  col = list(MarkerGroup = group_colors),
  show_annotation_name = FALSE,
  width = unit(4, "mm")
)

## 5. 绘图

col_fun <- colorRamp2(c(-2, 0, 2), c("#3B7FB6", "white", "#D73027"))

ht <- Heatmap(
  mat_scaled,
  name = "Expression",
  col = col_fun,
  
  # 顶部和左侧注释
  top_annotation = top_ha,
  left_annotation = left_ha,
  
  # 分组与排序
  cluster_rows = FALSE,            # 基因不聚类
  cluster_columns = FALSE,         # 细胞不聚类（已经按Cluster排好序了）
  column_split = cell_meta$Cluster, # 关键：在视觉上把不同 Cluster 分开
  column_title_gp = gpar(fontsize = 10, fontface = "bold"),
  column_gap = unit(0.5, "mm"),    # Cluster 之间的间隙
  
  row_split = row_split,           # 基因按功能分组
  row_title_rot = 0,
  row_title_gp = gpar(fontsize = 10, fontface = "bold"),
  
  # 细节设置
  show_column_names = FALSE,       # 细胞太多，不显示名字
  show_row_names = TRUE,
  row_names_side = "right",
  row_names_gp = gpar(fontsize = 7, fontface = "italic"),
  
  # 栅格化（非常重要！细胞多时能极大减小PDF体积并防止打开卡顿）
  use_raster = TRUE, 
  raster_device = "png",
  raster_quality = 5,
  
  heatmap_legend_param = list(title = "Z-score")
)
ht

## 6. 保存

pdf("outputs/NoGLIR/markers/cell_level_marker_heatmap.pdf", width = 12, height = 16)
draw(ht, merge_legend = TRUE)
dev.off()

png("outputs/NoGLIR/markers/cell_level_marker_heatmap.png", width = 4000, height = 5000, res = 300)
draw(ht, merge_legend = TRUE)
dev.off()





###     Markers heatmap -----------------
## -  1. 准备已知 Marker 列表并整理成 Dataframe 
library(Seurat)
library(dplyr)
library(ComplexHeatmap)
library(circlize)


# 合并你提供的两个 list
manual_marker_list <- c(Malignant_Cells_markers, immune_stromal_markers)

# 转换为 tidy data 格式 (基因, 分组)
manual_marker_df <- do.call(rbind, lapply(names(manual_marker_list), function(x) {
  data.frame(gene = manual_marker_list[[x]], cluster = x, stringsAsFactors = FALSE)
}))

##  2. 自动寻找 Top Markers 并与已知 Markers 合并
Idents(seurat_obj) <- "cell_type"
# all_celltype_markers <- FindAllMarkers(
#   seurat_obj, 
#   only.pos = TRUE, 
#   min.pct = 0.25, 
#   logfc.threshold = 0.5
# )

# 每个 CellType 取 Top 10 (因为已经有手动 Marker 了，自动取少一点防止图太长)
top_n_genes <- 10
auto_top_markers <- all_celltype_markers %>%
  group_by(cluster) %>%
  top_n(n = top_n_genes, wt = avg_log2FC) %>%
  select(gene, cluster)

# 合并：手动列表在前，自动列表在后
combined_markers <- rbind(manual_marker_df, auto_top_markers)

# --- 关键：过滤掉不在表达矩阵里的基因，并去重 ---
combined_markers <- combined_markers[combined_markers$gene %in% rownames(seurat_obj), ]
# 如果基因重复，优先保留手动指定的分类
combined_markers <- combined_markers[!duplicated(combined_markers$gene), ]

# 排序：按照你定义的 celltype_colors 顺序排列
# 注意：如果 manual 列表里的名字（如 Proliferating）不在 celltype_colors 里，
# 需要确保它们也在 ordered_celltypes 中有定义
ordered_celltypes <- names(celltype_colors)
combined_markers$cluster <- factor(combined_markers$cluster, levels = unique(c(ordered_celltypes, names(manual_marker_list))))
combined_markers <- combined_markers[order(combined_markers$cluster), ]
combined_markers <- combined_markers[!is.na(combined_markers$cluster), ] # 移除不在列表中的

genes_to_plot <- combined_markers$gene

##  3. 等量抽样 (每个 Cluster 抽 100 个细胞) 
set.seed(123)
max_cells_per_cluster <- 5000

idents_present <- sort(unique(as.character(seurat_obj$seurat_clusters)))
cells_sampled <- unlist(lapply(idents_present, function(x) {
  cluster_cells <- colnames(seurat_obj)[seurat_obj$seurat_clusters == x]
  sample(cluster_cells, min(length(cluster_cells), max_cells_per_cluster))
}))

# 准备元数据并排序
cell_meta <- data.frame(
  CellID = cells_sampled,
  Cluster = factor(as.character(seurat_obj$seurat_clusters[cells_sampled]), levels = names(cluster_colors)),
  CellType = factor(cluster2celltype[as.character(seurat_obj$seurat_clusters[cells_sampled])], levels = names(celltype_colors))
)
cell_meta <- cell_meta[order(cell_meta$CellType, cell_meta$Cluster), ]

## -   4. 提取数据并 Z-score 标准化 
# Seurat v5 使用 layer = "data"，v4 使用 slot = "data"
mat <- as.matrix(GetAssayData(seurat_obj, layer = "data")[genes_to_plot, cell_meta$CellID])
mat_scaled <- t(scale(t(mat)))
mat_scaled[mat_scaled > 2] <- 2
mat_scaled[mat_scaled < -2] <- -2

##   5. 绘图 
# 顶部注释：只显示 Cluster 名称
top_ha <- HeatmapAnnotation(
  Cluster = cell_meta$Cluster,
  col = list(Cluster = cluster_colors),
  show_annotation_name = TRUE,
  annotation_label = "Cluster ID",
  simple_anno_size = unit(6, "mm")
)

# 行分组
row_split_factor <- combined_markers$cluster

# 左侧注释：颜色尽量匹配 CellType 颜色
# 如果 MarkerGroup 的名字在 celltype_colors 里没有，ComplexHeatmap 会自动分配颜色
left_ha <- rowAnnotation(
  MarkerGroup = row_split_factor,
  col = list(MarkerGroup = celltype_colors), 
  show_annotation_name = FALSE,
  width = unit(4, "mm")
)

col_fun <- colorRamp2(c(-2, 0, 2), c("#3B7FB6", "white", "#D73027"))

ht <- Heatmap(
  mat_scaled,
  name = "Z-score",
  col = col_fun,
  
  top_annotation = top_ha,
  left_annotation = left_ha,
  
  column_split = cell_meta$CellType, 
  row_split = row_split_factor,      
  
  cluster_rows = FALSE, 
  cluster_columns = FALSE,
  
  # 顶部 CellType 标题显示
  column_title_rot = 45,
  column_title_gp = gpar(fontsize = 12, fontface = "bold"),
  
  # 行标题（Marker 分组名）
  row_title_rot = 0,
  row_title_gp = gpar(fontsize = 10, fontface = "bold"),
  
  show_column_names = FALSE,
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 7, fontface = "italic"),
  
  use_raster = TRUE, 
  raster_quality = 3,
  border = TRUE
)
ht
# 
# # 保存
# pdf("outputs/combined_markers_sampled_heatmap.pdf", width = 16, height = 22)
# draw(ht, merge_legend = TRUE)
# dev.off()







