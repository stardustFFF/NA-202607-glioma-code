rm(list = ls())
gc()

#####  颜色 ###############

named_colors_1 <- c(
  # Wildtype组 - 蓝色系
  "GL_1" = "#1F77B4",
  "GL_2" = "#AEC7E8",
  "GL_3" = "#2CA02C",
  "GL_4" = "#98DF8A",
  # CIN组 - 橙色系
  "AZ_1" = "#FF7F0E",
  "AZ_2" = "#FFBB78",
  "AZ_3" = "#D62728",
  # Treat组 - 紫色系
  "AZIR_1" = "#9467BD",
  "AZIR_2" = "#C5B0D5",
  "AZIR_3" = "#8C564B",
  "AZIR_4" = "#C49C94",
  # Relapse组 - 粉色系
  "AZIRre_1" = "#E377C2",
  "AZIRre_2" = "#F7B6D2",
  "AZIRre_3" = "#7F7F7F"
)

group_colors <- c(
  "Wildtype" = "#3C5488",
  "CIN"      = "#E64B35",
  "Treat"    = "#00A087",
  "Relapse"  = "#F39B7F"
)

cluster_colors<- c(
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
  "20" = "#FDAE61",  # Malignant_Cells_20
  "21" = "#E66101",  # Astrocytes_21
  "22" = "#B71C1C",  # Malignant_Cells_22
  "23" = "#1B7837",  # Endothelial_Cells_23
  "24" = "#8E1515",  # Malignant_Cells_24
  "25" = "#B35806"   # Microglia_Macrophages_25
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


# ============================================================================
# Monocle3 拟时序分析
# 按照 Malignant_Cells 细分
# 以 Wildtype 为起点，分析细胞在时间轴上的轨迹变化
# ============================================================================

# 加载必需的包
library(Seurat)
library(monocle3)
library(dplyr)
library(ggplot2)
library(tidyr)
library(patchwork)
library(Matrix)

options(stringsAsFactors = FALSE)

# 设置输出目录
out_dir <- "outputs/NoGLIR/Glioma_Subtyping/NewAnno/newAnno_Monocle3_results"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

cat("\n========== Monocle3 拟时序分析 ==========\n")
cat("输出目录:", out_dir, "\n
")

# 1. 数据加载与预处理 ============================================================

cat("1. 加载 Seurat 对象...\n")

input_rds <- "outputs/NoGLIR/Glioma_Subtyping/NewAnno/NewAnno_glioma_subclustered.rds"
if (!file.exists(input_rds)) {
  stop("输入文件不存在: ", input_rds)
}

seurat_obj <- readRDS(input_rds)

# 必要字段检查
required_meta_cols <- c("group", "glioma_subcluster")
missing_cols <- setdiff(required_meta_cols, colnames(seurat_obj@meta.data))
if (length(missing_cols) > 0) {
  stop("Seurat meta.data 缺少以下字段: ", paste(missing_cols, collapse = ", "))
}

# 设置 cluster 信息
seurat_obj$seurat_clusters <- as.character(seurat_obj$RNA_snn_res.0.6)

# 定义顺序
time_points <- c("Wildtype", "CIN", "Treat", "Relapse")
seurat_obj$group <- factor(as.character(seurat_obj$group), levels = time_points)

# cluster 顺序
cluster_vals <- unique(as.character(seurat_obj$seurat_clusters))
if (all(grepl("^[0-9]+$", cluster_vals))) {
  cluster_order <- as.character(sort(as.numeric(cluster_vals)))
} else {
  cluster_order <- sort(cluster_vals)
}
seurat_obj$seurat_clusters <- factor(as.character(seurat_obj$seurat_clusters),
                                     levels = cluster_order)

cat("  总细胞数:", ncol(seurat_obj), "\n")
cat("  Cluster 数:", length(cluster_order), "\n")
cat("  时间点:", paste(time_points, collapse = " -> "), "\n")
cat("  各时间点细胞数:\n")
for (tp in time_points) {
  cat("    ", tp, ":", sum(seurat_obj$group == tp, na.rm = TRUE), "\n")
}
cat("\n")

# 2. 转换为 Monocle3 CDS 对象 ===================================================

cat("2. 转换为 Monocle3 CDS 对象...\n")

expression_matrix <- seurat_obj@assays$RNA@counts
cell_metadata     <- seurat_obj@meta.data
gene_metadata     <- data.frame(
  gene_short_name = rownames(expression_matrix),
  row.names       = rownames(expression_matrix)
)

cds <- new_cell_data_set(
  expression_data = expression_matrix,
  cell_metadata   = cell_metadata,
  gene_metadata   = gene_metadata
)

cat("  CDS 对象创建成功
")
cat("  细胞数:", ncol(cds), "\n")
cat("  基因数:", nrow(cds), "\n
")

# 3. 数据预处理 ==================================================================

cat("3. 数据预处理...\n")

cds <- preprocess_cds(cds, num_dim = 50, verbose = TRUE)

cat("  预处理完成
")

pdf(file.path(out_dir, "01_PCA_variance_explained.pdf"), width = 8, height = 6)
print(plot_pc_variance_explained(cds))
dev.off()

cat("  已保存: 01_PCA_variance_explained.pdf

")

# 4. 降维（UMAP）================================================================

cat("4. 降维分析（UMAP）...\n")

cds <- reduce_dimension(
  cds,
  reduction_method = "UMAP",
  preprocess_method = "PCA",
  verbose = TRUE
)

cat("  UMAP 降维完成
")

# 按 group 着色
p1 <- plot_cells(
  cds,
  color_cells_by = "group",
  label_cell_groups = FALSE,
  show_trajectory_graph = FALSE,
  cell_size = 0.5
) +
  scale_color_manual(values = group_colors, na.value = "grey80") +
  theme(legend.position = "right") +
  labs(title = "UMAP colored by Time Point")

# 按 cluster 着色
p2 <- plot_cells(
  cds,
  color_cells_by = "seurat_clusters",
  label_cell_groups = FALSE,
  show_trajectory_graph = FALSE,
  cell_size = 0.5
) +
  scale_color_manual(values = cluster_colors, na.value = "grey80") +
  theme(legend.position = "right") +
  labs(title = "UMAP colored by Cluster")

pdf(file.path(out_dir, "02_UMAP_by_group_and_cluster.pdf"), width = 14, height = 6)
print(p1 | p2)
dev.off()

cat("  已保存: 02_UMAP_by_group_and_cluster.pdf

")

# 5. 聚类（Monocle3 自己的聚类）=================================================

cat("5. Monocle3 聚类分析...\n")

cds <- cluster_cells(
  cds,
  reduction_method = "UMAP",
  resolution = 1e-3,
  verbose = TRUE
)

cat("  聚类完成
")

monocle_partitions <- monocle3::partitions(cds, reduction_method = "UMAP")
monocle_clusters   <- monocle3::clusters(cds, reduction_method = "UMAP")

cat("  Monocle3 分区数:", length(unique(monocle_partitions)), "\n")
cat("  Monocle3 cluster 数:", length(unique(monocle_clusters)), "\n")

# Monocle3 cluster 图
p3 <- plot_cells(
  cds,
  color_cells_by = "partition",
  label_cell_groups = FALSE,
  show_trajectory_graph = FALSE,
  cell_size = 0.5
) +
  labs(title = "Monocle3 Partitions")

p4 <- plot_cells(
  cds,
  color_cells_by = "cluster",
  label_cell_groups = FALSE,
  show_trajectory_graph = FALSE,
  cell_size = 0.5
) +
  labs(title = "Monocle3 Clusters")

pdf(file.path(out_dir, "03_Monocle3_clustering.pdf"), width = 14, height = 6)
print(p3 | p4)
dev.off()

cat("  已保存: 03_Monocle3_clustering.pdf

")

# 6. 学习轨迹图 ==================================================================

cat("6. 学习细胞轨迹...\n")

cds <- learn_graph(
  cds,
  use_partition = TRUE,
  verbose = TRUE
)

cat("  轨迹学习完成
")

p5 <- plot_cells(
  cds,
  color_cells_by = "group",
  label_groups_by_cluster = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE,
  label_roots = FALSE,
  cell_size = 0.5
) +
  scale_color_manual(values = group_colors, na.value = "grey80") +
  theme(legend.position = "right") +
  labs(title = "Trajectory colored by Time Point")

p6 <- plot_cells(
  cds,
  color_cells_by = "seurat_clusters",
  label_groups_by_cluster = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE,
  label_roots = FALSE,
  cell_size = 0.5
) +
  scale_color_manual(values = cluster_colors, na.value = "grey80") +
  theme(legend.position = "right") +
  labs(title = "Trajectory colored by Cluster")

pdf(file.path(out_dir, "04_trajectory_overview.pdf"), width = 14, height = 6)
print(p5 | p6)
dev.off()

cat("  已保存: 04_trajectory_overview.pdf

")

# 7. 设置拟时序起点（Wildtype）==================================================

cat("7. 设置拟时序起点（Wildtype）...\n")

wildtype_cells <- colnames(cds)[colData(cds)$group == "Wildtype"]
cat("  Wildtype 细胞数:", length(wildtype_cells), "\n")

if (length(wildtype_cells) == 0) {
  stop("未找到 group == 'Wildtype' 的细胞，无法设置拟时序起点。")
}

# Wildtype 的 UMAP 中心
wildtype_umap <- reducedDims(cds)$UMAP[wildtype_cells, , drop = FALSE]
wildtype_center <- colMeans(wildtype_umap)

cat("  Wildtype UMAP 中心坐标: (",
    round(wildtype_center[1], 2), ", ",
    round(wildtype_center[2], 2), ")\n", sep = "")

# 自动寻找 Wildtype 富集最多的 principal node
get_earliest_principal_node <- function(cds, root_cells) {
  if (is.null(principal_graph(cds)[["UMAP"]])) {
    stop("principal_graph(cds)[['UMAP']] 不存在，请确认已运行 learn_graph()。")
  }
  
  closest_vertex <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  if (is.null(closest_vertex)) {
    stop("pr_graph_cell_proj_closest_vertex 不存在。")
  }
  
  graph_node_names <- igraph::V(principal_graph(cds)[["UMAP"]])$name
  
  # 保证按 cds 细胞顺序
  closest_vertex <- closest_vertex[colnames(cds), , drop = FALSE]
  closest_vals <- as.character(closest_vertex[, 1])
  
  root_cell_idx <- which(colnames(cds) %in% root_cells)
  if (length(root_cell_idx) == 0) {
    stop("root_cells 未匹配到 cds 中的细胞。")
  }
  
  # 统计 Wildtype 对应最多的节点
  root_tab <- table(closest_vals[root_cell_idx])
  root_id <- names(which.max(root_tab))
  
  # 如果已经是 Y_xxx 形式，直接返回
  if (root_id %in% graph_node_names) {
    return(root_id)
  }
  
  # 如果是数字索引，则映射成真实节点名
  root_idx <- suppressWarnings(as.numeric(root_id))
  if (!is.na(root_idx) && root_idx >= 1 && root_idx <= length(graph_node_names)) {
    return(graph_node_names[root_idx])
  }
  
  stop("无法将 root 节点转换为 principal graph 的有效节点名。")
}

root_pr_node <- get_earliest_principal_node(cds, wildtype_cells)
cat("  自动选择的 root principal node:", root_pr_node, "\n")

cds <- order_cells(
  cds,
  reduction_method = "UMAP",
  root_pr_nodes = root_pr_node
)


cat("  拟时序排序完成
")

saveRDS(cds, file.path(out_dir, "new_anno_monocle3_cds_object.rds"))
save_monocle_objects(cds,out_dir)
cat("  已保存: monocle3_cds_object

")

# 8. 可视化拟时序结果 ============================================================

cat("8. 可视化拟时序结果...\n")

p7 <- plot_cells(
  cds,
  color_cells_by = "pseudotime",
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE,
  label_roots = FALSE,
  cell_size = 0.5
) +
  scale_color_viridis_c() +
  labs(title = "Pseudotime")

p8 <- plot_cells(
  cds,
  color_cells_by = "group",
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = TRUE,
  label_roots = FALSE,
  graph_label_size = 3,
  cell_size = 0.5
) +
  scale_color_manual(values = group_colors, na.value = "grey80") +
  labs(title = "Trajectory with Time Points")

pdf(file.path(out_dir, "05_pseudotime_visualization.pdf"), width = 14, height = 6)
print(p7 | p8)
dev.off()

cat("  已保存: 05_pseudotime_visualization.pdf
")

p9 <- plot_cells(
  cds,
  color_cells_by = "seurat_clusters",
  label_cell_groups = FALSE,
  label_leaves = TRUE,
  label_branch_points = TRUE,
  label_roots = TRUE,
  cell_size = 0.5
) +
  scale_color_manual(values = cluster_colors, na.value = "grey80") +
  labs(title = "Trajectory with Clusters")

pdf(file.path(out_dir, "05_pseudotime_by_cluster.pdf"), width = 10, height = 8)
print(p9)
dev.off()

cat("  已保存: 05_pseudotime_by_cluster.pdf

")

# 9. 拟时序统计分析 ==============================================================

cat("9. 拟时序统计分析...\n")

pseudotime_df <- data.frame(
  cell_id          = colnames(cds),
  pseudotime       = pseudotime(cds),
  group            = colData(cds)$group,
  cluster          = colData(cds)$seurat_clusters,
  partition        = monocle3::partitions(cds, reduction_method = "UMAP"),
  monocle_cluster  = monocle3::clusters(cds, reduction_method = "UMAP")
)

write.csv(
  pseudotime_df,
  file.path(out_dir, "06_pseudotime_data.csv"),
  row.names = FALSE
)

cat("  已保存: 06_pseudotime_data.csv
")

# 各时间点拟时序统计
pseudotime_summary <- pseudotime_df %>%
  group_by(group) %>%
  summarise(
    n_cells            = n(),
    mean_pseudotime    = mean(pseudotime, na.rm = TRUE),
    median_pseudotime  = median(pseudotime, na.rm = TRUE),
    sd_pseudotime      = sd(pseudotime, na.rm = TRUE),
    min_pseudotime     = min(pseudotime, na.rm = TRUE),
    max_pseudotime     = max(pseudotime, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(
  pseudotime_summary,
  file.path(out_dir, "06_pseudotime_summary_by_group.csv"),
  row.names = FALSE
)

cat("\n各时间点拟时序统计:\n")
print(pseudotime_summary)

# 各 cluster 拟时序统计
cluster_pseudotime_summary <- pseudotime_df %>%
  group_by(cluster) %>%
  summarise(
    n_cells            = n(),
    mean_pseudotime    = mean(pseudotime, na.rm = TRUE),
    median_pseudotime  = median(pseudotime, na.rm = TRUE),
    sd_pseudotime      = sd(pseudotime, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(mean_pseudotime)

write.csv(
  cluster_pseudotime_summary,
  file.path(out_dir, "06_pseudotime_summary_by_cluster.csv"),
  row.names = FALSE
)

cat("\n各 Cluster 拟时序统计（按平均拟时序排序）:\n")
print(head(cluster_pseudotime_summary, 10))
cat("\n")

# 10. 拟时序分布可视化 ===========================================================

cat("10. 拟时序分布可视化...\n")

# 小提琴图 - 按时间点
p10 <- ggplot(pseudotime_df, aes(x = group, y = pseudotime, fill = group)) +
  geom_violin(alpha = 0.7, na.rm = TRUE) +
  geom_boxplot(width = 0.2, alpha = 0.5, outlier.shape = NA, na.rm = TRUE) +
  scale_fill_manual(values = group_colors, na.value = "grey80") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none") +
  labs(x = "Time Point", y = "Pseudotime",
       title = "Pseudotime Distribution by Time Point")

ggsave(
  file.path(out_dir, "07_pseudotime_violin_by_group.pdf"),
  p10, width = 8, height = 6
)

cat("  已保存: 07_pseudotime_violin_by_group.pdf
")

# 密度图 - 按时间点
p11 <- ggplot(pseudotime_df, aes(x = pseudotime, fill = group)) +
  geom_density(alpha = 0.5, na.rm = TRUE) +
  scale_fill_manual(values = group_colors, na.value = "grey80") +
  theme_bw() +
  labs(x = "Pseudotime", y = "Density",
       title = "Pseudotime Density by Time Point",
       fill = "Time Point")

ggsave(
  file.path(out_dir, "07_pseudotime_density_by_group.pdf"),
  p11, width = 10, height = 6
)

cat("  已保存: 07_pseudotime_density_by_group.pdf
")

# 箱线图 - 按 cluster（前20个）
top_clusters <- head(as.character(cluster_pseudotime_summary$cluster), 20)

pseudotime_df_top <- pseudotime_df %>%
  mutate(cluster = as.character(cluster)) %>%
  filter(cluster %in% top_clusters) %>%
  mutate(cluster = factor(cluster, levels = top_clusters))

p12 <- ggplot(pseudotime_df_top, aes(x = cluster, y = pseudotime, fill = cluster)) +
  geom_boxplot(outlier.size = 0.5, na.rm = TRUE) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none") +
  scale_fill_manual(values = cluster_colors, na.value = "grey80") +
  labs(x = "Cluster", y = "Pseudotime",
       title = "Pseudotime Distribution by Cluster (Top 20)")

ggsave(
  file.path(out_dir, "07_pseudotime_boxplot_by_cluster.pdf"),
  p12, width = 12, height = 6
)

cat("  已保存: 07_pseudotime_boxplot_by_cluster.pdf

")

# 11. 拟时序相关基因分析 =========================================================

cat("11. 识别拟时序相关基因...\n")
cat("  运行 graph_test（这可能需要一些时间）...\n")

expressed_genes <- rownames(cds)[Matrix::rowSums(counts(cds)) > 10]
cat("  测试基因数:", length(expressed_genes), "\n")

pseudotime_genes <- graph_test(
  cds[expressed_genes, ],
  neighbor_graph = "principal_graph",
  cores = 4,
  verbose = TRUE
)

pseudotime_genes <- pseudotime_genes %>%
  arrange(q_value)

write.csv(
  pseudotime_genes,
  file.path(out_dir, "08_pseudotime_associated_genes.csv"),
  row.names = FALSE
)

cat("  已保存: 08_pseudotime_associated_genes.csv
")

sig_genes <- pseudotime_genes %>% filter(q_value < 0.05)
cat("  显著相关基因数 (q < 0.05):", nrow(sig_genes), "\n")

cat("\n  Top 20 拟时序相关基因:\n")
print(head(pseudotime_genes %>% select(gene_short_name, morans_I, q_value), 20))
cat("\n")

# 12. 可视化拟时序相关基因表达 ===================================================

cat("12. 可视化 Top 拟时序相关基因...\n")

top_genes <- head(pseudotime_genes$gene_short_name, 9)
top_genes <- top_genes[!is.na(top_genes)]
top_genes <- top_genes[top_genes %in% rownames(cds)]

if (length(top_genes) > 0) {
  pdf(file.path(out_dir, "09_top_genes_along_pseudotime.pdf"), width = 15, height = 10)
  print(
    plot_genes_in_pseudotime(
      cds[top_genes, ],
      color_cells_by = "group",
      min_expr = 0.5,
      ncol = 3
    )
  )
  dev.off()
  cat("  已保存: 09_top_genes_along_pseudotime.pdf
")
} else {
  cat("  跳过: 无可用于绘图的 top_genes
")
}

if (length(top_genes) >= 1) {
  genes_to_plot_umap <- top_genes[1:min(6, length(top_genes))]
  pdf(file.path(out_dir, "09_top_genes_on_UMAP.pdf"), width = 15, height = 10)
  print(
    plot_cells(
      cds,
      genes = genes_to_plot_umap,
      label_cell_groups = FALSE,
      show_trajectory_graph = FALSE,
      cell_size = 0.5
    )
  )
  dev.off()
  cat("  已保存: 09_top_genes_on_UMAP.pdf
")
}
cat("\n")

# 13. 分支点分析（如果存在分支）==================================================

cat("13. 分支点分析...\n")

branch_points <- NULL
if (!is.null(cds@principal_graph_aux$UMAP$branch_points)) {
  branch_points <- unique(cds@principal_graph_aux$UMAP$branch_points)
  branch_points <- branch_points[!is.na(branch_points)]
}

if (!is.null(branch_points) && length(branch_points) > 0) {
  cat("  检测到", length(branch_points), "个分支点
")
  
  cat("  识别分支相关基因...\n")
  branch_genes <- graph_test(
    cds[expressed_genes, ],
    neighbor_graph = "principal_graph",
    cores = 4,
    verbose = TRUE
  )
  
  branch_genes <- branch_genes %>% arrange(q_value)
  
  write.csv(
    branch_genes,
    file.path(out_dir, "10_branch_associated_genes.csv"),
    row.names = FALSE
  )
  
  cat("  已保存: 10_branch_associated_genes.csv
")
} else {
  cat("  未检测到明显的分支点
")
}
cat("\n")

# 14. 生成分析报告 ===============================================================

cat("14. 生成分析报告...\n")

sink(file.path(out_dir, "00_MONOCLE3_ANALYSIS_SUMMARY.txt"))

cat(strrep("=", 72), "\n")
cat("Monocle3 拟时序分析报告
")
cat("分析时间:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat(strrep("=", 72), "\n
")

cat("1. 数据概况
")
cat("   总细胞数:", ncol(cds), "\n")
cat("   总基因数:", nrow(cds), "\n")
cat("   Cluster 数:", length(cluster_order), "\n")
cat("   时间点:", paste(time_points, collapse = " -> "), "\n")
cat("   各时间点细胞数:\n")
for (tp in time_points) {
  cat("    ", tp, ":", sum(colData(cds)$group == tp, na.rm = TRUE), "\n")
}
cat("\n")

cat("2. Monocle3 聚类结果
")
cat("   分区数:", length(unique(monocle3::partitions(cds, reduction_method = "UMAP"))), "\n")
cat("   Cluster 数:", length(unique(monocle3::clusters(cds, reduction_method = "UMAP"))), "\n
")

cat("3. 拟时序分析
")
cat("   起点设置: Wildtype 时间点
")
cat("   Wildtype 细胞数:", length(wildtype_cells), "\n")
cat("   Root principal node:", root_pr_node, "\n")
cat("   拟时序范围:",
    round(min(pseudotime(cds), na.rm = TRUE), 2), "-",
    round(max(pseudotime(cds), na.rm = TRUE), 2), "\n
")

cat("4. 各时间点拟时序统计
")
print(pseudotime_summary)
cat("\n")

cat("5. 拟时序相关基因
")
cat("   测试基因数:", length(expressed_genes), "\n")
cat("   显著相关基因数 (q < 0.05):", nrow(sig_genes), "\n")
cat("   Top 10 基因:\n")
top10_genes <- head(pseudotime_genes, 10)
for (i in seq_len(nrow(top10_genes))) {
  cat(sprintf("     %d. %s (Moran's I = %.3f, q = %s)\n",
              i,
              top10_genes$gene_short_name[i],
              top10_genes$morans_I[i],
              format(top10_genes$q_value[i], scientific = TRUE, digits = 3)))
}
cat("\n")

cat("6. 分支点分析
")
if (!is.null(branch_points) && length(branch_points) > 0) {
  cat("   检测到分支点数:", length(branch_points), "\n")
} else {
  cat("   未检测到明显分支点
")
}
cat("\n")

cat("7. 输出文件说明
")
cat("   01_PCA_variance_explained.pdf: PCA 方差解释图
")
cat("   02_UMAP_by_group_and_cluster.pdf: UMAP 降维结果
")
cat("   03_Monocle3_clustering.pdf: Monocle3 聚类结果
")
cat("   04_trajectory_overview.pdf: 轨迹总览
")
cat("   05_pseudotime_visualization.pdf: 拟时序可视化
")
cat("   05_pseudotime_by_cluster.pdf: 按 cluster 显示拟时序
")
cat("   06_pseudotime_data.csv: 拟时序数据
")
cat("   06_pseudotime_summary_*.csv: 拟时序统计
")
cat("   07_pseudotime_*_by_*.pdf: 拟时序分布图
")
cat("   08_pseudotime_associated_genes.csv: 拟时序相关基因
")
cat("   09_top_genes_*.pdf: Top 基因表达可视化
")
cat("   10_branch_associated_genes.csv: 分支相关基因（如有）\n")
cat("   monocle3_cds_object.rds: Monocle3 CDS 对象

")

cat("8. 结果摘要
")
cat("   - 已使用 Wildtype 富集的 principal node 作为拟时序起点
")
cat("   - 各时间点拟时序分布请结合 06_*.csv 与 07_*.pdf 综合判断
")
cat("   - 共识别出", nrow(sig_genes), "个显著的拟时序相关基因
")
cat("   - 这些基因可能参与疾病进展和治疗响应过程

")

cat(strrep("=", 72), "\n")
cat("分析完成！所有结果已保存至:", out_dir, "\n")
cat(strrep("=", 72), "\n")

sink()

cat("  已保存: 00_MONOCLE3_ANALYSIS_SUMMARY.txt

")

# 15. 完成 ======================================================================

cat(strrep("=", 80), "\n", sep = "")
cat("Monocle3 拟时序分析完成！\n")
cat(strrep("=", 80), "\n", sep = "")
cat("所有结果已保存至:", out_dir, "\n
")
cat("关键输出:\n")
cat("  ✓ monocle3_cds_object.rds: Monocle3 对象（可重新加载）\n")
cat("  ✓ 拟时序可视化图（05_*.pdf）\n")
cat("  ✓ 拟时序数据和统计（06_*.csv）\n")
cat("  ✓ 拟时序相关基因（08_*.csv）\n")
cat("  ✓ 完整分析报告（00_*.txt）\n
")
cat("建议后续分析:\n")
cat("  1. 深入分析 Top 拟时序相关基因的功能
")
cat("  2. 比较不同 cluster 在拟时序上的分布差异
")
cat("  3. 结合差异表达分析，识别关键转换点
")
cat("  4. 进行基因集富集分析（GSEA）\n")
cat(strrep("=", 80), "\n
", sep = "")
