# ============================================================
# 03C_malignant_recluster.R
#
# 功能：
# 1. 读取 03B 输出的清理后注释对象
# 2. 根据 celltype_manual 提取恶性细胞
# 3. 不重新 Harmony，直接使用原有降维结果
# 4. 生成 clustertree，辅助人工选择最终分群
# 5. 输出 UMAP、tree、marker、统计表
# 6. 保存恶性重聚类对象
# ============================================================

rm(list = ls())
gc()

options(stringsAsFactors = FALSE)
set.seed(1234)

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(clustree)
})

# ============================================================
# 0. 参数设置
# ============================================================

proj_dir <- "R:/SY_IDHwtScRNA"

# 从 celltype_manual 中哪些标签视为恶性细胞
malignant_labels <- c("malignant")

# 聚类参数
dims_use <- 1:30
resolutions_use <- c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1)
final_res <- 0.6

# ============================================================
# 1. 路径设置
# ============================================================

rds_annotation_dir <- file.path(proj_dir, "02_rds", "annotation_objects")
rds_merged_dir <- file.path(proj_dir, "02_rds", "merged_objects")

result_malignant_dir <- file.path(proj_dir, "03_results", "malignant_recluster")
result_table_dir <- file.path(proj_dir, "03_results", "tables")

dir.create(result_malignant_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(result_table_dir, showWarnings = FALSE, recursive = TRUE)

seu_file <- file.path(rds_merged_dir, "GBM_merged_singlet_harmony_annotated_clean.rds")

if (!file.exists(seu_file)) {
  stop("找不到清理后的注释对象：", seu_file)
}

# ============================================================
# 2. 读取对象
# ============================================================

seu <- readRDS(seu_file)

if (!"celltype_manual" %in% colnames(seu@meta.data)) {
  stop("对象中缺少 celltype_manual")
}
if (!"sample_id" %in% colnames(seu@meta.data)) {
  stop("对象中缺少 sample_id")
}

# ============================================================
# 3. 提取恶性细胞
# ============================================================

malignant_cells <- rownames(seu@meta.data)[seu$celltype_manual %in% malignant_labels]

if (length(malignant_cells) == 0) {
  stop("未提取到恶性细胞，请检查 malignant_labels")
}

seu_mal <- subset(seu, cells = malignant_cells)

cat("恶性细胞数：", ncol(seu_mal), "\n")
cat("样本数：", length(unique(seu_mal$sample_id)), "\n")

# ============================================================
# 4. 直接使用原对象已有的 PCA/Harmony 结果
# ============================================================

if (!"harmony" %in% Reductions(seu_mal)) {
  stop("对象中没有 harmony 降维结果，无法继续；请确认 03B 输出对象保留了 harmony")
}

# ============================================================
# 5. 多分辨率聚类
# ============================================================

seu_mal <- FindNeighbors(
  seu_mal,
  reduction = "harmony",
  dims = dims_use,
  verbose = FALSE
)

for (res in resolutions_use) {
  seu_mal <- FindClusters(
    seu_mal,
    resolution = res,
    verbose = FALSE
  )
}

# 统一当前默认聚类分辨率
final_cluster_col <- paste0("RNA_snn_res.", final_res)

if (!final_cluster_col %in% colnames(seu_mal@meta.data)) {
  stop("未找到最终分辨率列：", final_cluster_col)
}

seu_mal$malignant_subcluster <- as.character(seu_mal@meta.data[[final_cluster_col]])
Idents(seu_mal) <- "malignant_subcluster"

# ============================================================
# 6. clustree
# ============================================================

cluster_cols <- paste0("RNA_snn_res.", resolutions_use)
cluster_cols <- cluster_cols[cluster_cols %in% colnames(seu_mal@meta.data)]

p_tree <- clustree(
  seu_mal,
  prefix = "RNA_snn_res."
)

ggsave(
  filename = file.path(result_malignant_dir, "clustree_malignant.png"),
  plot = p_tree,
  width = 12,
  height = 8
)

# ============================================================
# 7. UMAP
# ============================================================

if (!"umap" %in% Reductions(seu_mal)) {
  seu_mal <- RunUMAP(
    seu_mal,
    reduction = "harmony",
    dims = dims_use,
    verbose = FALSE
  )
}

p_subcluster <- DimPlot(
  seu_mal,
  reduction = "umap",
  group.by = "malignant_subcluster",
  label = TRUE,
  repel = TRUE
) + ggtitle(paste0("Malignant subclusters (res = ", final_res, ")"))

ggsave(
  filename = file.path(result_malignant_dir, "UMAP_malignant_subclusters.png"),
  plot = p_subcluster,
  width = 8,
  height = 6
)

p_sample <- DimPlot(
  seu_mal,
  reduction = "umap",
  group.by = "sample_id"
) + ggtitle("Malignant cells by sample")

ggsave(
  filename = file.path(result_malignant_dir, "UMAP_malignant_by_sample.png"),
  plot = p_sample,
  width = 8,
  height = 6
)

# ============================================================
# 8. marker分析
# ============================================================

markers_malignant <- FindAllMarkers(
  object = seu_mal,
  only.pos = TRUE,
  min.pct = 0.1,
  logfc.threshold = 0.25
)

write.csv(
  markers_malignant,
  file = file.path(result_table_dir, "malignant_subcluster_markers.csv"),
  row.names = FALSE
)

top10_markers <- markers_malignant %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10) %>%
  ungroup()

write.csv(
  top10_markers,
  file = file.path(result_table_dir, "malignant_subcluster_top10_markers.csv"),
  row.names = FALSE
)

# ============================================================
# 9. 统计表
# ============================================================

malignant_subcluster_summary <- seu_mal@meta.data %>%
  group_by(malignant_subcluster) %>%
  summarise(
    n_cells = n(),
    n_samples = n_distinct(sample_id),
    prop = n_cells / nrow(seu_mal@meta.data),
    .groups = "drop"
  )

write.csv(
  malignant_subcluster_summary,
  file = file.path(result_table_dir, "malignant_subcluster_summary.csv"),
  row.names = FALSE
)

# ============================================================
# 10. 保存对象
# ============================================================

saveRDS(
  seu_mal,
  file = file.path(result_malignant_dir, "GBM_malignant_reclustered.rds")
)

saveRDS(
  seu_mal,
  file = file.path(rds_merged_dir, "GBM_malignant_reclustered.rds")
)

cat("\n============================================================\n")
cat("03C_malignant_recluster.R 运行完成！\n")
cat("已生成：\n")
cat("- clustree 图
")
cat("- 恶性亚群 UMAP 图
")
cat("- marker 表
")
cat("- 统计表
")
cat("下一步：人工根据 clustree 选定最终分群
")
cat("============================================================\n")
