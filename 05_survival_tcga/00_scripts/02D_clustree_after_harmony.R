# ============================================================
# 02D_clustree_after_harmony.R
#
# 功能：
# 1. 读取 02C 输出的 Harmony base 对象
# 2. 固定 dims_harmony，扫描多个 resolution
# 3. 输出 clustree 图
# 4. 输出每个 resolution 的 UMAP、sample/copykat 汇总
# 5. 手动设定最终 final_resolution
# 6. 输出最终 UMAP、最终统计表
# 7. 保存最终对象
#
# 适配脚本：
#   02C_merge_harmony_paramscan.R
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
  library(patchwork)
})

# ============================================================
# 0. 参数设置
# ============================================================

proj_dir <- "R:/SY_IDHwtScRNA"

# ------------------------------------------------------------
# 从 02C 参数扫描结果中选定一个 dims_harmony

# ------------------------------------------------------------
dims_harmony <- 1:50
dims_tag <- paste0("d", max(dims_harmony))

# ------------------------------------------------------------
# clustree 扫描的 resolution 候选
# 建议比 02C 更系统一些
# ------------------------------------------------------------
resolution_grid <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0)

# ------------------------------------------------------------
# clustree 聚类列前缀
# Seurat 默认通常为 RNA_snn_res.
# ------------------------------------------------------------
cluster_prefix <- "RNA_snn_res."

# ------------------------------------------------------------
# 是否在保存 final 对象后删除 multires 中间对象，保持目录整洁
# TRUE  = 删除中间 multires RDS
# FALSE = 保留
# ------------------------------------------------------------
remove_multires_rds_after_final <- TRUE

# ------------------------------------------------------------
# copykat 配色（与 02C 保持兼容）
# ------------------------------------------------------------
ck_cols <- c(
  "aneuploid" = "#D73027",
  "diploid" = "#4575B4",
  "not.defined" = "grey70",
  "not_run_small_sample" = "#FDAE61",
  "copykat_failed" = "#984EA3",
  "prediction_missing" = "#A6D854",
  "prediction_no_cellnames" = "#FFD92F",
  "prediction_no_label" = "#E5C494",
  "prediction_unmatched" = "#B3B3B3"
)

# ============================================================
# 1. 路径设置
# ============================================================

rds_merged_dir <- file.path(proj_dir, "02_rds", "merged_objects")
result_cluster_dir <- file.path(proj_dir, "03_results", "clustering")
result_cnv_dir <- file.path(proj_dir, "03_results", "CNV")
result_table_dir <- file.path(proj_dir, "03_results", "tables")

paramscan_rds_dir <- file.path(rds_merged_dir, "02C_harmony_paramscan_rds")

# 02D 独立结果目录，避免污染主目录
clustree_dir <- file.path(result_cluster_dir, "02D_clustree_after_harmony", dims_tag)
clustree_table_dir <- file.path(result_table_dir, "02D_clustree_after_harmony", dims_tag)
clustree_rds_dir <- file.path(rds_merged_dir, "02D_clustree_after_harmony")

dir.create(rds_merged_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(result_cluster_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(result_cnv_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(result_table_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(clustree_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(clustree_table_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(clustree_rds_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 2. 读取 Harmony base 对象
# ============================================================

infile <- file.path(paramscan_rds_dir, "GBM_merged_singlet_after_harmony_base.rds")

if (!file.exists(infile)) {
  stop("找不到输入对象：", infile,
       "\n请先运行 02C_merge_harmony_paramscan.R")
}

seu <- readRDS(infile)

if (!"harmony" %in% names(seu@reductions)) {
  stop("对象中不存在 harmony reduction，请检查 02C 是否正常完成")
}

if (!"sample_id" %in% colnames(seu@meta.data)) {
  stop("对象中缺少 sample_id 列")
}

if (!"copykat.pred" %in% colnames(seu@meta.data)) {
  stop("对象中缺少 copykat.pred 列")
}

cat("读取对象成功
")
cat("细胞数：", ncol(seu), "\n")
cat("基因数：", nrow(seu), "\n")
cat("使用 dims_harmony：", paste(range(dims_harmony), collapse = ":"), "\n")

# copykat 因子与颜色兼容
seu$copykat.pred <- as.character(seu$copykat.pred)
seu$copykat.pred[is.na(seu$copykat.pred)] <- "not.defined"

copykat_levels <- c(
  "aneuploid",
  "diploid",
  "not.defined",
  "not_run_small_sample",
  "copykat_failed",
  "prediction_missing",
  "prediction_no_cellnames",
  "prediction_no_label",
  "prediction_unmatched"
)
extra_levels <- setdiff(unique(seu$copykat.pred), copykat_levels)
copykat_levels <- c(copykat_levels, extra_levels)
seu$copykat.pred <- factor(seu$copykat.pred, levels = copykat_levels)

# ============================================================
# 3. 固定 dims_harmony 后运行 UMAP + 多 resolution 聚类
# ============================================================

cat("\n=================================================\n")
cat("固定 dims 后开始运行 neighbors / UMAP / 多分辨率聚类...\n")
cat("=================================================\n")
print(resolution_grid)

# 先统一构图
seu <- FindNeighbors(
  seu,
  reduction = "harmony",
  dims = dims_harmony,
  verbose = FALSE
)

# 再统一跑一个基于当前 dims 的 UMAP
# 后续所有 resolution 共享这个 UMAP，便于直接对比
seu <- RunUMAP(
  seu,
  reduction = "harmony",
  dims = dims_harmony,
  verbose = FALSE
)

cluster_count_df <- data.frame()

for (res in resolution_grid) {
  cat("Running FindClusters, resolution = ", res, "\n", sep = "")
  
  seu <- FindClusters(
    seu,
    resolution = res,
    verbose = FALSE
  )
  
  cluster_col <- paste0(cluster_prefix, res)
  
  if (!cluster_col %in% colnames(seu@meta.data)) {
    stop("未找到聚类结果列：", cluster_col,
         "\n请检查 cluster_prefix 是否与当前 Seurat 版本一致")
  }
  
  n_cluster <- length(unique(seu@meta.data[[cluster_col]]))
  
  cluster_count_df <- rbind(
    cluster_count_df,
    data.frame(
      dims_tag = dims_tag,
      resolution = res,
      n_clusters = n_cluster,
      stringsAsFactors = FALSE
    )
  )
}

write.csv(
  cluster_count_df,
  file = file.path(clustree_table_dir, paste0("harmony_", dims_tag, "_resolution_cluster_counts.csv")),
  row.names = FALSE
)

# 保存多分辨率对象到 02D 专属目录
multires_rds <- file.path(clustree_rds_dir, paste0("GBM_merged_harmony_multires_", dims_tag, ".rds"))
saveRDS(seu, file = multires_rds)

# ============================================================
# 4. clustree + 各 resolution UMAP
# ============================================================

cat("\n=================================================\n")
cat("绘制 clustree 和各 resolution UMAP...\n")
cat("=================================================\n")

# ---- 4.1 clustree ----
p_tree <- clustree(
  seu@meta.data,
  prefix = cluster_prefix
)

ggsave(
  filename = file.path(clustree_dir, paste0("GBM_clustree_harmony_", dims_tag, ".png")),
  plot = p_tree,
  width = 10,
  height = 8
)

ggsave(
  filename = file.path(clustree_dir, paste0("GBM_clustree_harmony_", dims_tag, ".pdf")),
  plot = p_tree,
  width = 10,
  height = 8
)

# ---- 4.2 每个 resolution 的 UMAP ----
umap_plot_list <- list()

for (res in resolution_grid) {
  cluster_col <- paste0(cluster_prefix, res)
  
  p_res <- DimPlot(
    seu,
    reduction = "umap",
    group.by = cluster_col,
    label = TRUE,
    repel = TRUE
  ) + ggtitle(
    paste0(
      "Harmony UMAP | ", dims_tag,
      " | res = ", res,
      " | n = ", length(unique(seu@meta.data[[cluster_col]]))
    )
  )
  
  umap_plot_list[[as.character(res)]] <- p_res
  
  ggsave(
    filename = file.path(clustree_dir, paste0("GBM_Harmony_UMAP_", dims_tag, "_res_", gsub("\\.", "p", res), ".png")),
    plot = p_res,
    width = 7,
    height = 6
  )
}

# ---- 4.3 汇总大图 ----
p_umap_all <- wrap_plots(umap_plot_list, ncol = 2)

ggsave(
  filename = file.path(clustree_dir, paste0("GBM_Harmony_UMAP_all_resolutions_", dims_tag, ".png")),
  plot = p_umap_all,
  width = 14,
  height = 4 * ceiling(length(umap_plot_list) / 2)
)

ggsave(
  filename = file.path(clustree_dir, paste0("GBM_Harmony_UMAP_all_resolutions_", dims_tag, ".pdf")),
  plot = p_umap_all,
  width = 14,
  height = 4 * ceiling(length(umap_plot_list) / 2)
)

# ---- 4.4 每个 resolution 的 sample / copykat 汇总表 ----
for (res in resolution_grid) {
  cluster_col <- paste0(cluster_prefix, res)
  res_tag <- gsub("\\.", "p", as.character(res))
  
  cluster_sample_summary <- seu@meta.data %>%
    dplyr::select(sample_id, !!sym(cluster_col)) %>%
    dplyr::rename(cluster = !!sym(cluster_col)) %>%
    dplyr::group_by(cluster, sample_id) %>%
    dplyr::summarise(n_cells = dplyr::n(), .groups = "drop") %>%
    dplyr::group_by(cluster) %>%
    dplyr::mutate(prop_in_cluster = n_cells / sum(n_cells)) %>%
    dplyr::ungroup()
  
  write.csv(
    cluster_sample_summary,
    file = file.path(clustree_table_dir, paste0("cluster_by_sample_", dims_tag, "_res", res_tag, ".csv")),
    row.names = FALSE
  )
  
  cluster_copykat_summary <- seu@meta.data %>%
    dplyr::select(copykat.pred, !!sym(cluster_col)) %>%
    dplyr::rename(cluster = !!sym(cluster_col)) %>%
    dplyr::group_by(cluster, copykat.pred) %>%
    dplyr::summarise(n_cells = dplyr::n(), .groups = "drop") %>%
    dplyr::group_by(cluster) %>%
    dplyr::mutate(prop_in_cluster = n_cells / sum(n_cells)) %>%
    dplyr::ungroup()
  
  write.csv(
    cluster_copykat_summary,
    file = file.path(clustree_table_dir, paste0("cluster_by_copykat_", dims_tag, "_res", res_tag, ".csv")),
    row.names = FALSE
  )
}

cat("\n请先查看以下文件后，再决定 final_resolution：\n")
cat("1. ", file.path(clustree_dir, paste0("GBM_clustree_harmony_", dims_tag, ".png")), "\n", sep = "")
cat("2. ", file.path(clustree_dir, paste0("GBM_Harmony_UMAP_all_resolutions_", dims_tag, ".png")), "\n", sep = "")
cat("3. ", file.path(clustree_table_dir, paste0("harmony_", dims_tag, "_resolution_cluster_counts.csv")), "\n", sep = "")

# ============================================================
# 5. 设定最终 resolution
# ============================================================

final_resolution <- 0.4

final_cluster_col <- paste0(cluster_prefix, final_resolution)

if (!final_cluster_col %in% colnames(seu@meta.data)) {
  stop("找不到最终分群列：", final_cluster_col,
       "\n请确认 final_resolution 是否在 resolution_grid 中")
}

seu$final_clusters <- seu@meta.data[[final_cluster_col]]
Idents(seu) <- "final_clusters"

# 为后续兼容保留 seurat_clusters
seu$seurat_clusters <- seu$final_clusters

cat("\n=================================================\n")
cat("最终 resolution 设为：", final_resolution, "\n")
cat("最终 cluster 数：", length(unique(seu$final_clusters)), "\n")
cat("各 cluster 细胞数：\n")
print(table(seu$final_clusters))
cat("=================================================\n")

# ============================================================
# 6. 输出最终 UMAP
# ============================================================

final_tag <- paste0(dims_tag, "_res", gsub("\\.", "p", as.character(final_resolution)))

p_umap_cluster <- DimPlot(
  seu,
  reduction = "umap",
  group.by = "final_clusters",
  label = TRUE,
  repel = TRUE
) + ggtitle(paste0("Harmony UMAP by final clusters: ", final_tag))

ggsave(
  filename = file.path(clustree_dir, paste0("GBM_Harmony_UMAP_final_clusters_", final_tag, ".png")),
  plot = p_umap_cluster,
  width = 8,
  height = 6
)

ggsave(
  filename = file.path(clustree_dir, paste0("GBM_Harmony_UMAP_final_clusters_", final_tag, ".pdf")),
  plot = p_umap_cluster,
  width = 8,
  height = 6
)

p_umap_sample <- DimPlot(
  seu,
  reduction = "umap",
  group.by = "sample_id"
) + ggtitle(paste0("Harmony UMAP by sample: ", final_tag))

ggsave(
  filename = file.path(clustree_dir, paste0("GBM_Harmony_UMAP_final_by_sample_", final_tag, ".png")),
  plot = p_umap_sample,
  width = 8,
  height = 6
)

present_ck <- intersect(names(ck_cols), unique(as.character(seu$copykat.pred)))
ck_cols_use <- ck_cols[present_ck]

p_umap_copykat <- DimPlot(
  seu,
  reduction = "umap",
  group.by = "copykat.pred",
  cols = ck_cols_use
) + ggtitle(paste0("Harmony UMAP by copykat: ", final_tag))

ggsave(
  filename = file.path(result_cnv_dir, paste0("GBM_Harmony_UMAP_final_by_copykat_", final_tag, ".png")),
  plot = p_umap_copykat,
  width = 8,
  height = 6
)

# ============================================================
# 7. 最终统计表
# ============================================================

cluster_cnv_summary <- seu@meta.data %>%
  dplyr::select(sample_id, final_clusters, copykat.pred) %>%
  dplyr::group_by(final_clusters, copykat.pred) %>%
  dplyr::summarise(n_cells = dplyr::n(), .groups = "drop") %>%
  dplyr::group_by(final_clusters) %>%
  dplyr::mutate(prop = n_cells / sum(n_cells)) %>%
  dplyr::ungroup()

write.csv(
  cluster_cnv_summary,
  file = file.path(clustree_table_dir, paste0("final_cluster_by_copykat_summary_", final_tag, ".csv")),
  row.names = FALSE
)

sample_cluster_summary <- seu@meta.data %>%
  dplyr::select(sample_id, final_clusters) %>%
  dplyr::group_by(sample_id, final_clusters) %>%
  dplyr::summarise(n_cells = dplyr::n(), .groups = "drop") %>%
  dplyr::group_by(sample_id) %>%
  dplyr::mutate(prop = n_cells / sum(n_cells)) %>%
  dplyr::ungroup()

write.csv(
  sample_cluster_summary,
  file = file.path(clustree_table_dir, paste0("sample_by_final_cluster_summary_", final_tag, ".csv")),
  row.names = FALSE
)

sample_cnv_summary <- seu@meta.data %>%
  dplyr::select(sample_id, copykat.pred) %>%
  dplyr::group_by(sample_id, copykat.pred) %>%
  dplyr::summarise(n_cells = dplyr::n(), .groups = "drop") %>%
  dplyr::group_by(sample_id) %>%
  dplyr::mutate(prop = n_cells / sum(n_cells)) %>%
  dplyr::ungroup()

write.csv(
  sample_cnv_summary,
  file = file.path(clustree_table_dir, paste0("sample_by_copykat_summary_", final_tag, ".csv")),
  row.names = FALSE
)

cluster_sample_summary <- seu@meta.data %>%
  dplyr::select(sample_id, final_clusters) %>%
  dplyr::group_by(final_clusters, sample_id) %>%
  dplyr::summarise(n_cells = dplyr::n(), .groups = "drop") %>%
  dplyr::group_by(final_clusters) %>%
  dplyr::mutate(prop = n_cells / sum(n_cells)) %>%
  dplyr::ungroup()

write.csv(
  cluster_sample_summary,
  file = file.path(clustree_table_dir, paste0("final_cluster_by_sample_summary_", final_tag, ".csv")),
  row.names = FALSE
)

cluster_sizes_final <- as.data.frame(table(seu$final_clusters), stringsAsFactors = FALSE)
colnames(cluster_sizes_final) <- c("final_cluster", "n_cells")
cluster_sizes_final$prop <- cluster_sizes_final$n_cells / sum(cluster_sizes_final$n_cells)

write.csv(
  cluster_sizes_final,
  file = file.path(clustree_table_dir, paste0("final_cluster_sizes_", final_tag, ".csv")),
  row.names = FALSE
)

# ============================================================
# 8. 保存最终对象
# ============================================================

# 只把最终对象放到 merged_objects 主目录，避免主目录堆满中间对象
final_rds_main <- file.path(rds_merged_dir, paste0("GBM_merged_singlet_harmony_final_", final_tag, ".rds"))
saveRDS(seu, file = final_rds_main)

# 同时在 02D 专属目录备份一个
final_rds_backup <- file.path(clustree_rds_dir, paste0("GBM_merged_harmony_final_", final_tag, ".rds"))
saveRDS(seu, file = final_rds_backup)

# 如需保持项目更干净，可删除 multires 中间对象
if (remove_multires_rds_after_final && file.exists(multires_rds)) {
  file.remove(multires_rds)
  cat("已删除中间 multires 对象：", multires_rds, "\n")
}

cat("\n============================================================\n")
cat("02D_clustree_after_harmony.R 运行完成！\n")
cat("dims_harmony：", paste(range(dims_harmony), collapse = ":"), "\n")
cat("最终 resolution：", final_resolution, "\n")
cat("最终对象：", final_rds_main, "\n")
cat("clustree结果目录：", clustree_dir, "\n")
cat("统计表目录：", clustree_table_dir, "\n")
cat("============================================================\n")
