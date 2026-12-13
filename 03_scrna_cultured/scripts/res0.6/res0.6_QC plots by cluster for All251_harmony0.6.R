############################################################
## QC plots by cluster for All251_harmony0.6
############################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
  library(patchwork)
})

set.seed(123)

############################################################
## 0. 读取数据
############################################################

All251_harmony0.6 <- readRDS("resource/All251_harmony0.6.rds")

DefaultAssay(All251_harmony0.6) <- "RNA"

All251_harmony0.6$time <- factor(
  All251_harmony0.6$time,
  levels = c("WT", "CIN", "Treat", "Relapse")
)

############################################################
## 1. 设置 cluster 列
############################################################

if ("RNA_snn_res.0.6" %in% colnames(All251_harmony0.6@meta.data)) {
  cluster_col <- "RNA_snn_res.0.6"
} else if ("seurat_clusters" %in% colnames(All251_harmony0.6@meta.data)) {
  cluster_col <- "seurat_clusters"
} else {
  stop("metadata 中找不到 RNA_snn_res.0.6 或 seurat_clusters")
}

All251_harmony0.6@meta.data[[cluster_col]] <- factor(
  All251_harmony0.6@meta.data[[cluster_col]],
  levels = sort(
    unique(as.character(All251_harmony0.6@meta.data[[cluster_col]]))
  )
)

cat("Using cluster column:", cluster_col, "\n")
print(table(All251_harmony0.6@meta.data[[cluster_col]]))

############################################################
## 2. 检查并计算 QC 指标
############################################################

## nFeature_RNA 和 nCount_RNA 通常 Seurat 已经自带
if (!"nFeature_RNA" %in% colnames(All251_harmony0.6@meta.data)) {
  All251_harmony0.6$nFeature_RNA <- Matrix::colSums(
    GetAssayData(All251_harmony0.6, assay = "RNA", slot = "counts") > 0
  )
}

if (!"nCount_RNA" %in% colnames(All251_harmony0.6@meta.data)) {
  All251_harmony0.6$nCount_RNA <- Matrix::colSums(
    GetAssayData(All251_harmony0.6, assay = "RNA", slot = "counts")
  )
}

## percent.mt 线粒体比例
## 人源数据通常是 ^MT-
## 如果你是小鼠数据，改成 ^mt-
if (!"percent.mt" %in% colnames(All251_harmony0.6@meta.data)) {
  All251_harmony0.6[["percent.mt"]] <- PercentageFeatureSet(
    All251_harmony0.6,
    pattern = "^MT-",
    assay = "RNA"
  )
}

## 可选：核糖体比例
if (!"percent.ribo" %in% colnames(All251_harmony0.6@meta.data)) {
  All251_harmony0.6[["percent.ribo"]] <- PercentageFeatureSet(
    All251_harmony0.6,
    pattern = "^RP[SL]",
    assay = "RNA"
  )
}

## 可选：血红蛋白基因比例，胶质瘤细胞系一般不重要
if (!"percent.hb" %in% colnames(All251_harmony0.6@meta.data)) {
  All251_harmony0.6[["percent.hb"]] <- PercentageFeatureSet(
    All251_harmony0.6,
    pattern = "^HB[^(P)]",
    assay = "RNA"
  )
}

qc_features <- c(
  "nFeature_RNA",
  "nCount_RNA",
  "percent.mt",
  "percent.ribo",
  "percent.hb"
)

############################################################
## 3. 新建输出目录
############################################################

outdir <- "outputs/res0.6/qc_by_cluster"

dir_list <- c(
  outdir,
  file.path(outdir, "01_violin"),
  file.path(outdir, "02_boxplot"),
  file.path(outdir, "03_scatter"),
  file.path(outdir, "04_density"),
  file.path(outdir, "05_summary_table"),
  file.path(outdir, "06_by_time")
)

for (d in dir_list) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

############################################################
## 4. 提取 metadata
############################################################

qc_df <- All251_harmony0.6@meta.data %>%
  tibble::rownames_to_column("cell") %>%
  dplyr::select(
    cell,
    all_of(cluster_col),
    time,
    all_of(qc_features)
  )

colnames(qc_df)[colnames(qc_df) == cluster_col] <- "cluster"

qc_df$cluster <- factor(
  qc_df$cluster,
  levels = sort(unique(as.character(qc_df$cluster)))
)

write.csv(
  qc_df,
  file = file.path(outdir, "05_summary_table", "cell_qc_metadata_by_cluster.csv"),
  row.names = FALSE
)

############################################################
## 5. 每个 cluster 的 QC 汇总表
############################################################

qc_summary_cluster <- qc_df %>%
  group_by(cluster) %>%
  summarise(
    n_cells = n(),
    
    median_nFeature_RNA = median(nFeature_RNA, na.rm = TRUE),
    mean_nFeature_RNA   = mean(nFeature_RNA, na.rm = TRUE),
    q05_nFeature_RNA    = quantile(nFeature_RNA, 0.05, na.rm = TRUE),
    q95_nFeature_RNA    = quantile(nFeature_RNA, 0.95, na.rm = TRUE),
    
    median_nCount_RNA = median(nCount_RNA, na.rm = TRUE),
    mean_nCount_RNA   = mean(nCount_RNA, na.rm = TRUE),
    q05_nCount_RNA    = quantile(nCount_RNA, 0.05, na.rm = TRUE),
    q95_nCount_RNA    = quantile(nCount_RNA, 0.95, na.rm = TRUE),
    
    median_percent_mt = median(percent.mt, na.rm = TRUE),
    mean_percent_mt   = mean(percent.mt, na.rm = TRUE),
    q05_percent_mt    = quantile(percent.mt, 0.05, na.rm = TRUE),
    q95_percent_mt    = quantile(percent.mt, 0.95, na.rm = TRUE),
    
    median_percent_ribo = median(percent.ribo, na.rm = TRUE),
    mean_percent_ribo   = mean(percent.ribo, na.rm = TRUE),
    
    median_percent_hb = median(percent.hb, na.rm = TRUE),
    mean_percent_hb   = mean(percent.hb, na.rm = TRUE),
    
    .groups = "drop"
  )

write.csv(
  qc_summary_cluster,
  file = file.path(outdir, "05_summary_table", "qc_summary_by_cluster.csv"),
  row.names = FALSE
)

print(qc_summary_cluster)

############################################################
## 6. Seurat VlnPlot: 每个 cluster 的 QC 小提琴图
############################################################

p_vln <- VlnPlot(
  All251_harmony0.6,
  features = qc_features,
  group.by = cluster_col,
  pt.size = 0,
  ncol = 3
) &
  theme_classic(base_size = 13) &
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(
  filename = file.path(outdir, "01_violin", "QC_violin_by_cluster.pdf"),
  plot = p_vln,
  width = 14,
  height = 9
)

ggsave(
  filename = file.path(outdir, "01_violin", "QC_violin_by_cluster.png"),
  plot = p_vln,
  width = 14,
  height = 9,
  dpi = 300
)

############################################################
## 7. ggplot 版小提琴图，更适合细调
############################################################

qc_long <- qc_df %>%
  pivot_longer(
    cols = all_of(qc_features),
    names_to = "QC_metric",
    values_to = "value"
  )

p_vln_gg <- ggplot(qc_long, aes(x = cluster, y = value, fill = cluster)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.2) +
  geom_boxplot(width = 0.12, outlier.size = 0.1, linewidth = 0.2, fill = "white") +
  facet_wrap(~ QC_metric, scales = "free_y", ncol = 3) +
  theme_classic(base_size = 13) +
  labs(
    x = "Cluster",
    y = "QC value",
    title = "QC metrics by cluster"
  ) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_rect(fill = "grey90", color = NA)
  )

ggsave(
  filename = file.path(outdir, "01_violin", "QC_violin_boxplot_by_cluster_ggplot.pdf"),
  plot = p_vln_gg,
  width = 14,
  height = 8
)

ggsave(
  filename = file.path(outdir, "01_violin", "QC_violin_boxplot_by_cluster_ggplot.png"),
  plot = p_vln_gg,
  width = 14,
  height = 8,
  dpi = 300
)

############################################################
## 8. 单独输出每个 QC 指标的小提琴图
############################################################

for (feature in qc_features) {
  
  p <- ggplot(qc_df, aes(x = cluster, y = .data[[feature]], fill = cluster)) +
    geom_violin(scale = "width", trim = TRUE, linewidth = 0.2) +
    geom_boxplot(width = 0.12, outlier.size = 0.1, linewidth = 0.2, fill = "white") +
    theme_classic(base_size = 14) +
    labs(
      x = "Cluster",
      y = feature,
      title = paste0(feature, " by cluster")
    ) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  
  ggsave(
    filename = file.path(outdir, "01_violin", paste0(feature, "_by_cluster.pdf")),
    plot = p,
    width = 8,
    height = 5
  )
  
  ggsave(
    filename = file.path(outdir, "01_violin", paste0(feature, "_by_cluster.png")),
    plot = p,
    width = 8,
    height = 5,
    dpi = 300
  )
}

############################################################
## 9. Boxplot：每个 cluster 的 QC
############################################################

p_box <- ggplot(qc_long, aes(x = cluster, y = value, fill = cluster)) +
  geom_boxplot(outlier.size = 0.15, linewidth = 0.25) +
  facet_wrap(~ QC_metric, scales = "free_y", ncol = 3) +
  theme_classic(base_size = 13) +
  labs(
    x = "Cluster",
    y = "QC value",
    title = "QC boxplots by cluster"
  ) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_rect(fill = "grey90", color = NA)
  )

ggsave(
  filename = file.path(outdir, "02_boxplot", "QC_boxplot_by_cluster.pdf"),
  plot = p_box,
  width = 14,
  height = 8
)

ggsave(
  filename = file.path(outdir, "02_boxplot", "QC_boxplot_by_cluster.png"),
  plot = p_box,
  width = 14,
  height = 8,
  dpi = 300
)

############################################################
## 10. Scatter plot: nCount vs nFeature，按 cluster 着色
############################################################

p_scatter_cluster <- ggplot(
  qc_df,
  aes(x = nCount_RNA, y = nFeature_RNA, color = cluster)
) +
  geom_point(size = 0.25, alpha = 0.5) +
  scale_x_log10(labels = comma) +
  scale_y_log10(labels = comma) +
  theme_classic(base_size = 14) +
  labs(
    x = "nCount_RNA, log10",
    y = "nFeature_RNA, log10",
    color = "Cluster",
    title = "nCount_RNA vs nFeature_RNA colored by cluster"
  )

ggsave(
  filename = file.path(outdir, "03_scatter", "nCount_vs_nFeature_colored_by_cluster.pdf"),
  plot = p_scatter_cluster,
  width = 7,
  height = 6
)

ggsave(
  filename = file.path(outdir, "03_scatter", "nCount_vs_nFeature_colored_by_cluster.png"),
  plot = p_scatter_cluster,
  width = 7,
  height = 6,
  dpi = 300
)

############################################################
## 11. Scatter plot: percent.mt vs nFeature，按 cluster 着色
############################################################

p_scatter_mt <- ggplot(
  qc_df,
  aes(x = nFeature_RNA, y = percent.mt, color = cluster)
) +
  geom_point(size = 0.25, alpha = 0.5) +
  scale_x_log10(labels = comma) +
  theme_classic(base_size = 14) +
  labs(
    x = "nFeature_RNA, log10",
    y = "percent.mt",
    color = "Cluster",
    title = "percent.mt vs nFeature_RNA colored by cluster"
  )

ggsave(
  filename = file.path(outdir, "03_scatter", "percent_mt_vs_nFeature_colored_by_cluster.pdf"),
  plot = p_scatter_mt,
  width = 7,
  height = 6
)

ggsave(
  filename = file.path(outdir, "03_scatter", "percent_mt_vs_nFeature_colored_by_cluster.png"),
  plot = p_scatter_mt,
  width = 7,
  height = 6,
  dpi = 300
)

############################################################
## 12. 每个 cluster 单独分面的 scatter
############################################################

p_scatter_facet <- ggplot(
  qc_df,
  aes(x = nCount_RNA, y = nFeature_RNA)
) +
  geom_point(size = 0.2, alpha = 0.45, color = "black") +
  scale_x_log10(labels = comma) +
  scale_y_log10(labels = comma) +
  facet_wrap(~ cluster, ncol = 5) +
  theme_classic(base_size = 12) +
  labs(
    x = "nCount_RNA, log10",
    y = "nFeature_RNA, log10",
    title = "nCount_RNA vs nFeature_RNA in each cluster"
  ) +
  theme(
    strip.background = element_rect(fill = "grey90", color = NA)
  )

ggsave(
  filename = file.path(outdir, "03_scatter", "nCount_vs_nFeature_facet_by_cluster.pdf"),
  plot = p_scatter_facet,
  width = 14,
  height = 8
)

ggsave(
  filename = file.path(outdir, "03_scatter", "nCount_vs_nFeature_facet_by_cluster.png"),
  plot = p_scatter_facet,
  width = 14,
  height = 8,
  dpi = 300
)

############################################################
## 13. Density plot：每个 cluster 的 QC 分布
############################################################

p_density <- ggplot(qc_long, aes(x = value, color = cluster, fill = cluster)) +
  geom_density(alpha = 0.15, linewidth = 0.4) +
  facet_wrap(~ QC_metric, scales = "free", ncol = 3) +
  theme_classic(base_size = 13) +
  labs(
    x = "QC value",
    y = "Density",
    color = "Cluster",
    fill = "Cluster",
    title = "QC density distribution by cluster"
  ) +
  theme(
    strip.background = element_rect(fill = "grey90", color = NA)
  )

ggsave(
  filename = file.path(outdir, "04_density", "QC_density_by_cluster.pdf"),
  plot = p_density,
  width = 14,
  height = 8
)

ggsave(
  filename = file.path(outdir, "04_density", "QC_density_by_cluster.png"),
  plot = p_density,
  width = 14,
  height = 8,
  dpi = 300
)

############################################################
## 14. 各时间点内，每个 cluster 的 QC 小提琴图
############################################################

qc_long_time <- qc_df %>%
  pivot_longer(
    cols = all_of(c("nFeature_RNA", "nCount_RNA", "percent.mt")),
    names_to = "QC_metric",
    values_to = "value"
  )

p_qc_time_cluster <- ggplot(
  qc_long_time,
  aes(x = cluster, y = value, fill = cluster)
) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.15) +
  geom_boxplot(width = 0.1, outlier.size = 0.05, linewidth = 0.15, fill = "white") +
  facet_grid(QC_metric ~ time, scales = "free_y") +
  theme_classic(base_size = 12) +
  labs(
    x = "Cluster",
    y = "QC value",
    title = "QC metrics by cluster in each time point"
  ) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_rect(fill = "grey90", color = NA)
  )

ggsave(
  filename = file.path(outdir, "06_by_time", "QC_violin_by_cluster_each_time.pdf"),
  plot = p_qc_time_cluster,
  width = 18,
  height = 10
)

ggsave(
  filename = file.path(outdir, "06_by_time", "QC_violin_by_cluster_each_time.png"),
  plot = p_qc_time_cluster,
  width = 18,
  height = 10,
  dpi = 300
)

############################################################
## 15. 各时间点内，每个 cluster 的 QC 汇总表
############################################################

qc_summary_time_cluster <- qc_df %>%
  group_by(time, cluster) %>%
  summarise(
    n_cells = n(),
    
    median_nFeature_RNA = median(nFeature_RNA, na.rm = TRUE),
    mean_nFeature_RNA   = mean(nFeature_RNA, na.rm = TRUE),
    
    median_nCount_RNA = median(nCount_RNA, na.rm = TRUE),
    mean_nCount_RNA   = mean(nCount_RNA, na.rm = TRUE),
    
    median_percent_mt = median(percent.mt, na.rm = TRUE),
    mean_percent_mt   = mean(percent.mt, na.rm = TRUE),
    
    median_percent_ribo = median(percent.ribo, na.rm = TRUE),
    mean_percent_ribo   = mean(percent.ribo, na.rm = TRUE),
    
    .groups = "drop"
  )

write.csv(
  qc_summary_time_cluster,
  file = file.path(outdir, "05_summary_table", "qc_summary_by_time_and_cluster.csv"),
  row.names = FALSE
)

############################################################
## 16. 保存带 QC 指标的对象
############################################################

saveRDS(
  All251_harmony0.6,
  file = file.path(outdir, "All251_harmony0.6_with_QC_metrics.rds")
)

cat("\nQC plot analysis finished.\n")
cat("Results saved to:\n")
cat(outdir, "\n")
