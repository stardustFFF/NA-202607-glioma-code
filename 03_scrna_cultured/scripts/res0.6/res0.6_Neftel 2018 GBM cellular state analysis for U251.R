############################################################
## Neftel 2018 GBM cellular state analysis for U251
## Object: All251_harmony0.6
## Output: outputs/res0.6/neftel2018
############################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ComplexHeatmap)
  library(circlize)
  library(RColorBrewer)
  library(grid)
  library(scales)
  library(patchwork)
})

set.seed(123)

############################################################
## 0. 读取数据并设置基础信息
############################################################

All251_harmony0.6 <- readRDS("resource/All251_harmony0.6.rds")

DefaultAssay(All251_harmony0.6) <- "RNA"

All251_harmony0.6$time <- factor(
  All251_harmony0.6$time,
  levels = c("WT", "CIN", "Treat", "Relapse")
)

if ("RNA_snn_res.0.6" %in% colnames(All251_harmony0.6@meta.data)) {
  cluster_col <- "RNA_snn_res.0.6"
} else if ("seurat_clusters" %in% colnames(All251_harmony0.6@meta.data)) {
  cluster_col <- "seurat_clusters"
} else {
  stop("metadata 中找不到 RNA_snn_res.0.6 或 seurat_clusters")
}

All251_harmony0.6@meta.data[[cluster_col]] <- factor(
  All251_harmony0.6@meta.data[[cluster_col]],
  levels = sort(unique(as.character(All251_harmony0.6@meta.data[[cluster_col]])))
)

cat("Using cluster column:", cluster_col, "\n")
cat("Cluster table:\n")
print(table(All251_harmony0.6@meta.data[[cluster_col]]))

cat("Time table:\n")
print(table(All251_harmony0.6$time))


############################################################
## 1. 新建输出目录
############################################################

outdir <- "outputs/res0.6/neftel2018"

dir_list <- c(
  outdir,
  file.path(outdir, "00_logs"),
  file.path(outdir, "01_marker_check"),
  file.path(outdir, "02_metadata"),
  file.path(outdir, "03_umap"),
  file.path(outdir, "04_score_plots"),
  file.path(outdir, "05_proportion"),
  file.path(outdir, "06_neftel_distribution"),
  file.path(outdir, "07_heatmap"),
  file.path(outdir, "08_rds")
)

for (d in dir_list) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

cat("Output directory:\n")
cat(outdir, "\n")


############################################################
## 2. Neftel 2018 GBM cellular state markers
############################################################

neftel2018_markers <- list(
  AC_like = c(
    "APOE", "ALDOC", "SLC1A3", "GFAP", "AQP4",
    "SPARCL1", "HOPX", "GJA1", "SOX9", "CST3",
    "CLU", "SLC1A2", "FABP7", "MT3", "HEPN1"
  ),
  
  OPC_like = c(
    "PDGFRA", "CSPG4", "OLIG1", "OLIG2", "BCAN",
    "SOX10", "NKX2-2", "TNR", "PLLP", "OMG",
    "PTPRZ1", "VCAN", "LHFPL3", "GPR17"
  ),
  
  NPC_like = c(
    "DLL3", "SOX4", "SOX11", "DCX", "TUBB3",
    "STMN2", "CD24", "HES6", "NEUROD1", "ASCL1",
    "MAP2", "ELAVL4", "SYN1", "NHLH1"
  ),
  
  MES_like = c(
    "CD44", "CHI3L1", "VIM", "ANXA2", "LGALS1",
    "SERPINE1", "TIMP1", "CCL2", "C1S", "C1R",
    "LYZ", "NAMPT", "WWTR1", "TAGLN2", "EMP3",
    "ITGA5", "FN1", "TNFAIP6"
  )
)

state_order <- c("AC_like", "OPC_like", "NPC_like", "MES_like")

state_colors <- c(
  AC_like  = "#4DBBD5",
  OPC_like = "#00A087",
  NPC_like = "#3C5488",
  MES_like = "#E64B35"
)

time_colors <- c(
  WT      = "#4DBBD5",
  CIN     = "#00A087",
  Treat   = "#EFC000",
  Relapse = "#E64B35"
)


############################################################
## 3. 检查 marker 是否存在
############################################################

all_genes <- rownames(All251_harmony0.6)

neftel2018_markers_use <- lapply(neftel2018_markers, function(x) {
  intersect(x, all_genes)
})

neftel2018_markers_missing <- lapply(neftel2018_markers, function(x) {
  setdiff(x, all_genes)
})

marker_check_df <- bind_rows(lapply(names(neftel2018_markers), function(state) {
  data.frame(
    State = state,
    Marker = neftel2018_markers[[state]],
    Present = neftel2018_markers[[state]] %in% all_genes,
    stringsAsFactors = FALSE
  )
}))

marker_summary_df <- data.frame(
  State = names(neftel2018_markers),
  N_total = sapply(neftel2018_markers, length),
  N_present = sapply(neftel2018_markers_use, length),
  N_missing = sapply(neftel2018_markers_missing, length)
)

write.csv(
  marker_check_df,
  file = file.path(outdir, "01_marker_check", "neftel2018_marker_check.csv"),
  row.names = FALSE
)

write.csv(
  marker_summary_df,
  file = file.path(outdir, "01_marker_check", "neftel2018_marker_summary.csv"),
  row.names = FALSE
)

cat("Marker summary:\n")
print(marker_summary_df)

if (any(marker_summary_df$N_present < 3)) {
  warning("有 Neftel 状态可用 marker 少于 3 个，请检查基因名是否为人类大写 gene symbol。")
}


############################################################
## 4. AddModuleScore 计算 Neftel 2018 score
############################################################

All251_harmony0.6 <- AddModuleScore(
  object = All251_harmony0.6,
  features = neftel2018_markers_use,
  name = "Neftel2018",
  assay = "RNA"
)

score_cols_old <- paste0("Neftel2018", seq_along(neftel2018_markers_use))
score_cols_new <- paste0(names(neftel2018_markers_use), "_score")

idx <- match(score_cols_old, colnames(All251_harmony0.6@meta.data))

if (any(is.na(idx))) {
  stop("AddModuleScore 生成的 Neftel2018 score 列没有找到。")
}

colnames(All251_harmony0.6@meta.data)[idx] <- score_cols_new

cat("Score columns:\n")
print(score_cols_new)


############################################################
## 5. 根据最高 score 定义 Neftel 状态
############################################################

score_mat <- as.matrix(
  All251_harmony0.6@meta.data[, score_cols_new, drop = FALSE]
)

max_score <- apply(score_mat, 1, max)
second_score <- apply(score_mat, 1, function(x) sort(x, decreasing = TRUE)[2])
delta_score <- max_score - second_score

state_call <- colnames(score_mat)[max.col(score_mat, ties.method = "first")]
state_call <- gsub("_score", "", state_call)

All251_harmony0.6$Neftel2018_state <- factor(
  state_call,
  levels = state_order
)

All251_harmony0.6$Neftel2018_max_score <- max_score
All251_harmony0.6$Neftel2018_delta_score <- delta_score

delta_cutoff <- 0.05

state_strict <- as.character(All251_harmony0.6$Neftel2018_state)
state_strict[All251_harmony0.6$Neftel2018_delta_score < delta_cutoff] <- "Ambiguous"

All251_harmony0.6$Neftel2018_state_strict <- factor(
  state_strict,
  levels = c(state_order, "Ambiguous")
)

cat("Neftel state table:\n")
print(table(All251_harmony0.6$Neftel2018_state))

cat("Neftel strict state table:\n")
print(table(All251_harmony0.6$Neftel2018_state_strict))


############################################################
## 6. 构建类似 Neftel 图 F 的二维坐标
############################################################

## x 轴：MES-like 相对 AC-like
## y 轴：NPC-like 相对 OPC-like
## 这里使用 AddModuleScore 后的分数差值。
## 差值越大，越偏向前者：
## x > 0: MES-like; x < 0: AC-like
## y > 0: NPC-like; y < 0: OPC-like

All251_harmony0.6$Neftel2018_x_MES_vs_AC <- 
  All251_harmony0.6$MES_like_score - All251_harmony0.6$AC_like_score

All251_harmony0.6$Neftel2018_y_NPC_vs_OPC <- 
  All251_harmony0.6$NPC_like_score - All251_harmony0.6$OPC_like_score

## 可选：为了画图更像论文，对 x/y 做 z-score
All251_harmony0.6$Neftel2018_x_z <- as.numeric(
  scale(All251_harmony0.6$Neftel2018_x_MES_vs_AC)
)

All251_harmony0.6$Neftel2018_y_z <- as.numeric(
  scale(All251_harmony0.6$Neftel2018_y_NPC_vs_OPC)
)

distribution_df <- All251_harmony0.6@meta.data %>%
  tibble::rownames_to_column("cell") %>%
  select(
    cell,
    time,
    all_of(cluster_col),
    Neftel2018_state,
    Neftel2018_state_strict,
    AC_like_score,
    OPC_like_score,
    NPC_like_score,
    MES_like_score,
    Neftel2018_x_MES_vs_AC,
    Neftel2018_y_NPC_vs_OPC,
    Neftel2018_x_z,
    Neftel2018_y_z,
    Neftel2018_delta_score
  )

colnames(distribution_df)[colnames(distribution_df) == cluster_col] <- "cluster"

write.csv(
  distribution_df,
  file = file.path(outdir, "06_neftel_distribution", "neftel2018_distribution_coordinates.csv"),
  row.names = FALSE
)


############################################################
## 7. 保存 metadata 和 RDS
############################################################

write.csv(
  All251_harmony0.6@meta.data,
  file = file.path(outdir, "02_metadata", "metadata_with_neftel2018_scores.csv"),
  row.names = TRUE
)

saveRDS(
  All251_harmony0.6,
  file = file.path(outdir, "08_rds", "All251_harmony0.6_with_neftel2018.rds")
)


############################################################
## 8. UMAP 图
############################################################

if ("umap" %in% names(All251_harmony0.6@reductions)) {
  
  p_umap_state <- DimPlot(
    All251_harmony0.6,
    reduction = "umap",
    group.by = "Neftel2018_state",
    cols = state_colors,
    label = TRUE,
    repel = TRUE
  ) +
    ggtitle("Neftel 2018 states") +
    theme_classic(base_size = 14)
  
  ggsave(
    file.path(outdir, "03_umap", "UMAP_Neftel2018_state.pdf"),
    p_umap_state,
    width = 7,
    height = 6
  )
  
  ggsave(
    file.path(outdir, "03_umap", "UMAP_Neftel2018_state.png"),
    p_umap_state,
    width = 7,
    height = 6,
    dpi = 300
  )
  
  p_umap_time <- DimPlot(
    All251_harmony0.6,
    reduction = "umap",
    group.by = "Neftel2018_state",
    split.by = "time",
    cols = state_colors,
    ncol = 4
  ) +
    ggtitle("Neftel 2018 states by time") +
    theme_classic(base_size = 14)
  
  ggsave(
    file.path(outdir, "03_umap", "UMAP_Neftel2018_state_by_time.pdf"),
    p_umap_time,
    width = 16,
    height = 5
  )
  
  ggsave(
    file.path(outdir, "03_umap", "UMAP_Neftel2018_state_by_time.png"),
    p_umap_time,
    width = 16,
    height = 5,
    dpi = 300
  )
  
  p_umap_cluster <- DimPlot(
    All251_harmony0.6,
    reduction = "umap",
    group.by = cluster_col,
    label = TRUE,
    repel = TRUE
  ) +
    ggtitle("Clusters, resolution 0.6") +
    theme_classic(base_size = 14)
  
  ggsave(
    file.path(outdir, "03_umap", "UMAP_clusters_res0.6.pdf"),
    p_umap_cluster,
    width = 7,
    height = 6
  )
  
  ggsave(
    file.path(outdir, "03_umap", "UMAP_clusters_res0.6.png"),
    p_umap_cluster,
    width = 7,
    height = 6,
    dpi = 300
  )
  
} else {
  warning("对象中没有 umap reduction，跳过 UMAP 绘图。")
}


############################################################
## 9. Neftel score 在四个时间点的分布
############################################################

score_long <- All251_harmony0.6@meta.data %>%
  select(time, all_of(score_cols_new)) %>%
  pivot_longer(
    cols = all_of(score_cols_new),
    names_to = "State",
    values_to = "Score"
  ) %>%
  mutate(
    State = gsub("_score", "", State),
    State = factor(State, levels = state_order)
  )

write.csv(
  score_long,
  file = file.path(outdir, "04_score_plots", "neftel2018_score_long.csv"),
  row.names = FALSE
)

p_score_violin <- ggplot(score_long, aes(x = time, y = Score, fill = time)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.2) +
  geom_boxplot(width = 0.12, outlier.size = 0.1, linewidth = 0.2) +
  facet_wrap(~ State, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = time_colors, drop = FALSE) +
  theme_classic(base_size = 14) +
  labs(
    x = "Time",
    y = "Neftel 2018 module score",
    title = "Neftel 2018 scores across time points"
  ) +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "grey90", color = NA)
  )

ggsave(
  file.path(outdir, "04_score_plots", "Neftel2018_score_violin_by_time.pdf"),
  p_score_violin,
  width = 14,
  height = 5
)

ggsave(
  file.path(outdir, "04_score_plots", "Neftel2018_score_violin_by_time.png"),
  p_score_violin,
  width = 14,
  height = 5,
  dpi = 300
)


############################################################
## 10. 四个时间点 Neftel 状态比例
############################################################

prop_df <- All251_harmony0.6@meta.data %>%
  group_by(time, Neftel2018_state) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(time) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

write.csv(
  prop_df,
  file = file.path(outdir, "05_proportion", "Neftel2018_state_proportion_by_time.csv"),
  row.names = FALSE
)

p_prop_time <- ggplot(prop_df, aes(x = time, y = prop, fill = Neftel2018_state)) +
  geom_bar(stat = "identity", width = 0.75, color = "black", linewidth = 0.2) +
  scale_fill_manual(values = state_colors, drop = FALSE) +
  scale_y_continuous(labels = percent_format()) +
  theme_classic(base_size = 14) +
  labs(
    x = "Time",
    y = "Cell proportion",
    fill = "Neftel state",
    title = "Neftel 2018 state proportion across time points"
  )

ggsave(
  file.path(outdir, "05_proportion", "Neftel2018_state_proportion_by_time.pdf"),
  p_prop_time,
  width = 7,
  height = 5
)

ggsave(
  file.path(outdir, "05_proportion", "Neftel2018_state_proportion_by_time.png"),
  p_prop_time,
  width = 7,
  height = 5,
  dpi = 300
)

count_df <- All251_harmony0.6@meta.data %>%
  group_by(time, Neftel2018_state) %>%
  summarise(n = n(), .groups = "drop")

p_count_time <- ggplot(count_df, aes(x = time, y = n, fill = Neftel2018_state)) +
  geom_bar(stat = "identity", width = 0.75, color = "black", linewidth = 0.2) +
  scale_fill_manual(values = state_colors, drop = FALSE) +
  theme_classic(base_size = 14) +
  labs(
    x = "Time",
    y = "Cell number",
    fill = "Neftel state",
    title = "Neftel 2018 state cell numbers across time points"
  )

ggsave(
  file.path(outdir, "05_proportion", "Neftel2018_state_cell_number_by_time.pdf"),
  p_count_time,
  width = 7,
  height = 5
)

ggsave(
  file.path(outdir, "05_proportion", "Neftel2018_state_cell_number_by_time.png"),
  p_count_time,
  width = 7,
  height = 5,
  dpi = 300
)


############################################################
## 11. 每个 cluster 的 Neftel 状态比例
############################################################

cluster_prop_df <- All251_harmony0.6@meta.data %>%
  group_by(.data[[cluster_col]], Neftel2018_state) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(.data[[cluster_col]]) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

colnames(cluster_prop_df)[1] <- "cluster"

write.csv(
  cluster_prop_df,
  file = file.path(outdir, "05_proportion", "Neftel2018_state_proportion_by_cluster.csv"),
  row.names = FALSE
)

p_prop_cluster <- ggplot(cluster_prop_df, aes(x = cluster, y = prop, fill = Neftel2018_state)) +
  geom_bar(stat = "identity", width = 0.75, color = "black", linewidth = 0.2) +
  scale_fill_manual(values = state_colors, drop = FALSE) +
  scale_y_continuous(labels = percent_format()) +
  theme_classic(base_size = 14) +
  labs(
    x = "Cluster",
    y = "Cell proportion",
    fill = "Neftel state",
    title = "Neftel 2018 state proportion in each cluster"
  )

ggsave(
  file.path(outdir, "05_proportion", "Neftel2018_state_proportion_by_cluster.pdf"),
  p_prop_cluster,
  width = 9,
  height = 5
)

ggsave(
  file.path(outdir, "05_proportion", "Neftel2018_state_proportion_by_cluster.png"),
  p_prop_cluster,
  width = 9,
  height = 5,
  dpi = 300
)


############################################################
## 12. 类似 Neftel 图 F 的二维分布图
############################################################

## 使用 z-score 后的 x/y，使图形尺度更容易看。
## x > 0: MES-like enriched
## x < 0: AC-like enriched
## y > 0: NPC-like enriched
## y < 0: OPC-like enriched

plot_df <- distribution_df %>%
  mutate(
    time = factor(time, levels = c("WT", "CIN", "Treat", "Relapse")),
    Neftel2018_state = factor(Neftel2018_state, levels = state_order),
    cluster = factor(cluster)
  )

x_lim <- max(abs(plot_df$Neftel2018_x_z), na.rm = TRUE)
y_lim <- max(abs(plot_df$Neftel2018_y_z), na.rm = TRUE)

x_lim <- ceiling(min(x_lim, quantile(abs(plot_df$Neftel2018_x_z), 0.995, na.rm = TRUE)))
y_lim <- ceiling(min(y_lim, quantile(abs(plot_df$Neftel2018_y_z), 0.995, na.rm = TRUE)))

if (!is.finite(x_lim) || x_lim < 1) x_lim <- 3
if (!is.finite(y_lim) || y_lim < 1) y_lim <- 3

base_neftel_distribution_theme <- theme_classic(base_size = 14) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    strip.background = element_rect(fill = "grey90", color = NA),
    strip.text = element_text(face = "bold"),
    legend.position = "right"
  )

############################################################
## 12.1 总体二维分布图：颜色显示 Neftel 状态
############################################################

p_dist_state_all <- ggplot(
  plot_df,
  aes(x = Neftel2018_x_z, y = Neftel2018_y_z, color = Neftel2018_state)
) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey40", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey40", linewidth = 0.4) +
  geom_point(size = 0.25, alpha = 0.65) +
  scale_color_manual(values = state_colors, drop = FALSE) +
  coord_cartesian(xlim = c(-x_lim, x_lim), ylim = c(-y_lim, y_lim)) +
  annotate("text", x = -x_lim * 0.65, y = -y_lim * 0.88, label = "AC-like", size = 5) +
  annotate("text", x =  x_lim * 0.65, y = -y_lim * 0.88, label = "MES-like", size = 5) +
  annotate("text", x = -x_lim * 0.82, y =  y_lim * 0.65, label = "OPC-like", size = 5, angle = 90) +
  annotate("text", x =  x_lim * 0.82, y =  y_lim * 0.65, label = "NPC-like", size = 5, angle = 90) +
  labs(
    x = "Relative meta-module score: MES-like vs AC-like",
    y = "Relative meta-module score: NPC-like vs OPC-like",
    color = "Cell type/state",
    title = "Neftel-like cellular state distribution"
  ) +
  base_neftel_distribution_theme

ggsave(
  file.path(outdir, "06_neftel_distribution", "Neftel2018_distribution_all_cells_colored_by_state.pdf"),
  p_dist_state_all,
  width = 7,
  height = 6
)

ggsave(
  file.path(outdir, "06_neftel_distribution", "Neftel2018_distribution_all_cells_colored_by_state.png"),
  p_dist_state_all,
  width = 7,
  height = 6,
  dpi = 300
)


############################################################
## 12.2 各时间点二维分布图：颜色显示细胞类型/状态
############################################################

p_dist_state_time <- ggplot(
  plot_df,
  aes(x = Neftel2018_x_z, y = Neftel2018_y_z, color = Neftel2018_state)
) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey40", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey40", linewidth = 0.4) +
  geom_point(size = 0.18, alpha = 0.65) +
  scale_color_manual(values = state_colors, drop = FALSE) +
  coord_cartesian(xlim = c(-x_lim, x_lim), ylim = c(-y_lim, y_lim)) +
  facet_wrap(~ time, ncol = 4) +
  annotate("text", x = -x_lim * 0.65, y = -y_lim * 0.88, label = "AC-like", size = 3.5) +
  annotate("text", x =  x_lim * 0.65, y = -y_lim * 0.88, label = "MES-like", size = 3.5) +
  annotate("text", x = -x_lim * 0.85, y =  y_lim * 0.60, label = "OPC-like", size = 3.5, angle = 90) +
  annotate("text", x =  x_lim * 0.85, y =  y_lim * 0.60, label = "NPC-like", size = 3.5, angle = 90) +
  labs(
    x = "Relative meta-module score: MES-like vs AC-like",
    y = "Relative meta-module score: NPC-like vs OPC-like",
    color = "Cell type/state",
    title = "Neftel-like cellular state distribution across time points"
  ) +
  base_neftel_distribution_theme

ggsave(
  file.path(outdir, "06_neftel_distribution", "Neftel2018_distribution_by_time_colored_by_state.pdf"),
  p_dist_state_time,
  width = 16,
  height = 5
)

ggsave(
  file.path(outdir, "06_neftel_distribution", "Neftel2018_distribution_by_time_colored_by_state.png"),
  p_dist_state_time,
  width = 16,
  height = 5,
  dpi = 300
)


############################################################
## 12.3 各时间点二维分布图：颜色显示 cluster
############################################################

cluster_levels <- levels(plot_df$cluster)
cluster_palette <- setNames(
  colorRampPalette(brewer.pal(12, "Paired"))(length(cluster_levels)),
  cluster_levels
)

p_dist_cluster_time <- ggplot(
  plot_df,
  aes(x = Neftel2018_x_z, y = Neftel2018_y_z, color = cluster)
) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey40", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey40", linewidth = 0.4) +
  geom_point(size = 0.18, alpha = 0.65) +
  scale_color_manual(values = cluster_palette, drop = FALSE) +
  coord_cartesian(xlim = c(-x_lim, x_lim), ylim = c(-y_lim, y_lim)) +
  facet_wrap(~ time, ncol = 4) +
  annotate("text", x = -x_lim * 0.65, y = -y_lim * 0.88, label = "AC-like", size = 3.5) +
  annotate("text", x =  x_lim * 0.65, y = -y_lim * 0.88, label = "MES-like", size = 3.5) +
  annotate("text", x = -x_lim * 0.85, y =  y_lim * 0.60, label = "OPC-like", size = 3.5, angle = 90) +
  annotate("text", x =  x_lim * 0.85, y =  y_lim * 0.60, label = "NPC-like", size = 3.5, angle = 90) +
  labs(
    x = "Relative meta-module score: MES-like vs AC-like",
    y = "Relative meta-module score: NPC-like vs OPC-like",
    color = "Cluster",
    title = "Neftel-like cellular state distribution across time points, colored by cluster"
  ) +
  base_neftel_distribution_theme +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1), ncol = 1))

ggsave(
  file.path(outdir, "06_neftel_distribution", "Neftel2018_distribution_by_time_colored_by_cluster.pdf"),
  p_dist_cluster_time,
  width = 17,
  height = 5.5
)

ggsave(
  file.path(outdir, "06_neftel_distribution", "Neftel2018_distribution_by_time_colored_by_cluster.png"),
  p_dist_cluster_time,
  width = 17,
  height = 5.5,
  dpi = 300
)


############################################################
## 12.4 各时间点二维分布图：颜色显示 time
############################################################

p_dist_time <- ggplot(
  plot_df,
  aes(x = Neftel2018_x_z, y = Neftel2018_y_z, color = time)
) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey40", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey40", linewidth = 0.4) +
  geom_point(size = 0.22, alpha = 0.55) +
  scale_color_manual(values = time_colors, drop = FALSE) +
  coord_cartesian(xlim = c(-x_lim, x_lim), ylim = c(-y_lim, y_lim)) +
  annotate("text", x = -x_lim * 0.65, y = -y_lim * 0.88, label = "AC-like", size = 5) +
  annotate("text", x =  x_lim * 0.65, y = -y_lim * 0.88, label = "MES-like", size = 5) +
  annotate("text", x = -x_lim * 0.82, y =  y_lim * 0.65, label = "OPC-like", size = 5, angle = 90) +
  annotate("text", x =  x_lim * 0.82, y =  y_lim * 0.65, label = "NPC-like", size = 5, angle = 90) +
  labs(
    x = "Relative meta-module score: MES-like vs AC-like",
    y = "Relative meta-module score: NPC-like vs OPC-like",
    color = "Time",
    title = "Neftel-like cellular state distribution colored by time"
  ) +
  base_neftel_distribution_theme

ggsave(
  file.path(outdir, "06_neftel_distribution", "Neftel2018_distribution_all_cells_colored_by_time.pdf"),
  p_dist_time,
  width = 7,
  height = 6
)

ggsave(
  file.path(outdir, "06_neftel_distribution", "Neftel2018_distribution_all_cells_colored_by_time.png"),
  p_dist_time,
  width = 7,
  height = 6,
  dpi = 300
)


############################################################
## 13. cluster 平均 Neftel score 热图
############################################################

cluster_score_df <- All251_harmony0.6@meta.data %>%
  group_by(.data[[cluster_col]]) %>%
  summarise(
    AC_like_score = mean(AC_like_score, na.rm = TRUE),
    OPC_like_score = mean(OPC_like_score, na.rm = TRUE),
    NPC_like_score = mean(NPC_like_score, na.rm = TRUE),
    MES_like_score = mean(MES_like_score, na.rm = TRUE),
    .groups = "drop"
  )

colnames(cluster_score_df)[1] <- "cluster"

write.csv(
  cluster_score_df,
  file = file.path(outdir, "07_heatmap", "cluster_average_neftel2018_scores.csv"),
  row.names = FALSE
)

cluster_score_mat <- as.data.frame(cluster_score_df)
rownames(cluster_score_mat) <- cluster_score_mat$cluster
cluster_score_mat$cluster <- NULL
cluster_score_mat <- as.matrix(cluster_score_mat)

cluster_score_mat_z <- t(scale(t(cluster_score_mat)))
cluster_score_mat_z[is.na(cluster_score_mat_z)] <- 0

pdf(
  file.path(outdir, "07_heatmap", "cluster_average_neftel2018_score_heatmap.pdf"),
  width = 6,
  height = 6
)

Heatmap(
  cluster_score_mat_z,
  name = "z-score",
  col = colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B")),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_title = "Cluster",
  column_title = "Neftel 2018 score",
  rect_gp = gpar(col = "white", lwd = 0.5)
)

dev.off()

png(
  file.path(outdir, "07_heatmap", "cluster_average_neftel2018_score_heatmap.png"),
  width = 1800,
  height = 1800,
  res = 300
)

Heatmap(
  cluster_score_mat_z,
  name = "z-score",
  col = colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B")),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_title = "Cluster",
  column_title = "Neftel 2018 score",
  rect_gp = gpar(col = "white", lwd = 0.5)
)

dev.off()


############################################################
## 14. marker 表达 DotPlot
############################################################

marker_features <- unique(unlist(neftel2018_markers_use))
marker_features <- marker_features[marker_features %in% rownames(All251_harmony0.6)]

p_dot_state <- DotPlot(
  All251_harmony0.6,
  features = marker_features,
  group.by = "Neftel2018_state"
) +
  RotatedAxis() +
  theme_classic(base_size = 12) +
  labs(title = "Neftel 2018 marker expression by state")

ggsave(
  file.path(outdir, "07_heatmap", "DotPlot_Neftel2018_markers_by_state.pdf"),
  p_dot_state,
  width = 16,
  height = 5
)

ggsave(
  file.path(outdir, "07_heatmap", "DotPlot_Neftel2018_markers_by_state.png"),
  p_dot_state,
  width = 16,
  height = 5,
  dpi = 300
)

p_dot_cluster <- DotPlot(
  All251_harmony0.6,
  features = marker_features,
  group.by = cluster_col
) +
  RotatedAxis() +
  theme_classic(base_size = 12) +
  labs(title = "Neftel 2018 marker expression by cluster")

ggsave(
  file.path(outdir, "07_heatmap", "DotPlot_Neftel2018_markers_by_cluster.pdf"),
  p_dot_cluster,
  width = 18,
  height = 6
)

ggsave(
  file.path(outdir, "07_heatmap", "DotPlot_Neftel2018_markers_by_cluster.png"),
  p_dot_cluster,
  width = 18,
  height = 6,
  dpi = 300
)


############################################################
## 15. marker 平均表达热图：cluster 层面
############################################################

avg_expr <- AverageExpression(
  All251_harmony0.6,
  features = marker_features,
  group.by = cluster_col,
  assays = "RNA",
  slot = "data"
)$RNA

avg_expr <- avg_expr[marker_features, , drop = FALSE]

avg_expr_z <- t(scale(t(as.matrix(avg_expr))))
avg_expr_z[is.na(avg_expr_z)] <- 0

gene_state <- data.frame(
  gene = unlist(neftel2018_markers_use),
  state = rep(names(neftel2018_markers_use), lengths(neftel2018_markers_use))
)

gene_state <- gene_state[!duplicated(gene_state$gene), ]
gene_state <- gene_state[match(rownames(avg_expr_z), gene_state$gene), ]

row_ha <- rowAnnotation(
  State = gene_state$state,
  col = list(State = state_colors),
  annotation_width = unit(4, "mm")
)

pdf(
  file.path(outdir, "07_heatmap", "cluster_average_neftel2018_marker_expression_heatmap.pdf"),
  width = 8,
  height = 10
)

Heatmap(
  avg_expr_z,
  name = "z-score",
  col = colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B")),
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  left_annotation = row_ha,
  row_names_gp = gpar(fontsize = 7),
  column_title = "Cluster average marker expression",
  rect_gp = gpar(col = "white", lwd = 0.3)
)

dev.off()

png(
  file.path(outdir, "07_heatmap", "cluster_average_neftel2018_marker_expression_heatmap.png"),
  width = 2400,
  height = 3000,
  res = 300
)

Heatmap(
  avg_expr_z,
  name = "z-score",
  col = colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B")),
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  left_annotation = row_ha,
  row_names_gp = gpar(fontsize = 7),
  column_title = "Cluster average marker expression",
  rect_gp = gpar(col = "white", lwd = 0.3)
)

dev.off()


############################################################
## 16. 卡方检验：time 和 Neftel 状态是否相关
############################################################

tab_time_state <- table(
  All251_harmony0.6$time,
  All251_harmony0.6$Neftel2018_state
)

chi_res <- chisq.test(tab_time_state)

capture.output(
  {
    cat("Table: time x Neftel2018_state
")
    print(tab_time_state)
    cat("\nChi-square test:\n")
    print(chi_res)
  },
  file = file.path(outdir, "00_logs", "chisq_test_time_vs_neftel2018_state.txt")
)


############################################################
## 17. 保存 sessionInfo 和分析说明
############################################################

capture.output(
  sessionInfo(),
  file = file.path(outdir, "00_logs", "sessionInfo.txt")
)

analysis_note <- c(
  "Neftel 2018 GBM cellular state analysis for U251 cell line.",
  "",
  "Input object:",
  "resource/All251_harmony0.6.rds",
  "",
  "Output directory:",
  outdir,
  "",
  "Time order:",
  "WT, CIN, Treat, Relapse",
  "",
  "Neftel states:",
  "AC_like, OPC_like, NPC_like, MES_like",
  "",
  "Distribution plot coordinates:",
  "x = MES_like_score - AC_like_score",
  "y = NPC_like_score - OPC_like_score",
  "x and y were also z-scored for visualization.",
  "",
  "Interpretation:",
  "x > 0 means MES-like tendency; x < 0 means AC-like tendency.",
  "y > 0 means NPC-like tendency; y < 0 means OPC-like tendency."
)

writeLines(
  analysis_note,
  con = file.path(outdir, "00_logs", "analysis_note.txt")
)

cat("\nAnalysis finished successfully.\n")
cat("Results saved to:\n")
cat(outdir, "\n")
