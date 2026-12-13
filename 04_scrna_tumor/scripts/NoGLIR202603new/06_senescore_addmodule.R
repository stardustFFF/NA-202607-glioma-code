# ============================================================
# Glioma malignant subclusters AddModuleScore analysis
# 目录整理版 / 修正版
# ============================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(future)
  library(scales)
})

# ============================================================
# 1. 参数与输出目录
# ============================================================

input_rds <- "outputs/NoGLIR/Glioma_Subtyping/glioma_subclustered.rds"

geneset_file <- "outputs/harmony/AddModuleScore_boxplot/geneset_mouse_conversion_summary.csv"

# 注意：这里去掉了原来路径里的空格
out_base <- "outputs/NoGLIR/Glioma_Subtyping/AddModuleScore_senescorePlot"

dir_boxplot <- file.path(out_base, "Boxplot")
dir_composition <- file.path(out_base, "Composition")
dir_dotplot <- file.path(out_base, "DotPlot")
dir_featureplot <- file.path(out_base, "FeaturePlot")
dir_vlnplot <- file.path(out_base, "VlnPlot")

dir_vec <- c(
  out_base,
  dir_boxplot,
  dir_composition,
  dir_dotplot,
  dir_featureplot,
  dir_vlnplot
)

invisible(
  lapply(
    dir_vec,
    dir.create,
    recursive = TRUE,
    showWarnings = FALSE
  )
)

cluster_levels <- c("0", "3", "7", "22", "24")

# ============================================================
# 2. 配色
# ============================================================

cluster_colors <- c(
  "0"  = "#F46D6B", "1"  = "#FEE08B", "2"  = "#FDC97A", "3"  = "#E34A42",
  "4"  = "#7BC87C", "5"  = "#1F78B4", "6"  = "#FDBF6F", "7"  = "#D73027",
  "8"  = "#FFD92F", "9"  = "#F4A259", "10" = "#A6CEE3", "11" = "#984EA3",
  "12" = "#CAB2D6", "13" = "#E08214", "14" = "#33A02C", "15" = "#B2DF8A",
  "16" = "#8DA0CB", "17" = "#FB9A99", "18" = "#6A3D9A", "19" = "#F4A6C1",
  "20" = "#FDAE61", "21" = "#E66101", "22" = "#B71C1C", "23" = "#1B7837",
  "24" = "#8E1515", "25" = "#B35806"
)

malignant_cluster_colors <- c(
  "0"  = "#F46D6B",
  "3"  = "#9852A5",
  "7"  = "#E56DB1",
  "22" = "#B35806",
  "24" = "#B71C1C"
)

group_colors <- c(
  "Wildtype" = "#3C5488",
  "CIN"      = "#E64B35",
  "Treat"    = "#00A087",
  "Relapse"  = "#F39B7F"
)

# ============================================================
# 3. 辅助函数
# ============================================================

safe_ggsave_pdf <- function(filename, plot, width = 8, height = 6) {
  tryCatch({
    ggsave(
      filename = filename,
      plot = plot,
      width = width,
      height = height,
      device = cairo_pdf
    )
  }, error = function(e) {
    message("保存 PDF 失败: ", filename)
    message("原因: ", e$message)
  })
}

safe_ggsave_png <- function(filename, plot, width = 8, height = 6, dpi = 600) {
  tryCatch({
    ggsave(
      filename = filename,
      plot = plot,
      width = width,
      height = height,
      dpi = dpi
    )
  }, error = function(e) {
    message("保存 PNG 失败: ", filename)
    message("原因: ", e$message)
  })
}

make_safe_filename <- function(x) {
  x <- gsub("[/\\\\:*?\"<>| ]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

get_dotplot_size <- function(n_features, n_groups) {
  width <- max(7, min(28, 0.55 * n_features + 4))
  height <- max(4.5, min(20, 0.55 * n_groups + 3.5))
  list(width = width, height = height)
}

get_featureplot_grid_size <- function(n_features, ncol = 2) {
  nrow <- ceiling(n_features / ncol)
  width <- 6 * ncol
  height <- 5 * nrow
  list(width = width, height = height)
}

get_split_featureplot_size <- function(n_features, n_groups) {
  width <- max(12, 3.8 * n_groups)
  height <- max(5, 4.2 * n_features)
  list(width = width, height = height)
}

make_custom_score_dotplot <- function(
    object,
    score_cols,
    group_by,
    group_levels = NULL,
    title = "AddModuleScore DotPlot"
) {
  
  meta_df <- object@meta.data
  
  if (!group_by %in% colnames(meta_df)) {
    stop("meta.data 中不存在列: ", group_by)
  }
  
  if (is.null(group_levels)) {
    group_levels <- unique(as.character(meta_df[[group_by]]))
  }
  
  dot_df <- lapply(score_cols, function(score_col) {
    
    if (!score_col %in% colnames(meta_df)) {
      return(NULL)
    }
    
    meta_df %>%
      dplyr::select(
        group_var = all_of(group_by),
        score = all_of(score_col)
      ) %>%
      dplyr::filter(!is.na(group_var), !is.na(score)) %>%
      dplyr::group_by(group_var) %>%
      dplyr::summarise(
        avg_score = mean(score, na.rm = TRUE),
        median_score = median(score, na.rm = TRUE),
        pct_positive = mean(score > 0, na.rm = TRUE) * 100,
        n_cells = dplyr::n(),
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        signature = score_col
      )
  }) %>%
    dplyr::bind_rows()
  
  dot_df <- dot_df %>%
    dplyr::mutate(
      group_var = factor(as.character(group_var), levels = group_levels),
      signature = factor(signature, levels = rev(score_cols))
    )
  
  p <- ggplot(
    dot_df,
    aes(x = group_var, y = signature)
  ) +
    geom_point(
      aes(size = pct_positive, color = avg_score),
      alpha = 0.9
    ) +
    scale_color_gradient2(
      low = "#4DBBD5",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      name = "Mean score"
    ) +
    scale_size_continuous(
      range = c(1.5, 8),
      name = "% cells
score > 0"
    ) +
    labs(
      title = title,
      x = NULL,
      y = NULL
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, color = "black"),
      axis.text.y = element_text(color = "black"),
      panel.grid.major = element_line(color = "grey90", linewidth = 0.2),
      panel.grid.minor = element_blank()
    )
  
  return(list(plot = p, data = dot_df))
}

# ============================================================
# 4. 读取 Seurat 对象
# ============================================================

glioma_cells <- readRDS(input_rds)

if (!"seurat_clusters" %in% colnames(glioma_cells@meta.data)) {
  stop("meta.data 中没有 seurat_clusters 列。")
}

if (!"group" %in% colnames(glioma_cells@meta.data)) {
  stop("meta.data 中没有 group 列，请检查对象。")
}

# 固定 cluster 顺序，只保留对象中实际存在的 cluster
cluster_levels_use <- intersect(
  cluster_levels,
  unique(as.character(glioma_cells$seurat_clusters))
)

if (length(cluster_levels_use) == 0) {
  cluster_levels_use <- unique(as.character(glioma_cells$seurat_clusters))
}

glioma_cells$seurat_clusters <- factor(
  as.character(glioma_cells$seurat_clusters),
  levels = cluster_levels_use
)

malignant_cluster_colors_use <- malignant_cluster_colors[cluster_levels_use]

if (any(is.na(malignant_cluster_colors_use))) {
  missing_cols <- cluster_levels_use[is.na(malignant_cluster_colors_use)]
  malignant_cluster_colors_use[missing_cols] <- scales::hue_pal()(length(missing_cols))
}

# 固定 group 顺序，只保留实际存在的水平
group_levels_use <- intersect(
  names(group_colors),
  unique(as.character(glioma_cells$group))
)

if (length(group_levels_use) == 0) {
  group_levels_use <- unique(as.character(glioma_cells$group))
}

glioma_cells$group <- factor(
  as.character(glioma_cells$group),
  levels = group_levels_use
)

group_colors_use <- group_colors[group_levels_use]

if (any(is.na(group_colors_use))) {
  missing_groups <- group_levels_use[is.na(group_colors_use)]
  group_colors_use[missing_groups] <- scales::hue_pal()(length(missing_groups))
}

# ============================================================
# 5. UMAP cluster 图
# ============================================================

p_cluster_umap <- DimPlot(
  glioma_cells,
  reduction = "umap",
  group.by = "seurat_clusters",
  cols = malignant_cluster_colors_use,
  label = TRUE,
  pt.size = 0.4
) +
  ggtitle("Glioma clusters") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

print(p_cluster_umap)

safe_ggsave_pdf(
  filename = file.path(out_base, "glioma_clusters_umap.pdf"),
  plot = p_cluster_umap,
  width = 7,
  height = 6
)

safe_ggsave_png(
  filename = file.path(out_base, "glioma_clusters_umap.png"),
  plot = p_cluster_umap,
  width = 7,
  height = 6,
  dpi = 600
)

# ============================================================
# 6. 读取基因集
# ============================================================

conversion_summary <- read.csv(
  geneset_file,
  stringsAsFactors = FALSE
)

if (!all(c("Geneset", "Present_Genes") %in% colnames(conversion_summary))) {
  stop("geneset 文件需要包含 Geneset 和 Present_Genes 两列。")
}

geneset_present <- setNames(
  lapply(conversion_summary$Present_Genes, function(x) {
    if (is.na(x) || x == "") {
      character(0)
    } else {
      unique(trimws(strsplit(x, ",\\s*")[[1]]))
    }
  }),
  conversion_summary$Geneset
)

cat("读取到基因集数量:", length(geneset_present), "\n")
print(names(geneset_present))

# 去掉空基因集
geneset_present <- geneset_present[sapply(geneset_present, length) > 0]

# 与对象基因取交集
all_genes <- rownames(glioma_cells)

geneset_present <- lapply(
  geneset_present,
  function(gs) intersect(gs, all_genes)
)

geneset_present <- geneset_present[sapply(geneset_present, length) > 0]

cat("最终可用于 AddModuleScore 打分的基因集数量:", length(geneset_present), "\n")
print(sapply(geneset_present, length))

if (length(geneset_present) == 0) {
  stop("没有可用于 AddModuleScore 打分的基因集。")
}

# 清理基因集名称
original_geneset_names <- names(geneset_present)
safe_geneset_names <- make.names(original_geneset_names)
names(geneset_present) <- safe_geneset_names

cat("清理后的基因集名称:\n")
print(names(geneset_present))

# 保存实际使用的基因集
geneset_used_df <- data.frame(
  Original_Geneset = original_geneset_names,
  Safe_Geneset = safe_geneset_names,
  N_genes = sapply(geneset_present, length),
  Genes = sapply(geneset_present, paste, collapse = ","),
  stringsAsFactors = FALSE
)

write.csv(
  geneset_used_df,
  file = file.path(out_base, "AddModuleScore_geneset_used.csv"),
  row.names = FALSE
)

# ============================================================
# 7. AddModuleScore 打分
# ============================================================

cat("\nRunning AddModuleScore...\n")

meta_cols_before <- colnames(glioma_cells@meta.data)

set.seed(123)

glioma_cells <- AddModuleScore(
  object = glioma_cells,
  features = geneset_present,
  name = "AMS",
  assay = DefaultAssay(glioma_cells)
)

meta_cols_after <- colnames(glioma_cells@meta.data)

new_score_cols <- setdiff(meta_cols_after, meta_cols_before)

# 正常情况下 AddModuleScore 会生成 AMS1, AMS2, ...
if (length(new_score_cols) != length(geneset_present)) {
  message("检测到 AddModuleScore 新增列数量与基因集数量不一致，尝试通过 AMS 前缀识别。")
  
  new_score_cols <- grep(
    "^AMS[0-9]+$",
    colnames(glioma_cells@meta.data),
    value = TRUE
  )
  
  new_score_cols <- setdiff(new_score_cols, meta_cols_before)
}

if (length(new_score_cols) != length(geneset_present)) {
  stop(
    "AddModuleScore 生成的分数列数量不正确。\n",
    "新增列: ", paste(new_score_cols, collapse = ", "), "\n",
    "基因集数量: ", length(geneset_present)
  )
}

# 按数字顺序排序 AMS1, AMS2, ...
new_score_cols <- new_score_cols[
  order(as.numeric(gsub("^AMS", "", new_score_cols)))
]

score_cols <- paste0(names(geneset_present), "_AddModuleScore")
score_cols <- make_safe_filename(score_cols)

# 如果已经存在同名列，先删除旧列名冲突
duplicated_score_cols <- intersect(score_cols, colnames(glioma_cells@meta.data))

if (length(duplicated_score_cols) > 0) {
  message("发现已有同名 AddModuleScore 列，将覆盖列名引用: ")
  print(duplicated_score_cols)
}

colnames(glioma_cells@meta.data)[
  match(new_score_cols, colnames(glioma_cells@meta.data))
] <- score_cols

cat("AddModuleScore score columns:\n")
print(score_cols)

score_mapping_df <- data.frame(
  Original_Geneset = original_geneset_names,
  Safe_Geneset = names(geneset_present),
  Score_Column = score_cols,
  stringsAsFactors = FALSE
)

write.csv(
  score_mapping_df,
  file = file.path(out_base, "AddModuleScore_score_column_mapping.csv"),
  row.names = FALSE
)

if (length(score_cols) == 0) {
  stop("AddModuleScore 打分后没有在 meta.data 中找到对应列。")
}

# ============================================================
# 8. FeaturePlot: q05-q95 裁剪
# ============================================================

plot_list_feature <- lapply(score_cols, function(score_col) {
  
  FeaturePlot(
    glioma_cells,
    features = score_col,
    reduction = "umap",
    cols = c("grey90", "#FDB863", "#B2182B"),
    pt.size = 0.5,
    order = TRUE,
    min.cutoff = "q05",
    max.cutoff = "q95"
  ) +
    ggtitle(score_col) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
})

p_feature_all <- wrap_plots(plot_list_feature, ncol = 2)

print(p_feature_all)

feature_size <- get_featureplot_grid_size(
  n_features = length(score_cols),
  ncol = 2
)

safe_ggsave_pdf(
  filename = file.path(dir_featureplot, "glioma_AddModuleScore_FeaturePlot_q05_q95.pdf"),
  plot = p_feature_all,
  width = feature_size$width,
  height = feature_size$height
)

safe_ggsave_png(
  filename = file.path(dir_featureplot, "glioma_AddModuleScore_FeaturePlot_q05_q95.png"),
  plot = p_feature_all,
  width = feature_size$width,
  height = feature_size$height,
  dpi = 600
)

# 单独保存每个 signature 的 FeaturePlot
for (score_col in score_cols) {
  
  p_single_feature <- FeaturePlot(
    glioma_cells,
    features = score_col,
    reduction = "umap",
    cols = c("grey90", "#FDB863", "#B2182B"),
    pt.size = 0.5,
    order = TRUE,
    min.cutoff = "q05",
    max.cutoff = "q95"
  ) +
    ggtitle(score_col) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
  
  safe_name <- make_safe_filename(score_col)
  
  safe_ggsave_pdf(
    filename = file.path(dir_featureplot, paste0(safe_name, "_FeaturePlot_q05_q95.pdf")),
    plot = p_single_feature,
    width = 6,
    height = 5
  )
  
  safe_ggsave_png(
    filename = file.path(dir_featureplot, paste0(safe_name, "_FeaturePlot_q05_q95.png")),
    plot = p_single_feature,
    width = 6,
    height = 5,
    dpi = 600
  )
}

# ============================================================
# 9. FeaturePlot split.by group
# ============================================================

plot_list_split <- lapply(score_cols, function(score_col) {
  
  FeaturePlot(
    glioma_cells,
    features = score_col,
    reduction = "umap",
    split.by = "group",
    cols = c("grey90", "#FDB863", "#B2182B"),
    pt.size = 0.4,
    order = TRUE,
    min.cutoff = "q05",
    max.cutoff = "q95"
  ) +
    ggtitle(paste0(score_col, " split by group")) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
})

p_split_all <- wrap_plots(plot_list_split, ncol = 1)

print(p_split_all)

split_size <- get_split_featureplot_size(
  n_features = length(score_cols),
  n_groups = length(group_levels_use)
)

safe_ggsave_pdf(
  filename = file.path(dir_featureplot, "glioma_AddModuleScore_FeaturePlot_splitByGroup.pdf"),
  plot = p_split_all,
  width = split_size$width,
  height = split_size$height
)

safe_ggsave_png(
  filename = file.path(dir_featureplot, "glioma_AddModuleScore_FeaturePlot_splitByGroup.png"),
  plot = p_split_all,
  width = split_size$width,
  height = split_size$height,
  dpi = 600
)

# 单独保存每个 signature 的 split FeaturePlot
for (score_col in score_cols) {
  
  p_single_split <- FeaturePlot(
    glioma_cells,
    features = score_col,
    reduction = "umap",
    split.by = "group",
    cols = c("grey90", "#FDB863", "#B2182B"),
    pt.size = 0.4,
    order = TRUE,
    min.cutoff = "q05",
    max.cutoff = "q95"
  ) +
    ggtitle(paste0(score_col, " split by group")) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
  
  safe_name <- make_safe_filename(score_col)
  
  safe_ggsave_pdf(
    filename = file.path(dir_featureplot, paste0(safe_name, "_FeaturePlot_splitByGroup.pdf")),
    plot = p_single_split,
    width = max(10, 3.8 * length(group_levels_use)),
    height = 5
  )
  
  safe_ggsave_png(
    filename = file.path(dir_featureplot, paste0(safe_name, "_FeaturePlot_splitByGroup.png")),
    plot = p_single_split,
    width = max(10, 3.8 * length(group_levels_use)),
    height = 5,
    dpi = 600
  )
}

# ============================================================
# 10. ViolinPlot: by cluster
#     使用 ggplot2 手动画，避免 Seurat::VlnPlot 兼容性报错
# ============================================================

for (score_col in score_cols) {
  
  plot_df_vln_cluster <- glioma_cells@meta.data %>%
    dplyr::select(seurat_clusters, all_of(score_col)) %>%
    dplyr::rename(ModuleScore = all_of(score_col)) %>%
    dplyr::filter(!is.na(seurat_clusters), !is.na(ModuleScore)) %>%
    dplyr::mutate(
      seurat_clusters = factor(as.character(seurat_clusters), levels = cluster_levels_use)
    )
  
  p_vln_cluster <- ggplot(
    plot_df_vln_cluster,
    aes(x = seurat_clusters, y = ModuleScore, fill = seurat_clusters)
  ) +
    geom_violin(
      scale = "width",
      trim = TRUE,
      color = "black",
      linewidth = 0.3,
      alpha = 0.85
    ) +
    geom_boxplot(
      width = 0.15,
      outlier.shape = NA,
      fill = "white",
      color = "black",
      linewidth = 0.35,
      alpha = 0.8
    ) +
    scale_fill_manual(values = malignant_cluster_colors_use, drop = FALSE) +
    labs(
      title = paste0(score_col, " by cluster"),
      x = "Cluster",
      y = "AddModuleScore",
      fill = "Cluster"
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
      axis.text.y = element_text(color = "black")
    )
  
  print(p_vln_cluster)
  
  safe_name <- make_safe_filename(score_col)
  
  safe_ggsave_pdf(
    filename = file.path(dir_vlnplot, paste0(safe_name, "_VlnPlot_byCluster.pdf")),
    plot = p_vln_cluster,
    width = 6.5,
    height = 5
  )
  
  safe_ggsave_png(
    filename = file.path(dir_vlnplot, paste0(safe_name, "_VlnPlot_byCluster.png")),
    plot = p_vln_cluster,
    width = 6.5,
    height = 5,
    dpi = 600
  )
}

# ============================================================
# 11. Boxplot + jitter: by cluster
# ============================================================

for (score_col in score_cols) {
  
  plot_df_box <- glioma_cells@meta.data %>%
    dplyr::select(seurat_clusters, all_of(score_col)) %>%
    dplyr::rename(ModuleScore = all_of(score_col)) %>%
    dplyr::filter(!is.na(seurat_clusters), !is.na(ModuleScore)) %>%
    dplyr::mutate(
      seurat_clusters = factor(
        as.character(seurat_clusters),
        levels = cluster_levels_use
      )
    )
  
  p_box <- ggplot(
    plot_df_box,
    aes(x = seurat_clusters, y = ModuleScore, color = seurat_clusters)
  ) +
    geom_boxplot(
      width = 0.8,
      outlier.shape = NA,
      fill = "white",
      linewidth = 0.6
    ) +
    geom_jitter(
      width = 0.3,
      size = 0.7,
      alpha = 0.9,
      stroke = 0
    ) +
    scale_color_manual(values = malignant_cluster_colors_use, drop = FALSE) +
    labs(
      title = paste0(score_col, " malignant subclusters"),
      x = "Cluster",
      y = "AddModuleScore",
      color = "Cluster"
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.x = element_text(angle = 0, hjust = 0.5, color = "black"),
      axis.text.y = element_text(color = "black"),
      axis.title = element_text(color = "black"),
      legend.title = element_text(color = "black"),
      legend.text = element_text(color = "black")
    )
  
  print(p_box)
  
  safe_name <- make_safe_filename(score_col)
  
  safe_ggsave_pdf(
    filename = file.path(dir_boxplot, paste0(safe_name, "_BoxplotJitter_byCluster.pdf")),
    plot = p_box,
    width = 7.8,
    height = 6.2
  )
  
  safe_ggsave_png(
    filename = file.path(dir_boxplot, paste0(safe_name, "_BoxplotJitter_byCluster.png")),
    plot = p_box,
    width = 7.8,
    height = 6.2,
    dpi = 600
  )
}

# ============================================================
# 12. ViolinPlot: by group
# ============================================================

for (score_col in score_cols) {
  
  message("Drawing group violin plot for: ", score_col)
  
  plot_df_group_vln <- glioma_cells@meta.data %>%
    dplyr::select(group, all_of(score_col)) %>%
    dplyr::rename(ModuleScore = all_of(score_col)) %>%
    dplyr::filter(!is.na(group), !is.na(ModuleScore)) %>%
    dplyr::mutate(
      group = factor(as.character(group), levels = group_levels_use)
    )
  
  if (nrow(plot_df_group_vln) == 0) {
    message("跳过，绘图数据为空: ", score_col)
    next
  }
  
  p_group_vln <- ggplot(
    plot_df_group_vln,
    aes(x = group, y = ModuleScore, fill = group)
  ) +
    geom_violin(
      scale = "width",
      trim = TRUE,
      color = "black",
      linewidth = 0.3,
      alpha = 0.85
    ) +
    geom_boxplot(
      width = 0.15,
      outlier.shape = NA,
      fill = "white",
      color = "black",
      linewidth = 0.35,
      alpha = 0.8
    ) +
    scale_fill_manual(values = group_colors_use, drop = FALSE) +
    labs(
      title = paste0(score_col, " by group"),
      x = "Group",
      y = "AddModuleScore",
      fill = "Group"
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
      axis.text.y = element_text(color = "black"),
      axis.title = element_text(color = "black"),
      legend.title = element_text(color = "black"),
      legend.text = element_text(color = "black")
    )
  
  print(p_group_vln)
  
  safe_name <- make_safe_filename(score_col)
  
  safe_ggsave_pdf(
    filename = file.path(dir_vlnplot, paste0(safe_name, "_VlnPlot_byGroup.pdf")),
    plot = p_group_vln,
    width = max(6.5, 1.2 * length(group_levels_use) + 2.5),
    height = 5
  )
  
  safe_ggsave_png(
    filename = file.path(dir_vlnplot, paste0(safe_name, "_VlnPlot_byGroup.png")),
    plot = p_group_vln,
    width = max(6.5, 1.2 * length(group_levels_use) + 2.5),
    height = 5,
    dpi = 600
  )
}

# ============================================================
# 13. DotPlot: AddModuleScore scores across clusters
#     自定义 DotPlot，适合 meta.data 分数
# ============================================================

dot_cluster_res <- make_custom_score_dotplot(
  object = glioma_cells,
  score_cols = score_cols,
  group_by = "seurat_clusters",
  group_levels = cluster_levels_use,
  title = "AddModuleScore scores across glioma clusters"
)

p_dot_cluster <- dot_cluster_res$plot

print(p_dot_cluster)

write.csv(
  dot_cluster_res$data,
  file = file.path(dir_dotplot, "glioma_AddModuleScore_DotPlot_byCluster_data.csv"),
  row.names = FALSE
)

dot_size_cluster <- get_dotplot_size(
  n_features = length(score_cols),
  n_groups = length(cluster_levels_use)
)

safe_ggsave_pdf(
  filename = file.path(dir_dotplot, "glioma_AddModuleScore_DotPlot_byCluster.pdf"),
  plot = p_dot_cluster,
  width = dot_size_cluster$width,
  height = dot_size_cluster$height
)

safe_ggsave_png(
  filename = file.path(dir_dotplot, "glioma_AddModuleScore_DotPlot_byCluster.png"),
  plot = p_dot_cluster,
  width = dot_size_cluster$width,
  height = dot_size_cluster$height,
  dpi = 600
)

# ============================================================
# 14. DotPlot: AddModuleScore scores across groups
# ============================================================

dot_group_res <- make_custom_score_dotplot(
  object = glioma_cells,
  score_cols = score_cols,
  group_by = "group",
  group_levels = group_levels_use,
  title = "AddModuleScore scores across groups"
)

p_dot_group <- dot_group_res$plot

print(p_dot_group)

write.csv(
  dot_group_res$data,
  file = file.path(dir_dotplot, "glioma_AddModuleScore_DotPlot_byGroup_data.csv"),
  row.names = FALSE
)

dot_size_group <- get_dotplot_size(
  n_features = length(score_cols),
  n_groups = length(group_levels_use)
)

safe_ggsave_pdf(
  filename = file.path(dir_dotplot, "glioma_AddModuleScore_DotPlot_byGroup.pdf"),
  plot = p_dot_group,
  width = dot_size_group$width,
  height = dot_size_group$height
)

safe_ggsave_png(
  filename = file.path(dir_dotplot, "glioma_AddModuleScore_DotPlot_byGroup.png"),
  plot = p_dot_group,
  width = dot_size_group$width,
  height = dot_size_group$height,
  dpi = 600
)

# ============================================================
# 15. Composition: group 内 cluster 比例
# ============================================================

df_prop_group <- glioma_cells@meta.data %>%
  group_by(group, seurat_clusters) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(group) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

write.csv(
  df_prop_group,
  file = file.path(dir_composition, "cluster_proportion_in_group.csv"),
  row.names = FALSE
)

p_prop_group <- ggplot(
  df_prop_group,
  aes(x = group, y = prop, fill = seurat_clusters)
) +
  geom_bar(stat = "identity", position = "fill", width = 0.7) +
  scale_fill_manual(values = malignant_cluster_colors_use, drop = FALSE) +
  scale_y_continuous(labels = percent_format()) +
  labs(
    title = "Cluster proportion in each group",
    x = "Group",
    y = "Proportion",
    fill = "Cluster"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

print(p_prop_group)

safe_ggsave_pdf(
  filename = file.path(dir_composition, "glioma_cluster_distribution_in_group_fixedColor.pdf"),
  plot = p_prop_group,
  width = 7,
  height = 5
)

safe_ggsave_png(
  filename = file.path(dir_composition, "glioma_cluster_distribution_in_group_fixedColor.png"),
  plot = p_prop_group,
  width = 7,
  height = 5,
  dpi = 600
)

# ============================================================
# 16. Composition: cluster 内 group 比例
# ============================================================

df_prop_cluster <- glioma_cells@meta.data %>%
  group_by(seurat_clusters, group) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(seurat_clusters) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

write.csv(
  df_prop_cluster,
  file = file.path(dir_composition, "group_proportion_in_cluster.csv"),
  row.names = FALSE
)

p_prop_cluster <- ggplot(
  df_prop_cluster,
  aes(x = seurat_clusters, y = prop, fill = group)
) +
  geom_bar(stat = "identity", position = "fill", width = 0.7) +
  scale_fill_manual(values = group_colors_use, drop = FALSE) +
  scale_y_continuous(labels = percent_format()) +
  labs(
    title = "Group proportion in each cluster",
    x = "Cluster",
    y = "Proportion",
    fill = "Group"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

print(p_prop_cluster)

safe_ggsave_pdf(
  filename = file.path(dir_composition, "glioma_group_distribution_in_cluster.pdf"),
  plot = p_prop_cluster,
  width = 8,
  height = 5
)

safe_ggsave_png(
  filename = file.path(dir_composition, "glioma_group_distribution_in_cluster.png"),
  plot = p_prop_cluster,
  width = 8,
  height = 5,
  dpi = 600
)

# ============================================================
# 17. Composition: 绝对细胞数
# ============================================================

df_count <- glioma_cells@meta.data %>%
  group_by(group, seurat_clusters) %>%
  summarise(n = n(), .groups = "drop")

write.csv(
  df_count,
  file = file.path(dir_composition, "cell_number_group_cluster.csv"),
  row.names = FALSE
)

p_count <- ggplot(
  df_count,
  aes(x = seurat_clusters, y = n, fill = seurat_clusters)
) +
  geom_bar(stat = "identity", position = "dodge", width = 0.7) +
  facet_wrap(~ group, scales = "free_y") +
  scale_fill_manual(values = malignant_cluster_colors_use, drop = FALSE) +
  labs(
    title = "Cell number of each cluster by group",
    x = "Cluster",
    y = "Cell number",
    fill = "Cluster"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

print(p_count)

safe_ggsave_pdf(
  filename = file.path(dir_composition, "glioma_cluster_cellnumber_fixedColor.pdf"),
  plot = p_count,
  width = 9,
  height = 5
)

safe_ggsave_png(
  filename = file.path(dir_composition, "glioma_cluster_cellnumber_fixedColor.png"),
  plot = p_count,
  width = 9,
  height = 5,
  dpi = 600
)

# ============================================================
# 18. 保存对象
# ============================================================

saveRDS(
  glioma_cells,
  file.path(out_base, "glioma_subclustered_with_AddModuleScore.rds")
)

cat("\n========================================\n")
cat("AddModuleScore analysis completed successfully!\n")
cat("Output directory:\n")
cat(out_base, "\n")
cat("Saved object:\n")
cat(file.path(out_base, "glioma_subclustered_with_AddModuleScore.rds"), "\n")
cat("Score columns:\n")
print(score_cols)
cat("========================================\n")
