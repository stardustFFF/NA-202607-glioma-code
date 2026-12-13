# ============================================================
# 0. 加载包
# ============================================================
library(Seurat)
library(dplyr)
library(ggplot2)
library(scales)
library(patchwork)
library(tidyr)
library(tibble)
library(biomaRt)
library(UCell)

# ============================================================
# 1. 颜色设置
# ============================================================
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
malignant_cluster_colors <- c(
  "0"  = "#F46D6B",
  "3"  = "#9852A5",
  "7"  = "#E56DB1",
  "22" = "#B35806",
  "24" = "#B71C1C"
)
# ============================================================
# 2. 读取 Seurat 对象
# ============================================================
seurat_obj <- readRDS("outputs/NoGLIR/rds/seurat_harmony_NoGLIR_annotated_manual.rds")

cat("原始数据信息：\n")
cat("总细胞数:", ncol(seurat_obj), "\n")
cat("细胞类型分布：\n")
print(table(seurat_obj$cell_type))
cat("\n")

# ============================================================
# 3. 统计每个 cluster 的主 cell type
# ============================================================
cluster_celltype_map <- seurat_obj@meta.data %>%
  as.data.frame() %>%
  dplyr::count(seurat_clusters, cell_type, name = "cell_number") %>%
  dplyr::group_by(seurat_clusters) %>%
  dplyr::slice_max(order_by = cell_number, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(as.numeric(as.character(seurat_clusters)))

cat("各 cluster 的主导细胞类型：\n")
print(cluster_celltype_map, n = 27)
cat("\n")

# ============================================================
# 4. 提取 Malignant_Cells
# ============================================================
glioma_cells <- subset(seurat_obj, subset = cell_type %in% "Malignant_Cells")

cat("提取 Malignant_Cells 后：\n")
cat("细胞数:", ncol(glioma_cells), "\n")
cat("cluster 分布：\n")
print(table(glioma_cells$seurat_clusters))
cat("\n")

# ============================================================
# 5. 读取基因集
# ============================================================
conversion_summary <- read.csv(
  "outputs/harmony/AddModuleScore_boxplot/geneset_mouse_conversion_summary.csv",
  stringsAsFactors = FALSE
)

geneset_present <- setNames(
  lapply(conversion_summary$Present_Genes, function(x) {
    if (is.na(x) || x == "") {
      character(0)
    } else {
      strsplit(x, ",\\s*")[[1]]
    }
  }),
  conversion_summary$Geneset
)

cat("读取到基因集数量:", length(geneset_present), "\n
")

# ============================================================
# 6. 通用绘图函数
# ============================================================
run_module_score_plot <- function(seurat_obj, mouse_genes, score_name,
                                  out_dir, obj_label, colors) {
  # ---------- 1) 空基因集检查 ----------
  if (length(mouse_genes) == 0) {
    cat("警告:", score_name, "没有可用的小鼠基因，跳过
")
    return(NULL)
  }
  
  # 去重并仅保留对象中存在的基因
  mouse_genes <- unique(mouse_genes)
  mouse_genes_use <- intersect(mouse_genes, rownames(seurat_obj))
  
  if (length(mouse_genes_use) == 0) {
    cat("警告:", score_name, "在 Seurat 对象中没有匹配到基因，跳过
")
    return(NULL)
  }
  
  cat("计算模块评分:", score_name, "| 输入基因", length(mouse_genes),
      "个 | 匹配到对象中", length(mouse_genes_use), "个
")
  
  # ---------- 2) 构建具名 features ----------
  features_list <- list()
  features_list[[score_name]] <- mouse_genes_use
  
  # ---------- 3) 计算 UCell score ----------
  obj_scored <- AddModuleScore_UCell(
    seurat_obj,
    features = features_list
  )
  
  # ---------- 4) 自动寻找评分列 ----------
  # 通常为 score_name_UCell
  expected_col <- paste0(score_name, "_UCell")
  
  if (expected_col %in% colnames(obj_scored@meta.data)) {
    score_col <- expected_col
  } else {
    matched_cols <- colnames(obj_scored@meta.data)[grepl(score_name, colnames(obj_scored@meta.data), fixed = TRUE)]
    matched_ucell_cols <- matched_cols[grepl("_UCell$", matched_cols)]
    
    if (length(matched_ucell_cols) >= 1) {
      score_col <- matched_ucell_cols[1]
      cat("提示:", score_name, "使用检测到的评分列:", score_col, "\n")
    } else {
      cat("错误:", score_name, "未找到对应评分列
")
      cat("相关列名如下：\n")
      print(matched_cols)
      return(NULL)
    }
  }
  
  # ---------- 5) 整理绘图数据 ----------
  plot_df <- obj_scored@meta.data %>%
    as.data.frame() %>%
    dplyr::mutate(
      seurat_clusters = as.character(seurat_clusters)
    )
  
  # cluster 顺序按数字排序
  cluster_levels <- sort(unique(plot_df$seurat_clusters), na.last = TRUE)
  cluster_levels <- cluster_levels[order(as.numeric(cluster_levels))]
  plot_df$seurat_clusters <- factor(plot_df$seurat_clusters, levels = cluster_levels)
  
  # 仅保留实际出现的颜色
  valid_colors <- colors[names(colors) %in% cluster_levels]
  
  # 如果有 cluster 没有颜色，自动补灰色
  missing_clusters <- setdiff(cluster_levels, names(valid_colors))
  if (length(missing_clusters) > 0) {
    extra_cols <- setNames(rep("#999999", length(missing_clusters)), missing_clusters)
    valid_colors <- c(valid_colors, extra_cols)
    valid_colors <- valid_colors[cluster_levels]
    cat("提示:", score_name, "以下 cluster 未提供颜色，已自动补灰色：",
        paste(missing_clusters, collapse = ", "), "\n")
  } else {
    valid_colors <- valid_colors[cluster_levels]
  }
  
  # ---------- 6) 绘图 ----------
  p <- ggplot(
    plot_df,
    aes(x = seurat_clusters, y = .data[[score_col]], color = seurat_clusters)
  ) +
    stat_boxplot(geom = "errorbar", width = 0.2) +
    geom_boxplot(outlier.shape = NA, width = 0.65) +
    geom_jitter(width = 0.2, size = 0.5, alpha = 0.5) +
    scale_color_manual(values = valid_colors) +
    labs(
      title = paste0(score_name, " (", obj_label, ")"),
      x = "Cluster",
      y = "Module Score"
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.x = element_text(angle = 0, vjust = 0.5),
      legend.position = "none"
    )
  
  print(p)
  
  # ---------- 7) 保存 ----------
  png_file <- file.path(out_dir, paste0(obj_label, "_", score_name, ".png"))
  pdf_file <- file.path(out_dir, paste0(obj_label, "_", score_name, ".pdf"))
  
  ggsave(
    filename = png_file,
    plot = p,
    width = 8,
    height = 3,
    dpi = 300
  )
  
  ggsave(
    filename = pdf_file,
    plot = p,
    width = 9,
    height = 4.4
  )
  
  cat("  已保存图片:\n")
  cat("   -", png_file, "\n")
  cat("   -", pdf_file, "\n
")
  
  return(p)
}

# ============================================================
# 7. 批量运行所有基因集
# ============================================================
cat("========================================\n")
cat("开始计算模块评分并绘图
")
cat("========================================\n
")

out_dir <- "outputs/NoGLIR/Glioma_Subtyping/newColor_AddModuleUcellScore_boxplot"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

obj_label <- "Malignant_sub"
plot_list <- list()

for (set_name in names(geneset_present)) {
  plot_list[[set_name]] <- run_module_score_plot(
    seurat_obj  = glioma_cells,
    mouse_genes = geneset_present[[set_name]],
    score_name  = set_name,
    out_dir     = out_dir,
    obj_label   = obj_label,
    colors      = malignant_cluster_colors 
  )
}
saveRDS(
  glioma_cells,
  "outputs/NoGLIR/Glioma_Subtyping/glioma_subclustered_withUCell.rds"
)
# 去掉返回 NULL 的项目
plot_list <- plot_list[!sapply(plot_list, is.null)]

# ============================================================
# 8. 输出完成信息
# ============================================================
cat("========================================\n")
cat("全部完成！\n")
cat("========================================\n")
cat("结果保存在:", out_dir, "\n
")

cat("生成的文件：\n")
cat("  - geneset_mouse_conversion_summary.csv (基因转换汇总，原文件)\n")
for (set_name in names(geneset_present)) {
  cat("  -", paste0(obj_label, "_", set_name, ".png"), "\n")
  cat("  -", paste0(obj_label, "_", set_name, ".pdf"), "\n")
}
