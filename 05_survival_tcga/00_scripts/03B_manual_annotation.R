# ============================================================
# 03B_manual_annotation.R
#
# 功能：
# 1. 读取 03A 输出的 annotation prep 对象
# 2. 基于人工定义的 cluster 注释表，为每个 cluster 赋予：
#    - malignancy_class
#    - celltype_major
#    - celltype_minor
#    - annotation_label
# 3. 将注释结果写回 Seurat 对象
# 4. 输出注释后对象、cluster 注释表、UMAP 可视化
# ============================================================

rm(list = ls())
gc()

options(stringsAsFactors = FALSE)
set.seed(1234)

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

cat("=================================================\n")
cat("03B Manual Annotation
")
cat("Compatible with 03A annotation prep outputs
")
cat("=================================================\n
")

# =================================================
# 0. 参数区
# =================================================
proj_dir <- "R:/SY_IDHwtScRNA"

dataset_tag <- "d50_res0p4"
final_tag <- "d50_res0p4_minpct025_logfc025_wilcox"

input_obj <- file.path(
  proj_dir,
  "03_results", "annotation",
  "03A_annotation_prep_d50_res0p4",
  "rds",
  paste0("GBM_merged_for_annotation_prep_", final_tag, ".rds")
)

input_template <- file.path(
  proj_dir,
  "03_results", "annotation",
  "03A_annotation_prep_d50_res0p4",
  "tables",
  paste0("cluster_annotation_prep_template_", final_tag, ".csv")
)

out_root <- file.path(
  proj_dir,
  "03_results", "annotation",
  "03B_manual_annotation_d50_res0p4"
)

plot_dir <- file.path(out_root, "plots")
table_dir <- file.path(out_root, "tables")
rds_dir <- file.path(out_root, "rds")

dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(rds_dir, recursive = TRUE, showWarnings = FALSE)

cluster_col <- "final_clusters"

# =================================================
# 1. 读取对象
# =================================================
cat("读取 03A 输出对象：", input_obj, "\n")
if (!file.exists(input_obj)) {
  stop("找不到输入对象：", input_obj)
}

seu <- readRDS(input_obj)

cat("对象类别：", class(seu), "\n")
cat("细胞数：", ncol(seu), "\n")
cat("基因数：", nrow(seu), "\n")
cat("默认 assay：", DefaultAssay(seu), "\n
")

if (!cluster_col %in% colnames(seu@meta.data)) {
  stop("对象 meta.data 中不存在列：", cluster_col)
}

Idents(seu) <- seu@meta.data[[cluster_col]]

cat("cluster 分布：\n")
print(table(Idents(seu)))
cat("\n")

# =================================================
# 2. 读取 03A 的注释模板（如果存在）
# =================================================
annotation_template <- NULL
if (file.exists(input_template)) {
  cat("读取 03A 注释模板：", input_template, "\n")
  annotation_template <- read.csv(input_template, stringsAsFactors = FALSE)
  cat("模板行数：", nrow(annotation_template), "\n
")
} else {
  warning("未找到 03A 注释模板，将直接使用脚本内定义的注释表")
}

# =================================================
# 3. 构建手动注释表
# =================================================
all_clusters <- sort(unique(as.character(seu@meta.data[[cluster_col]])))

cluster_annotation <- data.frame(
  final_clusters = all_clusters,
  malignancy_class = "non_malignant",
  celltype_major = "Unknown",
  celltype_minor = "Unknown",
  annotation_note = "",
  stringsAsFactors = FALSE
)

# ---------- 你的人工定义 ----------
clusters_tnk <- c("4", "18")
clusters_oligo <- c("10")
clusters_pericyte <- c("16")
clusters_endothelial <- c("17")
clusters_b_plasma <- c("19")
clusters_malignant <- c("1", "2", "3", "5", "7", "9", "12", "20", "22")
clusters_myeloid <- c("0", "6", "8", "11", "13","14", "15", "21")

# T / NK
cluster_annotation <- cluster_annotation %>%
  mutate(
    malignancy_class = ifelse(final_clusters %in% clusters_tnk, "non_malignant", malignancy_class),
    celltype_major = ifelse(final_clusters %in% clusters_tnk, "T_NK", celltype_major),
    celltype_minor = ifelse(final_clusters %in% clusters_tnk, "T_NK", celltype_minor),
    annotation_note = ifelse(final_clusters %in% clusters_tnk, "manual annotation", annotation_note)
  )

# Oligodendrocyte
cluster_annotation <- cluster_annotation %>%
  mutate(
    malignancy_class = ifelse(final_clusters %in% clusters_oligo, "non_malignant", malignancy_class),
    celltype_major = ifelse(final_clusters %in% clusters_oligo, "Oligodendrocyte", celltype_major),
    celltype_minor = ifelse(final_clusters %in% clusters_oligo, "Oligodendrocyte", celltype_minor),
    annotation_note = ifelse(final_clusters %in% clusters_oligo, "manual annotation", annotation_note)
  )

# Pericyte
cluster_annotation <- cluster_annotation %>%
  mutate(
    malignancy_class = ifelse(final_clusters %in% clusters_pericyte, "non_malignant", malignancy_class),
    celltype_major = ifelse(final_clusters %in% clusters_pericyte, "Pericyte", celltype_major),
    celltype_minor = ifelse(final_clusters %in% clusters_pericyte, "Pericyte", celltype_minor),
    annotation_note = ifelse(final_clusters %in% clusters_pericyte, "manual annotation", annotation_note)
  )

# Endothelial
cluster_annotation <- cluster_annotation %>%
  mutate(
    malignancy_class = ifelse(final_clusters %in% clusters_endothelial, "non_malignant", malignancy_class),
    celltype_major = ifelse(final_clusters %in% clusters_endothelial, "Endothelial", celltype_major),
    celltype_minor = ifelse(final_clusters %in% clusters_endothelial, "Endothelial", celltype_minor),
    annotation_note = ifelse(final_clusters %in% clusters_endothelial, "manual annotation", annotation_note)
  )

# B / Plasma
cluster_annotation <- cluster_annotation %>%
  mutate(
    malignancy_class = ifelse(final_clusters %in% clusters_b_plasma, "non_malignant", malignancy_class),
    celltype_major = ifelse(final_clusters %in% clusters_b_plasma, "B_Plasma", celltype_major),
    celltype_minor = ifelse(final_clusters %in% clusters_b_plasma, "B_Plasma", celltype_minor),
    annotation_note = ifelse(final_clusters %in% clusters_b_plasma, "manual annotation", annotation_note)
  )

# Malignant
cluster_annotation <- cluster_annotation %>%
  mutate(
    malignancy_class = ifelse(final_clusters %in% clusters_malignant, "malignant", malignancy_class),
    celltype_major = ifelse(final_clusters %in% clusters_malignant, "Tumor_Glioma", celltype_major),
    celltype_minor = ifelse(final_clusters %in% clusters_malignant, "Malignant", celltype_minor),
    annotation_note = ifelse(final_clusters %in% clusters_malignant, "manual annotation", annotation_note)
  )

# Myeloid / Microglia / Macrophage
cluster_annotation <- cluster_annotation %>%
  mutate(
    malignancy_class = ifelse(final_clusters %in% clusters_myeloid, "non_malignant", malignancy_class),
    celltype_major = ifelse(final_clusters %in% clusters_myeloid, "Myeloid", celltype_major),
    celltype_minor = ifelse(final_clusters %in% clusters_myeloid, "Microglia_Macrophage", celltype_minor),
    annotation_note = ifelse(final_clusters %in% clusters_myeloid, "manual annotation", annotation_note)
  )

# 若模板存在，则把 03A 统计信息并入
if (!is.null(annotation_template)) {
  if ("final_clusters" %in% colnames(annotation_template)) {
    annotation_template$final_clusters <- as.character(annotation_template$final_clusters)
    
    cluster_annotation_full <- annotation_template %>%
      mutate(final_clusters = as.character(final_clusters)) %>%
      select(-any_of(c("malignancy_class", "celltype_major", "celltype_minor", "annotation_note"))) %>%
      left_join(cluster_annotation, by = "final_clusters")
  } else {
    warning("03A 注释模板中不存在 final_clusters 列，改用脚本内注释表")
    cluster_annotation_full <- cluster_annotation
  }
} else {
  cluster_annotation_full <- cluster_annotation
}

# 增加组合标签
cluster_annotation_full <- cluster_annotation_full %>%
  mutate(
    annotation_label = paste0(celltype_major, "_C", final_clusters)
  )

cat("手动注释表如下：\n")
print(cluster_annotation_full)
cat("\n")

# 保存手动注释表
manual_table_file <- file.path(
  table_dir,
  paste0("cluster_manual_annotation_table_", final_tag, ".csv")
)
write.csv(cluster_annotation_full, manual_table_file, row.names = FALSE)
cat("已保存手动注释表：", manual_table_file, "\n
")

# =================================================
# 4. 写回 Seurat 对象
# =================================================
cat("将 cluster 注释写回对象...\n")

anno_map <- cluster_annotation_full
rownames(anno_map) <- anno_map$final_clusters

cluster_vec <- as.character(seu@meta.data[[cluster_col]])

seu$malignancy_class <- anno_map[cluster_vec, "malignancy_class"]
seu$celltype_major <- anno_map[cluster_vec, "celltype_major"]
seu$celltype_minor <- anno_map[cluster_vec, "celltype_minor"]
seu$annotation_label <- anno_map[cluster_vec, "annotation_label"]
seu$annotation_note <- anno_map[cluster_vec, "annotation_note"]

cat("写回完成。\n
")

cat("celltype_major 分布：\n")
print(table(seu$celltype_major, useNA = "ifany"))
cat("\n")

cat("malignancy_class 分布：\n")
print(table(seu$malignancy_class, useNA = "ifany"))
cat("\n")

# =================================================
# 5. 画注释结果图
# =================================================
cat("=================================================\n")
cat("绘制注释结果图 ...\n")
cat("=================================================\n")

available_reductions <- names(seu@reductions)
cat("可用 reductions：", paste(available_reductions, collapse = ", "), "\n")

red_to_use <- NULL
if ("umap" %in% available_reductions) {
  red_to_use <- "umap"
} else if ("tsne" %in% available_reductions) {
  red_to_use <- "tsne"
}

if (is.null(red_to_use)) {
  warning("对象中不存在 umap/tsne reduction，跳过 DimPlot")
} else {
  # 5.1 按 final_clusters
  p_cluster <- DimPlot(
    seu,
    reduction = red_to_use,
    group.by = cluster_col,
    label = TRUE,
    repel = TRUE,
    raster = FALSE
  ) +
    ggtitle("Final clusters") +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
  
  # 5.2 按 celltype_major
  p_major <- DimPlot(
    seu,
    reduction = red_to_use,
    group.by = "celltype_major",
    label = TRUE,
    repel = TRUE,
    raster = FALSE
  ) +
    ggtitle("Manual annotation: celltype_major") +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
  
  # 5.3 按 malignancy_class
  p_malignancy <- DimPlot(
    seu,
    reduction = red_to_use,
    group.by = "malignancy_class",
    label = TRUE,
    repel = TRUE,
    raster = FALSE
  ) +
    ggtitle("Manual annotation: malignancy_class") +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
  
  # 5.4 按 annotation_label
  p_label <- DimPlot(
    seu,
    reduction = red_to_use,
    group.by = "annotation_label",
    label = TRUE,
    repel = TRUE,
    raster = FALSE
  ) +
    ggtitle("Manual annotation: annotation_label") +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
  
  ggsave(
    filename = file.path(plot_dir, paste0("DimPlot_final_clusters_", final_tag, ".png")),
    plot = p_cluster,
    width = 8,
    height = 6,
    dpi = 300
  )
  ggsave(
    filename = file.path(plot_dir, paste0("DimPlot_final_clusters_", final_tag, ".pdf")),
    plot = p_cluster,
    width = 8,
    height = 6
  )
  
  ggsave(
    filename = file.path(plot_dir, paste0("DimPlot_celltype_major_", final_tag, ".png")),
    plot = p_major,
    width = 8,
    height = 6,
    dpi = 300
  )
  ggsave(
    filename = file.path(plot_dir, paste0("DimPlot_celltype_major_", final_tag, ".pdf")),
    plot = p_major,
    width = 8,
    height = 6
  )
  
  ggsave(
    filename = file.path(plot_dir, paste0("DimPlot_malignancy_class_", final_tag, ".png")),
    plot = p_malignancy,
    width = 8,
    height = 6,
    dpi = 300
  )
  ggsave(
    filename = file.path(plot_dir, paste0("DimPlot_malignancy_class_", final_tag, ".pdf")),
    plot = p_malignancy,
    width = 8,
    height = 6
  )
  
  ggsave(
    filename = file.path(plot_dir, paste0("DimPlot_annotation_label_", final_tag, ".png")),
    plot = p_label,
    width = 10,
    height = 8,
    dpi = 300
  )
  ggsave(
    filename = file.path(plot_dir, paste0("DimPlot_annotation_label_", final_tag, ".pdf")),
    plot = p_label,
    width = 10,
    height = 8
  )
  
  # 组合图
  p_combined <- (p_cluster | p_major) / (p_malignancy | p_label)
  
  ggsave(
    filename = file.path(plot_dir, paste0("DimPlot_annotation_combined_", final_tag, ".png")),
    plot = p_combined,
    width = 16,
    height = 12,
    dpi = 300
  )
  ggsave(
    filename = file.path(plot_dir, paste0("DimPlot_annotation_combined_", final_tag, ".pdf")),
    plot = p_combined,
    width = 16,
    height = 12
  )
  
  cat("注释结果图已保存。\n
")
}

# =================================================
# 6. 输出细胞注释汇总表
# =================================================
cat("=================================================\n")
cat("输出注释汇总表 ...\n")
cat("=================================================\n")

cluster_summary <- seu@meta.data %>%
  dplyr::select(
    all_of(cluster_col),
    malignancy_class,
    celltype_major,
    celltype_minor,
    annotation_label
  ) %>%
  dplyr::group_by(.data[[cluster_col]], malignancy_class, celltype_major, celltype_minor, annotation_label) %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    .groups = "drop"
  )

summary_file <- file.path(
  table_dir,
  paste0("cluster_annotation_summary_", final_tag, ".csv")
)
write.csv(cluster_summary, summary_file, row.names = FALSE)
cat("已保存 cluster annotation summary：", summary_file, "\n
")

# =================================================
# 7. 保存注释后对象
# =================================================
cat("保存注释后对象...\n")

output_rds <- file.path(
  rds_dir,
  paste0("GBM_merged_manual_annotated_", final_tag, ".rds")
)
saveRDS(seu, output_rds)

cat("已保存注释后对象：", output_rds, "\n
")

# =================================================
# 8. session info
# =================================================
writeLines(
  capture.output(sessionInfo()),
  con = file.path(out_root, paste0("sessionInfo_03B_", final_tag, ".txt"))
)

cat("=================================================\n")
cat("03B 完成
")
cat("输出目录：", out_root, "\n")
cat("主要输出：\n")
cat("- cluster_manual_annotation_table
")
cat("- DimPlot 注释图
")
cat("- cluster_annotation_summary
")
cat("- GBM_merged_manual_annotated rds
")
cat("=================================================\n")
