# ============================================================
# 03C_extract_malignant_and_score_genesets.R
#
# 功能：
# 1. 读取 03B 注释后的对象
# 2. 提取 malignant 肿瘤细胞
# 3. 对恶性细胞重新降维、聚类
# 4. 读取 01_data 中的基因集文件
# 5. 对不同样本的肿瘤细胞进行每个基因集的评分
# 6. 输出恶性细胞对象、分群图、基因集评分结果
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
  library(Matrix)
  library(readr)
})

cat("=================================================\n")
cat("03C Extract Malignant Cells + Gene Set Scoring
")
cat("=================================================\n
")

# =================================================
# 0. 参数区
# =================================================
proj_dir <- "R:/SY_IDHwtScRNA"

final_tag_03A03B <- "d50_res0p4_minpct025_logfc025_wilcox"

input_rds <- file.path(
  proj_dir,
  "03_results", "annotation",
  "03B_manual_annotation_d50_res0p4",
  "rds",
  paste0("GBM_merged_manual_annotated_", final_tag_03A03B, ".rds")
)

geneset_file <- file.path(proj_dir, "01_data", "geneset.csv")

out_root <- file.path(
  proj_dir,
  "03_results", "malignant_recluster_geneset_score",
  "03C_malignant_recluster_geneset_score"
)

plot_dir <- file.path(out_root, "plots")
table_dir <- file.path(out_root, "tables")
rds_dir <- file.path(out_root, "rds")

dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(rds_dir, recursive = TRUE, showWarnings = FALSE)

cluster_col_main <- "final_clusters"
malignant_col <- "malignancy_class"

# 重新分群参数
nfeatures <- 3000
npcs <- 30
dims_use <- 1:30
resolution_use <- 0.4
recluster_col <- paste0("malignant_res_", gsub("\\.", "p", as.character(resolution_use)))

# 基因集评分参数
min_genes_per_set <- 3
module_score_prefix <- "GS"

# =================================================
# 1. 读取注释后对象
# =================================================
cat("读取 03B 注释后对象：", input_rds, "\n")
if (!file.exists(input_rds)) {
  stop("找不到输入对象：", input_rds)
}

seu <- readRDS(input_rds)

cat("对象类别：", class(seu), "\n")
cat("细胞数：", ncol(seu), "\n")
cat("基因数：", nrow(seu), "\n")
cat("默认 assay：", DefaultAssay(seu), "\n
")

need_cols <- c(cluster_col_main, malignant_col, "sample_id")
missing_cols <- setdiff(need_cols, colnames(seu@meta.data))
if (length(missing_cols) > 0) {
  stop("对象 meta.data 缺少以下列：", paste(missing_cols, collapse = ", "))
}

cat("malignancy_class 分布：\n")
print(table(seu@meta.data[[malignant_col]], useNA = "ifany"))
cat("\n")

# =================================================
# 2. 提取恶性细胞
# =================================================
cat("=================================================\n")
cat("提取 malignant 细胞 ...\n")
cat("=================================================\n")

malignant_cells <- rownames(seu@meta.data)[seu@meta.data[[malignant_col]] == "malignant"]

if (length(malignant_cells) == 0) {
  stop("没有找到 malignancy_class == 'malignant' 的细胞")
}

seu_mal <- subset(seu, cells = malignant_cells)

cat("恶性细胞提取完成。\n")
cat("恶性细胞数：", ncol(seu_mal), "\n")
cat("样本分布：\n")
print(table(seu_mal$sample_id))
cat("\n")

# =================================================
# 3. 对恶性细胞重新标准化与分群
# =================================================
cat("=================================================\n")
cat("恶性细胞重新降维与分群 ...\n")
cat("=================================================\n")

DefaultAssay(seu_mal) <- "RNA"

# 清理旧降维结果，避免和原对象残留结果混淆
seu_mal@reductions$pca <- NULL
seu_mal@reductions$umap <- NULL
seu_mal@reductions$harmony <- NULL

# 重新标准化、找高变基因、Scale、PCA
seu_mal <- NormalizeData(seu_mal, verbose = FALSE)

seu_mal <- FindVariableFeatures(
  seu_mal,
  selection.method = "vst",
  nfeatures = nfeatures,
  verbose = FALSE
)

seu_mal <- ScaleData(
  seu_mal,
  features = VariableFeatures(seu_mal),
  verbose = FALSE
)

seu_mal <- RunPCA(
  seu_mal,
  features = VariableFeatures(seu_mal),
  npcs = npcs,
  verbose = FALSE
)

# Harmony 校正，兼容新版 harmony，不再使用 assay.use
use_harmony <- FALSE

if ("sample_id" %in% colnames(seu_mal@meta.data)) {
  if (requireNamespace("harmony", quietly = TRUE)) {
    cat("检测到 harmony 包，按 sample_id 进行 Harmony 校正。\n")
    
    seu_mal <- harmony::RunHarmony(
      object = seu_mal,
      group.by.vars = "sample_id",
      reduction.use = "pca",
      dims.use = dims_use,
      reduction.save = "harmony",
      verbose = FALSE
    )
    
    use_harmony <- TRUE
  } else {
    cat("未安装 harmony 包，使用 PCA 结果继续。\n")
  }
}

reduction_use <- if (use_harmony) "harmony" else "pca"

cat("后续降维聚类使用 reduction：", reduction_use, "\n")

seu_mal <- RunUMAP(
  seu_mal,
  reduction = reduction_use,
  dims = dims_use,
  verbose = FALSE
)

seu_mal <- FindNeighbors(
  seu_mal,
  reduction = reduction_use,
  dims = dims_use,
  verbose = FALSE
)

seu_mal <- FindClusters(
  seu_mal,
  resolution = resolution_use,
  verbose = FALSE
)

seu_mal[[recluster_col]] <- as.character(Idents(seu_mal))

cat("恶性细胞重分群完成。\n")
cat("新 cluster 分布：\n")
print(table(seu_mal[[recluster_col]][, 1]))
cat("\n")


# =================================================
# 4. 绘制恶性细胞分群图
# =================================================
cat("绘制恶性细胞分群图...\n")

p_mal_cluster <- DimPlot(
  seu_mal,
  reduction = "umap",
  group.by = recluster_col,
  label = TRUE,
  repel = TRUE,
  raster = FALSE
) +
  ggtitle("Malignant cells reclustering") +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

p_mal_sample <- DimPlot(
  seu_mal,
  reduction = "umap",
  group.by = "sample_id",
  raster = FALSE
) +
  ggtitle("Malignant cells by sample") +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

p_mal_combined <- p_mal_cluster | p_mal_sample

ggsave(
  filename = file.path(plot_dir, "UMAP_malignant_recluster.png"),
  plot = p_mal_combined,
  width = 14,
  height = 6,
  dpi = 300
)

ggsave(
  filename = file.path(plot_dir, "UMAP_malignant_recluster.pdf"),
  plot = p_mal_combined,
  width = 14,
  height = 6
)

# =================================================
# 5. 读取基因集文件
# =================================================
cat("=================================================\n")
cat("读取基因集文件 ...\n")
cat("=================================================\n")
cat("基因集文件：", geneset_file, "\n")

if (!file.exists(geneset_file)) {
  stop("找不到基因集文件：", geneset_file)
}

geneset_df <- readr::read_csv(geneset_file, show_col_types = FALSE)
geneset_df <- as.data.frame(geneset_df, stringsAsFactors = FALSE)

cat("基因集文件维度：", nrow(geneset_df), " x ", ncol(geneset_df), "\n", sep = "")
cat("原始列名：\n")
print(colnames(geneset_df))
cat("\n")

geneset_list_raw <- lapply(colnames(geneset_df), function(set_name) {
  gs <- geneset_df[[set_name]]
  gs <- trimws(gs)
  gs <- unique(gs[!is.na(gs) & gs != ""])
  gs
})
names(geneset_list_raw) <- colnames(geneset_df)

geneset_list_raw <- geneset_list_raw[sapply(geneset_list_raw, length) > 0]

if (length(geneset_list_raw) == 0) {
  stop("未从基因集文件中解析出任何有效基因集")
}

clean_set_names <- names(geneset_list_raw)
clean_set_names <- gsub("[^A-Za-z0-9_]+", "_", clean_set_names)
clean_set_names <- gsub("_+", "_", clean_set_names)
clean_set_names <- gsub("^_|_$", "", clean_set_names)
clean_set_names <- make.unique(clean_set_names)

geneset_list <- geneset_list_raw
names(geneset_list) <- clean_set_names

geneset_name_map <- data.frame(
  original_name = names(geneset_list_raw),
  clean_name = names(geneset_list),
  stringsAsFactors = FALSE
)

write.csv(
  geneset_name_map,
  file = file.path(table_dir, "geneset_name_mapping.csv"),
  row.names = FALSE
)

cat("清理后的基因集名称：\n")
print(names(geneset_list))
cat("\n")

cat("共解析出 ", length(geneset_list), " 个基因集。\n", sep = "")

# =================================================
# 6. 按对象基因过滤基因集
# =================================================
cat("=================================================\n")
cat("过滤并匹配对象中的基因集 ...\n")
cat("=================================================\n")

genes_in_obj <- rownames(seu_mal)

geneset_list_filtered <- lapply(geneset_list, function(gs) {
  intersect(gs, genes_in_obj)
})

geneset_stat <- data.frame(
  geneset = names(geneset_list_filtered),
  n_input = sapply(geneset_list, length),
  n_matched = sapply(geneset_list_filtered, length),
  stringsAsFactors = FALSE
)

write.csv(
  geneset_stat,
  file = file.path(table_dir, "geneset_match_stat.csv"),
  row.names = FALSE
)

cat("基因集匹配统计：\n")
print(geneset_stat)
cat("\n")

geneset_list_use <- geneset_list_filtered[sapply(geneset_list_filtered, length) >= min_genes_per_set]

if (length(geneset_list_use) == 0) {
  stop("没有任何基因集在对象中匹配到至少 ", min_genes_per_set, " 个基因")
}

cat("最终用于评分的基因集数量：", length(geneset_list_use), "\n
")

# =================================================
# 7. 进行基因集评分
# =================================================
cat("=================================================\n")
cat("进行基因集评分 ...\n")
cat("=================================================\n")

score_name_map <- data.frame(
  geneset = names(geneset_list_use),
  score_column = NA_character_,
  n_matched = sapply(geneset_list_use, length),
  stringsAsFactors = FALSE
)

for (i in seq_along(geneset_list_use)) {
  set_name <- names(geneset_list_use)[i]
  genes_now <- geneset_list_use[[set_name]]
  prefix_now <- paste0(module_score_prefix, "_", set_name, "_")
  
  cat("AddModuleScore: ", set_name, " (", length(genes_now), " genes)\n", sep = "")
  
  seu_mal <- AddModuleScore(
    object = seu_mal,
    features = list(genes_now),
    name = prefix_now,
    assay = "RNA",
    search = FALSE
  )
  
  old_col <- paste0(prefix_now, "1")
  new_col <- paste0(module_score_prefix, "_", set_name)
  
  if (old_col %in% colnames(seu_mal@meta.data)) {
    seu_mal@meta.data[[new_col]] <- seu_mal@meta.data[[old_col]]
    score_name_map$score_column[i] <- new_col
  } else {
    warning("未找到 AddModuleScore 生成的列：", old_col)
  }
}

score_name_map <- score_name_map[!is.na(score_name_map$score_column), , drop = FALSE]
write.csv(
  score_name_map,
  file = file.path(table_dir, "geneset_score_column_mapping.csv"),
  row.names = FALSE
)

score_cols <- score_name_map$score_column

if (length(score_cols) == 0) {
  stop("未成功生成任何基因集评分列")
}

cat("生成的评分列：\n")
print(score_cols)
cat("\n")

# =================================================
# 8. 输出每个样本的基因集评分汇总
# =================================================
cat("=================================================\n")
cat("汇总每个样本的基因集评分 ...\n")
cat("=================================================\n")

score_df <- seu_mal@meta.data %>%
  dplyr::select(sample_id, all_of(recluster_col), all_of(score_cols))

sample_score_summary <- score_df %>%
  group_by(sample_id) %>%
  summarise(across(all_of(score_cols), ~mean(.x, na.rm = TRUE)), .groups = "drop")

write.csv(
  sample_score_summary,
  file = file.path(table_dir, "sample_level_geneset_scores_mean.csv"),
  row.names = FALSE
)

sample_cluster_score_summary <- score_df %>%
  group_by(sample_id, .data[[recluster_col]]) %>%
  summarise(across(all_of(score_cols), ~mean(.x, na.rm = TRUE)), .groups = "drop")

write.csv(
  sample_cluster_score_summary,
  file = file.path(table_dir, "sample_by_malignantCluster_geneset_scores_mean.csv"),
  row.names = FALSE
)

cat("已保存样本层面和样本×恶性cluster层面的基因集评分表。\n
")

# =================================================
# 9. 输出基因集可视化
# =================================================
cat("=================================================\n")
cat("输出基因集评分图 ...\n")
cat("=================================================\n")

geneset_plot_dir <- file.path(plot_dir, "geneset_scores")
dir.create(geneset_plot_dir, recursive = TRUE, showWarnings = FALSE)

for (sc in score_cols) {
  p_feat <- FeaturePlot(
    seu_mal,
    features = sc,
    reduction = "umap"
  ) +
    ggtitle(sc) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  
  ggsave(
    filename = file.path(geneset_plot_dir, paste0("FeaturePlot_", sc, ".png")),
    plot = p_feat,
    width = 6,
    height = 5,
    dpi = 300
  )
  
  ggsave(
    filename = file.path(geneset_plot_dir, paste0("FeaturePlot_", sc, ".pdf")),
    plot = p_feat,
    width = 6,
    height = 5
  )
  
  p_vln_cluster <- VlnPlot(
    seu_mal,
    features = sc,
    group.by = recluster_col,
    pt.size = 0
  ) +
    ggtitle(paste0(sc, " by malignant cluster")) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1),
      axis.title.x = element_blank()
    )
  
  ggsave(
    filename = file.path(geneset_plot_dir, paste0("VlnPlot_cluster_", sc, ".png")),
    plot = p_vln_cluster,
    width = 9,
    height = 5,
    dpi = 300
  )
  
  ggsave(
    filename = file.path(geneset_plot_dir, paste0("VlnPlot_cluster_", sc, ".pdf")),
    plot = p_vln_cluster,
    width = 9,
    height = 5
  )
  
  p_vln_sample <- VlnPlot(
    seu_mal,
    features = sc,
    group.by = "sample_id",
    pt.size = 0
  ) +
    ggtitle(paste0(sc, " by sample")) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1),
      axis.title.x = element_blank()
    )
  
  ggsave(
    filename = file.path(geneset_plot_dir, paste0("VlnPlot_sample_", sc, ".png")),
    plot = p_vln_sample,
    width = 10,
    height = 5,
    dpi = 300
  )
  
  ggsave(
    filename = file.path(geneset_plot_dir, paste0("VlnPlot_sample_", sc, ".pdf")),
    plot = p_vln_sample,
    width = 10,
    height = 5
  )
}

cat("基因集评分图已保存。\n
")

# =================================================
# 10. 保存恶性细胞对象
# =================================================
cat("保存恶性细胞对象...\n")

saveRDS(
  seu_mal,
  file = file.path(rds_dir, "GBM_malignant_reclustered_geneset_scored.rds")
)

cat("已保存恶性细胞对象。\n
")

# =================================================
# 11. session info
# =================================================
writeLines(
  capture.output(sessionInfo()),
  con = file.path(out_root, "sessionInfo_03C.txt")
)

cat("=================================================\n")
cat("03C 完成
")
cat("输出目录：", out_root, "\n")
cat("主要输出：\n")
cat("- 恶性细胞重分群对象
")
cat("- UMAP 恶性细胞分群图
")
cat("- geneset_name_mapping.csv
")
cat("- geneset_match_stat.csv
")
cat("- sample_level_geneset_scores_mean.csv
")
cat("- sample_by_malignantCluster_geneset_scores_mean.csv
")
cat("- FeaturePlot / VlnPlot for geneset scores
")
cat("=================================================\n")
