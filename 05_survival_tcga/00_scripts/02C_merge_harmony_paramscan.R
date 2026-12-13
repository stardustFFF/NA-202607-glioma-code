# ============================================================
# 02C_merge_harmony_paramscan.R
#
# 功能：
# 1. 读取单样本 copykat 对象 *_with_doublet_copykat_umap.rds
# 2. 提取 singlet 并合并
# 3. 统一做 Normalize / HVG / Scale / PCA / Harmony
# 4. 扫描多个 dims_harmony + res_harmony 参数组合
# 5. 输出每组参数对应的 UMAP、RDS、统计表
# ============================================================

rm(list = ls())
gc()

options(stringsAsFactors = FALSE)
set.seed(1234)

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(ggplot2)
  library(harmony)
})

# ============================================================
# 0. 参数设置
# ============================================================

proj_dir <- "R:/SY_IDHwtScRNA"

# 预处理参数
nfeatures_merge <- 3000
npcs_merge <- 50

# Harmony参数
harmony_group_var <- "sample_id"

# 扫描参数组合
dims_candidates <- list(
  `d20` = 1:20,
  `d30` = 1:30,
  `d40` = 1:40,
  `d50` = 1:50
)

res_candidates <- 0.4

# copykat颜色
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

# 是否覆盖已有结果
overwrite_paramscan <- FALSE

# ============================================================
# 1. 路径设置
# ============================================================

rds_cnv_dir <- file.path(proj_dir, "02_rds", "cnv")
rds_merged_dir <- file.path(proj_dir, "02_rds", "merged_objects")

result_cluster_dir <- file.path(proj_dir, "03_results", "clustering")
result_cnv_dir <- file.path(proj_dir, "03_results", "CNV")
result_table_dir <- file.path(proj_dir, "03_results", "tables")

paramscan_dir <- file.path(result_cluster_dir, "02C_harmony_paramscan")
paramscan_rds_dir <- file.path(rds_merged_dir, "02C_harmony_paramscan_rds")

dir.create(rds_merged_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(result_cluster_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(result_cnv_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(result_table_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(paramscan_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(paramscan_rds_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 2. 读取单样本 copykat 对象并提取 singlet
# ============================================================

singlet_list_for_merge <- list()
sample_merge_summary <- data.frame()

rds_files <- list.files(
  rds_cnv_dir,
  pattern = "_with_doublet_copykat_umap.rds$",
  full.names = TRUE
)

if (length(rds_files) == 0) {
  stop("没有找到 *_with_doublet_copykat_umap.rds，请先运行 02B_singlesample_copykat_batch.R")
}

cat("检测到单样本 copykat 对象数：", length(rds_files), "\n")

for (f in rds_files) {
  
  sample_id <- gsub("_with_doublet_copykat_umap.rds$", "", basename(f))
  seu_all <- readRDS(f)
  
  if (!"scDblFinder.class" %in% colnames(seu_all@meta.data)) {
    stop("样本缺少 scDblFinder.class 列: ", sample_id)
  }
  if (!"copykat.pred" %in% colnames(seu_all@meta.data)) {
    stop("样本缺少 copykat.pred 列: ", sample_id)
  }
  
  if (!"sample_id" %in% colnames(seu_all@meta.data)) {
    seu_all$sample_id <- sample_id
  }
  if (!"orig.ident" %in% colnames(seu_all@meta.data)) {
    seu_all$orig.ident <- sample_id
  }
  
  seu_singlet <- subset(seu_all, subset = scDblFinder.class == "singlet")
  
  if (ncol(seu_singlet) == 0) {
    warning("样本无 singlet，跳过: ", sample_id)
    next
  }
  
  DefaultAssay(seu_singlet) <- "RNA"
  seu_singlet$sample_id <- sample_id
  seu_singlet$orig.ident <- sample_id
  
  seu_singlet$copykat.pred <- as.character(seu_singlet$copykat.pred)
  seu_singlet$copykat.pred[is.na(seu_singlet$copykat.pred)] <- "not.defined"
  
  cat("\n------------------------------------\n")
  cat("样本:", sample_id, "\n")
  cat("singlet细胞数:", ncol(seu_singlet), "\n")
  print(table(seu_singlet$copykat.pred, useNA = "ifany"))
  
  tmp_sum <- as.data.frame(table(seu_singlet$copykat.pred), stringsAsFactors = FALSE)
  colnames(tmp_sum) <- c("copykat.pred", "n_cells")
  tmp_sum$sample_id <- sample_id
  tmp_sum$n_singlet_total <- ncol(seu_singlet)
  sample_merge_summary <- rbind(sample_merge_summary, tmp_sum)
  
  singlet_list_for_merge[[sample_id]] <- seu_singlet
}

if (length(singlet_list_for_merge) == 0) {
  stop("没有可用于 merge 的 singlet 对象")
}

write.csv(
  sample_merge_summary,
  file = file.path(result_table_dir, "sample_singlet_copykat_summary_for_merge.csv"),
  row.names = FALSE
)

# ============================================================
# 3. merge singlet
# ============================================================

if (length(singlet_list_for_merge) == 1) {
  seu_merged <- singlet_list_for_merge[[1]]
} else {
  seu_merged <- merge(
    x = singlet_list_for_merge[[1]],
    y = singlet_list_for_merge[-1],
    add.cell.ids = names(singlet_list_for_merge),
    project = "GBM_scRNA_singlet_copykat"
  )
}

cat("\n====================================\n")
cat("合并后 singlet 细胞数：", ncol(seu_merged), "\n")
cat("合并后基因数：", nrow(seu_merged), "\n")

seu_merged$copykat.pred <- as.character(seu_merged$copykat.pred)
seu_merged$copykat.pred[is.na(seu_merged$copykat.pred)] <- "not.defined"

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
extra_levels <- setdiff(unique(seu_merged$copykat.pred), copykat_levels)
copykat_levels <- c(copykat_levels, extra_levels)
seu_merged$copykat.pred <- factor(seu_merged$copykat.pred, levels = copykat_levels)

saveRDS(
  seu_merged,
  file = file.path(rds_merged_dir, "GBM_merged_singlet_before_harmony.rds")
)

# ============================================================
# 4. 统一预处理 + PCA + Harmony（只做一次）
# ============================================================

DefaultAssay(seu_merged) <- "RNA"

cat("\n开始统一预处理...\n")

seu_merged <- NormalizeData(seu_merged, verbose = FALSE)

seu_merged <- FindVariableFeatures(
  seu_merged,
  selection.method = "vst",
  nfeatures = nfeatures_merge,
  verbose = FALSE
)

seu_merged <- ScaleData(
  seu_merged,
  features = VariableFeatures(seu_merged),
  verbose = FALSE
)

seu_merged <- RunPCA(
  seu_merged,
  npcs = npcs_merge,
  verbose = FALSE
)

p_elbow <- ElbowPlot(seu_merged, ndims = npcs_merge)
ggsave(
  filename = file.path(paramscan_dir, "GBM_ElbowPlot_before_Harmony.png"),
  plot = p_elbow,
  width = 6,
  height = 4
)

cat("开始运行 Harmony...\n")

seu_merged <- RunHarmony(
  object = seu_merged,
  group.by.vars = harmony_group_var,
  reduction.use = "pca"
)
saveRDS(
  seu_merged,
  file = file.path(paramscan_rds_dir, "GBM_merged_singlet_after_harmony_base.rds")
)

# ============================================================
# 5. 参数扫描
# ============================================================

param_overview <- data.frame()

for (dims_name in names(dims_candidates)) {
  
  dims_use <- dims_candidates[[dims_name]]
  
  for (res_use in res_candidates) {
    
    tag <- paste0(dims_name, "_res", gsub("\\.", "p", as.character(res_use)))
    cat("\n====================================================\n")
    cat("开始参数组合:", tag, "\n")
    cat("dims =", paste(range(dims_use), collapse = ":"), 
        "| resolution =", res_use, "\n")
    cat("====================================================\n")
    
    out_rds <- file.path(paramscan_rds_dir, paste0("GBM_merged_", tag, ".rds"))
    
    if (file.exists(out_rds) && !overwrite_paramscan) {
      cat("已存在结果，跳过：", tag, "\n")
      next
    }
    
    seu_tmp <- seu_merged
    
    seu_tmp <- FindNeighbors(
      seu_tmp,
      reduction = "harmony",
      dims = dims_use,
      verbose = FALSE
    )
    
    seu_tmp <- FindClusters(
      seu_tmp,
      resolution = res_use,
      verbose = FALSE
    )
    
    seu_tmp <- RunUMAP(
      seu_tmp,
      reduction = "harmony",
      dims = dims_use,
      verbose = FALSE
    )
    
    saveRDS(seu_tmp, file = out_rds)
    
    # -------------------------
    # 统计
    # -------------------------
    n_clusters <- length(unique(seu_tmp$seurat_clusters))
    cluster_sizes <- as.data.frame(table(seu_tmp$seurat_clusters), stringsAsFactors = FALSE)
    colnames(cluster_sizes) <- c("cluster", "n_cells")
    cluster_sizes$prop <- cluster_sizes$n_cells / sum(cluster_sizes$n_cells)
    cluster_sizes$param_tag <- tag
    
    write.csv(
      cluster_sizes,
      file = file.path(paramscan_dir, paste0("cluster_sizes_", tag, ".csv")),
      row.names = FALSE
    )
    
    cluster_sample_summary <- seu_tmp@meta.data %>%
      dplyr::select(sample_id, seurat_clusters) %>%
      dplyr::group_by(seurat_clusters, sample_id) %>%
      dplyr::summarise(n_cells = dplyr::n(), .groups = "drop") %>%
      dplyr::group_by(seurat_clusters) %>%
      dplyr::mutate(prop_in_cluster = n_cells / sum(n_cells)) %>%
      dplyr::ungroup()
    
    write.csv(
      cluster_sample_summary,
      file = file.path(paramscan_dir, paste0("cluster_by_sample_", tag, ".csv")),
      row.names = FALSE
    )
    
    cluster_copykat_summary <- seu_tmp@meta.data %>%
      dplyr::select(seurat_clusters, copykat.pred) %>%
      dplyr::group_by(seurat_clusters, copykat.pred) %>%
      dplyr::summarise(n_cells = dplyr::n(), .groups = "drop") %>%
      dplyr::group_by(seurat_clusters) %>%
      dplyr::mutate(prop_in_cluster = n_cells / sum(n_cells)) %>%
      dplyr::ungroup()
    
    write.csv(
      cluster_copykat_summary,
      file = file.path(paramscan_dir, paste0("cluster_by_copykat_", tag, ".csv")),
      row.names = FALSE
    )
    
    # -------------------------
    # 作图
    # -------------------------
    p_cluster <- DimPlot(
      seu_tmp,
      reduction = "umap",
      group.by = "seurat_clusters",
      label = TRUE,
      repel = TRUE
    ) + ggtitle(paste0("Harmony UMAP by cluster: ", tag))
    
    ggsave(
      filename = file.path(paramscan_dir, paste0("UMAP_cluster_", tag, ".png")),
      plot = p_cluster,
      width = 7,
      height = 6
    )
    
    p_sample <- DimPlot(
      seu_tmp,
      reduction = "umap",
      group.by = "sample_id"
    ) + ggtitle(paste0("Harmony UMAP by sample: ", tag))
    
    ggsave(
      filename = file.path(paramscan_dir, paste0("UMAP_sample_", tag, ".png")),
      plot = p_sample,
      width = 8,
      height = 6
    )
    
    present_ck <- intersect(names(ck_cols), unique(as.character(seu_tmp$copykat.pred)))
    ck_cols_use <- ck_cols[present_ck]
    
    p_copykat <- DimPlot(
      seu_tmp,
      reduction = "umap",
      group.by = "copykat.pred",
      cols = ck_cols_use
    ) + ggtitle(paste0("Harmony UMAP by copykat: ", tag))
    
    ggsave(
      filename = file.path(paramscan_dir, paste0("UMAP_copykat_", tag, ".png")),
      plot = p_copykat,
      width = 8,
      height = 6
    )
    
    # -------------------------
    # 参数总览
    # -------------------------
    param_overview <- rbind(
      param_overview,
      data.frame(
        param_tag = tag,
        dims_name = dims_name,
        dims_min = min(dims_use),
        dims_max = max(dims_use),
        n_dims = length(dims_use),
        resolution = res_use,
        n_clusters = n_clusters,
        n_cells_total = ncol(seu_tmp),
        stringsAsFactors = FALSE
      )
    )
    
    gc()
  }
}

write.csv(
  param_overview,
  file = file.path(paramscan_dir, "paramscan_overview.csv"),
  row.names = FALSE
)

cat("\n============================================================\n")
cat("02C_merge_harmony_paramscan.R 运行完成！\n")
cat("参数扫描结果目录：", paramscan_dir, "\n")
cat("RDS目录：", paramscan_rds_dir, "\n")
cat("参数总览表：", file.path(paramscan_dir, "paramscan_overview.csv"), "\n")
cat("============================================================\n")
