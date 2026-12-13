# ============================================================
# 02_doublet_copykat_harmony.R
#
# 功能：
# 1. 逐样本读取 QC 后 Seurat 对象
# 2. 使用 scDblFinder 去除双细胞（可跳过，如果已完成）
# 3. 每个样本单独做 PCA / UMAP / cluster，展示 singlet / doublet
# 4. 每个样本提取 singlet
# 5. 每个样本 singlet 单独跑 copykat
# 6. copykat 结果映射回每个样本 UMAP
# 7. 合并所有 singlet
# 8. 合并后做 Normalize / HVG / Scale / PCA
# 9. Harmony 去批次
# 10. 基于 Harmony 做 UMAP / cluster
# 11. copykat 结果映射回合并后的 Harmony UMAP
# 12. 输出 cluster × CNV 和 sample × CNV 统计
# ============================================================

rm(list = ls())
gc()

options(stringsAsFactors = FALSE)
set.seed(1234)

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(patchwork)
  library(ggplot2)
  library(data.table)
  library(SingleCellExperiment)
  library(scDblFinder)
  library(harmony)
  library(copykat)
})

# ============================================================
# 0. 参数设置
# ============================================================

proj_dir <- "R:/SY_IDHwtScRNA"

# 如果你已经完成 scDblFinder，并且已经生成：
# 02_rds/doublet_removed/*_with_doublet_info.rds
# 那这里改成 FALSE，就会直接从“单样本 UMAP + copykat”开始跑
rerun_scDblFinder <- FALSE

# 单样本降维参数
dims_sample <- 1:20
res_sample <- 0.4

# 合并后 Harmony 参数
dims_harmony <- 1:30
res_harmony <- 0.5

# copykat 参数
copykat_cores <- 1

# ============================================================
# 1. 路径设置
# ============================================================

rds_in_dir <- file.path(proj_dir, "02_rds", "seurat_objects")
rds_doublet_dir <- file.path(proj_dir, "02_rds", "doublet_removed")
rds_merged_dir <- file.path(proj_dir, "02_rds", "merged_objects")
rds_cnv_dir <- file.path(proj_dir, "02_rds", "cnv")

result_doublet_dir <- file.path(proj_dir, "03_results", "doublet")
result_doublet_umap_dir <- file.path(result_doublet_dir, "per_sample_umap")
result_cnv_dir <- file.path(proj_dir, "03_results", "CNV")
result_cluster_dir <- file.path(proj_dir, "03_results", "clustering")
result_table_dir <- file.path(proj_dir, "03_results", "tables")

dir.create(rds_doublet_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(rds_merged_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(rds_cnv_dir, showWarnings = FALSE, recursive = TRUE)

dir.create(result_doublet_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(result_doublet_umap_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(result_cnv_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(result_cluster_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(result_table_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 2. 读取样本信息
# ============================================================

rds_files <- list.files(
  rds_in_dir,
  pattern = "_filtered_seurat.rds$",
  full.names = TRUE
)

if (length(rds_files) == 0) {
  stop("没有找到 *_filtered_seurat.rds，请先运行 01_load_data_QC.R")
}

sample_ids <- gsub("_filtered_seurat.rds$", "", basename(rds_files))

cat("检测到样本数：", length(rds_files), "\n")
print(sample_ids)

# ============================================================
# 3. 逐样本 scDblFinder
# ============================================================

if (rerun_scDblFinder) {
  
  cat("\n=================================================\n")
  cat("开始重新运行逐样本 scDblFinder ...\n")
  cat("=================================================\n")
  
  doublet_summary <- data.frame()
  
  for (i in seq_along(rds_files)) {
    
    sample_id <- sample_ids[i]
    cat("\n==============================\n")
    cat("正在处理样本：", sample_id, "\n")
    cat("==============================\n")
    
    seu <- readRDS(rds_files[i])
    seu$sample_id <- sample_id
    seu$orig.ident <- sample_id
    
    cat("去双细胞前细胞数：", ncol(seu), "\n")
    
    sce <- as.SingleCellExperiment(seu)
    
    sce <- scDblFinder(
      sce,
      samples = sce$sample_id
    )
    
    seu$scDblFinder.class <- sce$scDblFinder.class
    seu$scDblFinder.score <- sce$scDblFinder.score
    
    tab <- table(seu$scDblFinder.class)
    print(tab)
    
    n_before <- ncol(seu)
    n_doublet <- sum(seu$scDblFinder.class == "doublet")
    n_singlet <- sum(seu$scDblFinder.class == "singlet")
    
    doublet_summary <- rbind(
      doublet_summary,
      data.frame(
        sample_id = sample_id,
        cells_before_doublet_filter = n_before,
        singlets = n_singlet,
        doublets = n_doublet,
        doublet_rate = round(n_doublet / n_before, 4)
      )
    )
    
    saveRDS(
      seu,
      file = file.path(rds_doublet_dir, paste0(sample_id, "_with_doublet_info.rds"))
    )
    
    seu_singlet <- subset(seu, subset = scDblFinder.class == "singlet")
    
    saveRDS(
      seu_singlet,
      file = file.path(rds_doublet_dir, paste0(sample_id, "_singlet_seurat.rds"))
    )
    
    p_doublet <- VlnPlot(
      seu,
      features = "scDblFinder.score",
      group.by = "scDblFinder.class",
      pt.size = 0.1
    ) + ggtitle(paste0(sample_id, " scDblFinder score"))
    
    ggsave(
      filename = file.path(result_doublet_dir, paste0(sample_id, "_scDblFinder_score.png")),
      plot = p_doublet,
      width = 6,
      height = 4
    )
    
    gc()
  }
  
  write.csv(
    doublet_summary,
    file = file.path(result_table_dir, "doublet_summary_scDblFinder.csv"),
    row.names = FALSE
  )
  
  cat("\n双细胞去除完成。\n")
  print(doublet_summary)
  
} else {
  cat("\n=================================================\n")
  cat("跳过 scDblFinder：使用已有的 *_with_doublet_info.rds 继续分析
")
}

# ============================================================
# 4. 每个样本单独 PCA / UMAP / cluster，展示 doublet
# ============================================================
# 
# doublet_rds_files <- list.files(
#   rds_doublet_dir,
#   pattern = "_with_doublet_info.rds$",
#   full.names = TRUE
# )
# 
# if (length(doublet_rds_files) == 0) {
#   stop("没有找到 *_with_doublet_info.rds，请先运行 scDblFinder 或确认文件路径")
# }
# 
# for (f in doublet_rds_files) {
#   
#   sample_id <- gsub("_with_doublet_info.rds$", "", basename(f))
#   cat("\n=================================================\n")
#   cat("单样本 UMAP / cluster / doublet 展示：", sample_id, "\n")
#   cat("=================================================\n")
#   
#   seu <- readRDS(f)
#   DefaultAssay(seu) <- "RNA"
#   
#   # 若 data layer 不存在，NormalizeData 会创建
#   seu <- NormalizeData(seu, verbose = FALSE)
#   seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
#   seu <- ScaleData(seu, features = rownames(seu), verbose = FALSE)
#   seu <- RunPCA(seu, npcs = 30, verbose = FALSE)
#   seu <- FindNeighbors(seu, dims = dims_sample, verbose = FALSE)
#   seu <- FindClusters(seu, resolution = res_sample, verbose = FALSE)
#   seu <- RunUMAP(seu, dims = dims_sample, verbose = FALSE)
#   
#   saveRDS(
#     seu,
#     file = file.path(rds_doublet_dir, paste0(sample_id, "_with_doublet_info_umap.rds"))
#   )
#   
#   p_cluster <- DimPlot(
#     seu,
#     reduction = "umap",
#     group.by = "seurat_clusters",
#     label = TRUE,
#     repel = TRUE
#   ) + ggtitle(paste0(sample_id, " UMAP by cluster"))
#   
#   p_class <- DimPlot(
#     seu,
#     reduction = "umap",
#     group.by = "scDblFinder.class",
#     cols = c("singlet" = "#1f78b4", "doublet" = "#e31a1c")
#   ) + ggtitle(paste0(sample_id, " UMAP by singlet/doublet"))
#   
#   p_score <- FeaturePlot(
#     seu,
#     reduction = "umap",
#     features = "scDblFinder.score"
#   ) + ggtitle(paste0(sample_id, " UMAP by scDblFinder score"))
#   
#   ggsave(
#     filename = file.path(result_doublet_umap_dir, paste0(sample_id, "_UMAP_clusters.png")),
#     plot = p_cluster, width = 6, height = 5
#   )
#   ggsave(
#     filename = file.path(result_doublet_umap_dir, paste0(sample_id, "_UMAP_doublet_class.png")),
#     plot = p_class, width = 6, height = 5
#   )
#   ggsave(
#     filename = file.path(result_doublet_umap_dir, paste0(sample_id, "_UMAP_doublet_score.png")),
#     plot = p_score, width = 6, height = 5
#   )
#   
#   gc()
# }
# 
# # ============================================================
# # 5.1 每个样本 singlet 单独跑 copykat，并映射回单样本 UMAP
# # ============================================================
# 
# umap_rds_files <- list.files(
#   rds_doublet_dir,
#   pattern = "_with_doublet_info_umap.rds$",
#   full.names = TRUE
# )
# 
# if (length(umap_rds_files) == 0) {
#   stop("没有找到 *_with_doublet_info_umap.rds")
# }
# 
# copykat_summary <- data.frame()
# singlet_list_for_merge <- list()
# 
# for (f in umap_rds_files) {
#   
#   sample_id <- gsub("_with_doublet_info_umap.rds$", "", basename(f))
#   cat("\n=================================================\n")
#   cat("逐样本运行 copykat：", sample_id, "\n")
#   cat("=================================================\n")
#   
#   seu_all <- readRDS(f)
#   
#   # 提取 singlet
#   seu_singlet <- subset(seu_all, subset = scDblFinder.class == "singlet")
#   cat("singlet cell number:", ncol(seu_singlet), "\n")
#   
#   # copykat 输入必须尽量使用 raw counts
#   counts_mat <- GetAssayData(seu_singlet, assay = "RNA", layer = "counts")
#   counts_mat <- as.matrix(counts_mat)
#   
#   # 跳过过小样本
#   if (ncol(counts_mat) < 200) {
#     cat("样本细胞数过少，跳过 copykat:", sample_id, "\n")
#     seu_all$copykat.pred <- ifelse(
#       seu_all$scDblFinder.class == "doublet",
#       "doublet_removed",
#       "not_run_small_sample"
#     )
#     
#     saveRDS(
#       seu_all,
#       file = file.path(rds_cnv_dir, paste0(sample_id, "_with_doublet_copykat_umap.rds"))
#     )
#     
#     singlet_list_for_merge[[sample_id]] <- subset(seu_all, subset = scDblFinder.class == "singlet")
#     next
#   }
#   
#   # 运行 copykat
#   ck <- tryCatch({
#     copykat(
#       rawmat = counts_mat,
#       id.type = "S",
#       ngene.chr = 5,
#       win.size = 25,
#       KS.cut = 0.1,
#       sam.name = sample_id,
#       distance = "euclidean",
#       norm.cell.names = "",
#       output.seg = FALSE,
#       plot.genes = TRUE,
#       genome = "hg20",
#       n.cores = copykat_cores
#     )
#   }, error = function(e) {
#     message("copykat 运行失败: ", sample_id, " | ", e$message)
#     return(NULL)
#   })
#   
#   # 初始化
#   seu_all$copykat.pred <- ifelse(
#     seu_all$scDblFinder.class == "doublet",
#     "doublet_removed",
#     "not.defined"
#   )
#   
#   if (!is.null(ck)) {
#     
#     saveRDS(
#       ck,
#       file = file.path(rds_cnv_dir, paste0(sample_id, "_copykat_result.rds"))
#     )
#     
#     pred <- ck$prediction
#     
#     write.csv(
#       pred,
#       file = file.path(result_cnv_dir, paste0(sample_id, "_copykat_prediction.csv"))
#     )
#     
#     common_cells <- intersect(colnames(seu_all), pred$cell.names)
#     if ("copykat.pred" %in% colnames(pred)) {
#       seu_all$copykat.pred[common_cells] <- pred$copykat.pred[match(common_cells, pred$cell.names)]
#     }
#     
#     if ("copykat.pred" %in% colnames(pred)) {
#       seu_all$copykat.pred[match(common_cells, colnames(seu_all))] <- pred[common_cells, "copykat.pred"]
#     }
#   }
#   
#   # 保存带 copykat 注释的单样本对象
#   saveRDS(
#     seu_all,
#     file = file.path(rds_cnv_dir, paste0(sample_id, "_with_doublet_copykat_umap.rds"))
#   )
#   
#   # 输出单样本 copykat UMAP
#   p_ck <- DimPlot(
#     seu_all,
#     reduction = "umap",
#     group.by = "copykat.pred"
#   ) + ggtitle(paste0(sample_id, " UMAP by copykat"))
#   
#   ggsave(
#     filename = file.path(result_cnv_dir, paste0(sample_id, "_UMAP_copykat_pred.png")),
#     plot = p_ck,
#     width = 6,
#     height = 5
#   )
#   
#   # 统计
#   tmp <- as.data.frame(table(seu_all$copykat.pred))
#   colnames(tmp) <- c("copykat.pred", "n_cells")
#   tmp$sample_id <- sample_id
#   copykat_summary <- rbind(copykat_summary, tmp)
#   
#   # 仅保留 singlet 用于后续合并
#   seu_singlet2 <- subset(seu_all, subset = scDblFinder.class == "singlet")
#   singlet_list_for_merge[[sample_id]] <- seu_singlet2
#   
#   gc()
# }
# 
# write.csv(
#   copykat_summary,
#   file = file.path(result_table_dir, "copykat_summary_per_sample.csv"),
#   row.names = FALSE
# )
# ============================================================
# 5.2 逐样本 copykat —— 已跳过（因为已用批量替换脚本修复好 .rds 文件）
# ============================================================

# 直接读取修复后的单样本全量对象，并提取 singlet 准备合并
singlet_list_for_merge <- list()

umap_rds_files <- list.files(
  rds_cnv_dir,
  pattern = "_with_doublet_copykat_umap.rds$",
  full.names = TRUE
)

for (f in umap_rds_files) {
  sample_id <- gsub("_with_doublet_copykat_umap.rds$", "", basename(f))
  seu_all <- readRDS(f)
  
  # 只保留 singlet
  seu_singlet <- subset(seu_all, subset = scDblFinder.class == "singlet")
  singlet_list_for_merge[[sample_id]] <- seu_singlet
}
# ============================================================
# 6. 合并所有 singlet
# ============================================================

if (length(singlet_list_for_merge) == 0) {
  stop("没有可用于合并的 singlet 对象")
}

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

cat("合并后 singlet 细胞数：", ncol(seu_merged), "\n")
cat("合并后基因数：", nrow(seu_merged), "\n")

saveRDS(
  seu_merged,
  file = file.path(rds_merged_dir, "GBM_merged_singlet_before_harmony.rds")
)

# ============================================================
# 7. 合并后标准预处理 + Harmony
# ============================================================

DefaultAssay(seu_merged) <- "RNA"

seu_merged <- NormalizeData(seu_merged, verbose = FALSE)
seu_merged <- FindVariableFeatures(seu_merged, selection.method = "vst", nfeatures = 3000, verbose = FALSE)
seu_merged <- ScaleData(seu_merged, features = rownames(seu_merged), verbose = FALSE)
seu_merged <- RunPCA(seu_merged, npcs = 50, verbose = FALSE)

# Elbow plot
p_elbow <- ElbowPlot(seu_merged, ndims = 50)
ggsave(
  filename = file.path(result_cluster_dir, "GBM_ElbowPlot_before_Harmony.png"),
  plot = p_elbow,
  width = 6,
  height = 4
)

# Harmony
seu_merged <- RunHarmony(
  object = seu_merged,
  group.by.vars = "sample_id",
  reduction = "pca",
  assay.use = "RNA"
)

# 基于 harmony 降维结果聚类
seu_merged <- FindNeighbors(
  seu_merged,
  reduction = "harmony",
  dims = dims_harmony,
  verbose = FALSE
)

seu_merged <- FindClusters(
  seu_merged,
  resolution = res_harmony,
  verbose = FALSE
)

seu_merged <- RunUMAP(
  seu_merged,
  reduction = "harmony",
  dims = dims_harmony,
  verbose = FALSE
)

saveRDS(
  seu_merged,
  file = file.path(rds_merged_dir, "GBM_merged_singlet_harmony_copykat.rds")
)

# ============================================================
# 8. 合并后 Harmony UMAP 可视化
# ============================================================

p_umap_cluster <- DimPlot(
  seu_merged,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE
) + ggtitle("Harmony UMAP by cluster")

ggsave(
  filename = file.path(result_cluster_dir, "GBM_Harmony_UMAP_clusters.png"),
  plot = p_umap_cluster,
  width = 7,
  height = 6
)

p_umap_sample <- DimPlot(
  seu_merged,
  reduction = "umap",
  group.by = "sample_id"
) + ggtitle("Harmony UMAP by sample")

ggsave(
  filename = file.path(result_cluster_dir, "GBM_Harmony_UMAP_samples.png"),
  plot = p_umap_sample,
  width = 8,
  height = 6
)

p_umap_copykat <- DimPlot(
  seu_merged,
  reduction = "umap",
  group.by = "copykat.pred"
) + ggtitle("Harmony UMAP by copykat prediction")

ggsave(
  filename = file.path(result_cnv_dir, "GBM_Harmony_UMAP_copykat_pred.png"),
  plot = p_umap_copykat,
  width = 8,
  height = 6
)

# ============================================================
# 9. cluster × CNV 状态统计
# ============================================================

cluster_cnv_summary <- seu_merged@meta.data %>%
  dplyr::select(sample_id, seurat_clusters, copykat.pred) %>%
  group_by(seurat_clusters, copykat.pred) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  group_by(seurat_clusters) %>%
  mutate(prop = n_cells / sum(n_cells)) %>%
  ungroup()

write.csv(
  cluster_cnv_summary,
  file = file.path(result_table_dir, "cluster_by_copykat_summary.csv"),
  row.names = FALSE
)

# ============================================================
# 10. sample × CNV 状态统计
# ============================================================

sample_cnv_summary <- seu_merged@meta.data %>%
  dplyr::select(sample_id, copykat.pred) %>%
  group_by(sample_id, copykat.pred) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  group_by(sample_id) %>%
  mutate(prop = n_cells / sum(n_cells)) %>%
  ungroup()

write.csv(
  sample_cnv_summary,
  file = file.path(result_table_dir, "sample_by_copykat_summary.csv"),
  row.names = FALSE
)

# ============================================================
# 11. 保存最终对象
# ============================================================

saveRDS(
  seu_merged,
  file = file.path(rds_merged_dir, "GBM_merged_singlet_harmony_copykat_final.rds")
)

cat("\n============================================================\n")
cat("02 脚本运行完成！\n")
cat("如果你已经完成了 scDblFinder，本次实际是从第4部分开始继续跑的。\n")
cat("输出对象：\n")
cat("1. 单样本 doublet 对象：", rds_doublet_dir, "\n")
cat("2. 单样本 copykat 对象：", rds_cnv_dir, "\n")
cat("3. 合并 Harmony 对象：", rds_merged_dir, "\n")
cat("4. doublet 图：", result_doublet_umap_dir, "\n")
cat("5. copykat 图：", result_cnv_dir, "\n")
cat("6. 统计表：", result_table_dir, "\n")
cat("============================================================\n")
