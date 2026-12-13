# ============================================================
# 02A_doublet_umap.R
#
# 功能：
# 1. 逐样本读取 QC + 去红 后 Seurat 对象
# 2. 使用 scDblFinder 进行双细胞检测（可跳过）
# 3. 保存带 doublet 注释的单样本对象
# 4. 每个样本单独做 PCA / UMAP / cluster
# 5. 输出 singlet / doublet 可视化
# 6. 为后续单样本 copykat 准备 *_with_doublet_info_umap.rds
# ============================================================

rm(list = ls())
gc()

options(stringsAsFactors = FALSE)
set.seed(1234)

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(SingleCellExperiment)
  library(scDblFinder)
})

# ============================================================
# 0. 参数设置
# ============================================================

proj_dir <- "R:/SY_IDHwtScRNA"

# 是否重新运行 scDblFinder
# TRUE  = 从 *_filtered_seurat.rds 重新跑
# FALSE = 直接使用已有 *_with_doublet_info.rds
rerun_scDblFinder <- TRUE

# 是否重新运行单样本 UMAP
overwrite_sample_umap <- TRUE

# 单样本降维聚类参数
dims_sample <- 1:20
res_sample <- 0.4

# ============================================================
# 1. 路径设置
# ============================================================

rds_in_dir <- file.path(proj_dir, "02_rds", "seurat_objects")
rds_doublet_dir <- file.path(proj_dir, "02_rds", "doublet_removed")

result_doublet_dir <- file.path(proj_dir, "03_results", "doublet")
result_doublet_umap_dir <- file.path(result_doublet_dir, "per_sample_umap")
result_table_dir <- file.path(proj_dir, "03_results", "tables")

dir.create(rds_doublet_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(result_doublet_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(result_doublet_umap_dir, showWarnings = FALSE, recursive = TRUE)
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
  stop("没有找到 *_filtered_seurat.rds，请先运行新的 QC + 去红 脚本。")
}

sample_ids <- gsub("_filtered_seurat.rds$", "", basename(rds_files))

cat("检测到样本数：", length(rds_files), "\n")
print(sample_ids)

# ============================================================
# 3. 逐样本运行 scDblFinder
# ============================================================

if (rerun_scDblFinder) {
  
  cat("\n=================================================\n")
  cat("开始重新运行逐样本 scDblFinder ...\n")
  cat("输入对象：QC + 去红后的 *_filtered_seurat.rds
")
  cat("=================================================\n")
  
  doublet_summary <- data.frame()
  
  for (i in seq_along(rds_files)) {
    
    sample_id <- sample_ids[i]
    cat("\n==============================\n")
    cat("正在处理样本：", sample_id, "\n")
    cat("==============================\n")
    
    seu <- readRDS(rds_files[i])
    
    # 确保 sample_id / orig.ident 存在
    seu$sample_id <- sample_id
    seu$orig.ident <- sample_id
    
    cat("doublet 检测前细胞数：", ncol(seu), "\n")
    
    # Seurat -> SCE
    sce <- as.SingleCellExperiment(seu)
    
    # 逐样本跑 scDblFinder
    sce <- scDblFinder(sce, samples = sce$sample_id)
    
    # 回填结果
    seu$scDblFinder.class <- sce$scDblFinder.class
    seu$scDblFinder.score <- sce$scDblFinder.score
    
    tab <- table(seu$scDblFinder.class)
    print(tab)
    
    n_before <- ncol(seu)
    n_doublet <- sum(seu$scDblFinder.class == "doublet", na.rm = TRUE)
    n_singlet <- sum(seu$scDblFinder.class == "singlet", na.rm = TRUE)
    
    doublet_summary <- rbind(
      doublet_summary,
      data.frame(
        sample_id = sample_id,
        cells_before_doublet_filter = n_before,
        singlets = n_singlet,
        doublets = n_doublet,
        doublet_rate = round(n_doublet / n_before, 4),
        median_scDblFinder_score = median(seu$scDblFinder.score, na.rm = TRUE)
      )
    )
    
    # 保存带 doublet 信息的完整对象
    saveRDS(
      seu,
      file = file.path(rds_doublet_dir, paste0(sample_id, "_with_doublet_info.rds"))
    )
    
    # 保存 singlet 对象
    seu_singlet <- subset(seu, subset = scDblFinder.class == "singlet")
    saveRDS(
      seu_singlet,
      file = file.path(rds_doublet_dir, paste0(sample_id, "_singlet_seurat.rds"))
    )
    
    # score 小提琴图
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
  
  cat("\n双细胞检测完成。\n")
  print(doublet_summary)
  
} else {
  
  cat("\n=================================================\n")
  cat("跳过 scDblFinder：使用已有的 *_with_doublet_info.rds 继续分析
")
  cat("=================================================\n")
}


doublet_rds_files <- list.files(
  rds_doublet_dir,
  pattern = "_with_doublet_info.rds$",
  full.names = TRUE
)

if (length(doublet_rds_files) == 0) {
  stop("没有找到 *_with_doublet_info.rds，请先运行 scDblFinder 或检查路径。")
}

for (f in doublet_rds_files) {
  
  sample_id <- gsub("_with_doublet_info.rds$", "", basename(f))
  out_file <- file.path(rds_doublet_dir, paste0(sample_id, "_with_doublet_info_umap.rds"))
  
  if (file.exists(out_file) && !overwrite_sample_umap) {
    cat("已存在单样本 UMAP 对象，跳过：", sample_id, "\n")
    next
  }
  
# ============================================================
# 4. 每个样本单独 PCA / UMAP / cluster，展示 doublet
# ============================================================
  
  cat("\n=================================================\n")
  cat("单样本 UMAP / cluster / doublet 展示：", sample_id, "\n")
  cat("=================================================\n")
  
  seu <- readRDS(f)
  DefaultAssay(seu) <- "RNA"
  
  if (!"sample_id" %in% colnames(seu@meta.data)) {
    seu$sample_id <- sample_id
  }
  if (!"orig.ident" %in% colnames(seu@meta.data)) {
    seu$orig.ident <- sample_id
  }
  
  if (!"scDblFinder.class" %in% colnames(seu@meta.data)) {
    stop(paste0("样本 ", sample_id, " 缺少 scDblFinder.class，请先运行 doublet 检测。"))
  }
  if (!"scDblFinder.score" %in% colnames(seu@meta.data)) {
    stop(paste0("样本 ", sample_id, " 缺少 scDblFinder.score，请先运行 doublet 检测。"))
  }
  
  # 单样本标准流程
  seu <- NormalizeData(seu, verbose = FALSE)
  seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  seu <- ScaleData(seu, features = VariableFeatures(seu), verbose = FALSE)
  seu <- RunPCA(seu, npcs = 30, verbose = FALSE)
  seu <- FindNeighbors(seu, dims = dims_sample, verbose = FALSE)
  seu <- FindClusters(seu, resolution = res_sample, verbose = FALSE)
  seu <- RunUMAP(seu, dims = dims_sample, verbose = FALSE)
  
  saveRDS(seu, file = out_file)
  
  # UMAP by cluster
  p_cluster <- DimPlot(
    seu,
    reduction = "umap",
    group.by = "seurat_clusters",
    label = TRUE,
    repel = TRUE
  ) + ggtitle(paste0(sample_id, " UMAP by cluster"))
  
  # UMAP by singlet/doublet
  p_class <- DimPlot(
    seu,
    reduction = "umap",
    group.by = "scDblFinder.class",
    cols = c("singlet" = "#1f78b4", "doublet" = "#e31a1c")
  ) + ggtitle(paste0(sample_id, " UMAP by singlet/doublet"))
  
  # UMAP by score
  p_score <- FeaturePlot(
    seu,
    reduction = "umap",
    features = "scDblFinder.score"
  ) + ggtitle(paste0(sample_id, " UMAP by scDblFinder score"))
  
  ggsave(
    filename = file.path(result_doublet_umap_dir, paste0(sample_id, "_UMAP_clusters.png")),
    plot = p_cluster,
    width = 6,
    height = 5
  )
  
  ggsave(
    filename = file.path(result_doublet_umap_dir, paste0(sample_id, "_UMAP_doublet_class.png")),
    plot = p_class,
    width = 6,
    height = 5
  )
  
  ggsave(
    filename = file.path(result_doublet_umap_dir, paste0(sample_id, "_UMAP_doublet_score.png")),
    plot = p_score,
    width = 6,
    height = 5
  )
  
  gc()


# ==========================================================
# 5. singlet-only PCA / UMAP / cluster（去掉双细胞后）
# ==========================================================

seu_singlet <- subset(seu, subset = scDblFinder.class == "singlet")

cat("去除 doublet 后 singlet 细胞数：", ncol(seu_singlet), "\n")

if (ncol(seu_singlet) < 50) {
  cat("singlet 细胞数过少，跳过 singlet-only UMAP：", sample_id, "\n")
} else {
  
  DefaultAssay(seu_singlet) <- "RNA"
  
  seu_singlet <- NormalizeData(seu_singlet, verbose = FALSE)
  seu_singlet <- FindVariableFeatures(
    seu_singlet,
    selection.method = "vst",
    nfeatures = 2000,
    verbose = FALSE
  )
  seu_singlet <- ScaleData(
    seu_singlet,
    features = VariableFeatures(seu_singlet),
    verbose = FALSE
  )
  seu_singlet <- RunPCA(seu_singlet, npcs = 30, verbose = FALSE)
  seu_singlet <- FindNeighbors(seu_singlet, dims = dims_sample, verbose = FALSE)
  seu_singlet <- FindClusters(seu_singlet, resolution = res_sample, verbose = FALSE)
  seu_singlet <- RunUMAP(seu_singlet, dims = dims_sample, verbose = FALSE)
  
  # 保存 singlet-only UMAP 对象
  saveRDS(
    seu_singlet,
    file = file.path(rds_doublet_dir, paste0(sample_id, "_singlet_seurat_umap.rds"))
  )
  
  # singlet-only UMAP by cluster
  p_singlet_cluster <- DimPlot(
    seu_singlet,
    reduction = "umap",
    group.by = "seurat_clusters",
    label = TRUE,
    repel = TRUE
  ) + ggtitle(paste0(sample_id, " singlet-only UMAP by cluster"))
  
  # singlet-only UMAP by scDblFinder.class
  p_singlet_class <- DimPlot(
    seu_singlet,
    reduction = "umap",
    group.by = "scDblFinder.class",
    cols = c("singlet" = "#1f78b4", "doublet" = "#e31a1c")
  ) + ggtitle(paste0(sample_id, " singlet-only UMAP"))
  
  # singlet-only score
  p_singlet_score <- FeaturePlot(
    seu_singlet,
    reduction = "umap",
    features = "scDblFinder.score"
  ) + ggtitle(paste0(sample_id, " singlet-only UMAP by scDblFinder score"))
  
  ggsave(
    filename = file.path(result_doublet_umap_dir, paste0(sample_id, "_singlet_UMAP_clusters.png")),
    plot = p_singlet_cluster,
    width = 6,
    height = 5
  )
  
  ggsave(
    filename = file.path(result_doublet_umap_dir, paste0(sample_id, "_singlet_UMAP_class.png")),
    plot = p_singlet_class,
    width = 6,
    height = 5
  )
  
  ggsave(
    filename = file.path(result_doublet_umap_dir, paste0(sample_id, "_singlet_UMAP_score.png")),
    plot = p_singlet_score,
    width = 6,
    height = 5
  )
}

gc()
}
cat("\n============================================================\n")
cat("02A_doublet_umap.R 运行完成！\n")
cat("已完成：doublet 检测/去除 + 单样本 UMAP 对象生成
")
cat("下一步请运行：02B_singlesample_copykat.R
")
cat("============================================================\n")
