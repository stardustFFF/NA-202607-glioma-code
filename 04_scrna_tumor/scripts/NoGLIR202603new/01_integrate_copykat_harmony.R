# =========================================================
# scDblFinder + CopyKAT + Harmony整合流程（NoGLIR）
# 输出目录: outputs/NoGLIR
# =========================================================

library(Seurat)
library(harmony)
library(ggplot2)
library(patchwork)
library(dplyr)
library(SingleCellExperiment)
library(scDblFinder)
library(reshape2)

# -----------------------------
# 0. 样本列表和分组信息
# -----------------------------
obj.names <- c(
  "GL_1", "GL_2",
 "GL_3", "GL_4",
"AZ_1", "AZ_2", "AZ_3",
"AZIR_1", "AZIR_2", "AZIR_3", "AZIR_4",
"AZIRre_1", "AZIRre_2", "AZIRre_3"
)

group_mapping <- c(
  "GL_1" = "Wildtype", "GL_2" = "Wildtype",
  "GL_3" = "Wildtype", "GL_4" = "Wildtype",
  "AZ_1" = "CIN", "AZ_2" = "CIN", "AZ_3" = "CIN",
  "AZIR_1" = "Treat", "AZIR_2" = "Treat", "AZIR_3" = "Treat", "AZIR_4" = "Treat",
  "AZIRre_1" = "Relapse", "AZIRre_2" = "Relapse", "AZIRre_3" = "Relapse"
 )

# -----------------------------
# 1. 输出目录
# -----------------------------
base_outdir <- "outputs/NoGLIR"

dir.create(base_outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(base_outdir, "doublet"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(base_outdir, "copyKAT"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(base_outdir, "rds"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(base_outdir, "integration"), recursive = TRUE, showWarnings = FALSE)

cat("========================================\n")
cat("开始完整流程：scDblFinder + CopyKAT + Harmony (NoGLIR)\n")
cat("========================================\n
")

# -----------------------------
# 2. 函数：整合CopyKAT结果
# -----------------------------
integrate_copykat <- function(seurat_obj, copykat_pred, sample_name = NA) {
  
  seurat_cells <- colnames(seurat_obj)
  seurat_barcodes <- gsub("-\\d+$", "", seurat_cells)
  copykat_barcodes <- gsub("-\\d+$", "", copykat_pred$cell.names)
  
  # 处理重复barcode
  dup_barcodes <- copykat_barcodes[duplicated(copykat_barcodes)]
  if (length(dup_barcodes) > 0) {
    warning(
      paste0(
        "[", sample_name, "] CopyKAT结果中存在重复barcode，保留第一次出现。重复barcode数: ",
        length(unique(dup_barcodes))
      )
    )
    keep_idx <- !duplicated(copykat_barcodes)
    copykat_barcodes <- copykat_barcodes[keep_idx]
    copykat_pred <- copykat_pred[keep_idx, , drop = FALSE]
  }
  
  copykat_map <- copykat_pred$copykat.pred
  names(copykat_map) <- copykat_barcodes
  
  matched_pred <- copykat_map[seurat_barcodes]
  matched_pred[is.na(matched_pred)] <- "not.defined"
  
  meta_df <- data.frame(copykat_pred = as.character(matched_pred))
  rownames(meta_df) <- seurat_cells
  
  seurat_obj <- AddMetaData(seurat_obj, metadata = meta_df)
  
  cat("整合完成!\n")
  cat("Seurat cells:", length(seurat_cells), "\n")
  cat("CopyKAT rows:", nrow(copykat_pred), "\n")
  cat("Barcode overlap:", sum(seurat_barcodes %in% copykat_barcodes), "\n")
  cat("Aneuploid:", sum(seurat_obj$copykat_pred == "aneuploid"), "\n")
  cat("Diploid:", sum(seurat_obj$copykat_pred == "diploid"), "\n")
  cat("Not defined:", sum(seurat_obj$copykat_pred == "not.defined"), "\n")
  
  return(seurat_obj)
}

# -----------------------------
# 3. 函数：scDblFinder去双细胞
# -----------------------------
remove_doublets_scDblFinder <- function(seurat_obj, sample_name) {
  
  cat("\n开始进行双细胞检测:", sample_name, "\n")
  
  DefaultAssay(seurat_obj) <- "RNA"
  
  sce <- as.SingleCellExperiment(seurat_obj, assay = "RNA")
  
  if ("seurat_clusters" %in% colnames(seurat_obj@meta.data)) {
    sce$cluster <- seurat_obj$seurat_clusters
    sce <- scDblFinder(sce, clusters = "cluster")
  } else {
    sce <- scDblFinder(sce)
  }
  
  seurat_obj$scDblFinder.class <- colData(sce)$scDblFinder.class
  seurat_obj$scDblFinder.score <- colData(sce)$scDblFinder.score
  
  tb <- table(seurat_obj$scDblFinder.class)
  singlet_n <- ifelse("singlet" %in% names(tb), as.numeric(tb["singlet"]), 0)
  doublet_n <- ifelse("doublet" %in% names(tb), as.numeric(tb["doublet"]), 0)
  total_n <- ncol(seurat_obj)
  doublet_rate <- round(doublet_n / total_n * 100, 2)
  
  cat("双细胞检测完成!\n")
  cat("总细胞数:", total_n, "\n")
  cat("Singlet:", singlet_n, "\n")
  cat("Doublet:", doublet_n, "\n")
  cat("Doublet rate:", doublet_rate, "%\n")
  
  seurat_singlet <- subset(seurat_obj, subset = scDblFinder.class == "singlet")
  
  cat("去除doublet后剩余细胞数:", ncol(seurat_singlet), "\n")
  
  return(list(
    seurat_with_doublet = seurat_obj,
    seurat_singlet = seurat_singlet,
    summary = data.frame(
      Sample = sample_name,
      Total_Cells = total_n,
      Singlet = singlet_n,
      Doublet = doublet_n,
      Doublet_Rate = doublet_rate,
      stringsAsFactors = FALSE
    )
  ))
}

# -----------------------------
# 4. 第一阶段：逐样本去双细胞 + 整合CopyKAT
# -----------------------------
cat("========================================\n")
cat("第一阶段：逐样本去双细胞并整合CopyKAT
")
cat("========================================\n
")

doublet_summary_list <- list()
copykat_summary_list <- list()
seurat_list <- list()

for (sample_name in obj.names) {
  
  cat("\n----------------------------------------\n")
  cat("处理样本:", sample_name, "\n")
  cat("----------------------------------------\n")
  
  seurat_file <- paste0("resource/", sample_name, ".rds")
  copykat_file <- paste0(
    "COPYkat_FXY_20260123/sample/", sample_name, "/",
    sample_name, "_copykat_prediction.txt"
  )
  
  if (!file.exists(seurat_file)) {
    cat("警告: Seurat文件不存在:", seurat_file, "\n")
    next
  }
  
  if (!file.exists(copykat_file)) {
    cat("警告: CopyKAT文件不存在:", copykat_file, "\n")
    next
  }
  
  # 读取Seurat对象
  cat("读取Seurat对象...\n")
  seurat_obj <- readRDS(seurat_file)
  
  # 读取CopyKAT结果
  cat("读取CopyKAT结果...\n")
  copykat_pred <- read.table(
    copykat_file,
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  required_cols <- c("cell.names", "copykat.pred")
  if (!all(required_cols %in% colnames(copykat_pred))) {
    cat("警告: CopyKAT文件缺少必要列
")
    cat("需要列名:", paste(required_cols, collapse = ", "), "\n")
    cat("实际列名:\n")
    print(colnames(copykat_pred))
    next
  }
  
  # 1) 去双细胞
  dbl_res <- remove_doublets_scDblFinder(seurat_obj, sample_name)
  seurat_obj_dbl <- dbl_res$seurat_with_doublet
  seurat_obj_singlet <- dbl_res$seurat_singlet
  doublet_summary_list[[sample_name]] <- dbl_res$summary
  
  # 保存带doublet信息对象
  saveRDS(
    seurat_obj_dbl,
    file = file.path(base_outdir, "rds", paste0(sample_name, "_with_doublet_info.rds"))
  )
  
  # 保存singlet对象
  saveRDS(
    seurat_obj_singlet,
    file = file.path(base_outdir, "rds", paste0(sample_name, "_singlet.rds"))
  )
  
  # doublet图
  if ("umap" %in% names(seurat_obj_dbl@reductions)) {
    p_dbl <- DimPlot(
      seurat_obj_dbl,
      group.by = "scDblFinder.class",
      cols = c("singlet" = "#4DBBD5", "doublet" = "#E64B35")
    ) + ggtitle(paste0("scDblFinder - ", sample_name))
    
    ggsave(
      filename = file.path(base_outdir, "doublet", paste0(sample_name, "_doublet_UMAP.tiff")),
      plot = p_dbl,
      width = 5,
      height = 5,
      dpi = 300,
      compression = "lzw"
    )
  }
  
  # 2) 整合CopyKAT到singlet对象
  cat("\n整合CopyKAT结果到去双细胞后的对象...\n")
  seurat_objCNV <- integrate_copykat(seurat_obj_singlet, copykat_pred, sample_name = sample_name)
  
  # 添加sample/group信息
  seurat_objCNV$sample <- rep(sample_name, ncol(seurat_objCNV))
  seurat_objCNV$group  <- rep(unname(group_mapping[sample_name]), ncol(seurat_objCNV))
  
  # 保存singlet+CopyKAT对象
  saveRDS(
    seurat_objCNV,
    file = file.path(base_outdir, "rds", paste0(sample_name, "_CNV_singlet.rds"))
  )
  
  # CopyKAT图
  if ("umap" %in% names(seurat_objCNV@reductions)) {
    p_cnv <- DimPlot(
      seurat_objCNV,
      group.by = "copykat_pred",
      cols = c("aneuploid" = "red", "diploid" = "blue", "not.defined" = "grey80")
    ) + ggtitle(paste0("CopyKAT Prediction (Singlets) - ", sample_name))
    
    ggsave(
      filename = file.path(base_outdir, "copyKAT", paste0(sample_name, "_copyKAT_UMAP_singlet.tiff")),
      plot = p_cnv,
      width = 5,
      height = 5,
      dpi = 300,
      compression = "lzw"
    )
  }
  
  # 记录CopyKAT汇总
  total_cells <- ncol(seurat_objCNV)
  aneuploid_n <- sum(seurat_objCNV$copykat_pred == "aneuploid")
  diploid_n <- sum(seurat_objCNV$copykat_pred == "diploid")
  not_defined_n <- sum(seurat_objCNV$copykat_pred == "not.defined")
  
  copykat_summary_list[[sample_name]] <- data.frame(
    Sample = sample_name,
    Total_Cells = total_cells,
    Aneuploid = aneuploid_n,
    Diploid = diploid_n,
    Not_Defined = not_defined_n,
    Aneuploid_Pct = round(aneuploid_n / total_cells * 100, 2),
    Diploid_Pct = round(diploid_n / total_cells * 100, 2),
    Not_Defined_Pct = round(not_defined_n / total_cells * 100, 2),
    stringsAsFactors = FALSE
  )
  
  # 放入整合列表
  seurat_list[[sample_name]] <- seurat_objCNV
  
  cat("样本", sample_name, "处理完成!\n")
}

# -----------------------------
# 5. 保存逐样本汇总
# -----------------------------
if (length(doublet_summary_list) > 0) {
  doublet_summary_df <- do.call(rbind, doublet_summary_list)
  rownames(doublet_summary_df) <- NULL
  
  write.csv(
    doublet_summary_df,
    file = file.path(base_outdir, "doublet", "doublet_summary.csv"),
    row.names = FALSE
  )
  
  p_doublet <- ggplot(doublet_summary_df, aes(x = Sample, y = Doublet_Rate)) +
    geom_bar(stat = "identity", fill = "#E64B35") +
    theme_classic() +
    labs(title = "Doublet Rate Across Samples (NoGLIR)",
         x = "Sample", y = "Doublet Rate (%)") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          plot.title = element_text(hjust = 0.5, face = "bold"))
  
  ggsave(
    file.path(base_outdir, "doublet", "all_samples_doublet_rate.tiff"),
    plot = p_doublet,
    width = 10,
    height = 6,
    dpi = 300,
    compression = "lzw"
  )
}

if (length(copykat_summary_list) > 0) {
  copykat_summary_df <- do.call(rbind, copykat_summary_list)
  rownames(copykat_summary_df) <- NULL
  
  write.csv(
    copykat_summary_df,
    file = file.path(base_outdir, "copyKAT", "copykat_summary.csv"),
    row.names = FALSE
  )
  
  copykat_long <- melt(
    copykat_summary_df[, c("Sample", "Aneuploid", "Diploid", "Not_Defined")],
    id.vars = "Sample",
    variable.name = "CopyKAT_Pred",
    value.name = "Count"
  )
  
  p_copykat_count <- ggplot(copykat_long, aes(x = Sample, y = Count, fill = CopyKAT_Pred)) +
    geom_bar(stat = "identity") +
    scale_fill_manual(values = c("Aneuploid" = "red", "Diploid" = "blue", "Not_Defined" = "grey80")) +
    labs(title = "CopyKAT Prediction Across Samples (Singlets Only)",
         y = "Cell Count", fill = "CopyKAT") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          plot.title = element_text(hjust = 0.5, face = "bold"))
  
  ggsave(
    file.path(base_outdir, "copyKAT", "all_samples_summary.tiff"),
    plot = p_copykat_count,
    width = 10,
    height = 6,
    dpi = 300,
    compression = "lzw"
  )
  
  p_copykat_prop <- ggplot(copykat_long, aes(x = Sample, y = Count, fill = CopyKAT_Pred)) +
    geom_bar(stat = "identity", position = "fill") +
    scale_fill_manual(values = c("Aneuploid" = "red", "Diploid" = "blue", "Not_Defined" = "grey80")) +
    labs(title = "CopyKAT Proportion Across Samples (Singlets Only)",
         y = "Proportion", fill = "CopyKAT") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          plot.title = element_text(hjust = 0.5, face = "bold"))
  
  ggsave(
    file.path(base_outdir, "copyKAT", "all_samples_proportion.tiff"),
    plot = p_copykat_prop,
    width = 10,
    height = 6,
    dpi = 300,
    compression = "lzw"
  )
}

cat("\n========================================\n")
cat("第一阶段完成：已获得每个样本的 singlet + CopyKAT 对象
")
cat("========================================\n
")

# -----------------------------
# 6. 第二阶段：Harmony整合
# -----------------------------
cat("========================================\n")
cat("第二阶段：Harmony整合与分群 (NoGLIR)\n")
cat("========================================\n
")

if (length(seurat_list) < 2) {
  stop("可用于合并的样本少于2个，无法进行Harmony整合。")
}

cat("成功读取", length(seurat_list), "个样本用于整合
")
cat("总细胞数:", sum(sapply(seurat_list, ncol)), "\n
")

# 合并样本
cat("步骤1: 合并所有样本...\n")
seurat_merged <- merge(
  x = seurat_list[[1]],
  y = seurat_list[2:length(seurat_list)],
  add.cell.ids = names(seurat_list),
  project = "Harmony_Integration_NoGLIR"
)

cat("合并完成!\n")
cat("合并后细胞数:", ncol(seurat_merged), "\n")
cat("合并后基因数:", nrow(seurat_merged), "\n
")

cat("样本分布:\n")
print(table(seurat_merged$sample))
cat("\n分组分布:\n")
print(table(seurat_merged$group))
cat("\n")

# 标准化和高变基因
cat("步骤2: 数据标准化和寻找高变基因...\n")
DefaultAssay(seurat_merged) <- "RNA"
seurat_merged <- NormalizeData(seurat_merged, verbose = FALSE)
seurat_merged <- FindVariableFeatures(
  seurat_merged,
  selection.method = "vst",
  nfeatures = 3000,
  verbose = FALSE
)
cat("完成! 识别到", length(VariableFeatures(seurat_merged)), "个高变基因

")

# Scale
cat("步骤3: 缩放数据...\n")
seurat_merged <- ScaleData(
  seurat_merged,
  features = VariableFeatures(seurat_merged),
  verbose = FALSE
)
cat("完成!\n
")

# PCA
cat("步骤4: PCA降维...\n")
seurat_merged <- RunPCA(
  seurat_merged,
  features = VariableFeatures(seurat_merged),
  npcs = 50,
  verbose = FALSE
)
cat("完成!\n
")

# PCA可视化（整合前）
cat("生成PCA可视化图（整合前）...\n")
p_pca_before_sample <- DimPlot(
  seurat_merged,
  raster = FALSE,
  reduction = "pca",
  group.by = "sample",
  pt.size = 0.1
) +
  ggtitle("PCA - Before Harmony (by Sample)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

p_pca_before_group <- DimPlot(
  seurat_merged,
  raster = FALSE,
  reduction = "pca",
  group.by = "group",
  pt.size = 0.1
) +
  ggtitle("PCA - Before Harmony (by Group)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

p_pca_before_copykat <- DimPlot(
  seurat_merged,
  raster = FALSE,
  reduction = "pca",
  group.by = "copykat_pred",
  cols = c("aneuploid" = "#E64B35", "diploid" = "#4DBBD5", "not.defined" = "grey80"),
  pt.size = 0.1
) +
  ggtitle("PCA - Before Harmony (by CopyKAT)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# Harmony
cat("步骤5: 运行Harmony整合...\n")
cat("整合变量: sample
")

seurat_merged <- RunHarmony(
  seurat_merged,
  group.by.vars = "sample",
  max.iter.harmony = 20,
  ncores = 4,
  verbose = TRUE,
  plot_convergence = TRUE
)

cat("Harmony整合完成!\n
")

# Harmony可视化
cat("生成Harmony可视化图（整合后）...\n")
p_harmony_sample <- DimPlot(
  seurat_merged,
  raster = FALSE,
  reduction = "harmony",
  group.by = "sample",
  pt.size = 0.1
) +
  ggtitle("Harmony - After Integration (by Sample)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

p_harmony_group <- DimPlot(
  seurat_merged,
  raster = FALSE,
  reduction = "harmony",
  group.by = "group",
  pt.size = 0.1
) +
  ggtitle("Harmony - After Integration (by Group)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

p_harmony_copykat <- DimPlot(
  seurat_merged,
  raster = FALSE,
  reduction = "harmony",
  group.by = "copykat_pred",
  cols = c("aneuploid" = "#E64B35", "diploid" = "#4DBBD5", "not.defined" = "grey80"),
  pt.size = 0.1
) +
  ggtitle("Harmony - After Integration (by CopyKAT)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# PCA/Harmony对比图
p_pca_comparison <- (p_pca_before_sample | p_harmony_sample) /
  (p_pca_before_group | p_harmony_group) /
  (p_pca_before_copykat | p_harmony_copykat)

p_pca_comparison <- p_pca_comparison +
  plot_annotation(
    title = "PCA vs Harmony Integration Comparison (No GLIR, Singlets Only)",
    theme = theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5))
  )

ggsave(
  file.path(base_outdir, "integration", "pca_harmony_comparison.tiff"),
  plot = p_pca_comparison,
  width = 14,
  height = 18,
  dpi = 300
)

# UMAP
cat("步骤6: UMAP降维（基于Harmony）...\n")
seurat_merged <- RunUMAP(
  seurat_merged,
  reduction = "harmony",
  dims = 1:30,
  verbose = FALSE
)
cat("UMAP降维完成!\n
")

# 聚类
cat("步骤7: 聚类分析...\n")
seurat_merged <- FindNeighbors(
  seurat_merged,
  reduction = "harmony",
  dims = 1:30,
  verbose = FALSE
)

resolutions <- seq(0, 2, 0.2)
cat("尝试多个分辨率:", paste(resolutions, collapse = ", "), "\n")

seurat_merged_res <- FindClusters(
  seurat_merged,
  resolution = resolutions,
  verbose = TRUE
)

if (!requireNamespace("clustree", quietly = TRUE)) {
  install.packages("clustree")
}
library(clustree)

p_tree <- clustree(seurat_merged_res@meta.data, prefix = "RNA_snn_res.")
ggsave(
  filename = file.path(base_outdir, "integration", "NoGLIR_clustertree.pdf"),
  plot = p_tree,
  width = 12,
  height = 8,
  dpi = 300
)


##################################################
##################################################
##################################################
##################################################


# 默认分辨率0.6
seurat_merged <- FindClusters(
  seurat_merged,
  resolution = 0.6,
  verbose = FALSE
)

cat("聚类完成!\n")
cat("识别到", length(unique(seurat_merged$seurat_clusters)), "个cluster (resolution = 0.6)\n
")

# -----------------------------
# 7. 可视化
# -----------------------------
cat("步骤8: 生成UMAP和分布图...\n")

p1 <- DimPlot(
  seurat_merged,
  raster = FALSE,
  reduction = "umap",
  group.by = "sample",
  pt.size = 0.1
) +
  ggtitle("UMAP - By Sample (No GLIR, Singlets Only)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))

p2 <- DimPlot(
  seurat_merged,
  raster = FALSE,
  reduction = "umap",
  group.by = "group",
  pt.size = 0.1
) +
  ggtitle("UMAP - By Group (No GLIR, Singlets Only)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))

p3 <- DimPlot(
  seurat_merged,
  raster = FALSE,
  reduction = "umap",
  group.by = "seurat_clusters",
  cols = cluster_colorsC,
  label = TRUE,
  label.size = 5,
  repel = TRUE,
  pt.size = 0.1
) +
  ggtitle("UMAP - Harmony Clusters (No GLIR, Singlets Only)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))

p4 <- DimPlot(
  seurat_merged,
  raster = FALSE,
  reduction = "umap",
  group.by = "copykat_pred",
  cols = c("aneuploid" = "#E64B35", "diploid" = "#4DBBD5", "not.defined" = "grey80"),
  pt.size = 0.1
) +
  ggtitle("UMAP - CopyKAT Prediction (No GLIR, Singlets Only)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))

p_combined <- (p1 | p2) / (p3 | p4)
p_combined <- p_combined +
  plot_annotation(
    title = "Harmony Integration Results (No GLIR, Singlets Only)",
    theme = theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5))
  )

ggsave(
  file.path(base_outdir, "integration", "harmony_integration_umap.tiff"),
  plot = p_combined,
  width = 16,
  height = 14,
  dpi = 300
)

ggsave(file.path(base_outdir, "integration", "umap_by_sample.tiff"), plot = p1, width = 8, height = 6, dpi = 300)
ggsave(file.path(base_outdir, "integration", "umap_by_group.tiff"), plot = p2, width = 8, height = 6, dpi = 300)
ggsave(file.path(base_outdir, "integration", "umap_by_cluster.tiff"), plot = p3, width = 8, height = 6, dpi = 300)
ggsave(file.path(base_outdir, "integration", "umap_by_copykat.tiff"), plot = p4, width = 8, height = 6, dpi = 300)

# 不同分辨率聚类图
cat("生成不同分辨率的聚类对比图...\n")
plot_list_res <- list()

for (res in resolutions) {
  colname <- paste0("RNA_snn_res.", res)
  if (colname %in% colnames(seurat_merged_res@meta.data)) {
    p <- DimPlot(
      seurat_merged_res,
      raster = FALSE,
      reduction = "umap",
      group.by = colname,
      label = TRUE,
      label.size = 4,
      pt.size = 0.1
    ) +
      ggtitle(paste0("Resolution = ", res)) +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    plot_list_res[[as.character(res)]] <- p
  }
}

p_res_comparison <- wrap_plots(plot_list_res, ncol = 3)
p_res_comparison <- p_res_comparison +
  plot_annotation(
    title = "Clustering at Different Resolutions (No GLIR, Singlets Only)",
    theme = theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5))
  )

ggsave(
  file.path(base_outdir, "integration", "clustering_resolutions.tiff"),
  plot = p_res_comparison,
  width = 18,
  height = 12,
  dpi = 300
)

# 样本-Cluster分布
cell_colors_grouped <- c(
  # Wildtype组 - 蓝色系
  "GL_1" = "#1F77B4",      # 蓝色
  "GL_2" = "#AEC7E8",      # 浅蓝色
  "GL_3" = "#2CA02C",      # 绿色
  "GL_4" = "#98DF8A",      # 浅绿色
  # CIN组 - 橙色系
  "AZ_1" = "#FF7F0E",      # 橙色
  "AZ_2" = "#FFBB78",      # 浅橙色
  "AZ_3" = "#D62728",      # 红色
  # Treat组 - 紫色系
  "AZIR_1" = "#9467BD",    # 紫色
  "AZIR_2" = "#C5B0D5",    # 浅紫色
  "AZIR_3" = "#8C564B",    # 棕色
  "AZIR_4" = "#C49C94",    # 浅棕色
  # Relapse组 - 粉色系
  "AZIRre_1" = "#E377C2",  # 粉色
  "AZIRre_2" = "#F7B6D2",  # 浅粉色
  "AZIRre_3" = "#7F7F7F" # 灰色
)

cluster_sample <- as.data.frame(table(seurat_merged$seurat_clusters, seurat_merged$sample))
colnames(cluster_sample) <- c("Cluster", "Sample", "Count")
cluster_sample$Sample <- factor(cluster_sample$Sample, levels = obj.names)

p_cluster_sample <- ggplot(cluster_sample, aes(x = Cluster, y = Count, fill = Sample)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_manual(values = cell_colors_grouped) +
  labs(title = "Sample Distribution Across Clusters (No GLIR, Singlets Only)",
       y = "Proportion") +
  scale_y_continuous(labels = scales::percent) +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))

ggsave(
  file.path(base_outdir, "integration", "cluster_sample_distribution.tiff"),
  plot = p_cluster_sample,
  width = 12,
  height = 6,
  dpi = 300
)

# group-Cluster分布
cluster_group <- as.data.frame(table(seurat_merged$seurat_clusters, seurat_merged$group))
colnames(cluster_group) <- c("Cluster", "Group", "Count")

p_cluster_group <- ggplot(cluster_group, aes(x = Cluster, y = Count, fill = Group)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_manual(values = c(
    "Wildtype" = "#3C5488",
    "CIN" = "#E64B35",
    "Treat" = "#00A087",
    "Relapse" = "#F39B7F"
  )) +
  labs(title = "Group Distribution Across Clusters (No GLIR, Singlets Only)",
       y = "Proportion") +
  scale_y_continuous(labels = scales::percent) +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))

ggsave(
  file.path(base_outdir, "integration", "cluster_group_distribution.tiff"),
  plot = p_cluster_group,
  width = 12,
  height = 6,
  dpi = 300
)

# CopyKAT-Cluster分布
cluster_copykat <- as.data.frame(table(seurat_merged$seurat_clusters, seurat_merged$copykat_pred))
colnames(cluster_copykat) <- c("Cluster", "CopyKAT", "Count")

p_cluster_copykat <- ggplot(cluster_copykat, aes(x = Cluster, y = Count, fill = CopyKAT)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_manual(values = c(
    "aneuploid" = "#E64B35",
    "diploid" = "#4DBBD5",
    "not.defined" = "grey80"
  )) +
  labs(title = "CopyKAT Distribution Across Clusters (No GLIR, Singlets Only)",
       y = "Proportion") +
  scale_y_continuous(labels = scales::percent) +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))

ggsave(
  file.path(base_outdir, "integration", "cluster_copykat_distribution.tiff"),
  plot = p_cluster_copykat,
  width = 12,
  height = 6,
  dpi = 300
)

cat("分布图已保存!\n
")

# -----------------------------
# 8. 保存整合对象和统计表
# -----------------------------
cat("步骤9: 保存整合后的Seurat对象...\n")
saveRDS(seurat_merged, file = file.path(base_outdir, "rds", "seurat_harmony_NoGLIR.rds"))
cat("已保存:", file.path(base_outdir, "rds", "seurat_harmony_NoGLIR.rds"), "\n
")

# 汇总统计
summary_stats <- data.frame(
  Metric = c(
    "Total Cells", "Total Genes", "Number of Samples",
    "Number of Groups", "Number of Clusters",
    "Aneuploid Cells", "Diploid Cells", "Not Defined Cells"
  ),
  Value = c(
    ncol(seurat_merged), nrow(seurat_merged),
    length(unique(seurat_merged$sample)),
    length(unique(seurat_merged$group)),
    length(unique(seurat_merged$seurat_clusters)),
    sum(seurat_merged$copykat_pred == "aneuploid"),
    sum(seurat_merged$copykat_pred == "diploid"),
    sum(seurat_merged$copykat_pred == "not.defined")
  )
)

write.csv(
  summary_stats,
  file.path(base_outdir, "integration", "integration_summary.csv"),
  row.names = FALSE
)

cluster_stats <- seurat_merged@meta.data %>%
  group_by(seurat_clusters) %>%
  summarise(
    N_Cells = n(),
    N_Samples = n_distinct(sample),
    N_Groups = n_distinct(group),
    Aneuploid = sum(copykat_pred == "aneuploid"),
    Diploid = sum(copykat_pred == "diploid"),
    Not_Defined = sum(copykat_pred == "not.defined"),
    Aneuploid_Pct = round(Aneuploid / N_Cells * 100, 2),
    .groups = "drop"
  )

write.csv(
  cluster_stats,
  file.path(base_outdir, "integration", "cluster_statistics.csv"),
  row.names = FALSE
)

# -----------------------------
# 9. 控制台汇总输出
# -----------------------------
cat("========================================\n")
cat("完整流程完成! (No GLIR, Singlets Only)\n")
cat("========================================\n
")

cat("整合信息:\n")
cat("  总细胞数:", ncol(seurat_merged), "\n")
cat("  总基因数:", nrow(seurat_merged), "\n")
cat("  样本数:", length(unique(seurat_merged$sample)), "\n")
cat("  分组数:", length(unique(seurat_merged$group)), "\n")
cat("  Cluster数:", length(unique(seurat_merged$seurat_clusters)), "\n
")

cat("样本分布:\n")
print(table(seurat_merged$sample))
cat("\n分组分布:\n")
print(table(seurat_merged$group))
cat("\nCluster分布:\n")
print(table(seurat_merged$seurat_clusters))
cat("\nCopyKAT分布:\n")
print(table(seurat_merged$copykat_pred))
cat("\n")

cat("结果文件位置:\n")
cat("1. 双细胞结果:\n")
cat("   - outputs/NoGLIR/doublet/\n
")
cat("2. CopyKAT结果:\n")
cat("   - outputs/NoGLIR/copyKAT/\n
")
cat("3. 中间和最终RDS:\n")
cat("   - outputs/NoGLIR/rds/\n
")
cat("4. Harmony整合结果:\n")
cat("   - outputs/NoGLIR/integration/\n
")

