# ============================================================
# 03C1_malignant_recluster.R
#
# 功能：
# 1. 读取 03B 注释后的对象
# 2. 提取 malignant 肿瘤细胞
# 3. 对恶性细胞重新降维、聚类
# 4. 输出恶性细胞重分群对象和 UMAP 图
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
cat("03C1 Malignant Cell Reclustering\n")
cat("=================================================\n")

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

out_root <- file.path(
  proj_dir,
  "03_results", "malignant_analysis",
  "03C1_malignant_recluster"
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

# 重分群参数
nfeatures <- 3000
npcs <- 30
dims_use <- 1:30
resolution_use <- 0.4
recluster_col <- paste0("malignant_res_", gsub("\\.", "p", as.character(resolution_use)))

use_harmony_if_available <- TRUE

# =================================================
# 1. 读取对象
# =================================================
cat("读取 03B 对象：", input_rds, "\n")

if (!file.exists(input_rds)) {
  stop("找不到输入对象：", input_rds)
}

seu <- readRDS(input_rds)

cat("对象类别：", class(seu), "\n")
cat("细胞数：", ncol(seu), "\n")
cat("基因数：", nrow(seu), "\n")
cat("默认 assay：", DefaultAssay(seu), "\n\n")

need_cols <- c(cluster_col_main, malignant_col, "sample_id")
missing_cols <- setdiff(need_cols, colnames(seu@meta.data))

if (length(missing_cols) > 0) {
  stop("对象 meta.data 缺少以下列：", paste(missing_cols, collapse = ", "))
}

cat("malignancy_class 分布：\n")
print(table(seu@meta.data[[malignant_col]], useNA = "ifany"))
cat("\n")

# =================================================
# 2. 提取 malignant cells
# =================================================
cat("=================================================\n")
cat("提取 malignant 细胞\n")
cat("=================================================\n")

malignant_cells <- rownames(seu@meta.data)[seu@meta.data[[malignant_col]] == "malignant"]

if (length(malignant_cells) == 0) {
  stop("没有找到 malignancy_class == 'malignant' 的细胞")
}

seu_mal <- subset(seu, cells = malignant_cells)

cat("恶性细胞数：", ncol(seu_mal), "\n")
cat("样本分布：\n")
print(table(seu_mal$sample_id))
cat("\n")

# 释放原完整对象，节省内存
rm(seu)
gc()

# =================================================
# 3. 恶性细胞重新降维聚类
# =================================================
cat("=================================================\n")
cat("恶性细胞重新降维与分群\n")
cat("=================================================\n")

DefaultAssay(seu_mal) <- "RNA"

# 清理旧 reductions，避免混淆
seu_mal@reductions$pca <- NULL
seu_mal@reductions$umap <- NULL
seu_mal@reductions$harmony <- NULL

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

# Harmony 可选
use_harmony <- FALSE

if (use_harmony_if_available && "sample_id" %in% colnames(seu_mal@meta.data)) {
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
    cat("未检测到 harmony 包，使用 PCA 进行后续分析。\n")
  }
}

reduction_use <- if (use_harmony) "harmony" else "pca"
cat("后续 UMAP / 聚类使用 reduction：", reduction_use, "\n")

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
# 4. UMAP 作图
# =================================================
cat("绘制 UMAP 图...\n")

p_cluster <- DimPlot(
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

p_sample <- DimPlot(
  seu_mal,
  reduction = "umap",
  group.by = "sample_id",
  raster = FALSE
) +
  ggtitle("Malignant cells by sample") +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

p_combined <- p_cluster | p_sample

ggsave(
  filename = file.path(plot_dir, "UMAP_malignant_recluster.png"),
  plot = p_combined,
  width = 14,
  height = 6,
  dpi = 300
)

ggsave(
  filename = file.path(plot_dir, "UMAP_malignant_recluster.pdf"),
  plot = p_combined,
  width = 14,
  height = 6
)

# =================================================
# 5. 输出 cell metadata
# =================================================
mal_meta <- seu_mal@meta.data
mal_meta$cell_id <- rownames(mal_meta)

write.csv(
  mal_meta,
  file = file.path(table_dir, "malignant_recluster_cell_metadata.csv"),
  row.names = FALSE
)

# =================================================
# 6. 保存对象，建议本地临时保存后验证
# =================================================
output_rds <- file.path(rds_dir, "GBM_malignant_reclustered.rds")
tmp_rds <- paste0(output_rds, ".tmp")

cat("保存恶性细胞重分群对象：", output_rds, "\n")

saveRDS(seu_mal, tmp_rds)
file.rename(tmp_rds, output_rds)

cat("回读验证 RDS...\n")
test_obj <- readRDS(output_rds)
rm(test_obj)
gc()

cat("RDS 验证成功。\n")

# =================================================
# 7. session info
# =================================================
writeLines(
  capture.output(sessionInfo()),
  con = file.path(out_root, "sessionInfo_03C1.txt")
)

cat("=================================================\n")
cat("03C1 完成\n")
cat("输出目录：", out_root, "\n")
cat("=================================================\n")
