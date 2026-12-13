rm(list = ls())
gc()

library(Seurat)
library(tidyverse)
library(patchwork)

proj_dir <- "R:/SY_IDHwtScRNA"
database <- "D:/LSC_SY_GBM-原始数据禁止删改/"

sample_info <- read.csv(file.path(proj_dir, "01_data", "sample_metadata.csv"))

# =========================
# 1) 批量读取所有样本并创建 Seurat 对象
# =========================

print(sample_info)

seu_list <- list()

for (i in 1:nrow(sample_info)) {
  
  sample_id <- sample_info$sample_id[i]
  matrix_dir <- sample_info$matrix_dir[i]
  
  cat("正在读取样本:", sample_id, "\n")
  
  expr <- Read10X(data.dir = matrix_dir)
  
  seu <- CreateSeuratObject(
    counts = expr,
    project = sample_id,
    min.cells = 3,
    min.features = 200
  )
  
  seu$sample_id <- sample_id
  seu$orig.ident <- sample_id
  
  # 线粒体比例
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
  
  # Hb / 红细胞相关比例
  hb_genes <- c("HBA1", "HBA2", "HBB", "HBD", "HBM", "HBQ1", "ALAS2", "AHSP")
  hb_genes_use <- intersect(hb_genes, rownames(seu))
  
  if (length(hb_genes_use) > 0) {
    seu[["percent.hb"]] <- PercentageFeatureSet(seu, features = hb_genes_use)
  } else {
    seu$percent.hb <- 0
  }
  
  # 保存单样本原始对象
  saveRDS(
    seu,
    file = file.path(proj_dir, "02_rds", "seurat_objects", paste0(sample_id, "_raw_seurat.rds"))
  )
  
  seu_list[[sample_id]] <- seu
}

# =========================
# 2) 汇总每个样本的基础QC信息
# =========================

qc_summary <- data.frame()

for (sample_id in names(seu_list)) {
  
  seu <- seu_list[[sample_id]]
  
  tmp <- data.frame(
    sample_id = sample_id,
    n_cells = ncol(seu),
    median_nFeature_RNA = median(seu$nFeature_RNA),
    median_nCount_RNA = median(seu$nCount_RNA),
    median_percent_mt = median(seu$percent.mt),
    median_percent_hb = median(seu$percent.hb)
  )
  
  qc_summary <- rbind(qc_summary, tmp)
}

write.csv(
  qc_summary,
  file = file.path(proj_dir, "03_results", "tables", "QC_summary_raw.csv"),
  row.names = FALSE
)

print(qc_summary)

# =========================
# 3) 绘制每个样本的 QC 图
# =========================

for (sample_id in names(seu_list)) {
  
  seu <- seu_list[[sample_id]]
  
  p1 <- VlnPlot(
    seu,
    features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.hb"),
    ncol = 4,
    pt.size = 0.1
  )
  
  ggsave(
    filename = file.path(proj_dir, "03_results", "QC", paste0(sample_id, "_VlnPlot_raw.png")),
    plot = p1,
    width = 16,
    height = 4
  )
  
  p2 <- FeatureScatter(seu, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
  p3 <- FeatureScatter(seu, feature1 = "nCount_RNA", feature2 = "percent.mt")
  p4 <- FeatureScatter(seu, feature1 = "nCount_RNA", feature2 = "percent.hb")
  
  p_scatter <- p2 + p3 + p4
  
  ggsave(
    filename = file.path(proj_dir, "03_results", "QC", paste0(sample_id, "_Scatter_raw.png")),
    plot = p_scatter,
    width = 15,
    height = 4
  )
}

# =========================
# 4) QC过滤 + 去红（doublet前）
# =========================
# 说明：
# - 先用原本基础QC
# - 再加一个温和的Hb过滤
# - 后续 filtered_list 可直接用于 scDblFinder
# =========================
hb_summary <- data.frame()

for (sample_id in names(seu_list)) {
  seu <- seu_list[[sample_id]]
  
  tmp <- data.frame(
    sample_id = sample_id,
    n_cells = ncol(seu),
    hb_gt1 = sum(seu$percent.hb > 1),
    hb_gt5 = sum(seu$percent.hb > 5),
    hb_gt10 = sum(seu$percent.hb > 10),
    prop_hb_gt1 = round(mean(seu$percent.hb > 1), 4),
    prop_hb_gt5 = round(mean(seu$percent.hb > 5), 4),
    prop_hb_gt10 = round(mean(seu$percent.hb > 10), 4)
  )
  
  hb_summary <- rbind(hb_summary, tmp)
}

write.csv(
  hb_summary,
  file = file.path(proj_dir, "03_results", "tables", "HB_summary_raw.csv"),
  row.names = FALSE
)




filtered_list <- list()
qc_filter_summary <- data.frame()

for (sample_id in names(seu_list)) {
  
  seu <- seu_list[[sample_id]]
  n_before <- ncol(seu)
  
  seu_filt <- subset(
    seu,
    subset = nFeature_RNA > 200 &
      nFeature_RNA < 9000 &
      percent.mt < 20 &
      percent.hb < 5
  )
  
  n_after <- ncol(seu_filt)
  
  filtered_list[[sample_id]] <- seu_filt
  
  saveRDS(
    seu_filt,
    file = file.path(proj_dir, "02_rds", "seurat_objects", paste0(sample_id, "_filtered_seurat.rds"))
  )
  
  qc_filter_summary <- rbind(
    qc_filter_summary,
    data.frame(
      sample_id = sample_id,
      cells_before = n_before,
      cells_after = n_after,
      cells_removed = n_before - n_after,
      remove_ratio = round((n_before - n_after) / n_before, 4),
      median_percent_hb_before = median(seu$percent.hb),
      median_percent_hb_after = median(seu_filt$percent.hb)
    )
  )
}

write.csv(
  qc_filter_summary,
  file = file.path(proj_dir, "03_results", "tables", "QC_filter_summary.csv"),
  row.names = FALSE
)

print(qc_filter_summary)

# =========================
# 5) 过滤后再画QC图
# =========================

for (sample_id in names(filtered_list)) {
  
  seu <- filtered_list[[sample_id]]
  
  p1 <- VlnPlot(
    seu,
    features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.hb"),
    ncol = 4,
    pt.size = 0.1
  )
  
  ggsave(
    filename = file.path(proj_dir, "03_results", "QC", paste0(sample_id, "_VlnPlot_filtered.png")),
    plot = p1,
    width = 16,
    height = 4
  )
  
  p2 <- FeatureScatter(seu, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
  p3 <- FeatureScatter(seu, feature1 = "nCount_RNA", feature2 = "percent.mt")
  p4 <- FeatureScatter(seu, feature1 = "nCount_RNA", feature2 = "percent.hb")
  
  p_scatter <- p2 + p3 + p4
  
  ggsave(
    filename = file.path(proj_dir, "03_results", "QC", paste0(sample_id, "_Scatter_filtered.png")),
    plot = p_scatter,
    width = 15,
    height = 4
  )
}

# =========================
# 6) 保存过滤后的对象列表（可选）
# =========================

saveRDS(
  filtered_list,
  file = file.path(proj_dir, "02_rds", "filtered_seu_list_before_doublet.rds")
)

cat("QC + 去红完成，可直接进入 doublet 检测步骤。\n")
