rm(list = ls())
gc()

options(stringsAsFactors = FALSE)

library(Seurat)
library(tidyverse)
library(patchwork)
library(data.table)

# =========================
# 1. 项目路径
# =========================
proj_dir <- "R:/SY_IDHwtScRNA"

# 原始数据目录（只读，不修改）
database <- "D:/LSC_SY_GBM-原始数据禁止删改/"

# =========================
# 2. 创建项目子目录
# =========================
dir.create(proj_dir, showWarnings = FALSE, recursive = TRUE)

subdirs <- c(
  "00_scripts",
  "01_data",
  "02_rds",
  "02_rds/seurat_objects",
  "02_rds/merged_objects",
  "03_results",
  "03_results/QC",
  "03_results/plots",
  "03_results/markers",
  "03_results/tables",
  "04_figures",
  "05_logs"
)

for (d in subdirs) {
  dir.create(file.path(proj_dir, d), showWarnings = FALSE, recursive = TRUE)
}

# =========================
# 3. 列出样本目录
# =========================
sample_dirs <- list.dirs(database, recursive = FALSE, full.names = TRUE)
sample_names <- basename(sample_dirs)

sample_table <- data.frame(
  sample_id = sample_names,
  sample_dir = sample_dirs,
  matrix_dir = file.path(sample_dirs, "filtered_feature_bc_matrix")
)

# 只保留真正存在 matrix 目录的样本
sample_table <- sample_table[dir.exists(sample_table$matrix_dir), ]

# 保存样本表
write.csv(
  sample_table,
  file = file.path(proj_dir, "01_data", "sample_metadata.csv"),
  row.names = FALSE
)

print(sample_table)
cat("共检测到样本数:", nrow(sample_table), "\n")
