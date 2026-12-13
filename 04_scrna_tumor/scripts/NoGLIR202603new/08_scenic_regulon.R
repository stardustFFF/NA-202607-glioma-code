rm(list = ls())
gc()

options(stringsAsFactors = FALSE)

# -加载包

suppressPackageStartupMessages({
  library(Seurat)
  library(SCENIC)
  library(AUCell)
  library(RcisTarget)
  library(GENIE3)
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(Matrix)
  library(data.table)
  library(pheatmap)
  library(arrow)
})

# -- 参数设置---------------------------------------------------------------------
cat("\n========== SCENIC 转录因子调控网络分析（Mouse mm10） ==========\n")

input_rds <- "outputs/NoGLIR/Glioma_Subtyping/glioma_subclustered.rds"

dbDir <- "data/cisTarget_databases"
dbs <- c(
  "mm10__refseq-r80__10kb_up_and_down_tss.mc9nr.feather",
  "mm10__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.feather"
)
org <- "mgi"
datasetTitle <- "Glioma_SCENIC_mm10"

out_dir <- "outputs/NoGLIR/Glioma_Subtyping/SCENIC_results_mm10"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

sub_dirs <- c(
  "00_logs",
  "01_input",
  "02_network",
  "03_regulons",
  "04_auc",
  "05_plots",
  "06_tables",
  "07_rds"
)

for (x in sub_dirs) {
  dir.create(file.path(out_dir, x), recursive = TRUE, showWarnings = FALSE)
}

malignant_clusters <- c("0", "3", "7", "22", "24")
time_points <- c("Wildtype", "CIN", "Treat", "Relapse")

# Windows 下建议先用 1 核，避免 MulticoreParam 问题
nCores <- 1
max_cells_per_group <- 2000

gene_filter_fraction <- 0.01
min_counts_factor <- 3

set.seed(123)

# -工具函数---------------------------------------------------------------------------
get_counts_matrix <- function(seurat_obj, assay = "RNA") {
  x <- tryCatch({
    GetAssayData(seurat_obj, assay = assay, layer = "counts")
  }, error = function(e) {
    GetAssayData(seurat_obj, assay = assay, slot = "counts")
  })
  as.matrix(x)
}

safe_average_expression <- function(obj, assay, group.by) {
  out <- tryCatch({
    AverageExpression(obj, assays = assay, group.by = group.by, layer = "data")[[assay]]
  }, error = function(e) {
    AverageExpression(obj, assays = assay, group.by = group.by, slot = "data")[[assay]]
  })
  out
}

fix_cistarget_db <- function(infile, overwrite = FALSE) {
  if (!file.exists(infile)) stop("数据库文件不存在: ", infile)
  
  outfile <- sub("\\.feather$", ".features_fixed.feather", infile)
  
  if (file.exists(outfile) && !overwrite) {
    cat("  已存在修复版数据库，直接使用:\n    ", outfile, "\n", sep = "")
    return(outfile)
  }
  
  cat("  读取数据库: ", infile, "\n", sep = "")
  tb <- arrow::read_feather(infile)
  
  old_first_col <- names(tb)[1]
  cat("  原始第一列名: ", old_first_col, "\n", sep = "")
  
  if (old_first_col != "features") {
    names(tb)[1] <- "features"
    cat("  已将第一列改名为: features
")
  } else {
    cat("  第一列已是 features，无需修改
")
  }
  
  cat("  写出修复版数据库: ", outfile, "\n", sep = "")
  arrow::write_feather(tb, outfile)
  
  return(outfile)
}

load_motif_annotations_mgi <- function() {
  if (exists("motifAnnotations_mgi", envir = .GlobalEnv)) {
    cat("  motifAnnotations_mgi 已存在于全局环境
")
    return(invisible(TRUE))
  }
  
  suppressWarnings(
    try(data("motifAnnotations_mgi", package = "RcisTarget", envir = .GlobalEnv), silent = TRUE)
  )
  if (exists("motifAnnotations_mgi", envir = .GlobalEnv)) {
    cat("  已成功加载 motifAnnotations_mgi
")
    return(invisible(TRUE))
  }
  
  suppressWarnings(
    try(data("motifAnnotations_mgi_v9", package = "RcisTarget", envir = .GlobalEnv), silent = TRUE)
  )
  if (exists("motifAnnotations_mgi_v9", envir = .GlobalEnv)) {
    assign("motifAnnotations_mgi", get("motifAnnotations_mgi_v9", envir = .GlobalEnv), envir = .GlobalEnv)
    cat("  已加载 motifAnnotations_mgi_v9，并映射为 motifAnnotations_mgi
")
    return(invisible(TRUE))
  }
  
  stop("无法加载 motifAnnotations_mgi 或 motifAnnotations_mgi_v9，请检查 RcisTarget 安装。")
}

check_rankings_import <- function(db_file) {
  cat("  测试导入 ranking 数据库: ", db_file, "\n", sep = "")
  rk <- tryCatch({
    importRankings(db_file)
  }, error = function(e) {
    message("  importRankings 失败: ", conditionMessage(e))
    return(NULL)
  })
  
  if (is.null(rk)) {
    stop("数据库无法被 importRankings() 正常导入: ", db_file)
  }
  
  cat("  importRankings 成功
")
  return(invisible(TRUE))
}

save_session_info <- function(outfile) {
  sink(outfile)
  cat("===== sessionInfo() =====\n")
  print(sessionInfo())
  sink()
}

# --0. 记录环境信息---------------------------------------------------------------------------
cat("0. 记录环境信息...\n")
save_session_info(file.path(out_dir, "00_logs", "sessionInfo.txt"))

cat("  包版本:\n")
cat("    SCENIC    :", as.character(packageVersion("SCENIC")), "\n")
cat("    RcisTarget:", as.character(packageVersion("RcisTarget")), "\n")
cat("    AUCell    :", as.character(packageVersion("AUCell")), "\n")
cat("    GENIE3    :", as.character(packageVersion("GENIE3")), "\n
")

#  1. 检查输入与数据库------------------------------------------------------------------------
cat("1. 检查输入文件、数据库与 motif 注释...\n")

if (!file.exists(input_rds)) {
  stop("输入文件不存在: ", input_rds)
}

for (db in dbs_original) {
  db_file <- file.path(dbDir, db)
  if (!file.exists(db_file)) {
    stop("数据库文件不存在: ", db_file)
  }
}

load_motif_annotations_mgi()

cat("  输入对象存在
")
cat("  原始数据库文件检查通过
")
cat("  motif annotation 检查通过
")
cat("  原始数据库:\n")
for (db in dbs_original) cat("   - ", file.path(dbDir, db), "\n", sep = "")
cat("\n")

# --3. 读取 Seurat 对象----------------------------------------------------------------------------
cat("3. 加载 Seurat 对象...\n")

seurat_obj <- readRDS(input_rds)

required_meta_cols <- c("group")
missing_cols <- setdiff(required_meta_cols, colnames(seurat_obj@meta.data))
if (length(missing_cols) > 0) {
  stop("Seurat meta.data 缺少字段: ", paste(missing_cols, collapse = ", "))
}

if ("seurat_clusters" %in% colnames(seurat_obj@meta.data)) {
  seurat_obj$seurat_clusters <- as.character(seurat_obj$seurat_clusters)
} else if ("RNA_snn_res.0.6" %in% colnames(seurat_obj@meta.data)) {
  seurat_obj$seurat_clusters <- as.character(seurat_obj$RNA_snn_res.0.6)
} else {
  stop("未找到 seurat_clusters 或 RNA_snn_res.0.6")
}

seurat_obj$group <- factor(as.character(seurat_obj$group), levels = time_points)

cat("  总细胞数:", ncol(seurat_obj), "\n")
cat("  总基因数:", nrow(seurat_obj), "\n")
cat("  group 分布:\n")
print(table(seurat_obj$group, useNA = "ifany"))
cat("\n")

cat("  前10个基因名:\n")
print(head(rownames(seurat_obj), 10))
cat("\n")

# -4. 提取恶性细胞----------------------------------------------------------------------------
cat("4. 提取恶性细胞群...\n")

seurat_malignant <- subset(
  seurat_obj,
  subset = seurat_clusters %in% malignant_clusters
)

if (ncol(seurat_malignant) == 0) {
  stop("没有提取到恶性细胞，请检查 malignant_clusters 是否正确。")
}

seurat_malignant$seurat_clusters <- as.character(seurat_malignant$seurat_clusters)
seurat_malignant$group <- factor(as.character(seurat_malignant$group), levels = time_points)

cat("  恶性细胞数:", ncol(seurat_malignant), "\n")
cat("  恶性 cluster 分布:\n")
print(table(seurat_malignant$seurat_clusters))
cat("\n")
cat("  恶性 group 分布:\n")
print(table(seurat_malignant$group, useNA = "ifany"))
cat("\n")

saveRDS(seurat_malignant, file.path(out_dir, "07_rds", "glioma_malignant_input.rds"))

# -5. 提取 RNA counts----------------------------------------------------------------------------
cat("5. 提取 RNA counts 矩阵...\n")

exprMat <- get_counts_matrix(seurat_malignant, assay = "RNA")

if (nrow(exprMat) == 0 || ncol(exprMat) == 0) {
  stop("表达矩阵为空。")
}

cat("  原始表达矩阵维度:", nrow(exprMat), "genes x", ncol(exprMat), "cells
")

ens_ratio <- mean(grepl("^ENSMUSG", rownames(exprMat)))
cat("  ENSMUSG 基因比例:", round(ens_ratio, 4), "\n")
if (ens_ratio > 0.5) {
  warning("基因名疑似以 Ensembl ID 为主，建议先转换为 mouse gene symbol。")
}
cat("\n")

saveRDS(exprMat, file.path(out_dir, "01_input", "exprMat_raw_counts.rds"))

# -6. 初始化 SCENIC-----------------------------------------------------------------------------
cat("6. 初始化 SCENIC...\n")

load_motif_annotations_mgi()

scenicOptions <- initializeScenic(
  org = org,
  dbDir = dbDir,
  dbs = dbs,
  datasetTitle = datasetTitle,
  nCores = nCores
)

saveRDS(scenicOptions, file.path(out_dir, "02_network", "scenicOptions_init.rds"))

cat("  SCENIC 初始化完成
")
cat("  当前数据库设置:\n")
print(getSettings(scenicOptions))
cat("\n")

# -- 7. 基因过滤-----------------------------------------------------------------------------
cat("7. 基因过滤...\n")

minCountsPerGene <- min_counts_factor * gene_filter_fraction * ncol(exprMat)
minSamples <- gene_filter_fraction * ncol(exprMat)

cat("  minCountsPerGene =", minCountsPerGene, "\n")
cat("  minSamples =", minSamples, "\n")

genesKept <- geneFiltering(
  exprMat,
  scenicOptions = scenicOptions,
  minCountsPerGene = minCountsPerGene,
  minSamples = minSamples
)

exprMat_filtered <- exprMat[genesKept, , drop = FALSE]

cat("  过滤后基因数:", nrow(exprMat_filtered), "\n")
cat("  过滤后矩阵维度:", nrow(exprMat_filtered), "genes x", ncol(exprMat_filtered), "cells

")

write.table(
  genesKept,
  file = file.path(out_dir, "01_input", "genesKept.txt"),
  row.names = FALSE,
  col.names = FALSE,
  quote = FALSE
)

saveRDS(exprMat_filtered, file.path(out_dir, "01_input", "exprMat_filtered.rds"))

# --8. 平衡抽样用于 GENIE3 建网 -----------------------------------------------------------------------------
cat("8. 为 GENIE3 建网进行平衡抽样...\n")

meta_df <- seurat_malignant@meta.data
meta_df$cell_id <- rownames(meta_df)

split_cells <- split(meta_df$cell_id, meta_df$group)
split_cells <- split_cells[names(split_cells) %in% time_points]

cells_use <- unlist(
  lapply(split_cells, function(x) {
    sample(x, min(length(x), max_cells_per_group))
  }),
  use.names = FALSE
)

cells_use <- intersect(cells_use, colnames(exprMat_filtered))
exprMat_network <- exprMat_filtered[, cells_use, drop = FALSE]

cat("  用于建网的细胞数:", ncol(exprMat_network), "\n")
cat("  各 group 抽样细胞数:\n")
print(table(seurat_malignant@meta.data[cells_use, "group"]))
cat("\n")

write.table(
  cells_use,
  file = file.path(out_dir, "01_input", "network_cells_used.txt"),
  row.names = FALSE,
  col.names = FALSE,
  quote = FALSE
)

saveRDS(exprMat_network, file.path(out_dir, "02_network", "exprMat_network.rds"))

# --9. 计算相关性----------------------------------------------------------------------------
cat("9. 计算基因共表达相关性...\n")

runCorrelation(exprMat_network, scenicOptions)
saveRDS(scenicOptions, file.path(out_dir, "02_network", "scenicOptions_afterCorrelation.rds"))

cat("  相关性计算完成

")

# -10. GENIE3 建网-----------------------------------------------------------------------------
cat("10. 运行 GENIE3 构建调控网络...\n")
cat("   这一步可能运行较久，请耐心等待...\n")

scenicOptions@settings$nCores <- 1
runGenie3(exprMat_network, scenicOptions, nParts=20)

saveRDS(scenicOptions, file.path(out_dir, "02_network", "scenicOptions_afterGENIE3.rds"))

cat("   GENIE3 完成

")

# -----------------------------------------------------------------------------
# 11. 共表达网络 -> modules
# -----------------------------------------------------------------------------
cat("11. 从共表达网络构建 regulon modules...\n")

scenicOptions <- runSCENIC_1_coexNetwork2modules(scenicOptions)
saveRDS(scenicOptions, file.path(out_dir, "03_regulons", "scenicOptions_after_step1.rds"))

cat("   step1 完成

")

# -----------------------------------------------------------------------------
# 12. motif 富集 -> regulons
# -----------------------------------------------------------------------------
cat("12. motif 富集分析并生成 regulons...\n")

# 再次确认 motif 注释已在全局环境
load_motif_annotations_mgi()

# 再次确认数据库可正常导入
for (dbf in dbs_fixed_fullpath) {
  check_rankings_import(dbf)
}

# Windows 下尽量单核，减少并行导致的问题
scenicOptions@settings$nCores <- 1

library(RcisTarget)
library(SCENIC)
source("scripts/NoGLIR202603new/Func_runSCENIC_2_createRegulons_fixed.R")
data(list = "motifAnnotations_mgi_v9", package = "RcisTarget")
motifAnnotations_mgi <- motifAnnotations_mgi_v9

scenicOptions@settings$org <- "mgi"
scenicOptions@settings$nCores <- 1

scenicOptions <- runSCENIC_2_createRegulons_fixed(scenicOptions)
saveRDS(scenicOptions, file.path(out_dir, "03_regulons", "scenicOptions_after_step2.rds"))

cat("   step2 完成

")

# -----------------------------------------------------------------------------
# 13. AUCell 打分
# -----------------------------------------------------------------------------
cat("13. 计算所有细胞 regulon 活性（AUCell）...\n")

library(foreach)
library(doParallel)

scenicOptions <- runSCENIC_3_scoreCells(
  scenicOptions,
  exprMat = exprMat_filtered
)
saveRDS(scenicOptions, file.path(out_dir, "04_auc", "scenicOptions_after_step3.rds"))

cat("   step3 完成

")

# -----------------------------------------------------------------------------
# 14. regulon 二值化
# -----------------------------------------------------------------------------
cat("14. 进行 regulon 活性二值化...\n")

scenicOptions <- runSCENIC_4_aucell_binarize(scenicOptions)
saveRDS(scenicOptions, file.path(out_dir, "04_auc", "scenicOptions_after_step4.rds"))

cat("   step4 完成

")

# -----------------------------------------------------------------------------
# 15. 提取 regulonAUC
# -----------------------------------------------------------------------------
cat("15. 提取 regulon AUC 矩阵...\n")

regulonAUC <- loadInt(scenicOptions, "aucell_regulonAUC")
regulonAUC_mat <- getAUC(regulonAUC)

cat("  regulonAUC 维度:", dim(regulonAUC_mat)[1], "regulons x", dim(regulonAUC_mat)[2], "cells

")

saveRDS(regulonAUC_mat, file.path(out_dir, "04_auc", "regulonAUC_matrix.rds"))
write.csv(regulonAUC_mat, file.path(out_dir, "04_auc", "regulonAUC_matrix.csv"))

# -----------------------------------------------------------------------------
# 16. 提取 regulons 列表
# -----------------------------------------------------------------------------
cat("16. 提取 regulon 列表...\n")

regulons <- loadInt(scenicOptions, "regulons")
saveRDS(regulons, file.path(out_dir, "03_regulons", "regulons_list.rds"))

regulon_sizes <- sapply(regulons, length)
regulon_sizes_df <- data.frame(
  regulon = names(regulon_sizes),
  n_targets = as.numeric(regulon_sizes)
)

write.csv(
  regulon_sizes_df,
  file.path(out_dir, "03_regulons", "regulon_sizes.csv"),
  row.names = FALSE
)

cat("  regulon 数量:", length(regulons), "\n
")

# -----------------------------------------------------------------------------
# 17. 写回 Seurat
# -----------------------------------------------------------------------------
cat("17. 将 regulon AUC 回写到 Seurat 对象...\n")

common_cells <- intersect(colnames(seurat_malignant), colnames(regulonAUC_mat))
seurat_malignant_auc <- subset(seurat_malignant, cells = common_cells)
regulonAUC_mat2 <- regulonAUC_mat[, common_cells, drop = FALSE]

seurat_malignant_auc[["SCENIC"]] <- CreateAssayObject(data = regulonAUC_mat2)

saveRDS(seurat_malignant_auc, file.path(out_dir, "07_rds", "glioma_malignant_SCENIC_mm10.rds"))

cat("  已保存: glioma_malignant_SCENIC_mm10.rds

")

# -----------------------------------------------------------------------------
# 18. 平均 regulon 活性
# -----------------------------------------------------------------------------
cat("18. 计算平均 regulon 活性...\n")

DefaultAssay(seurat_malignant_auc) <- "SCENIC"

avg_cluster <- safe_average_expression(
  seurat_malignant_auc,
  assay = "SCENIC",
  group.by = "seurat_clusters"
)

avg_group <- safe_average_expression(
  seurat_malignant_auc,
  assay = "SCENIC",
  group.by = "group"
)

write.csv(avg_cluster, file.path(out_dir, "06_tables", "average_regulon_activity_by_cluster.csv"))
write.csv(avg_group, file.path(out_dir, "06_tables", "average_regulon_activity_by_group.csv"))

cat("  平均活性矩阵已保存

")

# -----------------------------------------------------------------------------
# 19. 简单热图（统一分隔符，防止因 _/- 不匹配导致的越界错误）
# -----------------------------------------------------------------------------
cat("19. 绘制 top variable regulons 热图...\n")

# 1. 计算每个调控子的方差，选出前30个（如果不足30则全取）
regulon_var <- apply(regulonAUC_mat2, 1, var)
top_regulons <- names(sort(regulon_var, decreasing = TRUE))[1:min(30, length(regulon_var))]

# 2. 统一分隔符：将调控子名称中的下划线全替换为连字符
top_regulons_fixed <- gsub("_", "-", top_regulons)

# 3. 分别保留在 avg_cluster 和 avg_group 中真实存在的调控子
valid_in_cluster <- intersect(top_regulons_fixed, rownames(avg_cluster))
valid_in_group   <- intersect(top_regulons_fixed, rownames(avg_group))

# 4. 警告缺失情况
if(length(valid_in_cluster) < length(top_regulons)) {
  warning("部分调控子未在 avg_cluster 中找到，将只绘制交集。")
}
if(length(valid_in_group) < length(top_regulons)) {
  warning("部分调控子未在 avg_group 中找到，将只绘制交集。")
}

# 5. 绘制按 cluster 分组的平均热图
pdf(file.path(out_dir, "05_plots", "top30_regulons_heatmap_by_cluster.pdf"), width = 8, height = 10)
pheatmap(
  avg_cluster[valid_in_cluster, , drop = FALSE],
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  main = "Top variable regulons by cluster"
)
dev.off()

# 6. 绘制按 group 分组的平均热图（关键：使用 avg_group 矩阵）
pdf(file.path(out_dir, "05_plots", "top30_regulons_heatmap_by_group.pdf"), width = 8, height = 10)
pheatmap(
  avg_group[valid_in_group, , drop = FALSE],   # 之前这里错用了 avg_cluster
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  main = "Top variable regulons by group"
)
dev.off()

cat("  热图绘制完成\n")
# -----------------------------------------------------------------------------
# 19.1 简单热图（仅高置信度调控子）
# -----------------------------------------------------------------------------
cat("19.1 绘制 top variable regulons 热图（仅高置信度）...\n")

# 统一分隔符：将下划线替换为连字符，避免名字不匹配
fix_names <- function(x) gsub("_", "-", x)
rownames(avg_cluster) <- fix_names(rownames(avg_cluster))
rownames(avg_group)    <- fix_names(rownames(avg_group))
names(regulon_var)     <- fix_names(names(regulon_var))

# 保留高置信度调控子（剔除名字中包含 "extended" 的调控子）
high_conf_regulons <- grep("extended", names(regulon_var), invert = TRUE, value = TRUE)

# 按方差排序，取前30个高置信度调控子
top_regulons <- names(sort(regulon_var[high_conf_regulons], decreasing = TRUE))[1:min(30, length(high_conf_regulons))]

# 安全性检查：确保选出的调控子在 avg_cluster 中都存在（若缺失，取交集后发出警告）
valid_in_cluster <- intersect(top_regulons, rownames(avg_cluster))
valid_in_group   <- intersect(top_regulons, rownames(avg_group))

if(length(valid_in_cluster) < length(top_regulons)) {
  warning("Some selected regulons not found in avg_cluster, only common ones are plotted.")
}
if(length(valid_in_group) < length(top_regulons)) {
  warning("Some selected regulons not found in avg_group, only common ones are plotted.")
}

# 绘制按 cluster 分组的平均热图
pdf(file.path(out_dir, "05_plots", "top30_regulons_heatmap_by_cluster高置信度.pdf"), width = 8, height = 10)
pheatmap(
  avg_cluster[valid_in_cluster, , drop = FALSE],
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  main = "Top high-confidence regulons by cluster"
)
dev.off()

# 绘制按 group 分组的平均热图
pdf(file.path(out_dir, "05_plots", "top30_regulons_heatmap_by_group高置信度.pdf"), width = 8, height = 10)
pheatmap(
  avg_group[valid_in_group, , drop = FALSE],
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  main = "Top high-confidence regulons by group"
)
dev.off()

cat("  高置信度调控子热图绘制完成\n")
# -----------------------------------------------------------------------------
# 20. 导出 regulon 名称
# -----------------------------------------------------------------------------
cat("20. 导出 regulon 名列表...\n")

write.table(
  rownames(seurat_malignant_auc[["SCENIC"]]),
  file = file.path(out_dir, "06_tables", "all_regulon_names.txt"),
  row.names = FALSE,
  col.names = FALSE,
  quote = FALSE
)

cat("  已保存: all_regulon_names.txt

")

# -----------------------------------------------------------------------------
# 21. 汇总报告
# -----------------------------------------------------------------------------
cat("21. 生成分析报告...\n")

sink(file.path(out_dir, "00_logs", "00_SCENIC_ANALYSIS_SUMMARY.txt"))

cat(strrep("=", 72), "\n")
cat("SCENIC 转录因子调控网络分析报告（Mouse mm10）\n")
cat("分析时间:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat(strrep("=", 72), "\n
")

cat("1. 数据概况
")
cat("   输入对象:", input_rds, "\n")
cat("   恶性细胞数:", ncol(seurat_malignant), "\n")
cat("   恶性群基因数:", nrow(seurat_malignant), "\n")
cat("   恶性群 cluster 分布:\n")
print(table(seurat_malignant$seurat_clusters))
cat("\n")
cat("   恶性群 group 分布:\n")
print(table(seurat_malignant$group))
cat("\n")

cat("2. 数据库设置
")
cat("   物种:", org, "\n")
cat("   数据库目录:", dbDir, "\n")
cat("   使用数据库:\n")
for (db in dbs) cat("    - ", db, "\n", sep = "")
cat("   并行核数:", nCores, "\n
")

cat("3. 表达矩阵过滤
")
cat("   原始矩阵维度:", nrow(exprMat), "genes x", ncol(exprMat), "cells
")
cat("   过滤后矩阵维度:", nrow(exprMat_filtered), "genes x", ncol(exprMat_filtered), "cells

")

cat("4. regulon 结果
")
cat("   regulon 数量:", length(regulons), "\n")
cat("   Top 10 regulons by size:\n")
print(head(regulon_sizes_df[order(-regulon_sizes_df$n_targets), ], 10))
cat("\n")

cat("5. 关键输出文件
")
cat("   glioma_malignant_SCENIC_mm10.rds
")
cat("   regulonAUC_matrix.rds
")
cat("   regulons_list.rds
")
cat("   average_regulon_activity_by_cluster.csv
")
cat("   average_regulon_activity_by_group.csv
")
cat("   all_regulon_names.txt

")

cat(strrep("=", 72), "\n")
cat("分析完成！所有结果已保存至: ", out_dir, "\n", sep = "")
cat(strrep("=", 72), "\n")

sink()

cat("  已保存: 00_SCENIC_ANALYSIS_SUMMARY.txt

")

# -----------------------------------------------------------------------------
# 22. 完成
# -----------------------------------------------------------------------------
cat(strrep("=", 80), "\n", sep = "")
cat("SCENIC 转录因子调控网络分析（Mouse mm10）完成！\n")
cat(strrep("=", 80), "\n", sep = "")
cat("所有结果已保存至:", out_dir, "\n")
cat(strrep("=", 80), "\n
", sep = "")

