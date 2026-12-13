# ============================================================
# 02B_singlesample_copykat_batch.R
#
# 功能：
# 1. 读取新的 doublet 后单样本对象 *_with_doublet_info_umap.rds
# 2. 提取 singlet 细胞运行 copykat
# 3. 将 copykat 结果稳定回填至原 Seurat 对象
# 4. 保存带 copykat.pred 的对象
# 5. 输出单样本 UMAP 图、统计表、全局汇总表
# 6. 支持断点续跑，失败样本不中断全流程
# ============================================================

rm(list = ls())
gc()

options(stringsAsFactors = FALSE)
set.seed(1234)

suppressPackageStartupMessages({
  library(Seurat)
  library(copykat)
  library(ggplot2)
  library(data.table)
})

# ============================================================
# 0. 项目参数
# ============================================================

proj_dir <- "R:/SY_IDHwtScRNA"

copykat_cores <- 1              # Windows 下固定 1
min_cells_for_copykat <- 200    # 少于该细胞数跳过
overwrite_copykat <- FALSE      # TRUE: 强制重跑；FALSE: 已完成样本跳过

# copykat 参数
copykat_ngene_chr <- 5
copykat_win_size <- 25
copykat_KS_cut <- 0.1
copykat_distance <- "euclidean"
copykat_genome <- "hg20"

# ============================================================
# 1. 路径设置
# ============================================================

rds_doublet_dir <- file.path(proj_dir, "02_rds", "doublet_removed")
rds_cnv_dir <- file.path(proj_dir, "02_rds", "cnv")

result_cnv_dir <- file.path(proj_dir, "03_results", "CNV")
result_table_dir <- file.path(proj_dir, "03_results", "tables")

dir.create(rds_cnv_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(result_cnv_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(result_table_dir, showWarnings = FALSE, recursive = TRUE)

# 断点记录
progress_file <- file.path(result_cnv_dir, "copykat_progress_part3.txt")

if (file.exists(progress_file) && !overwrite_copykat) {
  processed_samples <- readLines(progress_file, warn = FALSE)
} else {
  processed_samples <- character(0)
}

# ============================================================
# 2. 手动指定当前脚本待处理样本
# ============================================================

sample_ids <- c(
  "G220110A",
  "G220110B_T",
  "G220216",
  "G220223B"
)

umap_rds_files <- file.path(
  rds_doublet_dir,
  paste0(sample_ids, "_with_doublet_info_umap.rds")
)

file_exists <- file.exists(umap_rds_files)

if (!all(file_exists)) {
  cat("以下样本缺少输入文件：\n")
  print(sample_ids[!file_exists])
  stop("请先确认这些样本已完成 02A_doublet_umap.R")
}

cat("当前脚本待处理样本数：", length(sample_ids), "\n")
print(sample_ids)

# ============================================================
# 3. 定义单样本 copykat 函数
# ============================================================

run_copykat_one_sample <- function(sample_id,
                                   proj_dir = "R:/SY_IDHwtScRNA",
                                   copykat_cores = 1,
                                   min_cells_for_copykat = 200,
                                   copykat_ngene_chr = 5,
                                   copykat_win_size = 25,
                                   copykat_KS_cut = 0.1,
                                   copykat_distance = "euclidean",
                                   copykat_genome = "hg20") {
  
  message("\n=================================================")
  message("开始运行 copykat: ", sample_id)
  message("=================================================\n")
  
  # ---------------------------
  # 路径
  # ---------------------------
  rds_doublet_dir <- file.path(proj_dir, "02_rds", "doublet_removed")
  rds_cnv_dir <- file.path(proj_dir, "02_rds", "cnv")
  result_cnv_dir <- file.path(proj_dir, "03_results", "CNV")
  
  dir.create(rds_cnv_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(result_cnv_dir, showWarnings = FALSE, recursive = TRUE)
  
  sample_outdir <- file.path(result_cnv_dir, sample_id)
  dir.create(sample_outdir, showWarnings = FALSE, recursive = TRUE)
  
  # ---------------------------
  # 输入文件
  # ---------------------------
  in_file <- file.path(rds_doublet_dir, paste0(sample_id, "_with_doublet_info_umap.rds"))
  if (!file.exists(in_file)) {
    stop("找不到输入文件: ", in_file)
  }
  
  seu_all <- readRDS(in_file)
  DefaultAssay(seu_all) <- "RNA"
  
  # 检查必要列
  if (!"scDblFinder.class" %in% colnames(seu_all@meta.data)) {
    stop(sample_id, " 缺少 scDblFinder.class 列")
  }
  
  # ---------------------------
  # 初始化 copykat.pred
  # ---------------------------
  seu_all$copykat.pred <- "not.defined"
  seu_all$copykat.pred[seu_all$scDblFinder.class == "doublet"] <- "doublet_removed"
  
  # ---------------------------
  # 提取 singlet
  # ---------------------------
  seu_singlet <- subset(seu_all, subset = scDblFinder.class == "singlet")
  n_singlet <- ncol(seu_singlet)
  
  message("singlet cell number: ", n_singlet)
  
  # 样本过小直接跳过
  if (n_singlet < min_cells_for_copykat) {
    message("样本 singlet 数量过少，跳过 copykat: ", sample_id)
    
    seu_all$copykat.pred[seu_all$scDblFinder.class == "singlet"] <- "not_run_small_sample"
    
    # 保存对象
    saveRDS(
      seu_all,
      file = file.path(rds_cnv_dir, paste0(sample_id, "_with_doublet_copykat_umap.rds"))
    )
    
    # 输出 summary
    tmp <- as.data.frame(table(seu_all$copykat.pred), stringsAsFactors = FALSE)
    colnames(tmp) <- c("copykat.pred", "n_cells")
    tmp$sample_id <- sample_id
    
    write.csv(
      tmp,
      file = file.path(sample_outdir, paste0(sample_id, "_copykat_summary.csv")),
      row.names = FALSE
    )
    
    return(invisible(list(
      sample_id = sample_id,
      status = "not_run_small_sample",
      seurat = seu_all,
      summary = tmp
    )))
  }
  
  # ---------------------------
  # counts matrix
  # ---------------------------
  counts_mat <- GetAssayData(seu_singlet, assay = "RNA", layer = "counts")
  counts_mat <- as.matrix(counts_mat)
  
  message("counts matrix dim: ", nrow(counts_mat), " genes x ", ncol(counts_mat), " cells")
  
  # ---------------------------
  # 切换工作目录，防止 copykat 输出文件乱飞
  # ---------------------------
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(sample_outdir)
  
  # ---------------------------
  # 运行 copykat
  # ---------------------------
  ck <- tryCatch({
    copykat::copykat(
      rawmat = counts_mat,
      id.type = "S",
      ngene.chr = copykat_ngene_chr,
      win.size = copykat_win_size,
      KS.cut = copykat_KS_cut,
      sam.name = sample_id,
      distance = copykat_distance,
      norm.cell.names = "",
      output.seg = FALSE,
      plot.genes = FALSE,
      genome = copykat_genome,
      n.cores = copykat_cores
    )
  }, error = function(e) {
    message("copykat 运行失败: ", sample_id, " | ", e$message)
    return(NULL)
  })
  
  # ---------------------------
  # 失败处理
  # ---------------------------
  if (is.null(ck)) {
    seu_all$copykat.pred[seu_all$scDblFinder.class == "singlet"] <- "copykat_failed"
    
    saveRDS(
      seu_all,
      file = file.path(rds_cnv_dir, paste0(sample_id, "_with_doublet_copykat_umap.rds"))
    )
    
    tmp <- as.data.frame(table(seu_all$copykat.pred), stringsAsFactors = FALSE)
    colnames(tmp) <- c("copykat.pred", "n_cells")
    tmp$sample_id <- sample_id
    
    write.csv(
      tmp,
      file = file.path(sample_outdir, paste0(sample_id, "_copykat_summary.csv")),
      row.names = FALSE
    )
    
    return(invisible(list(
      sample_id = sample_id,
      status = "copykat_failed",
      seurat = seu_all,
      summary = tmp
    )))
  }
  
  # ---------------------------
  # 保存 copykat 原始结果
  # ---------------------------
  saveRDS(
    ck,
    file = file.path(rds_cnv_dir, paste0(sample_id, "_copykat_result.rds"))
  )
  
  # ---------------------------
  # 稳定提取 prediction
  # ---------------------------
  pred <- ck$prediction
  
  if (is.null(pred) || nrow(pred) == 0) {
    message("警告: copykat prediction 为空: ", sample_id)
    seu_all$copykat.pred[seu_all$scDblFinder.class == "singlet"] <- "prediction_missing"
    
  } else {
    
    pred <- as.data.frame(pred, stringsAsFactors = FALSE)
    
    # 尽量兼容不同版本 copykat 的细胞名列
    if ("cell.names" %in% colnames(pred)) {
      pred_cells <- pred$cell.names
    } else if (!is.null(rownames(pred)) && all(rownames(pred) != "")) {
      pred_cells <- rownames(pred)
    } else {
      pred_cells <- NULL
    }
    
    if (is.null(pred_cells)) {
      message("警告: 无法识别 prediction 中的细胞名: ", sample_id)
      seu_all$copykat.pred[seu_all$scDblFinder.class == "singlet"] <- "prediction_no_cellnames"
    } else if (!"copykat.pred" %in% colnames(pred)) {
      message("警告: prediction 中没有 copykat.pred 列: ", sample_id)
      seu_all$copykat.pred[seu_all$scDblFinder.class == "singlet"] <- "prediction_no_label"
    } else {
      
      # 保存原始 prediction 表
      pred_out <- pred
      pred_out$cell_resolved <- pred_cells
      write.csv(
        pred_out,
        file = file.path(sample_outdir, paste0(sample_id, "_copykat_prediction.csv")),
        row.names = FALSE
      )
      
      # 构建命名向量并回填
      pred_vec <- pred$copykat.pred
      names(pred_vec) <- pred_cells
      
      common_cells <- intersect(colnames(seu_all), names(pred_vec))
      message("成功匹配 copykat prediction 细胞数: ", length(common_cells))
      
      if (length(common_cells) == 0) {
        message("警告: 未匹配到任何细胞: ", sample_id)
        seu_all$copykat.pred[seu_all$scDblFinder.class == "singlet"] <- "prediction_unmatched"
      } else {
        seu_all$copykat.pred[common_cells] <- pred_vec[common_cells]
        
        # 对未匹配的 singlet 单独标记
        singlet_cells <- colnames(seu_all)[seu_all$scDblFinder.class == "singlet"]
        unmatched_singlets <- setdiff(singlet_cells, common_cells)
        if (length(unmatched_singlets) > 0) {
          seu_all$copykat.pred[unmatched_singlets] <- "prediction_unmatched"
        }
      }
    }
  }
  
  # ---------------------------
  # 保存带注释 Seurat 对象
  # ---------------------------
  saveRDS(
    seu_all,
    file = file.path(rds_cnv_dir, paste0(sample_id, "_with_doublet_copykat_umap.rds"))
  )
  
  # ---------------------------
  # 输出 UMAP 图
  # ---------------------------
  if ("umap" %in% names(seu_all@reductions)) {
    
    p_ck <- DimPlot(
      seu_all,
      reduction = "umap",
      group.by = "copykat.pred"
    ) + ggtitle(paste0(sample_id, " UMAP by copykat"))
    
    ggsave(
      filename = file.path(sample_outdir, paste0(sample_id, "_UMAP_copykat_pred.png")),
      plot = p_ck,
      width = 7,
      height = 5
    )
    
    # 可选：只看 singlet 的 copykat 分布
    seu_plot_singlet <- subset(seu_all, subset = scDblFinder.class == "singlet")
    if (ncol(seu_plot_singlet) > 0 && "umap" %in% names(seu_plot_singlet@reductions)) {
      p_ck_singlet <- DimPlot(
        seu_plot_singlet,
        reduction = "umap",
        group.by = "copykat.pred"
      ) + ggtitle(paste0(sample_id, " singlet UMAP by copykat"))
      
      ggsave(
        filename = file.path(sample_outdir, paste0(sample_id, "_UMAP_copykat_pred_singlet_only.png")),
        plot = p_ck_singlet,
        width = 7,
        height = 5
      )
    }
  }
  
  # ---------------------------
  # 输出 summary
  # ---------------------------
  tmp <- as.data.frame(table(seu_all$copykat.pred), stringsAsFactors = FALSE)
  colnames(tmp) <- c("copykat.pred", "n_cells")
  tmp$sample_id <- sample_id
  
  write.csv(
    tmp,
    file = file.path(sample_outdir, paste0(sample_id, "_copykat_summary.csv")),
    row.names = FALSE
  )
  
  message("\n完成: ", sample_id)
  print(tmp)
  
  gc()
  
  invisible(list(
    sample_id = sample_id,
    status = "success",
    seurat = seu_all,
    summary = tmp
  ))
}

# ============================================================
# 4. 批量运行 copykat（支持断点续跑）
# ============================================================

all_summary <- data.frame()
failed_samples <- character(0)

global_summary_file <- file.path(result_table_dir, "copykat_summary_all_samples.csv")
failed_file <- file.path(result_cnv_dir, "copykat_failed_samples.txt")

# 若已有全局表且不重跑，则先读入
if (file.exists(global_summary_file) && !overwrite_copykat) {
  all_summary <- read.csv(global_summary_file, stringsAsFactors = FALSE)
}

for (sample_id in sample_ids) {
  
  if (!overwrite_copykat && sample_id %in% processed_samples) {
    cat("\n跳过已完成样本：", sample_id, "\n")
    next
  }
  
  res <- tryCatch({
    run_copykat_one_sample(
      sample_id = sample_id,
      proj_dir = proj_dir,
      copykat_cores = copykat_cores,
      min_cells_for_copykat = min_cells_for_copykat,
      copykat_ngene_chr = copykat_ngene_chr,
      copykat_win_size = copykat_win_size,
      copykat_KS_cut = copykat_KS_cut,
      copykat_distance = copykat_distance,
      copykat_genome = copykat_genome
    )
  }, error = function(e) {
    message("样本 ", sample_id, " 处理失败：", e$message)
    return(NULL)
  })
  
  if (is.null(res)) {
    failed_samples <- c(failed_samples, sample_id)
    next
  }
  
  # 更新全局汇总：删除旧记录再追加
  if (nrow(all_summary) > 0 && sample_id %in% all_summary$sample_id) {
    all_summary <- all_summary[all_summary$sample_id != sample_id, , drop = FALSE]
  }
  all_summary <- rbind(all_summary, res$summary)
  
  # 写入进度
  processed_samples <- unique(c(processed_samples, sample_id))
  writeLines(processed_samples, progress_file)
  
  # 实时更新全局表
  write.csv(
    all_summary,
    file = global_summary_file,
    row.names = FALSE
  )
  
  gc()
}

# ============================================================
# 5. 保存失败样本列表
# ============================================================

if (length(failed_samples) > 0) {
  writeLines(failed_samples, failed_file)
} else {
  if (file.exists(failed_file)) file.remove(failed_file)
}

cat("\n============================================================\n")
cat("02B_singlesample_copykat_batch.R 运行完成！\n")
cat("CNV结果目录：", result_cnv_dir, "\n")
cat("全局汇总表：", global_summary_file, "\n")
cat("进度文件：", progress_file, "\n")
if (length(failed_samples) > 0) {
  cat("失败样本列表：", failed_file, "\n")
}
cat("============================================================\n")
