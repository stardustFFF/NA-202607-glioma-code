# ============================================================
# CopyKAT analysis for All251_harmony0.6
# 按样本运行 / 断点续跑 / 内存友好版
# ============================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(copykat)
  library(tibble)
  library(scales)
  library(pheatmap)
  library(Matrix)
})

# ============================================================
# 1. 参数
# ============================================================

input_rds <- "resource/All251_harmony0.6.rds"

outdir <- "outputs/res0.6All251_copykat_bySample"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

dir_copykat <- file.path(outdir, "copykat_results_by_sample")
dir_heatmap <- file.path(outdir, "CNV_heatmap")
dir.create(dir_copykat, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_heatmap, recursive = TRUE, showWarnings = FALSE)

# 样本列名：请根据你的对象修改
sample_col <- "orig.ident"

# 如果单个样本细胞数太多，建议抽样
# 如果你机器内存很大，可以设为 Inf
max_cells_per_sample <- 8000

# CopyKAT 参数
copykat_ngene_chr <- 5
copykat_win_size <- 25
copykat_ncores <- 1

# Heatmap 最多展示细胞数，避免 pheatmap 爆内存
max_heatmap_cells_total <- 3000

set.seed(123)

# ============================================================
# 2. 读取对象
# ============================================================

All251_harmony0.6 <- readRDS(input_rds)

DefaultAssay(All251_harmony0.6) <- "RNA"
Idents(All251_harmony0.6) <- "seurat_clusters"

if (!"seurat_clusters" %in% colnames(All251_harmony0.6@meta.data)) {
  stop("meta.data 中没有 seurat_clusters 列。")
}

if (!sample_col %in% colnames(All251_harmony0.6@meta.data)) {
  stop("meta.data 中没有样本列: ", sample_col)
}

# ============================================================
# 3. 配色
# ============================================================

named_colors_1 <- c(
  "0" = "#a6cee3", "1" = "#1f78b4", "2" = "#b2df8a",
  "3" = "#e31a1c", "4" = "#fb9a99", "5" = "#33a02c",
  "6" = "#fdbf6f", "7" = "#ff7f00", "8" = "#cab2d6", "9" = "#6a3d9a"
)

copykat_cols <- c(
  "aneuploid" = "#E64B35",
  "diploid" = "#4DBBD5",
  "not.defined" = "grey80",
  "not defined" = "grey80",
  "NA" = "grey90"
)

# ============================================================
# 4. 获取 counts 的兼容函数
# ============================================================

get_counts_mat <- function(object) {
  
  mat <- tryCatch({
    GetAssayData(object, assay = "RNA", layer = "counts")
  }, error = function(e) {
    GetAssayData(object, assay = "RNA", slot = "counts")
  })
  
  return(mat)
}

# ============================================================
# 5. 按样本运行 CopyKAT
# ============================================================

sample_vec <- unique(as.character(All251_harmony0.6@meta.data[[sample_col]]))
sample_vec <- sample_vec[!is.na(sample_vec)]

cat("检测到样本数量:", length(sample_vec), "\n")
print(sample_vec)

all_prediction_list <- list()

for (sid in sample_vec) {
  
  cat("\n========================================\n")
  cat("Running CopyKAT for sample:", sid, "\n")
  cat("========================================\n")
  
  sid_safe <- gsub("[/\\\\:*?\"<>| ]+", "_", sid)
  
  pred_file <- file.path(dir_copykat, paste0("copykat_prediction_", sid_safe, ".csv"))
  res_file <- file.path(dir_copykat, paste0("copykat_result_", sid_safe, ".rds"))
  
  # 如果已经跑过，则直接读取 prediction
  if (file.exists(pred_file)) {
    
    cat("已存在 prediction，跳过 CopyKAT 运行，直接读取:\n")
    cat(pred_file, "\n")
    
    pred_df <- read.csv(pred_file, stringsAsFactors = FALSE)
    all_prediction_list[[sid]] <- pred_df
    
    next
  }
  
  # 当前样本细胞
  cells_sid <- rownames(All251_harmony0.6@meta.data)[
    as.character(All251_harmony0.6@meta.data[[sample_col]]) == sid
  ]
  
  cat("样本原始细胞数:", length(cells_sid), "\n")
  
  if (length(cells_sid) < 100) {
    message("样本细胞数过少，跳过: ", sid)
    next
  }
  
  # 如细胞过多，则抽样
  if (is.finite(max_cells_per_sample) && length(cells_sid) > max_cells_per_sample) {
    cells_use <- sample(cells_sid, max_cells_per_sample)
    cat("样本细胞数过多，抽样至:", length(cells_use), "\n")
  } else {
    cells_use <- cells_sid
  }
  
  obj_sid <- subset(All251_harmony0.6, cells = cells_use)
  
  expr_mat_sparse <- get_counts_mat(obj_sid)
  
  cat("表达矩阵维度 genes x cells:\n")
  print(dim(expr_mat_sparse))
  
  # 重要：CopyKAT 需要普通 matrix，这一步会占内存
  expr_mat_dense <- as.matrix(expr_mat_sparse)
  
  rm(expr_mat_sparse)
  gc()
  
  # 运行 CopyKAT
  ck_res <- tryCatch({
    
    copykat(
      rawmat = expr_mat_dense,
      id.type = "S",
      ngene.chr = copykat_ngene_chr,
      win.size = copykat_win_size,
      sam.name = sid_safe,
      distance = "euclidean",
      norm.cell.names = NULL,
      n.cores = copykat_ncores
    )
    
  }, error = function(e) {
    
    message("CopyKAT 运行失败: ", sid)
    message("错误原因: ", e$message)
    return(NULL)
  })
  
  rm(expr_mat_dense)
  gc()
  
  if (is.null(ck_res)) {
    next
  }
  
  # 保存完整结果，便于后续画 CNV heatmap
  saveRDS(ck_res, res_file)
  
  if (is.null(ck_res$prediction)) {
    message("CopyKAT 结果中没有 prediction: ", sid)
    next
  }
  
  pred_df <- ck_res$prediction %>%
    dplyr::rename(
      cell = cell.names,
      copykat_pred = copykat.pred
    ) %>%
    dplyr::mutate(
      sample = sid
    )
  
  write.csv(
    pred_df,
    pred_file,
    row.names = FALSE
  )
  
  all_prediction_list[[sid]] <- pred_df
  
  rm(ck_res, obj_sid)
  gc()
}

# ============================================================
# 6. 合并 prediction 到 Seurat metadata
# ============================================================

all_pred_df <- dplyr::bind_rows(all_prediction_list)

if (nrow(all_pred_df) == 0) {
  stop("没有获得任何 CopyKAT prediction，请检查前面 CopyKAT 是否成功运行。")
}

write.csv(
  all_pred_df,
  file.path(outdir, "All251_copykat_prediction_merged.csv"),
  row.names = FALSE
)

meta_df <- All251_harmony0.6@meta.data %>%
  tibble::rownames_to_column("cell") %>%
  left_join(
    all_pred_df %>% dplyr::select(cell, copykat_pred),
    by = "cell"
  )

# 没有跑到的细胞标记为 not.defined
meta_df$copykat_pred[is.na(meta_df$copykat_pred)] <- "not.defined"

rownames(meta_df) <- meta_df$cell

All251_harmony0.6@meta.data <- meta_df[, setdiff(colnames(meta_df), "cell"), drop = FALSE]

All251_harmony0.6$copykat_pred <- factor(
  as.character(All251_harmony0.6$copykat_pred),
  levels = c("aneuploid", "diploid", "not.defined", "not defined")
)

write.csv(
  meta_df,
  file.path(outdir, "All251_metadata_with_copykat.csv"),
  row.names = TRUE
)

saveRDS(
  All251_harmony0.6,
  file.path(outdir, "All251_harmony0.6_with_copykat.rds")
)

# ============================================================
# 7. UMAP plots
# ============================================================

p_cluster <- DimPlot(
  All251_harmony0.6,
  reduction = "umap",
  group.by = "seurat_clusters",
  cols = named_colors_1,
  label = TRUE,
  repel = TRUE
) +
  ggtitle("UMAP by Cluster") +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

ggsave(
  file.path(outdir, "UMAP_by_cluster.png"),
  p_cluster,
  width = 8,
  height = 6,
  dpi = 300
)

ggsave(
  file.path(outdir, "UMAP_by_cluster.pdf"),
  p_cluster,
  width = 8,
  height = 6
)

p_copykat <- DimPlot(
  All251_harmony0.6,
  reduction = "umap",
  group.by = "copykat_pred",
  cols = copykat_cols,
  na.value = "grey90"
) +
  ggtitle("UMAP by CopyKAT Prediction") +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

ggsave(
  file.path(outdir, "UMAP_by_copykat.png"),
  p_copykat,
  width = 8,
  height = 6,
  dpi = 300
)

ggsave(
  file.path(outdir, "UMAP_by_copykat.pdf"),
  p_copykat,
  width = 8,
  height = 6
)

# ============================================================
# 8. cluster x copykat summary
# ============================================================

cnv_cluster_tab <- All251_harmony0.6@meta.data %>%
  dplyr::select(seurat_clusters, copykat_pred) %>%
  dplyr::filter(!is.na(copykat_pred)) %>%
  dplyr::count(seurat_clusters, copykat_pred) %>%
  dplyr::group_by(seurat_clusters) %>%
  dplyr::mutate(freq = n / sum(n)) %>%
  dplyr::ungroup()

write.csv(
  cnv_cluster_tab,
  file.path(outdir, "cluster_copykat_fraction.csv"),
  row.names = FALSE
)

p_bar <- ggplot(
  cnv_cluster_tab,
  aes(
    x = factor(seurat_clusters),
    y = freq,
    fill = copykat_pred
  )
) +
  geom_bar(stat = "identity", width = 0.8) +
  scale_fill_manual(values = copykat_cols, drop = FALSE) +
  scale_y_continuous(labels = percent_format()) +
  labs(
    title = "CopyKAT Prediction by Cluster",
    x = "Cluster",
    y = "Fraction",
    fill = "CopyKAT"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

ggsave(
  file.path(outdir, "CopyKAT_by_cluster_barplot.png"),
  p_bar,
  width = 8,
  height = 5,
  dpi = 300
)

ggsave(
  file.path(outdir, "CopyKAT_by_cluster_barplot.pdf"),
  p_bar,
  width = 8,
  height = 5
)

# ============================================================
# 9. sample x copykat summary
# ============================================================

cnv_sample_tab <- All251_harmony0.6@meta.data %>%
  tibble::rownames_to_column("cell") %>%
  dplyr::select(sample = all_of(sample_col), copykat_pred) %>%
  dplyr::filter(!is.na(copykat_pred)) %>%
  dplyr::count(sample, copykat_pred) %>%
  dplyr::group_by(sample) %>%
  dplyr::mutate(freq = n / sum(n)) %>%
  dplyr::ungroup()

write.csv(
  cnv_sample_tab,
  file.path(outdir, "sample_copykat_fraction.csv"),
  row.names = FALSE
)

p_sample_bar <- ggplot(
  cnv_sample_tab,
  aes(
    x = sample,
    y = freq,
    fill = copykat_pred
  )
) +
  geom_bar(stat = "identity", width = 0.8) +
  scale_fill_manual(values = copykat_cols, drop = FALSE) +
  scale_y_continuous(labels = percent_format()) +
  labs(
    title = "CopyKAT Prediction by Sample",
    x = "Sample",
    y = "Fraction",
    fill = "CopyKAT"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(
  file.path(outdir, "CopyKAT_by_sample_barplot.png"),
  p_sample_bar,
  width = max(8, 0.35 * length(sample_vec) + 4),
  height = 5,
  dpi = 300
)

ggsave(
  file.path(outdir, "CopyKAT_by_sample_barplot.pdf"),
  p_sample_bar,
  width = max(8, 0.35 * length(sample_vec) + 4),
  height = 5
)

# ============================================================
# 10. CNV heatmap：合并各样本的 CNAmat 后抽样展示
# ============================================================

cat("\nPreparing CNV heatmap...\n")

res_files <- list.files(
  dir_copykat,
  pattern = "^copykat_result_.*\\.rds$",
  full.names = TRUE
)

cnv_list <- list()

for (rf in res_files) {
  
  sid_name <- basename(rf)
  cat("读取 CNAmat:", sid_name, "\n")
  
  ck_res <- readRDS(rf)
  
  if (is.null(ck_res$CNAmat)) {
    next
  }
  
  cnv_list[[sid_name]] <- ck_res$CNAmat
  
  rm(ck_res)
  gc()
}

if (length(cnv_list) > 0) {
  
  # 取共同 genomic bins
  common_bins <- Reduce(intersect, lapply(cnv_list, rownames))
  
  if (length(common_bins) == 0) {
    message("不同样本 CNAmat 没有共同 rownames，跳过合并 heatmap。")
  } else {
    
    cnv_list2 <- lapply(cnv_list, function(x) {
      x[common_bins, , drop = FALSE]
    })
    
    cnv_mat_all <- do.call(cbind, cnv_list2)
    
    cat("合并后 CNV matrix 维度:\n")
    print(dim(cnv_mat_all))
    
    # 只保留 metadata 中存在的细胞
    valid_cells <- intersect(colnames(cnv_mat_all), rownames(All251_harmony0.6@meta.data))
    cnv_mat_all <- cnv_mat_all[, valid_cells, drop = FALSE]
    
    # 抽样避免 heatmap 爆内存
    if (ncol(cnv_mat_all) > max_heatmap_cells_total) {
      
      cell_meta_tmp <- All251_harmony0.6@meta.data[valid_cells, , drop = FALSE] %>%
        tibble::rownames_to_column("cell")
      
      # 尽量按 cluster 分层抽样
      cells_heatmap <- cell_meta_tmp %>%
        dplyr::group_by(seurat_clusters) %>%
        dplyr::slice_sample(
          n = min(
            ceiling(max_heatmap_cells_total / length(unique(cell_meta_tmp$seurat_clusters))),
            dplyr::n()
          )
        ) %>%
        dplyr::ungroup() %>%
        dplyr::pull(cell)
      
    } else {
      cells_heatmap <- colnames(cnv_mat_all)
    }
    
    cell_order_df <- All251_harmony0.6@meta.data[cells_heatmap, , drop = FALSE] %>%
      tibble::rownames_to_column("cell") %>%
      dplyr::mutate(
        seurat_clusters = factor(
          as.character(seurat_clusters),
          levels = as.character(sort(as.numeric(unique(as.character(seurat_clusters)))))
        ),
        copykat_pred = factor(
          as.character(copykat_pred),
          levels = c("aneuploid", "diploid", "not.defined", "not defined")
        )
      ) %>%
      dplyr::arrange(seurat_clusters, copykat_pred)
    
    cnv_mat_ord <- cnv_mat_all[, cell_order_df$cell, drop = FALSE]
    
    ann_col <- data.frame(
      cluster = cell_order_df$seurat_clusters,
      copykat = cell_order_df$copykat_pred
    )
    rownames(ann_col) <- cell_order_df$cell
    
    cluster_levels_heat <- levels(cell_order_df$seurat_clusters)
    cluster_cols_heat <- named_colors_1[cluster_levels_heat]
    
    missing_cluster_cols <- names(cluster_cols_heat)[is.na(cluster_cols_heat)]
    if (length(missing_cluster_cols) > 0) {
      cluster_cols_heat[missing_cluster_cols] <- scales::hue_pal()(length(missing_cluster_cols))
    }
    
    ann_colors <- list(
      cluster = cluster_cols_heat,
      copykat = copykat_cols
    )
    
    png(
      file.path(dir_heatmap, "CopyKAT_CNV_heatmap_by_cluster_sampled.png"),
      width = 2200,
      height = 1000,
      res = 150
    )
    
    pheatmap(
      cnv_mat_ord,
      cluster_rows = FALSE,
      cluster_cols = FALSE,
      show_colnames = FALSE,
      show_rownames = FALSE,
      annotation_col = ann_col,
      annotation_colors = ann_colors,
      color = colorRampPalette(c("#3B4CC0", "white", "#B40426"))(100),
      main = paste0(
        "CNV heatmap ordered by cluster, sampled cells = ",
        ncol(cnv_mat_ord)
      )
    )
    
    dev.off()
    
    rm(cnv_mat_all, cnv_mat_ord, cnv_list, cnv_list2)
    gc()
  }
  
} else {
  message("没有找到可用的 CNAmat，跳过 CNV heatmap。")
}

# ============================================================
# 11. 完成
# ============================================================

cat("\n========================================\n")
cat("CopyKAT analysis completed.\n")
cat("Output directory:\n")
cat(outdir, "\n")
cat("Saved object:\n")
cat(file.path(outdir, "All251_harmony0.6_with_copykat.rds"), "\n")
cat("========================================\n")
