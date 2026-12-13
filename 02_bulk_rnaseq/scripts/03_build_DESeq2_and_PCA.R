############################################################
# 03_build_DESeq2_and_PCA_split_by_cellline.R
# 按细胞系分开进行 DESeq2 预处理、VST、PCA 和样本聚类
# 分组: WT / CIN / Treat / Relapse
############################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
  library(matrixStats)
})

dir.create("outputs/plots/251", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/plots/87", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/tables/251", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/tables/87", showWarnings = FALSE, recursive = TRUE)
dir.create("data/processed/rds", showWarnings = FALSE, recursive = TRUE)

############################################################
# 0. 读取基因注释
############################################################

gene_anno_file <- "data/processed/gene_annotation.csv"

gene_anno <- NULL
if (file.exists(gene_anno_file)) {
  gene_anno <- read.csv(
    gene_anno_file,
    check.names = FALSE,
    stringsAsFactors = FALSE
  ) %>%
    distinct(ensembl_gene_id, .keep_all = TRUE)
  
  cat("Gene annotation loaded:\n")
  cat("  File:", gene_anno_file, "\n")
  cat("  Rows:", nrow(gene_anno), "\n
")
} else {
  cat("Warning: gene annotation file not found:\n")
  cat("  ", gene_anno_file, "\n")
  cat("Outputs will keep ensembl_gene_id only.\n
")
}

############################################################
# 1. 通用函数：读取数据
############################################################
read_count_meta <- function(count_file, meta_file) {
  
  # count
  count_df <- read.csv(count_file, check.names = FALSE, stringsAsFactors = FALSE)
  
  if (!("ensembl_gene_id" %in% colnames(count_df))) {
    stop("count matrix 缺少 ensembl_gene_id 列: ", count_file)
  }
  
  rownames(count_df) <- count_df$ensembl_gene_id
  count_df <- count_df[, setdiff(colnames(count_df), "ensembl_gene_id"), drop = FALSE]
  
  # metadata
  meta <- read.csv(meta_file, check.names = FALSE, stringsAsFactors = FALSE)
  meta <- as.data.frame(meta)
  
  if (!("sample" %in% colnames(meta))) {
    stop("metadata 文件缺少 sample 列: ", meta_file)
  }
  if (!("sample_type" %in% colnames(meta))) {
    stop("metadata 文件缺少 sample_type 列: ", meta_file)
  }
  
  rownames(meta) <- meta$sample
  
  # 对齐样本
  common_samples <- intersect(colnames(count_df), rownames(meta))
  count_df <- count_df[, common_samples, drop = FALSE]
  meta <- meta[common_samples, , drop = FALSE]
  
  if (length(common_samples) == 0) {
    stop("count matrix 和 metadata 没有共同样本，请检查样本名。")
  }
  
  stopifnot(all(colnames(count_df) == rownames(meta)))
  
  # 设置因子顺序
  meta$sample_type <- factor(
    meta$sample_type,
    levels = c("WT", "CIN", "Treat", "Relapse")
  )
  
  if ("replicate" %in% colnames(meta)) {
    meta$replicate <- as.factor(meta$replicate)
  }
  
  # 转矩阵
  count_mat <- as.matrix(count_df)
  storage.mode(count_mat) <- "integer"
  
  # 去掉全0基因
  count_mat <- count_mat[rowSums(count_mat) > 0, , drop = FALSE]
  
  return(list(count_mat = count_mat, meta = meta))
}

############################################################
# 2. 通用函数：过滤低表达
############################################################
filter_low_counts <- function(count_mat, min_count = 10, min_samples = 3) {
  keep <- rowSums(count_mat >= min_count) >= min_samples
  count_mat[keep, , drop = FALSE]
}

############################################################
# 3. 通用函数：PCA 作图
############################################################
plot_pca_custom <- function(vsd, meta, cell_tag, out_plot_dir, out_table_dir) {
  
  pca_data <- plotPCA(vsd, intgroup = "sample_type", returnData = TRUE)
  percentVar <- round(100 * attr(pca_data, "percentVar"))
  
  pca_data$sample <- rownames(pca_data)
  pca_data$sample_type <- meta[rownames(pca_data), "sample_type"]
  
  if ("replicate" %in% colnames(meta)) {
    pca_data$replicate <- meta[rownames(pca_data), "replicate"]
  }
  
  p <- ggplot(pca_data, aes(PC1, PC2, color = sample_type, label = sample)) +
    geom_point(size = 3.5) +
    theme_bw(base_size = 14) +
    labs(
      title = paste0("PCA - Cell line ", cell_tag),
      x = paste0("PC1: ", percentVar[1], "% variance"),
      y = paste0("PC2: ", percentVar[2], "% variance"),
      color = "sample_type"
    )
  
  ggsave(
    filename = file.path(out_plot_dir, paste0("03_PCA_", cell_tag, ".pdf")),
    plot = p,
    width = 7,
    height = 5.5
  )
  
  ggsave(
    filename = file.path(out_plot_dir, paste0("03_PCA_", cell_tag, ".png")),
    plot = p,
    width = 7,
    height = 5.5,
    dpi = 300
  )
  
  write.csv(
    pca_data,
    file.path(out_table_dir, paste0("03_PCA_coordinates_", cell_tag, ".csv")),
    row.names = FALSE
  )
}

############################################################
# 4. 通用函数：样本距离热图
############################################################
plot_sample_distance_heatmap <- function(vsd, meta, cell_tag, out_plot_dir, out_table_dir) {
  
  sampleDists <- dist(t(assay(vsd)))
  sampleDistMatrix <- as.matrix(sampleDists)
  
  anno_col <- meta[, intersect(c("sample_type", "replicate"), colnames(meta)), drop = FALSE]
  
  pdf(file.path(out_plot_dir, paste0("03_sample_distance_heatmap_", cell_tag, ".pdf")),
      width = 8, height = 7)
  pheatmap(
    sampleDistMatrix,
    annotation_col = anno_col,
    annotation_row = anno_col,
    clustering_distance_rows = sampleDists,
    clustering_distance_cols = sampleDists,
    col = colorRampPalette(rev(brewer.pal(9, "Blues")))(255),
    main = paste0("Sample distance - ", cell_tag)
  )
  dev.off()
  
  write.csv(
    sampleDistMatrix,
    file.path(out_table_dir, paste0("03_sample_distance_matrix_", cell_tag, ".csv")),
    row.names = TRUE
  )
}

############################################################
# 5. 通用函数：样本相关性热图
############################################################
plot_sample_correlation_heatmap <- function(vsd, meta, cell_tag, out_plot_dir, out_table_dir) {
  
  cor_mat <- cor(assay(vsd), method = "pearson")
  anno_col <- meta[, intersect(c("sample_type", "replicate"), colnames(meta)), drop = FALSE]
  
  pdf(file.path(out_plot_dir, paste0("03_sample_correlation_heatmap_", cell_tag, ".pdf")),
      width = 8, height = 7)
  pheatmap(
    cor_mat,
    annotation_col = anno_col,
    annotation_row = anno_col,
    main = paste0("Sample correlation - ", cell_tag)
  )
  dev.off()
  
  write.csv(
    cor_mat,
    file.path(out_table_dir, paste0("03_sample_correlation_matrix_", cell_tag, ".csv")),
    row.names = TRUE
  )
}

############################################################
# 6. 通用函数：Top variable genes heatmap
############################################################
plot_top_variable_genes_heatmap <- function(vsd, meta, cell_tag, out_plot_dir, out_table_dir,
                                            gene_anno = NULL,
                                            n_top = 500,
                                            show_gene_labels = FALSE,
                                            n_show_label = 50) {
  
  rv <- matrixStats::rowVars(assay(vsd))
  n_top <- min(n_top, length(rv))
  top_var_idx <- order(rv, decreasing = TRUE)[1:n_top]
  top_gene_ids <- rownames(vsd)[top_var_idx]
  
  mat_top <- assay(vsd)[top_var_idx, , drop = FALSE]
  mat_top <- t(scale(t(mat_top)))
  mat_top[is.na(mat_top)] <- 0
  
  top_gene_df <- data.frame(
    ensembl_gene_id = top_gene_ids,
    variance = rv[top_var_idx],
    stringsAsFactors = FALSE
  )
  
  if (!is.null(gene_anno)) {
    top_gene_df <- top_gene_df %>%
      left_join(gene_anno, by = "ensembl_gene_id")
  }
  
  if ("gene_name" %in% colnames(top_gene_df)) {
    top_gene_df$display_name <- ifelse(
      !is.na(top_gene_df$gene_name) & top_gene_df$gene_name != "",
      top_gene_df$gene_name,
      top_gene_df$ensembl_gene_id
    )
  } else {
    top_gene_df$display_name <- top_gene_df$ensembl_gene_id
  }
  
  top_gene_df$display_name <- make.unique(top_gene_df$display_name)
  rownames(mat_top) <- top_gene_df$display_name
  
  anno_col <- meta[, intersect(c("sample_type", "replicate"), colnames(meta)), drop = FALSE]
  
  # 导出 top variable genes 列表
  write.csv(
    top_gene_df,
    file.path(out_table_dir, paste0("03_top_variable_genes_", cell_tag, ".csv")),
    row.names = FALSE
  )
  
  # 是否显示行名
  if (show_gene_labels) {
    show_n <- min(n_show_label, nrow(mat_top))
    mat_plot <- mat_top[1:show_n, , drop = FALSE]
    show_rownames_flag <- TRUE
    pdf_height <- 10
  } else {
    mat_plot <- mat_top
    show_rownames_flag <- FALSE
    pdf_height <- 10
  }
  
  pdf(file.path(out_plot_dir, paste0("03_top_variable_genes_heatmap_", cell_tag, ".pdf")),
      width = 8, height = pdf_height)
  pheatmap(
    mat_plot,
    annotation_col = anno_col,
    show_rownames = show_rownames_flag,
    fontsize_row = 6,
    fontsize_col = 10,
    main = paste0("Top variable genes - ", cell_tag)
  )
  dev.off()
}

############################################################
# 7. 通用函数：保存带注释的 VST 矩阵
############################################################
save_vst_matrix_with_annotation <- function(vsd, cell_tag, gene_anno = NULL) {
  
  vsd_mat <- assay(vsd)
  
  vsd_df <- data.frame(
    ensembl_gene_id = rownames(vsd_mat),
    vsd_mat,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  if (!is.null(gene_anno)) {
    vsd_df <- vsd_df %>%
      left_join(gene_anno, by = "ensembl_gene_id")
    
    # 把 gene_name 放前面
    front_cols <- c("ensembl_gene_id", "gene_name")
    exist_front_cols <- front_cols[front_cols %in% colnames(vsd_df)]
    other_cols <- setdiff(colnames(vsd_df), exist_front_cols)
    vsd_df <- vsd_df[, c(exist_front_cols, other_cols), drop = FALSE]
  }
  
  write.csv(
    vsd_df,
    file.path("data/processed", paste0("vst_matrix_", cell_tag, "_4groups.csv")),
    row.names = FALSE
  )
}

############################################################
# 8. 通用函数：保存按组平均的 VST 表达
############################################################
save_group_mean_vst <- function(vsd, meta, cell_tag, out_table_dir, gene_anno = NULL) {
  
  expr_mat <- assay(vsd)
  groups <- c("WT", "CIN", "Treat", "Relapse")
  
  mean_list <- lapply(groups, function(g) {
    smp <- rownames(meta)[meta$sample_type == g]
    if (length(smp) == 0) {
      rep(NA_real_, nrow(expr_mat))
    } else if (length(smp) == 1) {
      as.numeric(expr_mat[, smp])
    } else {
      rowMeans(expr_mat[, smp, drop = FALSE], na.rm = TRUE)
    }
  })
  
  mean_df <- as.data.frame(mean_list, stringsAsFactors = FALSE)
  colnames(mean_df) <- groups
  mean_df$ensembl_gene_id <- rownames(expr_mat)
  mean_df <- mean_df %>% relocate(ensembl_gene_id)
  
  if (!is.null(gene_anno)) {
    mean_df <- mean_df %>%
      left_join(gene_anno, by = "ensembl_gene_id")
    
    front_cols <- c("ensembl_gene_id", "gene_name")
    exist_front_cols <- front_cols[front_cols %in% colnames(mean_df)]
    other_cols <- setdiff(colnames(mean_df), exist_front_cols)
    mean_df <- mean_df[, c(exist_front_cols, other_cols), drop = FALSE]
  }
  
  write.csv(
    mean_df,
    file.path(out_table_dir, paste0("03_vst_group_mean_", cell_tag, ".csv")),
    row.names = FALSE
  )
}

############################################################
# 9. 通用函数：运行单个细胞系
############################################################
run_one_cellline <- function(cell_tag, count_file, meta_file, out_plot_dir, out_table_dir,
                             gene_anno = NULL) {
  
  cat("\n=====================================\n")
  cat("Running cell line:", cell_tag, "\n")
  cat("=====================================\n")
  
  # 读取
  obj <- read_count_meta(count_file, meta_file)
  count_mat <- obj$count_mat
  meta <- obj$meta
  
  # 过滤前记录
  n_gene_raw <- nrow(count_mat)
  n_sample <- ncol(count_mat)
  
  # 低表达过滤
  count_mat_filt <- filter_low_counts(count_mat, min_count = 10, min_samples = 3)
  n_gene_filt <- nrow(count_mat_filt)
  
  cat("Raw genes:", n_gene_raw, "\n")
  cat("Filtered genes:", n_gene_filt, "\n")
  cat("Samples:", n_sample, "\n")
  print(table(meta$sample_type))
  
  # 过滤总结
  write.csv(
    data.frame(
      metric = c("n_genes_raw", "n_genes_filtered", "n_samples"),
      value = c(n_gene_raw, n_gene_filt, n_sample)
    ),
    file.path(out_table_dir, paste0("03_filter_summary_", cell_tag, ".csv")),
    row.names = FALSE
  )
  
  # 保存过滤后 count matrix
  count_df_filt <- data.frame(
    ensembl_gene_id = rownames(count_mat_filt),
    count_mat_filt,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  if (!is.null(gene_anno)) {
    count_df_filt <- count_df_filt %>%
      left_join(gene_anno, by = "ensembl_gene_id")
    
    front_cols <- c("ensembl_gene_id", "gene_name")
    exist_front_cols <- front_cols[front_cols %in% colnames(count_df_filt)]
    other_cols <- setdiff(colnames(count_df_filt), exist_front_cols)
    count_df_filt <- count_df_filt[, c(exist_front_cols, other_cols), drop = FALSE]
  }
  
  write.csv(
    count_df_filt,
    file.path("data/processed", paste0("count_matrix_", cell_tag, "_4groups_filtered.csv")),
    row.names = FALSE
  )
  
  # DESeq2
  dds <- DESeqDataSetFromMatrix(
    countData = count_mat_filt,
    colData = meta,
    design = ~ sample_type
  )
  
  dds$sample_type <- relevel(dds$sample_type, ref = "WT")
  dds <- DESeq(dds)
  
  saveRDS(
    dds,
    file = file.path("data/processed/rds", paste0("dds_", cell_tag, "_4groups.rds"))
  )
  
  # VST
  vsd <- vst(dds, blind = FALSE)
  saveRDS(
    vsd,
    file = file.path("data/processed/rds", paste0("vsd_", cell_tag, "_4groups.rds"))
  )
  
  # 保存带注释的 VST matrix
  save_vst_matrix_with_annotation(vsd, cell_tag, gene_anno)
  
  # 保存按组平均 VST
  save_group_mean_vst(vsd, meta, cell_tag, out_table_dir, gene_anno)
  
  # PCA
  plot_pca_custom(vsd, meta, cell_tag, out_plot_dir, out_table_dir)
  
  # 样本距离热图
  plot_sample_distance_heatmap(vsd, meta, cell_tag, out_plot_dir, out_table_dir)
  
  # 样本相关性热图
  plot_sample_correlation_heatmap(vsd, meta, cell_tag, out_plot_dir, out_table_dir)
  
  # 高变基因热图
  plot_top_variable_genes_heatmap(
    vsd = vsd,
    meta = meta,
    cell_tag = cell_tag,
    out_plot_dir = out_plot_dir,
    out_table_dir = out_table_dir,
    gene_anno = gene_anno,
    n_top = 500,
    show_gene_labels = FALSE,
    n_show_label = 50
  )
  
  return(list(dds = dds, vsd = vsd, meta = meta))
}

############################################################
# 10. 分别运行 251 和 87
############################################################

res_251 <- run_one_cellline(
  cell_tag = "251",
  count_file = "data/processed/count_matrix_251_4groups.csv",
  meta_file = "data/processed/sample_metadata_251_4groups.csv",
  out_plot_dir = "outputs/plots/251",
  out_table_dir = "outputs/tables/251",
  gene_anno = gene_anno
)

res_87 <- run_one_cellline(
  cell_tag = "87",
  count_file = "data/processed/count_matrix_87_4groups.csv",
  meta_file = "data/processed/sample_metadata_87_4groups.csv",
  out_plot_dir = "outputs/plots/87",
  out_table_dir = "outputs/tables/87",
  gene_anno = gene_anno
)

############################################################
# 11. sessionInfo
############################################################
writeLines(
  capture.output(sessionInfo()),
  "outputs/tables/03_sessionInfo.txt"
)
