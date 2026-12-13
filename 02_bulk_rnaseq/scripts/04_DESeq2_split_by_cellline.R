############################################################
# 04_DESeq2_split_by_cellline.R
# 读取 03 生成的 dds 对象，按细胞系分别做 DESeq2 差异分析
# 分组: WT / CIN / Treat / Relapse
# 输出:
# 1) 完整 DEG 表
# 2) 显著 DEG 表
# 3) Up / Down 分开表
# 4) 火山图
# 5) summary 汇总表（增加显著性判断列）
############################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(tibble)
  library(ggplot2)
})

dir.create("outputs/tables/251", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/tables/87", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/plots/251", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/plots/87", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/tables", showWarnings = FALSE, recursive = TRUE)

############################################################
# 1. 基础参数
############################################################

padj_cutoff <- 0.05
lfc_cutoff  <- 1

############################################################
# 2. 读取注释表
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
  cat("DEG results will only keep ensembl_gene_id.\n
")
}

############################################################
# 3. 火山图函数
############################################################

plot_volcano <- function(res_df, title_txt, outfile_prefix,
                         padj_cutoff = 0.05, lfc_cutoff = 1,
                         top_n_label = 10) {
  
  df <- res_df
  
  df$log10padj <- -log10(df$padj)
  df$log10padj[is.infinite(df$log10padj)] <- NA
  
  df$regulation_plot <- "NS"
  df$regulation_plot[!is.na(df$padj) & df$padj < padj_cutoff & df$log2FoldChange >= lfc_cutoff] <- "Up"
  df$regulation_plot[!is.na(df$padj) & df$padj < padj_cutoff & df$log2FoldChange <= -lfc_cutoff] <- "Down"
  
  # 选择标注基因：优先显著基因，再按 padj 排序
  label_df <- df %>%
    filter(!is.na(padj), !is.na(log2FoldChange)) %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top_n_label)
  
  if ("gene_name" %in% colnames(label_df)) {
    label_df$label <- ifelse(
      !is.na(label_df$gene_name) & label_df$gene_name != "",
      label_df$gene_name,
      label_df$ensembl_gene_id
    )
  } else {
    label_df$label <- label_df$ensembl_gene_id
  }
  
  p <- ggplot(df, aes(x = log2FoldChange, y = log10padj, color = regulation_plot)) +
    geom_point(size = 1.2, alpha = 0.75) +
    scale_color_manual(values = c("Up" = "#D73027", "Down" = "#4575B4", "NS" = "grey75")) +
    geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = 2, color = "black") +
    geom_hline(yintercept = -log10(padj_cutoff), linetype = 2, color = "black") +
    theme_bw(base_size = 14) +
    labs(
      title = title_txt,
      x = "log2 Fold Change",
      y = "-log10 adjusted P",
      color = "Group"
    )
  
  if (requireNamespace("ggrepel", quietly = TRUE) && nrow(label_df) > 0) {
    p <- p + ggrepel::geom_text_repel(
      data = label_df,
      aes(label = label),
      size = 3,
      max.overlaps = 100,
      box.padding = 0.3
    )
  }
  
  ggsave(
    filename = paste0(outfile_prefix, ".pdf"),
    plot = p,
    width = 6.8,
    height = 5.8
  )
  
  ggsave(
    filename = paste0(outfile_prefix, ".png"),
    plot = p,
    width = 6.8,
    height = 5.8,
    dpi = 300
  )
}

############################################################
# 4. 结果整理函数
############################################################

extract_deg_result <- function(dds, contrast_vec, anno_df = NULL,
                               padj_cutoff = 0.05, lfc_cutoff = 1) {
  
  res <- results(dds, contrast = contrast_vec)
  
  res_df <- as.data.frame(res) %>%
    rownames_to_column("ensembl_gene_id")
  
  # 合并注释
  if (!is.null(anno_df) && "ensembl_gene_id" %in% colnames(anno_df)) {
    res_df <- res_df %>%
      left_join(anno_df, by = "ensembl_gene_id")
  }
  
  # 显著性标记
  res_df$sig_flag <- ifelse(
    !is.na(res_df$padj) & res_df$padj < padj_cutoff & abs(res_df$log2FoldChange) > lfc_cutoff,
    "Significant",
    "Not_Significant"
  )
  
  # 上下调 + 显著性合并判断
  res_df$regulation_sig <- "NS"
  res_df$regulation_sig[!is.na(res_df$padj) & res_df$padj < padj_cutoff & res_df$log2FoldChange > lfc_cutoff] <- "Up"
  res_df$regulation_sig[!is.na(res_df$padj) & res_df$padj < padj_cutoff & res_df$log2FoldChange < -lfc_cutoff] <- "Down"
  
  # 方便展示的名称列
  if ("gene_name" %in% colnames(res_df)) {
    res_df$display_name <- ifelse(
      !is.na(res_df$gene_name) & res_df$gene_name != "",
      res_df$gene_name,
      res_df$ensembl_gene_id
    )
  } else {
    res_df$display_name <- res_df$ensembl_gene_id
  }
  
  # 排序
  res_df <- res_df %>%
    arrange(padj)
  
  # 显著结果
  sig_df <- res_df %>%
    filter(sig_flag == "Significant")
  
  up_df <- res_df %>%
    filter(regulation_sig == "Up")
  
  down_df <- res_df %>%
    filter(regulation_sig == "Down")
  
  # summary 表：增加是否存在显著上下调的判断列
  summary_df <- data.frame(
    contrast = paste(contrast_vec[2], "vs", contrast_vec[3]),
    up = nrow(up_df),
    down = nrow(down_df),
    sig = nrow(sig_df),
    up_sig_flag = ifelse(nrow(up_df) > 0, "Yes", "No"),
    down_sig_flag = ifelse(nrow(down_df) > 0, "Yes", "No"),
    any_sig_flag = ifelse(nrow(sig_df) > 0, "Yes", "No"),
    stringsAsFactors = FALSE
  )
  
  list(
    res = res,
    res_df = res_df,
    sig_df = sig_df,
    up_df = up_df,
    down_df = down_df,
    summary_df = summary_df
  )
}

############################################################
# 5. 单个细胞系分析函数
############################################################

run_one_cellline_deg <- function(cell_tag,
                                 dds_file,
                                 out_table_dir,
                                 out_plot_dir,
                                 anno_df = NULL,
                                 padj_cutoff = 0.05,
                                 lfc_cutoff = 1) {
  
  cat("\n====================================\n")
  cat("DEG analysis for cell line:", cell_tag, "\n")
  cat("====================================\n")
  
  if (!file.exists(dds_file)) {
    stop("dds file not found: ", dds_file)
  }
  
  dds <- readRDS(dds_file)
  
  # 确认 reference level
  dds$sample_type <- relevel(dds$sample_type, ref = "WT")
  
  cat("\nAvailable coefficients:\n")
  print(resultsNames(dds))
  
  contrast_list <- list(
    CIN_vs_WT        = c("sample_type", "CIN", "WT"),
    Treat_vs_WT      = c("sample_type", "Treat", "WT"),
    Relapse_vs_WT    = c("sample_type", "Relapse", "WT"),
    Relapse_vs_Treat = c("sample_type", "Relapse", "Treat")
  )
  
  summary_list <- list()
  
  for (nm in names(contrast_list)) {
    cat("\nProcessing:", cell_tag, "-", nm, "\n")
    
    out <- extract_deg_result(
      dds = dds,
      contrast_vec = contrast_list[[nm]],
      anno_df = anno_df,
      padj_cutoff = padj_cutoff,
      lfc_cutoff = lfc_cutoff
    )
    
    res_df <- out$res_df
    sig_df <- out$sig_df
    up_df  <- out$up_df
    down_df <- out$down_df
    summary_df <- out$summary_df
    
    summary_df$cell_line <- cell_tag
    summary_df <- summary_df[, c(
      "cell_line", "contrast", "up", "down", "sig",
      "up_sig_flag", "down_sig_flag", "any_sig_flag"
    )]
    
    # 完整结果表
    write.csv(
      res_df,
      file.path(out_table_dir, paste0("04_DEG_", cell_tag, "_", nm, ".csv")),
      row.names = FALSE
    )
    
    # 显著结果表
    write.csv(
      sig_df,
      file.path(out_table_dir, paste0("04_DEG_", cell_tag, "_", nm, "_sig.csv")),
      row.names = FALSE
    )
    
    # Up / Down 表
    write.csv(
      up_df,
      file.path(out_table_dir, paste0("04_DEG_", cell_tag, "_", nm, "_up.csv")),
      row.names = FALSE
    )
    
    write.csv(
      down_df,
      file.path(out_table_dir, paste0("04_DEG_", cell_tag, "_", nm, "_down.csv")),
      row.names = FALSE
    )
    
    # 再输出一个精简版结果，便于人工查看
    keep_cols <- c(
      "ensembl_gene_id", "gene_name", "display_name",
      "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj",
      "sig_flag", "regulation_sig"
    )
    keep_cols <- keep_cols[keep_cols %in% colnames(res_df)]
    
    res_df_simple <- res_df[, keep_cols, drop = FALSE]
    
    write.csv(
      res_df_simple,
      file.path(out_table_dir, paste0("04_DEG_", cell_tag, "_", nm, "_simple.csv")),
      row.names = FALSE
    )
    
    # 火山图
    plot_volcano(
      res_df = res_df,
      title_txt = paste0("Cell line ", cell_tag, ": ", nm),
      outfile_prefix = file.path(out_plot_dir, paste0("04_volcano_", cell_tag, "_", nm)),
      padj_cutoff = padj_cutoff,
      lfc_cutoff = lfc_cutoff,
      top_n_label = 10
    )
    
    summary_list[[nm]] <- summary_df
  }
  
  summary_all <- bind_rows(summary_list)
  
  write.csv(
    summary_all,
    file.path(out_table_dir, paste0("04_DEG_summary_", cell_tag, ".csv")),
    row.names = FALSE
  )
  
  return(summary_all)
}

############################################################
# 6. 跑 251
############################################################

summary_251 <- run_one_cellline_deg(
  cell_tag = "251",
  dds_file = "data/processed/rds/dds_251_4groups.rds",
  out_table_dir = "outputs/tables/251",
  out_plot_dir = "outputs/plots/251",
  anno_df = gene_anno,
  padj_cutoff = padj_cutoff,
  lfc_cutoff = lfc_cutoff
)

############################################################
# 7. 跑 87
############################################################

summary_87 <- run_one_cellline_deg(
  cell_tag = "87",
  dds_file = "data/processed/rds/dds_87_4groups.rds",
  out_table_dir = "outputs/tables/87",
  out_plot_dir = "outputs/plots/87",
  anno_df = gene_anno,
  padj_cutoff = padj_cutoff,
  lfc_cutoff = lfc_cutoff
)

############################################################
# 8. 合并 summary
############################################################

summary_all <- bind_rows(summary_251, summary_87)

write.csv(
  summary_all,
  "outputs/tables/04_DEG_summary_all_celllines.csv",
  row.names = FALSE
)

cat("\n================ Combined summary ================\n")
print(summary_all)

############################################################
# 9. sessionInfo
############################################################

writeLines(
  capture.output(sessionInfo()),
  "outputs/tables/04_sessionInfo.txt"
)
