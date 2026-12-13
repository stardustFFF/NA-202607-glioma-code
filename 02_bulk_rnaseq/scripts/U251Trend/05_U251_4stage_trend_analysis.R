############################################################
# 05_U251_4stage_trend_analysis.R
# 基于 dds_251_4groups.rds 做 U251 四阶段趋势分析
# 主线: WT -> CIN -> Treat -> Relapse
#
# 输出:
# 1) vst标准化矩阵
# 2) 四组组均值表达矩阵
# 3) 基因趋势分类结果
# 4) 各类趋势基因列表
# 5) top trend heatmap
# 6) 代表基因折线图
############################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(pheatmap)
  library(tidyr)
})

dir.create("outputs/trend/251", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/trend/251/gene_lists", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/trend/251/plots", showWarnings = FALSE, recursive = TRUE)

############################################################
# 1. 参数设置
############################################################

dds_file <- "data/processed/rds/dds_251_4groups.rds"
gene_anno_file <- "data/processed/gene_annotation.csv"

# 趋势分类阈值
# 用于判断相邻阶段变化是否足够明显
delta_min <- 0.30

# 用于判断末端是否明显高/低
relapse_diff_min <- 0.50

# 每类热图最多展示多少基因
top_n_each_class <- 30

# 每类折线图展示多少基因
top_n_lineplot <- 8

############################################################
# 2. 读取数据
############################################################

if (!file.exists(dds_file)) {
  stop("dds file not found: ", dds_file)
}

dds <- readRDS(dds_file)

cat("dds loaded.\n")
cat("samples:", ncol(dds), "\n")
cat("genes:", nrow(dds), "\n
")

# 检查 sample_type
if (!"sample_type" %in% colnames(as.data.frame(colData(dds)))) {
  stop("sample_type not found in colData(dds)")
}

# 只保留主线四组，并设定顺序
keep_groups <- c("WT", "CIN", "Treat", "Relapse")
dds <- dds[, dds$sample_type %in% keep_groups]
dds$sample_type <- factor(dds$sample_type, levels = keep_groups)

# 按 group 顺序排列样本
dds <- dds[, order(dds$sample_type)]

cat("Samples retained for trend analysis:\n")
print(table(dds$sample_type))
cat("\n")

############################################################
# 3. 读取注释
############################################################

gene_anno <- NULL
if (file.exists(gene_anno_file)) {
  gene_anno <- read.csv(
    gene_anno_file,
    check.names = FALSE,
    stringsAsFactors = FALSE
  ) %>%
    distinct(ensembl_gene_id, .keep_all = TRUE)
  
  cat("Gene annotation loaded:", nrow(gene_anno), "rows

")
} else {
  cat("Warning: gene annotation file not found.\n
")
}

############################################################
# 4. vst标准化
############################################################

vsd <- vst(dds, blind = FALSE)
vst_mat <- assay(vsd)

write.csv(
  as.data.frame(vst_mat) %>% rownames_to_column("ensembl_gene_id"),
  "outputs/trend/251/05_U251_vst_matrix.csv",
  row.names = FALSE
)

############################################################
# 5. 计算四组组均值
############################################################

sample_info <- as.data.frame(colData(dds)) %>%
  rownames_to_column("sample_id") %>%
  select(sample_id, sample_type)

group_mean_df <- data.frame(
  ensembl_gene_id = rownames(vst_mat),
  WT = rowMeans(vst_mat[, sample_info$sample_id[sample_info$sample_type == "WT"], drop = FALSE]),
  CIN = rowMeans(vst_mat[, sample_info$sample_id[sample_info$sample_type == "CIN"], drop = FALSE]),
  Treat = rowMeans(vst_mat[, sample_info$sample_id[sample_info$sample_type == "Treat"], drop = FALSE]),
  Relapse = rowMeans(vst_mat[, sample_info$sample_id[sample_info$sample_type == "Relapse"], drop = FALSE]),
  stringsAsFactors = FALSE
)

# 合并注释
if (!is.null(gene_anno)) {
  group_mean_df <- group_mean_df %>%
    left_join(gene_anno, by = "ensembl_gene_id")
}

# display_name
if ("gene_name" %in% colnames(group_mean_df)) {
  group_mean_df$display_name <- ifelse(
    !is.na(group_mean_df$gene_name) & group_mean_df$gene_name != "",
    group_mean_df$gene_name,
    group_mean_df$ensembl_gene_id
  )
} else {
  group_mean_df$display_name <- group_mean_df$ensembl_gene_id
}

write.csv(
  group_mean_df,
  "outputs/trend/251/05_U251_group_mean_expression.csv",
  row.names = FALSE
)

############################################################
# 6. 计算趋势特征
############################################################

trend_df <- group_mean_df %>%
  mutate(
    d1_WT_CIN = CIN - WT,
    d2_CIN_Treat = Treat - CIN,
    d3_Treat_Relapse = Relapse - Treat,
    
    overall_WT_to_Relapse = Relapse - WT,
    max_stage = c("WT", "CIN", "Treat", "Relapse")[max.col(cbind(WT, CIN, Treat, Relapse), ties.method = "first")],
    min_stage = c("WT", "CIN", "Treat", "Relapse")[max.col(cbind(-WT, -CIN, -Treat, -Relapse), ties.method = "first")]
  )

############################################################
# 7. 趋势分类函数
############################################################

classify_trend <- function(wt, cin, treat, relapse,
                           delta_min = 0.30,
                           relapse_diff_min = 0.50) {
  
  d1 <- cin - wt
  d2 <- treat - cin
  d3 <- relapse - treat
  
  vals <- c(WT = wt, CIN = cin, Treat = treat, Relapse = relapse)
  
  # 严格单调上升
  if (d1 >= delta_min && d2 >= delta_min && d3 >= delta_min) {
    return("monotonic_up")
  }
  
  # 严格单调下降
  if (d1 <= -delta_min && d2 <= -delta_min && d3 <= -delta_min) {
    return("monotonic_down")
  }
  
  # Treat峰值
  if ((treat == max(vals)) &&
      (treat - wt >= relapse_diff_min) &&
      (treat - cin >= delta_min) &&
      (treat - relapse >= delta_min)) {
    return("treat_peak")
  }
  
  # Treat谷值
  if ((treat == min(vals)) &&
      (wt - treat >= delta_min) &&
      (cin - treat >= delta_min) &&
      (relapse - treat >= delta_min)) {
    return("treat_valley")
  }
  
  # Relapse最高
  if ((relapse == max(vals)) &&
      (relapse - treat >= delta_min) &&
      (relapse - cin >= relapse_diff_min) &&
      (relapse - wt >= relapse_diff_min)) {
    return("relapse_high")
  }
  
  # Relapse最低
  if ((relapse == min(vals)) &&
      (wt - relapse >= relapse_diff_min) &&
      (cin - relapse >= delta_min) &&
      (treat - relapse >= delta_min)) {
    return("relapse_low")
  }
  
  # CIN诱导后持续高平台
  if (d1 >= delta_min &&
      abs(d2) < delta_min &&
      abs(d3) < delta_min &&
      cin >= wt + delta_min &&
      treat >= wt + delta_min &&
      relapse >= wt + delta_min) {
    return("cin_induced_plateau_high")
  }
  
  # CIN诱导后持续低平台
  if (d1 <= -delta_min &&
      abs(d2) < delta_min &&
      abs(d3) < delta_min &&
      cin <= wt - delta_min &&
      treat <= wt - delta_min &&
      relapse <= wt - delta_min) {
    return("cin_induced_plateau_low")
  }
  
  # 先上升后下降
  if (d1 >= delta_min && d2 >= 0 && d3 <= -delta_min) {
    return("up_then_down")
  }
  
  # 先下降后上升
  if (d1 <= -delta_min && d2 <= 0 && d3 >= delta_min) {
    return("down_then_up")
  }
  
  return("other")
}

trend_df$trend_class <- mapply(
  classify_trend,
  wt = trend_df$WT,
  cin = trend_df$CIN,
  treat = trend_df$Treat,
  relapse = trend_df$Relapse,
  MoreArgs = list(
    delta_min = delta_min,
    relapse_diff_min = relapse_diff_min
  )
)

############################################################
# 8. 计算每个基因的组内Z-score用于热图
############################################################

expr_mean_mat <- as.matrix(trend_df[, c("WT", "CIN", "Treat", "Relapse")])
rownames(expr_mean_mat) <- trend_df$display_name

z_mat <- t(scale(t(expr_mean_mat)))
z_mat[is.na(z_mat)] <- 0

write.csv(
  trend_df,
  "outputs/trend/251/05_U251_gene_trend_classification.csv",
  row.names = FALSE
)

############################################################
# 9. 输出各类趋势基因列表
############################################################

trend_count_df <- trend_df %>%
  count(trend_class, sort = TRUE)

write.csv(
  trend_count_df,
  "outputs/trend/251/05_U251_trend_class_counts.csv",
  row.names = FALSE
)

cat("Trend class counts:\n")
print(trend_count_df)
cat("\n")

for (cls in unique(trend_df$trend_class)) {
  out_df <- trend_df %>%
    filter(trend_class == cls) %>%
    arrange(desc(abs(overall_WT_to_Relapse)))
  
  write.csv(
    out_df,
    file.path("outputs/trend/251/gene_lists", paste0("05_U251_", cls, "_genes.csv")),
    row.names = FALSE
  )
}

############################################################
# 10. 画 top trend heatmap
############################################################

# 每类选变化幅度最大的前N个
heatmap_gene_df <- trend_df %>%
  filter(trend_class != "other") %>%
  group_by(trend_class) %>%
  slice_max(order_by = abs(overall_WT_to_Relapse), n = top_n_each_class, with_ties = FALSE) %>%
  ungroup()

if (nrow(heatmap_gene_df) > 1) {
  heatmap_mat <- z_mat[heatmap_gene_df$display_name, , drop = FALSE]
  
  annotation_row <- data.frame(
    trend_class = heatmap_gene_df$trend_class
  )
  rownames(annotation_row) <- heatmap_gene_df$display_name
  
  pdf("outputs/trend/251/plots/05_U251_top_trend_heatmap.pdf", width = 7, height = 11)
  pheatmap(
    heatmap_mat,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    scale = "none",
    annotation_row = annotation_row,
    show_rownames = FALSE,
    fontsize_col = 12,
    main = "U251 trend genes: WT -> CIN -> Treat -> Relapse"
  )
  dev.off()
  
  png("outputs/trend/251/plots/05_U251_top_trend_heatmap.png", width = 1800, height = 2600, res = 220)
  pheatmap(
    heatmap_mat,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    scale = "none",
    annotation_row = annotation_row,
    show_rownames = FALSE,
    fontsize_col = 12,
    main = "U251 trend genes: WT -> CIN -> Treat -> Relapse"
  )
  dev.off()
}

############################################################
# 11. 画每类代表基因折线图
############################################################

pick_top_genes_for_plot <- function(df, cls, n = 8) {
  df %>%
    filter(trend_class == cls) %>%
    arrange(desc(abs(overall_WT_to_Relapse))) %>%
    slice_head(n = n)
}

plot_classes <- setdiff(unique(trend_df$trend_class), "other")

for (cls in plot_classes) {
  sub_df <- pick_top_genes_for_plot(trend_df, cls, n = top_n_lineplot)
  
  if (nrow(sub_df) == 0) next
  
  plot_df <- sub_df %>%
    select(display_name, WT, CIN, Treat, Relapse) %>%
    pivot_longer(
      cols = c("WT", "CIN", "Treat", "Relapse"),
      names_to = "stage",
      values_to = "expr"
    )
  
  plot_df$stage <- factor(plot_df$stage, levels = c("WT", "CIN", "Treat", "Relapse"))
  
  p <- ggplot(plot_df, aes(x = stage, y = expr, group = display_name, color = display_name)) +
    geom_line(size = 0.9) +
    geom_point(size = 2) +
    theme_bw(base_size = 13) +
    labs(
      title = paste0("U251 representative genes: ", cls),
      x = NULL,
      y = "Mean vst expression",
      color = "Gene"
    ) +
    theme(
      axis.text.x = element_text(angle = 0, hjust = 0.5),
      legend.position = "right"
    )
  
  ggsave(
    filename = file.path("outputs/trend/251/plots", paste0("05_U251_", cls, "_lineplot.pdf")),
    plot = p,
    width = 8,
    height = 5.5
  )
  
  ggsave(
    filename = file.path("outputs/trend/251/plots", paste0("05_U251_", cls, "_lineplot.png")),
    plot = p,
    width = 8,
    height = 5.5,
    dpi = 300
  )
}

############################################################
# 12. 导出一个热图用精简矩阵
############################################################

heatmap_export_df <- heatmap_gene_df %>%
  select(ensembl_gene_id, display_name, trend_class, WT, CIN, Treat, Relapse, overall_WT_to_Relapse)

write.csv(
  heatmap_export_df,
  "outputs/trend/251/05_U251_top_trend_heatmap_genes.csv",
  row.names = FALSE
)

############################################################
# 13. sessionInfo
############################################################

writeLines(
  capture.output(sessionInfo()),
  "outputs/trend/251/05_sessionInfo.txt"
)

cat("Trend analysis finished.\n")

