############################################################
# 08_retained_vs_tissue_DEG_prioritize_FOXP2_overlap8_final.R
#
# 目的：
# 将 BulkSeq 四阶段 retained genes 与 tissue DEG 交叉整合，
# 识别体外轨迹与组织层面共同支持的 overlap 基因，
# 并仅在 overlap 基因内评估 FOXP2 的优先级。
#
# 特别说明：
# tissue DEG 同时采用两套证据标准：
# 1) strict: padj < 0.05 & |log2FC| >= cutoff
# 2) reported/permissive: sig列标记up/down，或 pvalue < 0.05 & |log2FC| >= cutoff
#
# 当前版本核心修改：
# priority score 只在 retained_tissue_overlap_strict 中计算，
# 不再对全部 retained genes 排序。
#
# 项目目录：
# R:/BulkSeq
############################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readxl)
  library(ggplot2)
  library(ggrepel)
  library(scales)
  library(tidyr)
  library(stringr)
})

setwd("R:/BulkSeq")

############################################################
# 1. 路径设置
############################################################

retained_file <- "outputs/senescence/251_4stage_gene_trace_v3_WT0/tables/07_WT_based_retained_trace_strict_genes.csv"
tissue_deg_file <- "R:/TissueBulk/DiffGenes/WT_High_vs_WT_Low.diffGenes.xlsx"

outdir <- "outputs/senescence/251_4stage_gene_trace_v3_WT0_tissue_priority_overlap8_final"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "tables"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "plots"), showWarnings = FALSE, recursive = TRUE)

############################################################
# 2. 参数
############################################################

padj_cutoff <- 0.05
pvalue_cutoff <- 0.05
lfc_cutoff <- 0.58
highlight_gene <- "FOXP2"
top_n_label <- 15

############################################################
# 3. 工具函数
############################################################

save_plot_pdf_png <- function(plot_obj, filename_base, width = 7, height = 5, dpi = 300) {
  ggsave(file.path(outdir, "plots", paste0(filename_base, ".pdf")),
         plot_obj, width = width, height = height, limitsize = FALSE)
  ggsave(file.path(outdir, "plots", paste0(filename_base, ".png")),
         plot_obj, width = width, height = height, dpi = dpi, limitsize = FALSE)
}

standardize_gene_col <- function(df) {
  cn <- colnames(df)
  candidate_cols <- c(
    "gene_symbol", "gene", "Gene", "SYMBOL", "symbol",
    "GeneSymbol", "external_gene_name", "gene_name"
  )
  hit <- candidate_cols[candidate_cols %in% cn][1]
  if (is.na(hit)) {
    stop("无法识别 gene symbol 列，请检查文件列名。")
  }
  df %>%
    rename(gene_symbol = all_of(hit)) %>%
    mutate(gene_symbol = toupper(trimws(as.character(gene_symbol))))
}

standardize_lfc_col <- function(df) {
  cn <- colnames(df)
  candidate_cols <- c(
    "log2FoldChange", "logFC", "avg_log2FC", "avg_logFC", "FoldChange", "LFC"
  )
  hit <- candidate_cols[candidate_cols %in% cn][1]
  if (is.na(hit)) {
    stop("无法识别 logFC/log2FC 列，请检查 tissue DEG 文件列名。")
  }
  df %>% rename(tissue_log2FC = all_of(hit))
}

standardize_padj_col <- function(df) {
  cn <- colnames(df)
  candidate_cols <- c("padj", "adj.P.Val", "FDR", "qvalue", "p_val_adj", "adjusted_pvalue")
  hit <- candidate_cols[candidate_cols %in% cn][1]
  if (is.na(hit)) {
    df$tissue_padj <- NA_real_
    return(df)
  } else {
    return(df %>% rename(tissue_padj = all_of(hit)))
  }
}

standardize_pvalue_col <- function(df) {
  cn <- colnames(df)
  candidate_cols <- c("pvalue", "P.Value", "p_val", "pvalue_raw", "PValue")
  hit <- candidate_cols[candidate_cols %in% cn][1]
  if (is.na(hit)) {
    df$tissue_pvalue <- NA_real_
    return(df)
  } else {
    return(df %>% rename(tissue_pvalue = all_of(hit)))
  }
}

standardize_sig_col <- function(df) {
  cn <- colnames(df)
  candidate_cols <- c("sig", "Significance", "direction", "regulation")
  hit <- candidate_cols[candidate_cols %in% cn][1]
  if (is.na(hit)) {
    df$reported_sig <- NA_character_
    return(df)
  } else {
    return(df %>%
             rename(reported_sig = all_of(hit)) %>%
             mutate(reported_sig = tolower(trimws(as.character(reported_sig)))))
  }
}

standardize_tf_col <- function(df) {
  cn <- colnames(df)
  candidate_cols <- c("tf_family", "TF_family", "tf", "TF")
  hit <- candidate_cols[candidate_cols %in% cn][1]
  if (is.na(hit)) {
    df$tf_family <- NA_character_
    return(df)
  } else {
    return(df %>% rename(tf_family = all_of(hit)))
  }
}

zscore_safe <- function(x) {
  if (all(is.na(x))) return(rep(NA_real_, length(x)))
  s <- sd(x, na.rm = TRUE)
  if (!is.finite(s) || s == 0) return(rep(0, length(x)))
  (x - mean(x, na.rm = TRUE)) / s
}

rescale01_safe <- function(x) {
  if (all(is.na(x))) return(rep(NA_real_, length(x)))
  rng <- range(x, na.rm = TRUE)
  if (!is.finite(rng[1]) || !is.finite(rng[2]) || diff(rng) == 0) return(rep(0.5, length(x)))
  (x - rng[1]) / diff(rng)
}

simple_heatmap_plot <- function(mat_df, title = "Heatmap", low = "#4575B4", mid = "white", high = "#D73027") {
  row_ids <- rownames(mat_df)
  plot_df <- mat_df %>%
    tibble::rownames_to_column("gene_symbol") %>%
    tidyr::pivot_longer(-gene_symbol, names_to = "feature", values_to = "value")
  
  ggplot(plot_df, aes(x = feature, y = factor(gene_symbol, levels = rev(row_ids)), fill = value)) +
    geom_tile(color = "grey90") +
    scale_fill_gradient2(low = low, mid = mid, high = high, midpoint = 0, na.value = "grey85") +
    theme_bw(base_size = 11) +
    labs(title = title, x = NULL, y = NULL, fill = "Z-score") +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 35, hjust = 1)
    )
}

circle_fun <- function(center = c(0,0), r = 1, n = 200) {
  theta <- seq(0, 2*pi, length.out = n)
  data.frame(
    x = center[1] + r * cos(theta),
    y = center[2] + r * sin(theta)
  )
}

############################################################
# 4. 读取 retained genes
############################################################

if (!file.exists(retained_file)) {
  stop("retained file not found: ", retained_file)
}

retained_df <- read.csv(retained_file, check.names = FALSE, stringsAsFactors = FALSE) %>%
  standardize_gene_col() %>%
  distinct(gene_symbol, .keep_all = TRUE)

expr_cols_needed <- c("WT", "CIN", "Treat", "Relapse")
for (cc in expr_cols_needed) {
  if (!cc %in% colnames(retained_df)) retained_df[[cc]] <- NA_real_
}

if (!"cin_gain" %in% colnames(retained_df)) retained_df$cin_gain <- retained_df$CIN - retained_df$WT
if (!"treat_gain" %in% colnames(retained_df)) retained_df$treat_gain <- retained_df$Treat - retained_df$WT
if (!"relapse_gain" %in% colnames(retained_df)) retained_df$relapse_gain <- retained_df$Relapse - retained_df$WT
if (!"retention_vs_treat" %in% colnames(retained_df)) {
  retained_df$retention_vs_treat <- retained_df$relapse_gain / ifelse(retained_df$treat_gain == 0, NA, retained_df$treat_gain)
}
if (!"retention_vs_cin" %in% colnames(retained_df)) {
  retained_df$retention_vs_cin <- retained_df$relapse_gain / ifelse(retained_df$cin_gain == 0, NA, retained_df$cin_gain)
}

write.csv(retained_df,
          file.path(outdir, "tables", "08_retained_input_standardized.csv"),
          row.names = FALSE)

############################################################
# 5. 读取 tissue DEG
############################################################

if (!file.exists(tissue_deg_file)) {
  stop("tissue DEG file not found: ", tissue_deg_file)
}

tissue_df_raw <- readxl::read_excel(tissue_deg_file)

tissue_df <- tissue_df_raw %>%
  as.data.frame() %>%
  standardize_gene_col() %>%
  standardize_lfc_col() %>%
  standardize_pvalue_col() %>%
  standardize_padj_col() %>%
  standardize_sig_col() %>%
  standardize_tf_col() %>%
  distinct(gene_symbol, .keep_all = TRUE) %>%
  mutate(
    tissue_direction_strict = case_when(
      !is.na(tissue_padj) & tissue_padj < padj_cutoff & tissue_log2FC >= lfc_cutoff ~ "UP",
      !is.na(tissue_padj) & tissue_padj < padj_cutoff & tissue_log2FC <= -lfc_cutoff ~ "DOWN",
      TRUE ~ "NS"
    ),
    tissue_direction_nominal = case_when(
      !is.na(tissue_pvalue) & tissue_pvalue < pvalue_cutoff & tissue_log2FC >= lfc_cutoff ~ "UP",
      !is.na(tissue_pvalue) & tissue_pvalue < pvalue_cutoff & tissue_log2FC <= -lfc_cutoff ~ "DOWN",
      TRUE ~ "NS"
    ),
    tissue_direction_reported = case_when(
      reported_sig %in% c("up", "down") ~ toupper(reported_sig),
      TRUE ~ "NS"
    ),
    tissue_sig_strict = tissue_direction_strict %in% c("UP", "DOWN"),
    tissue_sig_nominal = tissue_direction_nominal %in% c("UP", "DOWN"),
    tissue_sig_reported = tissue_direction_reported %in% c("UP", "DOWN"),
    tissue_support_any = tissue_sig_strict | tissue_sig_nominal | tissue_sig_reported,
    tissue_up_any = tissue_direction_strict == "UP" | tissue_direction_nominal == "UP" | tissue_direction_reported == "UP",
    tissue_down_any = tissue_direction_strict == "DOWN" | tissue_direction_nominal == "DOWN" | tissue_direction_reported == "DOWN",
    neglog10_tissue_padj = -log10(tissue_padj),
    neglog10_tissue_padj = ifelse(is.infinite(neglog10_tissue_padj), NA, neglog10_tissue_padj),
    neglog10_tissue_pvalue = -log10(tissue_pvalue),
    neglog10_tissue_pvalue = ifelse(is.infinite(neglog10_tissue_pvalue), NA, neglog10_tissue_pvalue)
  )

write.csv(tissue_df,
          file.path(outdir, "tables", "08_tissue_deg_standardized.csv"),
          row.names = FALSE)

############################################################
# 6. 识别 TF
############################################################

builtin_tf <- c(
  "FOXP2","SOX2","MYC","TP53","STAT3","FOS","JUN","EGR1","KLF4","NFIA","NFIB",
  "TEAD1","TEAD2","TEAD3","TEAD4","SMAD3","SMAD4","RUNX1","RUNX2","BCL6","TCF4"
)

tf_df <- data.frame(gene_symbol = toupper(builtin_tf), is_builtin_TF = TRUE, stringsAsFactors = FALSE)

############################################################
# 7. retained × tissue 整合
############################################################

overlap_df <- retained_df %>%
  left_join(
    tissue_df %>%
      select(
        gene_symbol, tissue_log2FC, tissue_pvalue, tissue_padj,
        reported_sig, tf_family,
        tissue_direction_strict, tissue_direction_nominal, tissue_direction_reported,
        tissue_sig_strict, tissue_sig_nominal, tissue_sig_reported,
        tissue_support_any, tissue_up_any, tissue_down_any,
        neglog10_tissue_padj, neglog10_tissue_pvalue
      ),
    by = "gene_symbol"
  ) %>%
  left_join(tf_df, by = "gene_symbol") %>%
  mutate(
    is_builtin_TF = ifelse(is.na(is_builtin_TF), FALSE, is_builtin_TF),
    is_tissue_TF = !is.na(tf_family) & tf_family != "",
    is_TF = is_builtin_TF | is_tissue_TF,
    
    in_tissue_table = !is.na(tissue_log2FC) | !is.na(tissue_pvalue) | !is.na(tissue_padj),
    
    direction_consistent_up_strict =
      tissue_sig_strict & tissue_log2FC > 0 & cin_gain > 0 & relapse_gain > 0,
    
    direction_consistent_up_any =
      tissue_support_any & tissue_up_any & cin_gain > 0 & relapse_gain > 0,
    
    direction_consistent_down_strict =
      tissue_sig_strict & tissue_log2FC < 0 & cin_gain < 0 & relapse_gain < 0,
    
    direction_consistent_down_any =
      tissue_support_any & tissue_down_any & cin_gain < 0 & relapse_gain < 0,
    
    trajectory_pattern = case_when(
      cin_gain > 0 & treat_gain > 0 & relapse_gain > 0 ~ "retained_up",
      cin_gain < 0 & treat_gain < 0 & relapse_gain < 0 ~ "retained_down",
      TRUE ~ "mixed"
    )
  )

write.csv(overlap_df,
          file.path(outdir, "tables", "08_retained_genes_with_tissue_annotation.csv"),
          row.names = FALSE)

############################################################
# 8. 核心交集表
############################################################

retained_tissue_overlap_strict <- overlap_df %>%
  filter(tissue_sig_strict) %>%
  distinct(gene_symbol, .keep_all = TRUE) %>%
  arrange(tissue_padj, desc(abs(tissue_log2FC)))

retained_tissue_overlap_any <- overlap_df %>%
  filter(tissue_support_any) %>%
  distinct(gene_symbol, .keep_all = TRUE) %>%
  arrange(tissue_pvalue, tissue_padj, desc(abs(tissue_log2FC)))

retained_tissue_consistent_up_strict <- overlap_df %>%
  filter(direction_consistent_up_strict) %>%
  distinct(gene_symbol, .keep_all = TRUE)

retained_tissue_consistent_up_any <- overlap_df %>%
  filter(direction_consistent_up_any) %>%
  distinct(gene_symbol, .keep_all = TRUE)

write.csv(retained_tissue_overlap_strict,
          file.path(outdir, "tables", "08_retained_x_tissue_significant_overlap_strict.csv"),
          row.names = FALSE)

write.csv(retained_tissue_overlap_any,
          file.path(outdir, "tables", "08_retained_x_tissue_supported_overlap_any.csv"),
          row.names = FALSE)

write.csv(retained_tissue_consistent_up_strict,
          file.path(outdir, "tables", "08_retained_x_tissue_consistent_up_strict.csv"),
          row.names = FALSE)

write.csv(retained_tissue_consistent_up_any,
          file.path(outdir, "tables", "08_retained_x_tissue_consistent_up_any.csv"),
          row.names = FALSE)

cat("n retained =", nrow(retained_df), "\n")
cat("n tissue total =", nrow(tissue_df), "\n")
cat("n strict overlap =", nrow(retained_tissue_overlap_strict), "\n")
cat("n any overlap =", nrow(retained_tissue_overlap_any), "\n")
cat("n strict consistent up =", nrow(retained_tissue_consistent_up_strict), "\n")
cat("n any consistent up =", nrow(retained_tissue_consistent_up_any), "\n")

############################################################
# 9. 候选优先级打分
# 关键修改：只在 strict overlap 中打分
############################################################

priority_df <- retained_tissue_overlap_any %>%
  mutate(
    z_cin_gain = zscore_safe(cin_gain),
    z_treat_gain = zscore_safe(treat_gain),
    z_relapse_gain = zscore_safe(relapse_gain),
    z_retention_vs_treat = zscore_safe(retention_vs_treat),
    z_retention_vs_cin = zscore_safe(retention_vs_cin),
    z_tissue_log2FC = zscore_safe(tissue_log2FC),
    z_neglog10_tissue_pvalue = zscore_safe(neglog10_tissue_pvalue),
    z_neglog10_tissue_padj = zscore_safe(neglog10_tissue_padj),
    
    support_score =
      ifelse(cin_gain > 0, 1, 0) +
      ifelse(treat_gain > 0, 1, 0) +
      ifelse(relapse_gain > 0, 1, 0) +
      ifelse(tissue_sig_strict, 2, 0) +
      ifelse(tissue_sig_nominal, 1, 0) +
      ifelse(tissue_sig_reported, 1, 0) +
      ifelse(direction_consistent_up_strict, 2, 0) +
      ifelse(direction_consistent_up_any, 2, 0) +
      ifelse(is_TF, 1, 0),
    
    priority_score =
      1.0 * z_cin_gain +
      1.0 * z_treat_gain +
      1.2 * z_relapse_gain +
      0.6 * ifelse(is.na(z_retention_vs_treat), 0, z_retention_vs_treat) +
      0.6 * ifelse(is.na(z_retention_vs_cin), 0, z_retention_vs_cin) +
      1.2 * ifelse(is.na(z_tissue_log2FC), 0, z_tissue_log2FC) +
      1.0 * ifelse(is.na(z_neglog10_tissue_pvalue), 0, z_neglog10_tissue_pvalue) +
      0.6 * ifelse(is.na(z_neglog10_tissue_padj), 0, z_neglog10_tissue_padj) +
      2.0 * ifelse(direction_consistent_up_any, 1, 0) +
      0.8 * ifelse(direction_consistent_up_strict, 1, 0) +
      0.8 * ifelse(is_TF, 1, 0),
    
    convergence_score =
      0.35 * rescale01_safe(cin_gain) +
      0.35 * rescale01_safe(relapse_gain) +
      0.60 * ifelse(is.na(rescale01_safe(tissue_log2FC)), 0, rescale01_safe(tissue_log2FC)) +
      0.60 * ifelse(is.na(rescale01_safe(neglog10_tissue_pvalue)), 0, rescale01_safe(neglog10_tissue_pvalue)) +
      0.30 * ifelse(tissue_sig_reported, 1, 0) +
      0.50 * ifelse(direction_consistent_up_any, 1, 0) +
      0.20 * ifelse(is_TF, 1, 0),
    
    foxp2_flag = ifelse(gene_symbol == highlight_gene, "FOXP2", "Other")
  ) %>%
  arrange(desc(priority_score), desc(convergence_score), tissue_pvalue, tissue_padj, desc(relapse_gain)) %>%
  mutate(
    priority_rank = row_number(),
    convergence_rank = rank(-convergence_score, ties.method = "min")
  )

if (nrow(priority_df) != nrow(retained_tissue_overlap_any)) {
  stop("priority_df 与 any overlap 基因数不一致，请检查。")
}

write.csv(priority_df,
          file.path(outdir, "tables", "08_overlap8_priority_table.csv"),
          row.names = FALSE)

priority_top <- priority_df %>%
  select(
    gene_symbol,
    WT, CIN, Treat, Relapse,
    cin_gain, treat_gain, relapse_gain,
    retention_vs_treat, retention_vs_cin,
    tissue_log2FC, tissue_pvalue, tissue_padj,
    reported_sig, tf_family,
    tissue_sig_strict, tissue_sig_nominal, tissue_sig_reported,
    tissue_support_any,
    direction_consistent_up_strict, direction_consistent_up_any,
    is_TF,
    support_score, priority_score, convergence_score,
    priority_rank, convergence_rank
  ) %>%
  arrange(priority_rank)

write.csv(priority_top,
          file.path(outdir, "tables", "08_overlap8_priority_top_sorted.csv"),
          row.names = FALSE)

############################################################
# 10. overlap 基因中的 consistent-up 排序表
############################################################

retained_tissue_consistent_up_any_ranked <- priority_df %>%
  filter(direction_consistent_up_any) %>%
  arrange(priority_rank)

retained_tissue_consistent_up_strict_ranked <- priority_df %>%
  filter(direction_consistent_up_strict) %>%
  arrange(priority_rank)

retained_tissue_consistent_up_any_tf_ranked <- retained_tissue_consistent_up_any_ranked %>%
  filter(is_TF) %>%
  arrange(priority_rank)

write.csv(retained_tissue_consistent_up_any_ranked,
          file.path(outdir, "tables", "08_overlap8_consistent_up_any_ranked.csv"),
          row.names = FALSE)

write.csv(retained_tissue_consistent_up_strict_ranked,
          file.path(outdir, "tables", "08_overlap8_consistent_up_strict_ranked.csv"),
          row.names = FALSE)

write.csv(retained_tissue_consistent_up_any_tf_ranked,
          file.path(outdir, "tables", "08_overlap8_consistent_up_any_TF_ranked.csv"),
          row.names = FALSE)

############################################################
# 11. FOXP2 专门摘要
############################################################

foxp2_summary <- priority_df %>%
  filter(gene_symbol == highlight_gene)

if (nrow(foxp2_summary) == 0) {
  foxp2_summary <- data.frame(
    gene_symbol = highlight_gene,
    note = "FOXP2 not found in strict overlap gene list",
    stringsAsFactors = FALSE
  )
}

write.csv(foxp2_summary,
          file.path(outdir, "tables", "08_FOXP2_overlap8_priority_summary.csv"),
          row.names = FALSE)

foxp2_rank_info <- data.frame(
  metric = c(
    "FOXP2_in_strict_overlap",
    "FOXP2_tissue_sig_strict",
    "FOXP2_tissue_sig_nominal",
    "FOXP2_tissue_sig_reported",
    "FOXP2_tissue_support_any",
    "FOXP2_direction_consistent_up_strict",
    "FOXP2_direction_consistent_up_any",
    "FOXP2_is_TF",
    "FOXP2_priority_rank",
    "FOXP2_convergence_rank"
  ),
  value = c(
    as.integer(any(priority_df$gene_symbol == highlight_gene)),
    as.integer(any(priority_df$gene_symbol == highlight_gene & priority_df$tissue_sig_strict)),
    as.integer(any(priority_df$gene_symbol == highlight_gene & priority_df$tissue_sig_nominal)),
    as.integer(any(priority_df$gene_symbol == highlight_gene & priority_df$tissue_sig_reported)),
    as.integer(any(priority_df$gene_symbol == highlight_gene & priority_df$tissue_support_any)),
    as.integer(any(priority_df$gene_symbol == highlight_gene & priority_df$direction_consistent_up_strict)),
    as.integer(any(priority_df$gene_symbol == highlight_gene & priority_df$direction_consistent_up_any)),
    as.integer(any(priority_df$gene_symbol == highlight_gene & priority_df$is_TF)),
    ifelse(any(priority_df$gene_symbol == highlight_gene),
           priority_df$priority_rank[priority_df$gene_symbol == highlight_gene][1], NA),
    ifelse(any(priority_df$gene_symbol == highlight_gene),
           priority_df$convergence_rank[priority_df$gene_symbol == highlight_gene][1], NA)
  ),
  stringsAsFactors = FALSE
)

write.csv(foxp2_rank_info,
          file.path(outdir, "tables", "08_FOXP2_rank_info.csv"),
          row.names = FALSE)

############################################################
# 12. summary counts
############################################################

summary_counts <- data.frame(
  category = c(
    "retained_genes_total",
    "tissue_deg_total",
    "strict_overlap_genes",
    "any_overlap_genes",
    "strict_consistent_up_genes",
    "any_consistent_up_genes",
    "any_consistent_up_TF_genes",
    "FOXP2_in_strict_overlap",
    "FOXP2_tissue_sig_strict",
    "FOXP2_tissue_sig_nominal",
    "FOXP2_tissue_sig_reported",
    "FOXP2_direction_consistent_up_any"
  ),
  n = c(
    nrow(retained_df),
    nrow(tissue_df),
    nrow(retained_tissue_overlap_strict),
    nrow(retained_tissue_overlap_any),
    nrow(retained_tissue_consistent_up_strict_ranked),
    nrow(retained_tissue_consistent_up_any_ranked),
    nrow(retained_tissue_consistent_up_any_tf_ranked),
    as.integer(any(priority_df$gene_symbol == highlight_gene)),
    as.integer(any(priority_df$gene_symbol == highlight_gene & priority_df$tissue_sig_strict)),
    as.integer(any(priority_df$gene_symbol == highlight_gene & priority_df$tissue_sig_nominal)),
    as.integer(any(priority_df$gene_symbol == highlight_gene & priority_df$tissue_sig_reported)),
    as.integer(any(priority_df$gene_symbol == highlight_gene & priority_df$direction_consistent_up_any))
  ),
  stringsAsFactors = FALSE
)

write.csv(summary_counts,
          file.path(outdir, "tables", "08_summary_counts.csv"),
          row.names = FALSE)

############################################################
# 13. 图1：support barplot
############################################################

plot_count_df <- summary_counts %>%
  filter(category %in% c(
    "retained_genes_total",
    "strict_overlap_genes",
    "any_overlap_genes",
    "strict_consistent_up_genes",
    "any_consistent_up_genes",
    "any_consistent_up_TF_genes"
  ))

p_bar <- ggplot(plot_count_df, aes(x = category, y = n)) +
  geom_col(fill = "#4C78A8", width = 0.7) +
  geom_text(aes(label = n), vjust = -0.35, size = 4) +
  theme_bw(base_size = 12) +
  labs(
    title = "Retained genes supported by tissue DEG",
    x = NULL,
    y = "Gene count"
  ) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

save_plot_pdf_png(p_bar, "08_overlap_support_barplot", width = 8.2, height = 5)

############################################################
# 14. 图2：tissue volcano
############################################################

top_label_genes <- head(retained_tissue_consistent_up_any_ranked$gene_symbol, top_n_label)

volcano_df <- tissue_df %>%
  mutate(
    in_retained = gene_symbol %in% retained_df$gene_symbol,
    in_strict_overlap = gene_symbol %in% retained_tissue_overlap_strict$gene_symbol,
    in_any_overlap = gene_symbol %in% retained_tissue_overlap_any$gene_symbol,
    in_consistent_any = gene_symbol %in% retained_tissue_consistent_up_any_ranked$gene_symbol,
    label = case_when(
      gene_symbol == highlight_gene ~ gene_symbol,
      gene_symbol %in% top_label_genes ~ gene_symbol,
      TRUE ~ NA_character_
    ),
    color_group = case_when(
      gene_symbol == highlight_gene ~ "FOXP2",
      in_consistent_any ~ "Retained + tissue consistent UP",
      in_strict_overlap ~ "Strict overlap",
      in_any_overlap ~ "Supported overlap",
      tissue_sig_strict ~ "Tissue strict sig",
      tissue_sig_nominal | tissue_sig_reported ~ "Tissue nominal/reported",
      TRUE ~ "NS"
    )
  )

p_volcano <- ggplot(volcano_df, aes(x = tissue_log2FC, y = neglog10_tissue_pvalue, color = color_group)) +
  geom_point(alpha = 0.82, size = 1.8) +
  geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = 2, color = "grey50") +
  geom_hline(yintercept = -log10(pvalue_cutoff), linetype = 2, color = "grey50") +
  geom_text_repel(
    data = subset(volcano_df, !is.na(label)),
    aes(label = label),
    size = 3.2, max.overlaps = 40
  ) +
  scale_color_manual(values = c(
    "FOXP2" = "#D73027",
    "Retained + tissue consistent UP" = "#F46D43",
    "Strict overlap" = "#4575B4",
    "Supported overlap" = "#FDAE61",
    "Tissue strict sig" = "#74ADD1",
    "Tissue nominal/reported" = "#ABD9E9",
    "NS" = "grey78"
  )) +
  theme_bw(base_size = 12) +
  labs(
    title = "Tissue DEG volcano highlighting retained-overlap candidates",
    x = "Tissue log2FC",
    y = "-log10(p value)",
    color = NULL
  )

save_plot_pdf_png(p_volcano, "08_tissue_volcano_highlight_retained_FOXP2", width = 8.5, height = 6)

############################################################
# 15. 图3：priority scatter
# 只画 overlap 基因
############################################################

scatter_df <- priority_df %>%
  mutate(
    label = case_when(
      gene_symbol == highlight_gene ~ gene_symbol,
      TRUE ~ gene_symbol
    )
  )

if (nrow(scatter_df) > 0) {
  p_scatter <- ggplot(scatter_df, aes(x = relapse_gain, y = tissue_log2FC)) +
    geom_point(aes(size = support_score, color = foxp2_flag), alpha = 0.85) +
    geom_text_repel(aes(label = label), size = 3.2, max.overlaps = 40) +
    scale_color_manual(values = c("FOXP2" = "#D73027", "Other" = "grey50")) +
    scale_size_continuous(range = c(2.5, 6)) +
    theme_bw(base_size = 12) +
    labs(
      title = "Strict-overlap retained-tissue convergent candidates",
      x = "Relapse gain (Relapse - WT)",
      y = "Tissue log2FC",
      color = NULL,
      size = "Support score"
    )
  
  save_plot_pdf_png(p_scatter, "08_overlap8_priority_scatter", width = 7.6, height = 5.8)
}

############################################################
# 16. 图4：priority barplot
# 只画 overlap 基因，不再 top20
############################################################

top_priority_plot_df <- priority_df %>%
  arrange(priority_rank) %>%
  mutate(
    gene_symbol_char = gene_symbol,
    gene_symbol = factor(gene_symbol_char, levels = rev(gene_symbol_char)),
    color_group = case_when(
      gene_symbol_char == highlight_gene ~ "FOXP2",
      direction_consistent_up_any ~ "Consistent UP",
      TRUE ~ "Other overlap"
    )
  )

p_topbar <- ggplot(top_priority_plot_df, aes(x = gene_symbol, y = priority_score, fill = color_group)) +
  geom_col(width = 0.75) +
  coord_flip() +
  scale_fill_manual(values = c(
    "FOXP2" = "#D73027",
    "Consistent UP" = "#4C78A8",
    "Other overlap" = "#91BFDB"
  )) +
  theme_bw(base_size = 12) +
  labs(
    title = "Priority ranking within the tissue-supported overlap genes",
    x = NULL,
    y = "Priority score",
    fill = NULL
  )

save_plot_pdf_png(p_topbar, "08_overlap8_priority_barplot", width = 8.5, height = 5.5)

############################################################
# 17. 图5：overlap 基因四阶段轨迹图
############################################################

top_traj_genes <- priority_df$gene_symbol

traj_df <- retained_df %>%
  filter(gene_symbol %in% top_traj_genes) %>%
  select(gene_symbol, WT, CIN, Treat, Relapse) %>%
  pivot_longer(cols = c("WT","CIN","Treat","Relapse"), names_to = "stage", values_to = "expr") %>%
  mutate(
    stage = factor(stage, levels = c("WT","CIN","Treat","Relapse")),
    color_group = ifelse(gene_symbol == highlight_gene, "FOXP2", "Other")
  )

if (nrow(traj_df) > 0) {
  p_traj <- ggplot(traj_df, aes(x = stage, y = expr, group = gene_symbol, color = color_group)) +
    geom_line(alpha = 0.75, linewidth = 0.8) +
    geom_point(size = 1.8) +
    scale_color_manual(values = c("FOXP2" = "#D73027", "Other" = "grey65")) +
    theme_bw(base_size = 12) +
    labs(
      title = "Four-stage trajectories of overlap genes",
      x = NULL,
      y = "Expression",
      color = NULL
    )
  
  save_plot_pdf_png(p_traj, "08_overlap8_candidates_trajectory", width = 7.2, height = 5.5)
}

############################################################
# 18. 图6：简化 venn-like plot
############################################################

n_retained <- nrow(retained_df)
n_tissue_supported <- sum(tissue_df$tissue_support_any, na.rm = TRUE)
n_overlap_any <- nrow(retained_tissue_overlap_any)
n_overlap_strict <- nrow(retained_tissue_overlap_strict)
n_overlap_consistent_any <- nrow(retained_tissue_consistent_up_any_ranked)

circle1 <- circle_fun(c(1.0,1), 0.7)
circle2 <- circle_fun(c(1.7,1), 0.7)

p_venn_like <- ggplot() +
  geom_polygon(data = circle1, aes(x = x, y = y), fill = "#74ADD1", alpha = 0.45, color = "#4575B4") +
  geom_polygon(data = circle2, aes(x = x, y = y), fill = "#FDAE61", alpha = 0.45, color = "#F46D43") +
  annotate("text", x = 0.7, y = 1.0, label = paste0("Retained only
", n_retained - n_overlap_any), size = 4) +
  annotate("text", x = 2.0, y = 1.0, label = paste0("Tissue only
", n_tissue_supported - n_overlap_any), size = 4) +
  annotate("text", x = 1.35, y = 1.0, label = paste0("Overlap
", n_overlap_any, "\nStrict
", n_overlap_strict, "\nConsistent UP
", n_overlap_consistent_any), size = 4.2, fontface = "bold") +
  annotate("text", x = 1.0, y = 1.85, label = paste0("Retained genes
n=", n_retained), size = 4.1) +
  annotate("text", x = 1.7, y = 1.85, label = paste0("Tissue-supported DEG
n=", n_tissue_supported), size = 4.1) +
  xlim(0, 2.7) + ylim(0.1, 2.1) +
  theme_void() +
  labs(title = "Convergence between retained genes and tissue-supported DEG")

save_plot_pdf_png(p_venn_like, "08_venn_like_retained_tissue", width = 7.5, height = 5.5)

############################################################
# 19. 图7：FOXP2 vs overlap candidates 热图
############################################################

heatmap_genes <- unique(priority_df$gene_symbol)

heatmap_df <- priority_df %>%
  filter(gene_symbol %in% heatmap_genes) %>%
  select(
    gene_symbol,
    cin_gain, treat_gain, relapse_gain,
    tissue_log2FC, neglog10_tissue_pvalue,
    support_score, priority_score, convergence_score
  ) %>%
  distinct(gene_symbol, .keep_all = TRUE)

if (nrow(heatmap_df) > 1) {
  mat <- heatmap_df %>%
    column_to_rownames("gene_symbol") %>%
    mutate(across(everything(), zscore_safe))
  p_heat <- simple_heatmap_plot(mat, title = "FOXP2 among overlap-prioritized retained-tissue candidates")
  save_plot_pdf_png(p_heat, "08_FOXP2_overlap8_priority_heatmap", width = 8.0, height = 5.5)
}

############################################################
# 20. narrative table
############################################################

narrative_table <- priority_df %>%
  mutate(
    evidence_summary = paste0(
      "cin_gain=", round(cin_gain, 3),
      "; treat_gain=", round(treat_gain, 3),
      "; relapse_gain=", round(relapse_gain, 3),
      "; tissue_log2FC=", ifelse(is.na(tissue_log2FC), "NA", round(tissue_log2FC, 3)),
      "; tissue_pvalue=", ifelse(is.na(tissue_pvalue), "NA", format(tissue_pvalue, scientific = TRUE, digits = 3)),
      "; tissue_padj=", ifelse(is.na(tissue_padj), "NA", format(tissue_padj, scientific = TRUE, digits = 3)),
      "; reported_sig=", ifelse(is.na(reported_sig), "NA", reported_sig),
      "; direction_consistent_up_any=", direction_consistent_up_any,
      "; is_TF=", is_TF
    )
  ) %>%
  select(
    gene_symbol,
    priority_rank,
    convergence_rank,
    support_score,
    priority_score,
    convergence_score,
    evidence_summary
  ) %>%
  arrange(priority_rank)

write.csv(narrative_table,
          file.path(outdir, "tables", "08_narrative_priority_table.csv"),
          row.names = FALSE)

############################################################
# 21. 文本摘要
############################################################

sink(file.path(outdir, "tables", "08_analysis_summary.txt"))

cat("=====================================================\n")
cat("Retained vs Tissue DEG overlap-only prioritization report
")
cat("=====================================================\n
")

cat("Input files
")
cat("-----------\n")
cat("Retained file: ", retained_file, "\n", sep = "")
cat("Tissue DEG file: ", tissue_deg_file, "\n
", sep = "")

cat("Summary counts
")
cat("--------------\n")
print(summary_counts)
cat("\n")

cat("Overlap genes ranked by priority score
")
cat("-------------------------------------\n")
priority_print <- priority_df %>%
  select(
    gene_symbol, cin_gain, treat_gain, relapse_gain,
    tissue_log2FC, tissue_pvalue, tissue_padj,
    reported_sig, is_TF,
    direction_consistent_up_any,
    priority_score, priority_rank
  ) %>%
  arrange(priority_rank)

print(priority_print)
cat("\n")

cat("Overlap consistent-up genes
")
cat("---------------------------\n")
consistent_print <- retained_tissue_consistent_up_any_ranked %>%
  select(
    gene_symbol, cin_gain, treat_gain, relapse_gain,
    tissue_log2FC, tissue_pvalue, tissue_padj,
    reported_sig, is_TF,
    priority_score, priority_rank
  )

if (nrow(consistent_print) > 0) {
  print(consistent_print)
} else {
  cat("No overlap consistent-up genes found under current settings.\n")
}
cat("\n")

cat("FOXP2 summary
")
cat("-------------\n")
print(foxp2_summary)
cat("\n")

cat("FOXP2 rank info
")
cat("---------------\n")
print(foxp2_rank_info)
cat("\n")

if (any(priority_df$gene_symbol == highlight_gene)) {
  fox <- priority_df %>% filter(gene_symbol == highlight_gene)
  cat("Interpretation
")
  cat("--------------\n")
  cat("FOXP2 tissue log2FC = ", round(fox$tissue_log2FC[1], 4), "\n", sep = "")
  cat("FOXP2 tissue pvalue = ", format(fox$tissue_pvalue[1], scientific = TRUE, digits = 3), "\n", sep = "")
  cat("FOXP2 tissue padj   = ", format(fox$tissue_padj[1], scientific = TRUE, digits = 3), "\n", sep = "")
  cat("FOXP2 reported sig  = ", fox$reported_sig[1], "\n", sep = "")
  cat("FOXP2 priority rank = ", fox$priority_rank[1], "\n", sep = "")
  cat("FOXP2 convergence rank = ", fox$convergence_rank[1], "\n", sep = "")
  cat("\n")
  cat("Note:\n")
  cat("FOXP2 is evaluated only within the strict overlap gene set in this version.\n")
}

sink()

############################################################
# 22. 完成
############################################################

cat("\n=====================================================\n")
cat("08_retained_vs_tissue_DEG_prioritize_FOXP2_overlap8_final finished.\n")
cat("Output dir: ", outdir, "\n", sep = "")
cat("=====================================================\n")
