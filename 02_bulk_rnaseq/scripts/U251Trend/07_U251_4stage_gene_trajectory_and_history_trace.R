############################################################
# 07_U251_4stage_gene_trajectory_and_history_trace.R
#
# 目的：
# 基于 WT -> CIN -> Treat -> Relapse 的完整时序，
# 做 gene-level trajectory analysis 与 history-trace analysis。
#
# 不做 Treat 内部分层，不做 senHigh/senLow。
#
# 核心问题：
# 1) CIN 阶段的早期变化是什么？
# 2) Treat 阶段哪些基因达到峰值？
# 3) Relapse 保留了哪些 Treat 历史痕迹？
# 4) Relapse 新获得了哪些特异程序？
# 5) 哪些基因呈现连续上升/下降？
#
# 输入:
# 1) data/processed/rds/dds_251_4groups.rds
# 2) data/processed/gene_annotation.csv
# 3) outputs/senescence/251_4stage/tables/06_vst_symbol_matrix.csv
#
# 输出:
# outputs/senescence/251_4stage_gene_trace/
############################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
  library(limma)
})

dir.create("outputs/senescence/251_4stage_gene_trace", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/senescence/251_4stage_gene_trace/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/senescence/251_4stage_gene_trace/plots", showWarnings = FALSE, recursive = TRUE)

############################################################
# 1. 参数
############################################################

dds_file <- "data/processed/rds/dds_251_4groups.rds"
gene_anno_file <- "data/processed/gene_annotation.csv"
vst_symbol_file <- "outputs/senescence/251_4stage/tables/06_vst_symbol_matrix.csv"

stage_order <- c("WT", "CIN", "Treat", "Relapse")

padj_cutoff <- 0.05
lfc_cutoff <- 0.58   # ~ 1.5 fold

top_n_heatmap <- 40
min_genes_for_heatmap <- 5
monotonic_margin <- 0.15

############################################################
# 2. 工具函数
############################################################

safe_p <- function(x) {
  ifelse(is.na(x), NA, signif(x, 3))
}

safe_cor_test <- function(x, y, method = "spearman") {
  tryCatch(cor.test(x, y, method = method), error = function(e) NULL)
}

classify_direction <- function(df, padj_cutoff = 0.05, lfc_cutoff = 0.58) {
  df %>%
    mutate(
      de_label = case_when(
        !is.na(padj) & padj < padj_cutoff & log2FoldChange >= lfc_cutoff ~ "UP",
        !is.na(padj) & padj < padj_cutoff & log2FoldChange <= -lfc_cutoff ~ "DOWN",
        TRUE ~ "NS"
      )
    )
}

collapse_de_to_symbol <- function(res_df) {
  res_df %>%
    filter(!is.na(gene_symbol), gene_symbol != "") %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    distinct(gene_symbol, .keep_all = TRUE)
}

make_res_df <- function(dds_obj, contrast_vec, gene_anno, symbol_col,
                        padj_cutoff = 0.05, lfc_cutoff = 0.58) {
  res <- results(dds_obj, contrast = contrast_vec)
  res_df <- as.data.frame(res) %>%
    rownames_to_column("ensembl_gene_id") %>%
    left_join(
      gene_anno %>% select(ensembl_gene_id, all_of(symbol_col)),
      by = "ensembl_gene_id"
    )
  
  colnames(res_df)[colnames(res_df) == symbol_col] <- "gene_symbol"
  res_df$gene_symbol <- toupper(res_df$gene_symbol)
  res_df <- classify_direction(res_df, padj_cutoff, lfc_cutoff)
  res_df
}

zscore_rows <- function(mat) {
  t(scale(t(mat)))
}

safe_interpret_trajectory <- function(wt, cin, treat, relapse, eps = 1e-8) {
  vals <- c(WT = wt, CIN = cin, Treat = treat, Relapse = relapse)
  max_stage <- names(vals)[which.max(vals)]
  
  mono_up <- (cin >= wt + eps) && (treat >= cin + eps) && (relapse >= treat + eps)
  mono_down <- (cin <= wt - eps) && (treat <= cin - eps) && (relapse <= treat - eps)
  
  if (mono_up) return("Monotonic_up")
  if (mono_down) return("Monotonic_down")
  
  if ((cin > wt + eps) && (cin >= treat - eps) && (cin >= relapse - eps)) {
    return("CIN_early_peak_or_shift")
  }
  if ((treat == max(vals)) && (treat > cin + eps) && (treat > wt + eps) && (treat > relapse + eps)) {
    if ((relapse > wt + eps) || (relapse > cin + eps)) {
      return("Treat_peak_with_partial_retention")
    } else {
      return("Treat_peak")
    }
  }
  if ((relapse == max(vals)) && (relapse > treat + eps) && (relapse > cin + eps) && (relapse > wt + eps)) {
    return("Relapse_specific_or_highest")
  }
  if ((treat > relapse + eps) && (relapse > wt + eps) && (relapse > cin + eps)) {
    return("Retained_trace")
  }
  return(paste0("Other_max_", max_stage))
}

############################################################
# 3. 读取 dds
############################################################

if (!file.exists(dds_file)) stop("dds file not found: ", dds_file)
dds <- readRDS(dds_file)

if (!"sample_type" %in% colnames(as.data.frame(colData(dds)))) {
  stop("sample_type not found in colData(dds)")
}

dds <- dds[, dds$sample_type %in% stage_order]
dds$sample_type <- factor(dds$sample_type, levels = stage_order)
dds <- dds[, order(dds$sample_type)]

sample_info <- as.data.frame(colData(dds)) %>%
  rownames_to_column("sample_id") %>%
  mutate(sample_type = factor(sample_type, levels = stage_order))

write.csv(
  sample_info,
  "outputs/senescence/251_4stage_gene_trace/tables/07_sample_info.csv",
  row.names = FALSE
)

cat("DDS loaded.\n")
print(table(dds$sample_type))
cat("\n")

############################################################
# 4. 读取 gene annotation
############################################################

if (!file.exists(gene_anno_file)) stop("gene annotation file not found: ", gene_anno_file)

gene_anno <- read.csv(
  gene_anno_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
) %>%
  distinct(ensembl_gene_id, .keep_all = TRUE)

symbol_col <- NULL
if ("gene_name" %in% colnames(gene_anno)) {
  symbol_col <- "gene_name"
} else if ("symbol" %in% colnames(gene_anno)) {
  symbol_col <- "symbol"
} else if ("external_gene_name" %in% colnames(gene_anno)) {
  symbol_col <- "external_gene_name"
} else {
  stop("No gene symbol column found in gene_annotation.csv")
}

############################################################
# 5. vst symbol matrix
############################################################

if (!file.exists(vst_symbol_file)) {
  stop("vst symbol matrix file not found: ", vst_symbol_file)
}

expr_symbol_df <- read.csv(
  vst_symbol_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (!"gene_symbol" %in% colnames(expr_symbol_df)) {
  stop("Column 'gene_symbol' not found in vst symbol matrix")
}

expr_symbol_mat <- expr_symbol_df %>%
  distinct(gene_symbol, .keep_all = TRUE)

rownames(expr_symbol_mat) <- expr_symbol_mat$gene_symbol
expr_symbol_mat <- as.matrix(expr_symbol_mat[, sample_info$sample_id, drop = FALSE])
mode(expr_symbol_mat) <- "numeric"

############################################################
# 6. stage mean expression
############################################################

stage_means <- data.frame(gene_symbol = rownames(expr_symbol_mat), stringsAsFactors = FALSE)

for (st in stage_order) {
  st_samples <- sample_info$sample_id[sample_info$sample_type == st]
  stage_means[[st]] <- rowMeans(expr_symbol_mat[, st_samples, drop = FALSE], na.rm = TRUE)
}

stage_means <- stage_means %>%
  mutate(
    max_stage = c("WT", "CIN", "Treat", "Relapse")[max.col(cbind(WT, CIN, Treat, Relapse), ties.method = "first")],
    min_stage = c("WT", "CIN", "Treat", "Relapse")[max.col(cbind(-WT, -CIN, -Treat, -Relapse), ties.method = "first")],
    CIN_minus_WT = CIN - WT,
    Treat_minus_CIN = Treat - CIN,
    Relapse_minus_Treat = Relapse - Treat,
    Treat_minus_WT = Treat - WT,
    Relapse_minus_WT = Relapse - WT,
    Relapse_minus_CIN = Relapse - CIN,
    trajectory_shape = mapply(safe_interpret_trajectory, WT, CIN, Treat, Relapse)
  )

write.csv(
  stage_means,
  "outputs/senescence/251_4stage_gene_trace/tables/07_stage_mean_expression_by_symbol.csv",
  row.names = FALSE
)

############################################################
# 7. 四阶段 DE 分析
############################################################

dds_stage <- dds
dds_stage$sample_type <- relevel(dds_stage$sample_type, ref = "WT")
design(dds_stage) <- ~ sample_type
dds_stage <- DESeq(dds_stage)

res_cin_vs_wt_raw <- make_res_df(
  dds_stage, c("sample_type", "CIN", "WT"),
  gene_anno, symbol_col, padj_cutoff, lfc_cutoff
)

res_treat_vs_cin_raw <- make_res_df(
  dds_stage, c("sample_type", "Treat", "CIN"),
  gene_anno, symbol_col, padj_cutoff, lfc_cutoff
)

res_relapse_vs_treat_raw <- make_res_df(
  dds_stage, c("sample_type", "Relapse", "Treat"),
  gene_anno, symbol_col, padj_cutoff, lfc_cutoff
)

res_treat_vs_wt_raw <- make_res_df(
  dds_stage, c("sample_type", "Treat", "WT"),
  gene_anno, symbol_col, padj_cutoff, lfc_cutoff
)

res_relapse_vs_wt_raw <- make_res_df(
  dds_stage, c("sample_type", "Relapse", "WT"),
  gene_anno, symbol_col, padj_cutoff, lfc_cutoff
)

res_relapse_vs_cin_raw <- make_res_df(
  dds_stage, c("sample_type", "Relapse", "CIN"),
  gene_anno, symbol_col, padj_cutoff, lfc_cutoff
)

res_treat_vs_relapse_raw <- make_res_df(
  dds_stage, c("sample_type", "Treat", "Relapse"),
  gene_anno, symbol_col, padj_cutoff, lfc_cutoff
)

raw_list <- list(
  CIN_vs_WT = res_cin_vs_wt_raw,
  Treat_vs_CIN = res_treat_vs_cin_raw,
  Relapse_vs_Treat = res_relapse_vs_treat_raw,
  Treat_vs_WT = res_treat_vs_wt_raw,
  Relapse_vs_WT = res_relapse_vs_wt_raw,
  Relapse_vs_CIN = res_relapse_vs_cin_raw,
  Treat_vs_Relapse = res_treat_vs_relapse_raw
)

for (nm in names(raw_list)) {
  write.csv(
    raw_list[[nm]],
    file.path("outputs/senescence/251_4stage_gene_trace/tables", paste0("07_", nm, "_raw.csv")),
    row.names = FALSE
  )
}

res_cin_vs_wt <- collapse_de_to_symbol(res_cin_vs_wt_raw)
res_treat_vs_cin <- collapse_de_to_symbol(res_treat_vs_cin_raw)
res_relapse_vs_treat <- collapse_de_to_symbol(res_relapse_vs_treat_raw)
res_treat_vs_wt <- collapse_de_to_symbol(res_treat_vs_wt_raw)
res_relapse_vs_wt <- collapse_de_to_symbol(res_relapse_vs_wt_raw)
res_relapse_vs_cin <- collapse_de_to_symbol(res_relapse_vs_cin_raw)
res_treat_vs_relapse <- collapse_de_to_symbol(res_treat_vs_relapse_raw)

symbol_list <- list(
  CIN_vs_WT = res_cin_vs_wt,
  Treat_vs_CIN = res_treat_vs_cin,
  Relapse_vs_Treat = res_relapse_vs_treat,
  Treat_vs_WT = res_treat_vs_wt,
  Relapse_vs_WT = res_relapse_vs_wt,
  Relapse_vs_CIN = res_relapse_vs_cin,
  Treat_vs_Relapse = res_treat_vs_relapse
)

for (nm in names(symbol_list)) {
  write.csv(
    symbol_list[[nm]],
    file.path("outputs/senescence/251_4stage_gene_trace/tables", paste0("07_", nm, "_symbol.csv")),
    row.names = FALSE
  )
}

############################################################
# 8. 定义关键基因集合
############################################################

# 8.1 CIN early genes
cin_up_genes <- res_cin_vs_wt %>%
  filter(de_label == "UP") %>%
  left_join(stage_means %>% select(gene_symbol, WT, CIN, Treat, Relapse, CIN_minus_WT), by = "gene_symbol") %>%
  arrange(desc(log2FoldChange))

cin_down_genes <- res_cin_vs_wt %>%
  filter(de_label == "DOWN") %>%
  left_join(stage_means %>% select(gene_symbol, WT, CIN, Treat, Relapse, CIN_minus_WT), by = "gene_symbol") %>%
  arrange(log2FoldChange)

write.csv(cin_up_genes,   "outputs/senescence/251_4stage_gene_trace/tables/07_cin_up_genes.csv", row.names = FALSE)
write.csv(cin_down_genes, "outputs/senescence/251_4stage_gene_trace/tables/07_cin_down_genes.csv", row.names = FALSE)

# 8.2 Treat peak genes
treat_peak_genes <- stage_means %>%
  filter(max_stage == "Treat") %>%
  inner_join(
    res_treat_vs_cin %>%
      filter(de_label == "UP") %>%
      select(gene_symbol, log2FoldChange, padj) %>%
      rename(Treat_vs_CIN_log2FC = log2FoldChange, Treat_vs_CIN_padj = padj),
    by = "gene_symbol"
  ) %>%
  inner_join(
    res_treat_vs_wt %>%
      filter(de_label == "UP") %>%
      select(gene_symbol, log2FoldChange, padj) %>%
      rename(Treat_vs_WT_log2FC = log2FoldChange, Treat_vs_WT_padj = padj),
    by = "gene_symbol"
  ) %>%
  inner_join(
    res_treat_vs_relapse %>%
      filter(de_label == "UP") %>%
      select(gene_symbol, log2FoldChange, padj) %>%
      rename(Treat_vs_Relapse_log2FC = log2FoldChange, Treat_vs_Relapse_padj = padj),
    by = "gene_symbol"
  ) %>%
  mutate(
    Treat_peak_margin = Treat - pmax(WT, CIN, Relapse)
  ) %>%
  arrange(desc(Treat_peak_margin))

write.csv(
  treat_peak_genes,
  "outputs/senescence/251_4stage_gene_trace/tables/07_treat_peak_genes.csv",
  row.names = FALSE
)

# 8.3 retained trace genes
retained_trace_genes <- stage_means %>%
  filter(Treat > Relapse, Relapse > WT, Relapse > CIN) %>%
  inner_join(
    res_treat_vs_relapse %>%
      filter(de_label == "UP") %>%
      select(gene_symbol, log2FoldChange, padj) %>%
      rename(Treat_vs_Relapse_log2FC = log2FoldChange, Treat_vs_Relapse_padj = padj),
    by = "gene_symbol"
  ) %>%
  inner_join(
    res_relapse_vs_wt %>%
      filter(de_label == "UP") %>%
      select(gene_symbol, log2FoldChange, padj) %>%
      rename(Relapse_vs_WT_log2FC = log2FoldChange, Relapse_vs_WT_padj = padj),
    by = "gene_symbol"
  ) %>%
  inner_join(
    res_relapse_vs_cin %>%
      filter(de_label == "UP") %>%
      select(gene_symbol, log2FoldChange, padj) %>%
      rename(Relapse_vs_CIN_log2FC = log2FoldChange, Relapse_vs_CIN_padj = padj),
    by = "gene_symbol"
  ) %>%
  mutate(
    Trace_strength = (Relapse - pmax(WT, CIN)) + (Treat - Relapse)
  ) %>%
  arrange(desc(Trace_strength))

write.csv(
  retained_trace_genes,
  "outputs/senescence/251_4stage_gene_trace/tables/07_retained_trace_genes.csv",
  row.names = FALSE
)

# 8.4 relapse specific genes
relapse_specific_genes <- stage_means %>%
  filter(max_stage == "Relapse") %>%
  inner_join(
    res_relapse_vs_treat %>%
      filter(de_label == "UP") %>%
      select(gene_symbol, log2FoldChange, padj) %>%
      rename(Relapse_vs_Treat_log2FC = log2FoldChange, Relapse_vs_Treat_padj = padj),
    by = "gene_symbol"
  ) %>%
  inner_join(
    res_relapse_vs_wt %>%
      filter(de_label == "UP") %>%
      select(gene_symbol, log2FoldChange, padj) %>%
      rename(Relapse_vs_WT_log2FC = log2FoldChange, Relapse_vs_WT_padj = padj),
    by = "gene_symbol"
  ) %>%
  inner_join(
    res_relapse_vs_cin %>%
      filter(de_label == "UP") %>%
      select(gene_symbol, log2FoldChange, padj) %>%
      rename(Relapse_vs_CIN_log2FC = log2FoldChange, Relapse_vs_CIN_padj = padj),
    by = "gene_symbol"
  ) %>%
  mutate(
    Relapse_specific_margin = Relapse - pmax(WT, CIN, Treat)
  ) %>%
  arrange(desc(Relapse_specific_margin))

write.csv(
  relapse_specific_genes,
  "outputs/senescence/251_4stage_gene_trace/tables/07_relapse_specific_genes.csv",
  row.names = FALSE
)

# 8.5 monotonic up / down
monotonic_up_genes <- stage_means %>%
  filter(
    CIN >= WT + monotonic_margin,
    Treat >= CIN + monotonic_margin,
    Relapse >= Treat + monotonic_margin
  ) %>%
  inner_join(
    res_cin_vs_wt %>% filter(de_label == "UP") %>% select(gene_symbol, CIN_vs_WT_log2FC = log2FoldChange, CIN_vs_WT_padj = padj),
    by = "gene_symbol"
  ) %>%
  inner_join(
    res_treat_vs_cin %>% filter(de_label == "UP") %>% select(gene_symbol, Treat_vs_CIN_log2FC = log2FoldChange, Treat_vs_CIN_padj = padj),
    by = "gene_symbol"
  ) %>%
  inner_join(
    res_relapse_vs_treat %>% filter(de_label == "UP") %>% select(gene_symbol, Relapse_vs_Treat_log2FC = log2FoldChange, Relapse_vs_Treat_padj = padj),
    by = "gene_symbol"
  ) %>%
  mutate(total_gain = Relapse - WT) %>%
  arrange(desc(total_gain))

monotonic_down_genes <- stage_means %>%
  filter(
    WT >= CIN + monotonic_margin,
    CIN >= Treat + monotonic_margin,
    Treat >= Relapse + monotonic_margin
  ) %>%
  inner_join(
    res_cin_vs_wt %>% filter(de_label == "DOWN") %>% select(gene_symbol, CIN_vs_WT_log2FC = log2FoldChange, CIN_vs_WT_padj = padj),
    by = "gene_symbol"
  ) %>%
  inner_join(
    res_treat_vs_cin %>% filter(de_label == "DOWN") %>% select(gene_symbol, Treat_vs_CIN_log2FC = log2FoldChange, Treat_vs_CIN_padj = padj),
    by = "gene_symbol"
  ) %>%
  inner_join(
    res_relapse_vs_treat %>% filter(de_label == "DOWN") %>% select(gene_symbol, Relapse_vs_Treat_log2FC = log2FoldChange, Relapse_vs_Treat_padj = padj),
    by = "gene_symbol"
  ) %>%
  mutate(total_loss = WT - Relapse) %>%
  arrange(desc(total_loss))

write.csv(
  monotonic_up_genes,
  "outputs/senescence/251_4stage_gene_trace/tables/07_monotonic_up_genes.csv",
  row.names = FALSE
)
write.csv(
  monotonic_down_genes,
  "outputs/senescence/251_4stage_gene_trace/tables/07_monotonic_down_genes.csv",
  row.names = FALSE
)

############################################################
# 9. 全基因 trajectory annotation
############################################################

gene_trajectory_table <- stage_means %>%
  left_join(
    res_cin_vs_wt %>%
      select(gene_symbol, CIN_vs_WT_log2FC = log2FoldChange, CIN_vs_WT_padj = padj, CIN_vs_WT_label = de_label),
    by = "gene_symbol"
  ) %>%
  left_join(
    res_treat_vs_cin %>%
      select(gene_symbol, Treat_vs_CIN_log2FC = log2FoldChange, Treat_vs_CIN_padj = padj, Treat_vs_CIN_label = de_label),
    by = "gene_symbol"
  ) %>%
  left_join(
    res_relapse_vs_treat %>%
      select(gene_symbol, Relapse_vs_Treat_log2FC = log2FoldChange, Relapse_vs_Treat_padj = padj, Relapse_vs_Treat_label = de_label),
    by = "gene_symbol"
  ) %>%
  left_join(
    res_treat_vs_wt %>%
      select(gene_symbol, Treat_vs_WT_log2FC = log2FoldChange, Treat_vs_WT_padj = padj, Treat_vs_WT_label = de_label),
    by = "gene_symbol"
  ) %>%
  left_join(
    res_relapse_vs_wt %>%
      select(gene_symbol, Relapse_vs_WT_log2FC = log2FoldChange, Relapse_vs_WT_padj = padj, Relapse_vs_WT_label = de_label),
    by = "gene_symbol"
  ) %>%
  left_join(
    res_relapse_vs_cin %>%
      select(gene_symbol, Relapse_vs_CIN_log2FC = log2FoldChange, Relapse_vs_CIN_padj = padj, Relapse_vs_CIN_label = de_label),
    by = "gene_symbol"
  ) %>%
  left_join(
    res_treat_vs_relapse %>%
      select(gene_symbol, Treat_vs_Relapse_log2FC = log2FoldChange, Treat_vs_Relapse_padj = padj, Treat_vs_Relapse_label = de_label),
    by = "gene_symbol"
  ) %>%
  mutate(
    is_cin_up = gene_symbol %in% cin_up_genes$gene_symbol,
    is_cin_down = gene_symbol %in% cin_down_genes$gene_symbol,
    is_treat_peak = gene_symbol %in% treat_peak_genes$gene_symbol,
    is_retained_trace = gene_symbol %in% retained_trace_genes$gene_symbol,
    is_relapse_specific = gene_symbol %in% relapse_specific_genes$gene_symbol,
    is_monotonic_up = gene_symbol %in% monotonic_up_genes$gene_symbol,
    is_monotonic_down = gene_symbol %in% monotonic_down_genes$gene_symbol,
    trajectory_category = case_when(
      is_relapse_specific ~ "Relapse_specific",
      is_retained_trace ~ "Retained_trace",
      is_treat_peak ~ "Treat_peak",
      is_monotonic_up ~ "Monotonic_up",
      is_monotonic_down ~ "Monotonic_down",
      is_cin_up ~ "CIN_early_up",
      is_cin_down ~ "CIN_early_down",
      TRUE ~ "Other"
    )
  ) %>%
  arrange(
    desc(is_relapse_specific),
    desc(is_retained_trace),
    desc(is_treat_peak),
    desc(is_monotonic_up),
    desc(is_cin_up),
    desc(Relapse),
    desc(Treat)
  )

write.csv(
  gene_trajectory_table,
  "outputs/senescence/251_4stage_gene_trace/tables/07_gene_trajectory_annotation_table.csv",
  row.names = FALSE
)

trajectory_category_count <- gene_trajectory_table %>%
  count(trajectory_category, sort = TRUE)

write.csv(
  trajectory_category_count,
  "outputs/senescence/251_4stage_gene_trace/tables/07_gene_trajectory_category_count.csv",
  row.names = FALSE
)

############################################################
# 10. overlap 结构
############################################################

overlap_list <- list(
  cin_up_and_treat_peak = intersect(cin_up_genes$gene_symbol, treat_peak_genes$gene_symbol),
  cin_up_and_retained_trace = intersect(cin_up_genes$gene_symbol, retained_trace_genes$gene_symbol),
  treat_peak_and_retained_trace = intersect(treat_peak_genes$gene_symbol, retained_trace_genes$gene_symbol),
  treat_peak_and_relapse_specific = intersect(treat_peak_genes$gene_symbol, relapse_specific_genes$gene_symbol),
  retained_trace_and_relapse_specific = intersect(retained_trace_genes$gene_symbol, relapse_specific_genes$gene_symbol),
  cin_up_and_relapse_specific = intersect(cin_up_genes$gene_symbol, relapse_specific_genes$gene_symbol)
)

overlap_summary <- data.frame(
  set_name = c(
    "cin_up_genes",
    "cin_down_genes",
    "treat_peak_genes",
    "retained_trace_genes",
    "relapse_specific_genes",
    "monotonic_up_genes",
    "monotonic_down_genes",
    names(overlap_list)
  ),
  n = c(
    nrow(cin_up_genes),
    nrow(cin_down_genes),
    nrow(treat_peak_genes),
    nrow(retained_trace_genes),
    nrow(relapse_specific_genes),
    nrow(monotonic_up_genes),
    nrow(monotonic_down_genes),
    sapply(overlap_list, length)
  )
)

write.csv(
  overlap_summary,
  "outputs/senescence/251_4stage_gene_trace/tables/07_overlap_summary.csv",
  row.names = FALSE
)

for (nm in names(overlap_list)) {
  write.csv(
    data.frame(gene_symbol = overlap_list[[nm]], stringsAsFactors = FALSE),
    file.path("outputs/senescence/251_4stage_gene_trace/tables", paste0("07_", nm, ".csv")),
    row.names = FALSE
  )
}

############################################################
# 11. volcano plots
############################################################

make_volcano_plot <- function(res_df, title_text, out_prefix, highlight_genes = character(0)) {
  plot_df <- res_df %>%
    mutate(
      neglog10_padj = -log10(padj),
      neglog10_padj = ifelse(is.infinite(neglog10_padj), NA, neglog10_padj),
      label = ifelse(gene_symbol %in% highlight_genes, gene_symbol, NA)
    )
  
  p <- ggplot(plot_df, aes(x = log2FoldChange, y = neglog10_padj, color = de_label)) +
    geom_point(alpha = 0.8, size = 1.9) +
    scale_color_manual(values = c(UP = "#D73027", DOWN = "#4575B4", NS = "grey70")) +
    geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = 2, color = "grey40") +
    geom_hline(yintercept = -log10(padj_cutoff), linetype = 2, color = "grey40") +
    geom_text(
      data = subset(plot_df, !is.na(label)),
      aes(label = label),
      size = 3,
      vjust = -0.3,
      check_overlap = TRUE
    ) +
    theme_bw(base_size = 13) +
    labs(
      title = title_text,
      x = "log2FoldChange",
      y = "-log10(adjusted p value)",
      color = NULL
    )
  
  ggsave(
    file.path("outputs/senescence/251_4stage_gene_trace/plots", paste0(out_prefix, ".pdf")),
    p,
    width = 8.2,
    height = 6.0,
    limitsize = FALSE
  )
  
  ggsave(
    file.path("outputs/senescence/251_4stage_gene_trace/plots", paste0(out_prefix, ".png")),
    p,
    width = 8.2,
    height = 6.0,
    dpi = 300,
    limitsize = FALSE
  )
}

highlight_cin <- unique(c(head(cin_up_genes$gene_symbol, 10), "FOXP2"))
highlight_treat <- unique(c(head(treat_peak_genes$gene_symbol, 10), "FOXP2"))
highlight_relapse <- unique(c(head(relapse_specific_genes$gene_symbol, 10), head(retained_trace_genes$gene_symbol, 10), "FOXP2"))

make_volcano_plot(
  res_cin_vs_wt,
  "CIN vs WT",
  "07_CIN_vs_WT_volcano",
  highlight_cin
)

make_volcano_plot(
  res_treat_vs_cin,
  "Treat vs CIN",
  "07_Treat_vs_CIN_volcano",
  highlight_treat
)

make_volcano_plot(
  res_relapse_vs_treat,
  "Relapse vs Treat",
  "07_Relapse_vs_Treat_volcano",
  highlight_relapse
)

############################################################
# 12. trajectory heatmaps
############################################################

plot_sample_info <- sample_info %>%
  arrange(sample_type)

annotation_col <- plot_sample_info %>%
  select(sample_type) %>%
  as.data.frame()
rownames(annotation_col) <- plot_sample_info$sample_id

make_heatmap <- function(genes, out_prefix, main_title, rank_df = NULL, n_top = 40) {
  genes <- unique(genes)
  genes <- intersect(genes, rownames(expr_symbol_mat))
  if (!is.null(rank_df)) {
    rank_df <- rank_df %>% filter(gene_symbol %in% genes)
    genes <- head(rank_df$gene_symbol, n_top)
  } else {
    genes <- head(genes, n_top)
  }
  genes <- intersect(genes, rownames(expr_symbol_mat))
  
  if (length(genes) < min_genes_for_heatmap) return(NULL)
  
  mat <- expr_symbol_mat[genes, plot_sample_info$sample_id, drop = FALSE]
  
  pdf(
    file.path("outputs/senescence/251_4stage_gene_trace/plots", paste0(out_prefix, ".pdf")),
    width = max(10, 0.65 * ncol(mat) + 5),
    height = max(6, 0.35 * nrow(mat) + 4)
  )
  pheatmap(
    mat,
    scale = "row",
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    annotation_col = annotation_col,
    border_color = NA,
    fontsize = 11,
    fontsize_row = 9.5,
    fontsize_col = 10,
    main = main_title
  )
  dev.off()
  
  png(
    file.path("outputs/senescence/251_4stage_gene_trace/plots", paste0(out_prefix, ".png")),
    width = max(2200, 220 * ncol(mat) + 900),
    height = max(1600, 70 * nrow(mat) + 800),
    res = 220
  )
  pheatmap(
    mat,
    scale = "row",
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    annotation_col = annotation_col,
    border_color = NA,
    fontsize = 11,
    fontsize_row = 9.5,
    fontsize_col = 10,
    main = main_title
  )
  dev.off()
}

make_heatmap(
  cin_up_genes$gene_symbol,
  "07_CIN_early_genes_heatmap",
  "CIN early-up genes across WT -> CIN -> Treat -> Relapse",
  rank_df = cin_up_genes %>% arrange(desc(log2FoldChange)),
  n_top = top_n_heatmap
)

make_heatmap(
  treat_peak_genes$gene_symbol,
  "07_Treat_peak_genes_heatmap",
  "Treat-peak genes across WT -> CIN -> Treat -> Relapse",
  rank_df = treat_peak_genes %>% arrange(desc(Treat_peak_margin)),
  n_top = top_n_heatmap
)

make_heatmap(
  retained_trace_genes$gene_symbol,
  "07_Retained_trace_genes_heatmap",
  "Retained-trace genes across WT -> CIN -> Treat -> Relapse",
  rank_df = retained_trace_genes %>% arrange(desc(Trace_strength)),
  n_top = top_n_heatmap
)

make_heatmap(
  relapse_specific_genes$gene_symbol,
  "07_Relapse_specific_genes_heatmap",
  "Relapse-specific genes across WT -> CIN -> Treat -> Relapse",
  rank_df = relapse_specific_genes %>% arrange(desc(Relapse_specific_margin)),
  n_top = top_n_heatmap
)

############################################################
# 13. selected genes line plot
############################################################

selected_genes <- unique(c(
  "FOXP2",
  head(cin_up_genes$gene_symbol, 3),
  head(treat_peak_genes$gene_symbol, 3),
  head(retained_trace_genes$gene_symbol, 3),
  head(relapse_specific_genes$gene_symbol, 3)
))

selected_genes <- intersect(selected_genes, rownames(expr_symbol_mat))

if (length(selected_genes) > 0) {
  selected_long <- expr_symbol_mat[selected_genes, sample_info$sample_id, drop = FALSE] %>%
    as.data.frame() %>%
    rownames_to_column("gene_symbol") %>%
    pivot_longer(
      cols = -gene_symbol,
      names_to = "sample_id",
      values_to = "expr"
    ) %>%
    left_join(sample_info, by = "sample_id") %>%
    group_by(gene_symbol, sample_type) %>%
    summarise(
      mean_expr = mean(expr, na.rm = TRUE),
      .groups = "drop"
    )
  
  p_sel_line <- ggplot(
    selected_long,
    aes(x = sample_type, y = mean_expr, group = gene_symbol, color = gene_symbol)
  ) +
    geom_line(linewidth = 1.1) +
    geom_point(size = 2.6) +
    facet_wrap(~ gene_symbol, scales = "free_y", ncol = 3) +
    theme_bw(base_size = 12) +
    labs(
      title = "Selected gene trajectories across 4 stages",
      x = NULL,
      y = "Mean vst expression",
      color = NULL
    ) +
    theme(
      legend.position = "none",
      strip.text = element_text(size = 10)
    )
  
  ggsave(
    "outputs/senescence/251_4stage_gene_trace/plots/07_selected_gene_trajectories.pdf",
    p_sel_line,
    width = 11,
    height = 9,
    limitsize = FALSE
  )
  
  ggsave(
    "outputs/senescence/251_4stage_gene_trace/plots/07_selected_gene_trajectories.png",
    p_sel_line,
    width = 11,
    height = 9,
    dpi = 300,
    limitsize = FALSE
  )
}

############################################################
# 14. FOXP2 analysis
############################################################

foxp2_status <- "FOXP2 not found."

if ("FOXP2" %in% rownames(expr_symbol_mat)) {
  foxp2_status <- "FOXP2 found."
  
  fox_df <- data.frame(
    sample_id = colnames(expr_symbol_mat),
    FOXP2_expr = as.numeric(expr_symbol_mat["FOXP2", ]),
    stringsAsFactors = FALSE
  ) %>%
    left_join(sample_info, by = "sample_id")
  
  write.csv(
    fox_df,
    "outputs/senescence/251_4stage_gene_trace/tables/07_FOXP2_expression.csv",
    row.names = FALSE
  )
  
  fox_group_summary <- fox_df %>%
    group_by(sample_type) %>%
    summarise(
      mean_expr = mean(FOXP2_expr, na.rm = TRUE),
      sd_expr = sd(FOXP2_expr, na.rm = TRUE),
      n = dplyr::n(),
      .groups = "drop"
    )
  
  write.csv(
    fox_group_summary,
    "outputs/senescence/251_4stage_gene_trace/tables/07_FOXP2_group_summary.csv",
    row.names = FALSE
  )
  
  # FOXP2 vs all genes across all samples
  fox_vec_all <- as.numeric(expr_symbol_mat["FOXP2", sample_info$sample_id])
  
  fox_cor_all <- lapply(rownames(expr_symbol_mat), function(g) {
    x <- as.numeric(expr_symbol_mat[g, sample_info$sample_id])
    ct <- safe_cor_test(x, fox_vec_all, method = "spearman")
    data.frame(
      gene_symbol = g,
      spearman_rho = ifelse(is.null(ct), NA, unname(ct$estimate)),
      spearman_p = ifelse(is.null(ct), NA, ct$p.value),
      stringsAsFactors = FALSE
    )
  }) %>%
    bind_rows() %>%
    mutate(spearman_fdr = p.adjust(spearman_p, method = "BH")) %>%
    arrange(desc(spearman_rho))
  
  write.csv(
    fox_cor_all,
    "outputs/senescence/251_4stage_gene_trace/tables/07_FOXP2_gene_correlations_all.csv",
    row.names = FALSE
  )
  
  # FOXP2 with key gene groups
  key_union <- unique(c(
    retained_trace_genes$gene_symbol,
    relapse_specific_genes$gene_symbol,
    treat_peak_genes$gene_symbol,
    cin_up_genes$gene_symbol
  ))
  
  fox_key_cor <- fox_cor_all %>%
    filter(gene_symbol %in% key_union) %>%
    mutate(
      in_cin_up = gene_symbol %in% cin_up_genes$gene_symbol,
      in_treat_peak = gene_symbol %in% treat_peak_genes$gene_symbol,
      in_retained_trace = gene_symbol %in% retained_trace_genes$gene_symbol,
      in_relapse_specific = gene_symbol %in% relapse_specific_genes$gene_symbol
    ) %>%
    arrange(desc(in_retained_trace), desc(in_relapse_specific), desc(spearman_rho))
  
  write.csv(
    fox_key_cor,
    "outputs/senescence/251_4stage_gene_trace/tables/07_FOXP2_key_trajectory_gene_correlations.csv",
    row.names = FALSE
  )
  
  # FOXP2 vs stage index
  fox_stage_df <- fox_df %>%
    mutate(stage_index = c(1, 2, 3, 4)[match(sample_type, stage_order)])
  
  ct_p <- safe_cor_test(fox_stage_df$stage_index, fox_stage_df$FOXP2_expr, method = "pearson")
  ct_s <- safe_cor_test(fox_stage_df$stage_index, fox_stage_df$FOXP2_expr, method = "spearman")
  
  fox_stage_cor <- data.frame(
    method = c("Pearson", "Spearman"),
    estimate = c(
      ifelse(is.null(ct_p), NA, unname(ct_p$estimate)),
      ifelse(is.null(ct_s), NA, unname(ct_s$estimate))
    ),
    p_value = c(
      ifelse(is.null(ct_p), NA, ct_p$p.value),
      ifelse(is.null(ct_s), NA, ct_s$p.value)
    )
  )
  
  write.csv(
    fox_stage_cor,
    "outputs/senescence/251_4stage_gene_trace/tables/07_FOXP2_vs_stage_index_correlation.csv",
    row.names = FALSE
  )
  
  p_fox_box <- ggplot(fox_df, aes(x = sample_type, y = FOXP2_expr, fill = sample_type)) +
    geom_boxplot(outlier.shape = NA, width = 0.65, alpha = 0.8) +
    geom_jitter(width = 0.12, size = 2.3, alpha = 0.9) +
    theme_bw(base_size = 13) +
    labs(
      title = "FOXP2 expression across WT -> CIN -> Treat -> Relapse",
      x = NULL,
      y = "FOXP2 vst expression"
    ) +
    theme(legend.position = "none")
  
  ggsave(
    "outputs/senescence/251_4stage_gene_trace/plots/07_FOXP2_expression_boxplot.pdf",
    p_fox_box,
    width = 6.5,
    height = 4.8,
    limitsize = FALSE
  )
  
  ggsave(
    "outputs/senescence/251_4stage_gene_trace/plots/07_FOXP2_expression_boxplot.png",
    p_fox_box,
    width = 6.5,
    height = 4.8,
    dpi = 300,
    limitsize = FALSE
  )
}

############################################################
# 15. summary interpretation table
############################################################

summary_table <- gene_trajectory_table %>%
  mutate(
    interpretation = case_when(
      trajectory_category == "CIN_early_up" ~ "Early increase already present at CIN stage",
      trajectory_category == "CIN_early_down" ~ "Early decrease already present at CIN stage",
      trajectory_category == "Treat_peak" ~ "Induced most strongly at Treat stage",
      trajectory_category == "Retained_trace" ~ "Peaks at Treat and remains elevated in Relapse relative to WT/CIN",
      trajectory_category == "Relapse_specific" ~ "Specifically elevated in Relapse stage",
      trajectory_category == "Monotonic_up" ~ "Gradually increases from WT to Relapse",
      trajectory_category == "Monotonic_down" ~ "Gradually decreases from WT to Relapse",
      TRUE ~ "No simple trajectory label"
    )
  )

write.csv(
  summary_table,
  "outputs/senescence/251_4stage_gene_trace/tables/07_gene_trajectory_interpretation_table.csv",
  row.names = FALSE
)

############################################################
# 16. sessionInfo
############################################################

writeLines(
  capture.output(sessionInfo()),
  "outputs/senescence/251_4stage_gene_trace/tables/07_sessionInfo.txt"
)

cat("=========================================\n")
cat("07_U251_4stage_gene_trajectory_and_history_trace finished.\n")
cat("FOXP2 status:", foxp2_status, "\n")
cat("Output dir: outputs/senescence/251_4stage_gene_trace/\n")
cat("=========================================\n")
