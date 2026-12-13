############################################################
# 07_U251_4stage_gene_trajectory_and_history_trace_v3_WT0.R
#
# 目的：
# 基于 WT -> CIN -> Treat -> Relapse 的完整时序，
# 做 gene-level trajectory analysis 与 WT-based retained trace analysis。
#
# retained trace 核心定义：
# 1) CIN 相对 WT 已经上调（trace 起点）
# 2) Treat 维持或增强
# 3) Relapse 相对 WT 仍保持升高（trace retained）
#
# 额外新增：
# 1) stage mean WT=0 heatmap
# 2) sample-level WT mean=0 heatmap
#
# 输入:
# 1) data/processed/rds/dds_251_4groups.rds
# 2) data/processed/gene_annotation.csv
# 3) outputs/senescence/251_4stage/tables/06_vst_symbol_matrix.csv
#
# 输出:
# outputs/senescence/251_4stage_gene_trace_v3_WT0/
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
  library(ggrepel)
})

outdir <- "outputs/senescence/251_4stage_gene_trace_v3_WT0"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "tables"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "plots"), showWarnings = FALSE, recursive = TRUE)

############################################################
# 1. 参数
############################################################

dds_file <- "data/processed/rds/dds_251_4groups.rds"
gene_anno_file <- "data/processed/gene_annotation.csv"
vst_symbol_file <- "outputs/senescence/251_4stage/tables/06_vst_symbol_matrix.csv"

stage_order <- c("WT", "CIN", "Treat", "Relapse")

padj_cutoff <- 0.05
lfc_cutoff <- 0.58   # ~1.5 fold

top_n_heatmap <- 40
top_n_lineplot <- 20
min_genes_for_heatmap <- 5
monotonic_margin <- 0.15

# retained trace 阈值
cin_gain_cutoff <- 0.30
treat_gain_cutoff <- 0.30
relapse_gain_cutoff <- 0.30
relapse_vs_cin_margin <- -0.20
retention_vs_treat_cutoff <- 0.25
retention_vs_cin_cutoff <- 0.80

############################################################
# 2. 工具函数
############################################################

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
  classify_direction(res_df, padj_cutoff, lfc_cutoff)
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
    return("Treat_peak")
  }
  if ((relapse == max(vals)) && (relapse > treat + eps) && (relapse > cin + eps) && (relapse > wt + eps)) {
    return("Relapse_specific_or_highest")
  }
  if ((cin > wt + eps) && (treat >= cin - eps) && (relapse > wt + eps)) {
    return("WT_based_retained_trace_like")
  }
  return(paste0("Other_max_", max_stage))
}

save_plot_pdf_png <- function(plot_obj, filename_base, width = 7, height = 5, dpi = 300) {
  ggsave(file.path(outdir, "plots", paste0(filename_base, ".pdf")),
         plot_obj, width = width, height = height, limitsize = FALSE)
  ggsave(file.path(outdir, "plots", paste0(filename_base, ".png")),
         plot_obj, width = width, height = height, dpi = dpi, limitsize = FALSE)
}

get_symmetric_breaks <- function(mat, n = 101) {
  max_abs <- max(abs(mat), na.rm = TRUE)
  if (!is.finite(max_abs) || max_abs == 0) max_abs <- 1
  seq(-max_abs, max_abs, length.out = n)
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

write.csv(sample_info,
          file.path(outdir, "tables", "07_sample_info.csv"),
          row.names = FALSE)

cat("DDS loaded.\n")
print(table(dds$sample_type))
cat("\n")

############################################################
# 4. 读取 gene annotation
############################################################

if (!file.exists(gene_anno_file)) stop("gene annotation file not found: ", gene_anno_file)

gene_anno <- read.csv(gene_anno_file,
                      check.names = FALSE,
                      stringsAsFactors = FALSE) %>%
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

expr_symbol_df <- read.csv(vst_symbol_file,
                           check.names = FALSE,
                           stringsAsFactors = FALSE)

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
    cin_gain = CIN - WT,
    treat_gain = Treat - WT,
    relapse_gain = Relapse - WT,
    retention_vs_treat = ifelse((Treat - WT) > 0, (Relapse - WT) / (Treat - WT), NA_real_),
    retention_vs_cin = ifelse((CIN - WT) > 0, (Relapse - WT) / (CIN - WT), NA_real_),
    trajectory_shape = mapply(safe_interpret_trajectory, WT, CIN, Treat, Relapse)
  )

write.csv(stage_means,
          file.path(outdir, "tables", "07_stage_mean_expression_by_symbol.csv"),
          row.names = FALSE)

############################################################
# 7. 构建 WT-reference 矩阵
############################################################

# 7.1 stage mean WT=0
stage_means_wt0 <- stage_means %>%
  transmute(
    gene_symbol,
    WT = 0,
    CIN = CIN - WT,
    Treat = Treat - WT,
    Relapse = Relapse - WT
  )

write.csv(stage_means_wt0,
          file.path(outdir, "tables", "07_stage_mean_expression_WT0_reference.csv"),
          row.names = FALSE)

# 7.2 sample-level WT mean=0
wt_samples <- sample_info$sample_id[sample_info$sample_type == "WT"]
wt_gene_mean <- rowMeans(expr_symbol_mat[, wt_samples, drop = FALSE], na.rm = TRUE)
expr_symbol_mat_wt0 <- sweep(expr_symbol_mat, 1, wt_gene_mean, FUN = "-")

write.csv(
  data.frame(gene_symbol = rownames(expr_symbol_mat_wt0), expr_symbol_mat_wt0, check.names = FALSE),
  file.path(outdir, "tables", "07_vst_symbol_matrix_WT0_reference.csv"),
  row.names = FALSE
)

############################################################
# 8. 四阶段 DE 分析
############################################################

dds_stage <- dds
dds_stage$sample_type <- relevel(dds_stage$sample_type, ref = "WT")
design(dds_stage) <- ~ sample_type
dds_stage <- DESeq(dds_stage)

res_cin_vs_wt_raw <- make_res_df(dds_stage, c("sample_type", "CIN", "WT"),
                                 gene_anno, symbol_col, padj_cutoff, lfc_cutoff)

res_treat_vs_cin_raw <- make_res_df(dds_stage, c("sample_type", "Treat", "CIN"),
                                    gene_anno, symbol_col, padj_cutoff, lfc_cutoff)

res_relapse_vs_treat_raw <- make_res_df(dds_stage, c("sample_type", "Relapse", "Treat"),
                                        gene_anno, symbol_col, padj_cutoff, lfc_cutoff)

res_treat_vs_wt_raw <- make_res_df(dds_stage, c("sample_type", "Treat", "WT"),
                                   gene_anno, symbol_col, padj_cutoff, lfc_cutoff)

res_relapse_vs_wt_raw <- make_res_df(dds_stage, c("sample_type", "Relapse", "WT"),
                                     gene_anno, symbol_col, padj_cutoff, lfc_cutoff)

res_relapse_vs_cin_raw <- make_res_df(dds_stage, c("sample_type", "Relapse", "CIN"),
                                      gene_anno, symbol_col, padj_cutoff, lfc_cutoff)

res_treat_vs_relapse_raw <- make_res_df(dds_stage, c("sample_type", "Treat", "Relapse"),
                                        gene_anno, symbol_col, padj_cutoff, lfc_cutoff)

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
  write.csv(raw_list[[nm]],
            file.path(outdir, "tables", paste0("07_", nm, "_raw.csv")),
            row.names = FALSE)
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
  write.csv(symbol_list[[nm]],
            file.path(outdir, "tables", paste0("07_", nm, "_symbol.csv")),
            row.names = FALSE)
}

############################################################
# 9. 基础基因集合
############################################################

cin_up_genes <- res_cin_vs_wt %>%
  filter(de_label == "UP") %>%
  left_join(stage_means %>% select(gene_symbol, WT, CIN, Treat, Relapse, CIN_minus_WT),
            by = "gene_symbol") %>%
  arrange(desc(log2FoldChange))

cin_down_genes <- res_cin_vs_wt %>%
  filter(de_label == "DOWN") %>%
  left_join(stage_means %>% select(gene_symbol, WT, CIN, Treat, Relapse, CIN_minus_WT),
            by = "gene_symbol") %>%
  arrange(log2FoldChange)

treat_peak_genes <- stage_means %>%
  filter(max_stage == "Treat") %>%
  inner_join(
    res_treat_vs_cin %>%
      filter(de_label == "UP") %>%
      select(gene_symbol, Treat_vs_CIN_log2FC = log2FoldChange, Treat_vs_CIN_padj = padj),
    by = "gene_symbol"
  ) %>%
  inner_join(
    res_treat_vs_wt %>%
      filter(de_label == "UP") %>%
      select(gene_symbol, Treat_vs_WT_log2FC = log2FoldChange, Treat_vs_WT_padj = padj),
    by = "gene_symbol"
  ) %>%
  mutate(Treat_peak_margin = Treat - pmax(WT, CIN, Relapse)) %>%
  arrange(desc(Treat_peak_margin))

relapse_specific_genes <- stage_means %>%
  filter(max_stage == "Relapse") %>%
  inner_join(
    res_relapse_vs_treat %>% filter(de_label == "UP") %>%
      select(gene_symbol, Relapse_vs_Treat_log2FC = log2FoldChange, Relapse_vs_Treat_padj = padj),
    by = "gene_symbol"
  ) %>%
  inner_join(
    res_relapse_vs_wt %>% filter(de_label == "UP") %>%
      select(gene_symbol, Relapse_vs_WT_log2FC = log2FoldChange, Relapse_vs_WT_padj = padj),
    by = "gene_symbol"
  ) %>%
  mutate(Relapse_specific_margin = Relapse - pmax(WT, CIN, Treat)) %>%
  arrange(desc(Relapse_specific_margin))

monotonic_up_genes <- stage_means %>%
  filter(
    CIN >= WT + monotonic_margin,
    Treat >= CIN + monotonic_margin,
    Relapse >= Treat + monotonic_margin
  ) %>%
  inner_join(
    res_cin_vs_wt %>% filter(de_label == "UP") %>%
      select(gene_symbol, CIN_vs_WT_log2FC = log2FoldChange, CIN_vs_WT_padj = padj),
    by = "gene_symbol"
  ) %>%
  inner_join(
    res_treat_vs_cin %>% filter(de_label == "UP") %>%
      select(gene_symbol, Treat_vs_CIN_log2FC = log2FoldChange, Treat_vs_CIN_padj = padj),
    by = "gene_symbol"
  ) %>%
  inner_join(
    res_relapse_vs_treat %>% filter(de_label == "UP") %>%
      select(gene_symbol, Relapse_vs_Treat_log2FC = log2FoldChange, Relapse_vs_Treat_padj = padj),
    by = "gene_symbol"
  ) %>%
  mutate(total_gain = Relapse - WT) %>%
  arrange(desc(total_gain))

write.csv(cin_up_genes, file.path(outdir, "tables", "07_cin_up_genes.csv"), row.names = FALSE)
write.csv(cin_down_genes, file.path(outdir, "tables", "07_cin_down_genes.csv"), row.names = FALSE)
write.csv(treat_peak_genes, file.path(outdir, "tables", "07_treat_peak_genes.csv"), row.names = FALSE)
write.csv(relapse_specific_genes, file.path(outdir, "tables", "07_relapse_specific_genes.csv"), row.names = FALSE)
write.csv(monotonic_up_genes, file.path(outdir, "tables", "07_monotonic_up_genes.csv"), row.names = FALSE)

############################################################
# 10. WT-based retained trace genes
############################################################

wt_retained_trace_loose <- stage_means %>%
  inner_join(
    res_cin_vs_wt %>% filter(de_label == "UP") %>%
      select(gene_symbol, CIN_vs_WT_log2FC = log2FoldChange, CIN_vs_WT_padj = padj),
    by = "gene_symbol"
  ) %>%
  inner_join(
    res_treat_vs_wt %>% filter(de_label == "UP") %>%
      select(gene_symbol, Treat_vs_WT_log2FC = log2FoldChange, Treat_vs_WT_padj = padj),
    by = "gene_symbol"
  ) %>%
  inner_join(
    res_relapse_vs_wt %>% filter(de_label == "UP") %>%
      select(gene_symbol, Relapse_vs_WT_log2FC = log2FoldChange, Relapse_vs_WT_padj = padj),
    by = "gene_symbol"
  ) %>%
  mutate(
    retained_trace_class = "WT_based_retained_loose"
  ) %>%
  arrange(desc(cin_gain), desc(relapse_gain))

wt_retained_trace_strict <- stage_means %>%
  filter(
    cin_gain > cin_gain_cutoff,
    treat_gain > treat_gain_cutoff,
    relapse_gain > relapse_gain_cutoff,
    Treat >= CIN,
    Relapse >= CIN + relapse_vs_cin_margin,
    retention_vs_treat >= retention_vs_treat_cutoff,
    retention_vs_cin >= retention_vs_cin_cutoff
  ) %>%
  inner_join(
    res_cin_vs_wt %>% filter(de_label == "UP") %>%
      select(gene_symbol, CIN_vs_WT_log2FC = log2FoldChange, CIN_vs_WT_padj = padj),
    by = "gene_symbol"
  ) %>%
  inner_join(
    res_treat_vs_wt %>% filter(de_label == "UP") %>%
      select(gene_symbol, Treat_vs_WT_log2FC = log2FoldChange, Treat_vs_WT_padj = padj),
    by = "gene_symbol"
  ) %>%
  inner_join(
    res_relapse_vs_wt %>% filter(de_label == "UP") %>%
      select(gene_symbol, Relapse_vs_WT_log2FC = log2FoldChange, Relapse_vs_WT_padj = padj),
    by = "gene_symbol"
  ) %>%
  left_join(
    res_treat_vs_cin %>%
      select(gene_symbol, Treat_vs_CIN_log2FC = log2FoldChange, Treat_vs_CIN_padj = padj, Treat_vs_CIN_label = de_label),
    by = "gene_symbol"
  ) %>%
  left_join(
    res_relapse_vs_cin %>%
      select(gene_symbol, Relapse_vs_CIN_log2FC = log2FoldChange, Relapse_vs_CIN_padj = padj, Relapse_vs_CIN_label = de_label),
    by = "gene_symbol"
  ) %>%
  mutate(
    retained_trace_strength = cin_gain + relapse_gain + treat_gain,
    retained_trace_class = case_when(
      retention_vs_treat >= 0.60 & retention_vs_cin >= 1.00 ~ "Strong_retained_trace",
      retention_vs_treat >= 0.40 & retention_vs_cin >= 0.90 ~ "Moderate_retained_trace",
      TRUE ~ "Partial_retained_trace"
    )
  ) %>%
  arrange(desc(retention_vs_cin), desc(relapse_gain), desc(cin_gain))

write.csv(wt_retained_trace_loose,
          file.path(outdir, "tables", "07_WT_based_retained_trace_loose_genes.csv"),
          row.names = FALSE)

write.csv(wt_retained_trace_strict,
          file.path(outdir, "tables", "07_WT_based_retained_trace_strict_genes.csv"),
          row.names = FALSE)

############################################################
# 11. trajectory annotation table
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
  mutate(
    is_cin_up = gene_symbol %in% cin_up_genes$gene_symbol,
    is_treat_peak = gene_symbol %in% treat_peak_genes$gene_symbol,
    is_relapse_specific = gene_symbol %in% relapse_specific_genes$gene_symbol,
    is_monotonic_up = gene_symbol %in% monotonic_up_genes$gene_symbol,
    is_wt_retained_loose = gene_symbol %in% wt_retained_trace_loose$gene_symbol,
    is_wt_retained_strict = gene_symbol %in% wt_retained_trace_strict$gene_symbol,
    trajectory_category = case_when(
      is_relapse_specific ~ "Relapse_specific",
      is_wt_retained_strict ~ "WT_based_retained_trace_strict",
      is_wt_retained_loose ~ "WT_based_retained_trace_loose",
      is_treat_peak ~ "Treat_peak",
      is_monotonic_up ~ "Monotonic_up",
      is_cin_up ~ "CIN_early_up",
      TRUE ~ "Other"
    )
  ) %>%
  arrange(
    desc(is_wt_retained_strict),
    desc(is_relapse_specific),
    desc(is_treat_peak),
    desc(is_monotonic_up),
    desc(Relapse),
    desc(Treat)
  )

write.csv(gene_trajectory_table,
          file.path(outdir, "tables", "07_gene_trajectory_annotation_table.csv"),
          row.names = FALSE)

trajectory_category_count <- gene_trajectory_table %>%
  count(trajectory_category, sort = TRUE)

write.csv(trajectory_category_count,
          file.path(outdir, "tables", "07_gene_trajectory_category_count.csv"),
          row.names = FALSE)

############################################################
# 12. volcano plots
############################################################

make_volcano_plot <- function(res_df, title_text, out_prefix, highlight_genes = character(0)) {
  plot_df <- res_df %>%
    mutate(
      neglog10_padj = -log10(padj),
      neglog10_padj = ifelse(is.infinite(neglog10_padj), NA, neglog10_padj),
      label = ifelse(gene_symbol %in% highlight_genes, gene_symbol, NA)
    )
  
  p <- ggplot(plot_df, aes(x = log2FoldChange, y = neglog10_padj, color = de_label)) +
    geom_point(alpha = 0.8, size = 1.8) +
    scale_color_manual(values = c(UP = "#D73027", DOWN = "#4575B4", NS = "grey70")) +
    geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = 2, color = "grey40") +
    geom_hline(yintercept = -log10(padj_cutoff), linetype = 2, color = "grey40") +
    geom_text_repel(
      data = subset(plot_df, !is.na(label)),
      aes(label = label),
      size = 3,
      max.overlaps = 30
    ) +
    theme_bw(base_size = 13) +
    labs(title = title_text, x = "log2FoldChange", y = "-log10(adjusted p value)", color = NULL)
  
  save_plot_pdf_png(p, out_prefix, width = 8.2, height = 6.0)
}

highlight_cin <- unique(c(head(cin_up_genes$gene_symbol, 10), "FOXP2"))
highlight_treat_wt <- unique(c(head(wt_retained_trace_strict$gene_symbol, 10), "FOXP2"))
highlight_relapse_wt <- unique(c(head(relapse_specific_genes$gene_symbol, 10), head(wt_retained_trace_strict$gene_symbol, 10), "FOXP2"))

make_volcano_plot(res_cin_vs_wt, "CIN vs WT", "07_CIN_vs_WT_volcano", highlight_cin)
make_volcano_plot(res_treat_vs_wt, "Treat vs WT", "07_Treat_vs_WT_volcano", highlight_treat_wt)
make_volcano_plot(res_relapse_vs_wt, "Relapse vs WT", "07_Relapse_vs_WT_volcano", highlight_relapse_wt)

############################################################
# 13. heatmap 注释
############################################################

plot_sample_info <- sample_info %>% arrange(sample_type)
annotation_col <- plot_sample_info %>% select(sample_type) %>% as.data.frame()
rownames(annotation_col) <- plot_sample_info$sample_id

############################################################
# 14. heatmap 函数
############################################################

# 14.1 原始 row-scale sample heatmap
make_sample_heatmap_rowscaled <- function(genes, out_prefix, main_title, rank_df = NULL, rank_col = NULL, n_top = 40) {
  genes <- unique(genes)
  genes <- intersect(genes, rownames(expr_symbol_mat))
  
  if (!is.null(rank_df) && !is.null(rank_col)) {
    rank_df <- rank_df %>%
      filter(gene_symbol %in% genes) %>%
      arrange(desc(.data[[rank_col]]))
    genes <- head(rank_df$gene_symbol, n_top)
  } else {
    genes <- head(genes, n_top)
  }
  
  genes <- intersect(genes, rownames(expr_symbol_mat))
  if (length(genes) < min_genes_for_heatmap) return(NULL)
  
  mat <- expr_symbol_mat[genes, plot_sample_info$sample_id, drop = FALSE]
  
  pdf(file.path(outdir, "plots", paste0(out_prefix, ".pdf")),
      width = max(10, 0.65 * ncol(mat) + 5),
      height = max(6, 0.35 * nrow(mat) + 4))
  pheatmap(
    mat,
    scale = "row",
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    annotation_col = annotation_col,
    border_color = NA,
    fontsize = 11,
    fontsize_row = 9,
    fontsize_col = 10,
    main = main_title
  )
  dev.off()
  
  png(file.path(outdir, "plots", paste0(out_prefix, ".png")),
      width = max(2200, 220 * ncol(mat) + 900),
      height = max(1600, 70 * nrow(mat) + 800),
      res = 220)
  pheatmap(
    mat,
    scale = "row",
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    annotation_col = annotation_col,
    border_color = NA,
    fontsize = 11,
    fontsize_row = 9,
    fontsize_col = 10,
    main = main_title
  )
  dev.off()
}

# 14.2 stage mean row-scale heatmap
make_stage_mean_heatmap_rowscaled <- function(df, out_prefix, main_title, rank_col, n_top = 40) {
  if (nrow(df) < min_genes_for_heatmap) return(NULL)
  
  genes <- df %>%
    arrange(desc(.data[[rank_col]])) %>%
    slice_head(n = n_top) %>%
    pull(gene_symbol) %>%
    unique()
  
  mat <- stage_means %>%
    filter(gene_symbol %in% genes) %>%
    select(gene_symbol, WT, CIN, Treat, Relapse) %>%
    column_to_rownames("gene_symbol") %>%
    as.matrix()
  
  pdf(file.path(outdir, "plots", paste0(out_prefix, ".pdf")),
      width = 6.8, height = max(5.5, 0.28 * nrow(mat) + 2.5))
  pheatmap(
    mat,
    scale = "row",
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    border_color = NA,
    fontsize = 11,
    fontsize_row = 9,
    fontsize_col = 11,
    main = main_title
  )
  dev.off()
  
  png(file.path(outdir, "plots", paste0(out_prefix, ".png")),
      width = 1800, height = max(1400, 55 * nrow(mat) + 500), res = 220)
  pheatmap(
    mat,
    scale = "row",
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    border_color = NA,
    fontsize = 11,
    fontsize_row = 9,
    fontsize_col = 11,
    main = main_title
  )
  dev.off()
}

# 14.3 stage mean WT=0 heatmap
make_stage_mean_heatmap_wt0 <- function(df, out_prefix, main_title, rank_col, n_top = 40) {
  if (nrow(df) < min_genes_for_heatmap) return(NULL)
  
  genes <- df %>%
    arrange(desc(.data[[rank_col]])) %>%
    slice_head(n = n_top) %>%
    pull(gene_symbol) %>%
    unique()
  
  mat <- stage_means_wt0 %>%
    filter(gene_symbol %in% genes) %>%
    select(gene_symbol, WT, CIN, Treat, Relapse) %>%
    column_to_rownames("gene_symbol") %>%
    as.matrix()
  
  bk <- get_symmetric_breaks(mat, n = 101)
  
  pdf(file.path(outdir, "plots", paste0(out_prefix, ".pdf")),
      width = 6.8, height = max(5.5, 0.28 * nrow(mat) + 2.5))
  pheatmap(
    mat,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    border_color = NA,
    fontsize = 11,
    fontsize_row = 9,
    fontsize_col = 11,
    color = colorRampPalette(c("#4575B4", "white", "#D73027"))(100),
    breaks = bk,
    main = main_title
  )
  dev.off()
  
  png(file.path(outdir, "plots", paste0(out_prefix, ".png")),
      width = 1800, height = max(1400, 55 * nrow(mat) + 500), res = 220)
  pheatmap(
    mat,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    border_color = NA,
    fontsize = 11,
    fontsize_row = 9,
    fontsize_col = 11,
    color = colorRampPalette(c("#4575B4", "white", "#D73027"))(100),
    breaks = bk,
    main = main_title
  )
  dev.off()
}

# 14.4 sample-level WT mean=0 heatmap
make_sample_heatmap_wt0 <- function(genes, out_prefix, main_title, rank_df = NULL, rank_col = NULL, n_top = 40) {
  genes <- unique(genes)
  genes <- intersect(genes, rownames(expr_symbol_mat_wt0))
  
  if (!is.null(rank_df) && !is.null(rank_col)) {
    rank_df <- rank_df %>%
      filter(gene_symbol %in% genes) %>%
      arrange(desc(.data[[rank_col]]))
    genes <- head(rank_df$gene_symbol, n_top)
  } else {
    genes <- head(genes, n_top)
  }
  
  genes <- intersect(genes, rownames(expr_symbol_mat_wt0))
  if (length(genes) < min_genes_for_heatmap) return(NULL)
  
  mat <- expr_symbol_mat_wt0[genes, plot_sample_info$sample_id, drop = FALSE]
  bk <- get_symmetric_breaks(mat, n = 101)
  
  pdf(file.path(outdir, "plots", paste0(out_prefix, ".pdf")),
      width = max(10, 0.65 * ncol(mat) + 5),
      height = max(6, 0.35 * nrow(mat) + 4))
  pheatmap(
    mat,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    annotation_col = annotation_col,
    border_color = NA,
    fontsize = 11,
    fontsize_row = 9,
    fontsize_col = 10,
    color = colorRampPalette(c("#4575B4", "white", "#D73027"))(100),
    breaks = bk,
    main = main_title
  )
  dev.off()
  
  png(file.path(outdir, "plots", paste0(out_prefix, ".png")),
      width = max(2200, 220 * ncol(mat) + 900),
      height = max(1600, 70 * nrow(mat) + 800),
      res = 220)
  pheatmap(
    mat,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    annotation_col = annotation_col,
    border_color = NA,
    fontsize = 11,
    fontsize_row = 9,
    fontsize_col = 10,
    color = colorRampPalette(c("#4575B4", "white", "#D73027"))(100),
    breaks = bk,
    main = main_title
  )
  dev.off()
}

############################################################
# 15. retained trace heatmaps
############################################################

make_sample_heatmap_rowscaled(
  wt_retained_trace_strict$gene_symbol,
  "07_WT_based_retained_trace_strict_sample_heatmap_rowscaled",
  "WT-based retained trace genes (sample-level, row-scaled)",
  rank_df = wt_retained_trace_strict,
  rank_col = "retention_vs_cin",
  n_top = top_n_heatmap
)

make_stage_mean_heatmap_rowscaled(
  wt_retained_trace_strict,
  "07_WT_based_retained_trace_strict_stage_mean_heatmap_rowscaled",
  "WT-based retained trace genes (stage mean, row-scaled)",
  rank_col = "retention_vs_cin",
  n_top = top_n_heatmap
)

make_stage_mean_heatmap_wt0(
  wt_retained_trace_strict,
  "07_WT_based_retained_trace_strict_stage_mean_heatmap_WT0",
  "WT-based retained trace genes (stage mean, WT = 0)",
  rank_col = "retention_vs_cin",
  n_top = top_n_heatmap
)

make_sample_heatmap_wt0(
  wt_retained_trace_strict$gene_symbol,
  "07_WT_based_retained_trace_strict_sample_heatmap_WT0",
  "WT-based retained trace genes (sample-level, WT mean = 0)",
  rank_df = wt_retained_trace_strict,
  rank_col = "retention_vs_cin",
  n_top = top_n_heatmap
)

############################################################
# 16. retained trace line plot
############################################################

if (nrow(wt_retained_trace_strict) > 0) {
  top_retained_genes <- wt_retained_trace_strict %>%
    arrange(desc(retention_vs_cin), desc(relapse_gain), desc(cin_gain)) %>%
    slice_head(n = top_n_lineplot) %>%
    pull(gene_symbol)
  
  retained_line_df <- stage_means %>%
    filter(gene_symbol %in% top_retained_genes) %>%
    select(gene_symbol, WT, CIN, Treat, Relapse) %>%
    pivot_longer(cols = c(WT, CIN, Treat, Relapse),
                 names_to = "Stage", values_to = "Expr") %>%
    mutate(Stage = factor(Stage, levels = stage_order))
  
  p_retained_line <- ggplot(retained_line_df,
                            aes(x = Stage, y = Expr, group = gene_symbol)) +
    geom_line(color = "grey60", alpha = 0.45) +
    geom_point(color = "grey50", alpha = 0.55, size = 1.6) +
    stat_summary(aes(group = 1), fun = mean, geom = "line",
                 color = "#D73027", linewidth = 1.4) +
    stat_summary(aes(group = 1), fun = mean, geom = "point",
                 color = "#D73027", size = 2.6) +
    theme_bw(base_size = 13) +
    labs(
      title = "Average trajectory of top WT-based retained trace genes",
      x = NULL,
      y = "Mean vst expression"
    )
  
  save_plot_pdf_png(p_retained_line,
                    "07_WT_based_retained_trace_top_genes_lineplot",
                    width = 6.8, height = 5.2)
}

############################################################
# 17. scatter plots
############################################################

if (nrow(wt_retained_trace_loose) > 0) {
  scatter_df <- wt_retained_trace_loose %>%
    mutate(
      is_strict = gene_symbol %in% wt_retained_trace_strict$gene_symbol,
      label = ifelse(gene_symbol %in% c("FOXP2"), gene_symbol, NA)
    )
  
  p_scatter_treat_relapse <- ggplot(scatter_df,
                                    aes(x = treat_gain, y = relapse_gain, color = is_strict)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey50") +
    geom_abline(slope = 0.5, intercept = 0, linetype = 3, color = "grey60") +
    geom_point(size = 2, alpha = 0.8) +
    geom_text_repel(aes(label = label), na.rm = TRUE, size = 3.5) +
    scale_color_manual(values = c(`TRUE` = "#D73027", `FALSE` = "grey70")) +
    theme_bw(base_size = 13) +
    labs(
      title = "Treat gain vs Relapse gain (WT-referenced)",
      x = "Treat - WT",
      y = "Relapse - WT",
      color = "Strict retained"
    )
  
  save_plot_pdf_png(p_scatter_treat_relapse,
                    "07_Treat_gain_vs_Relapse_gain_scatter",
                    width = 6.5, height = 5.5)
  
  p_scatter_cin_relapse <- ggplot(scatter_df,
                                  aes(x = cin_gain, y = relapse_gain, color = is_strict)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey50") +
    geom_abline(slope = 0.8, intercept = 0, linetype = 3, color = "grey60") +
    geom_point(size = 2, alpha = 0.8) +
    geom_text_repel(aes(label = label), na.rm = TRUE, size = 3.5) +
    scale_color_manual(values = c(`TRUE` = "#D73027", `FALSE` = "grey70")) +
    theme_bw(base_size = 13) +
    labs(
      title = "CIN gain vs Relapse gain (WT-referenced)",
      x = "CIN - WT",
      y = "Relapse - WT",
      color = "Strict retained"
    )
  
  save_plot_pdf_png(p_scatter_cin_relapse,
                    "07_CIN_gain_vs_Relapse_gain_scatter",
                    width = 6.5, height = 5.5)
}

############################################################
# 18. selected genes line plot
############################################################

selected_genes <- unique(c(
  "FOXP2",
  head(wt_retained_trace_strict$gene_symbol, 5),
  head(cin_up_genes$gene_symbol, 3),
  head(relapse_specific_genes$gene_symbol, 3)
))
selected_genes <- intersect(selected_genes, rownames(expr_symbol_mat))

if (length(selected_genes) > 0) {
  selected_long <- expr_symbol_mat[selected_genes, sample_info$sample_id, drop = FALSE] %>%
    as.data.frame() %>%
    rownames_to_column("gene_symbol") %>%
    pivot_longer(cols = -gene_symbol, names_to = "sample_id", values_to = "expr") %>%
    left_join(sample_info, by = "sample_id") %>%
    group_by(gene_symbol, sample_type) %>%
    summarise(mean_expr = mean(expr, na.rm = TRUE), .groups = "drop")
  
  p_sel_line <- ggplot(selected_long,
                       aes(x = sample_type, y = mean_expr, group = gene_symbol, color = gene_symbol)) +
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
  
  save_plot_pdf_png(p_sel_line,
                    "07_selected_gene_trajectories",
                    width = 11, height = 9)
}

############################################################
# 19. FOXP2 analysis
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
  
  write.csv(fox_df,
            file.path(outdir, "tables", "07_FOXP2_expression.csv"),
            row.names = FALSE)
  
  fox_group_summary <- fox_df %>%
    group_by(sample_type) %>%
    summarise(
      mean_expr = mean(FOXP2_expr, na.rm = TRUE),
      sd_expr = sd(FOXP2_expr, na.rm = TRUE),
      n = dplyr::n(),
      .groups = "drop"
    )
  
  write.csv(fox_group_summary,
            file.path(outdir, "tables", "07_FOXP2_group_summary.csv"),
            row.names = FALSE)
  
  fox_stage_row <- stage_means %>%
    filter(gene_symbol == "FOXP2") %>%
    mutate(
      in_wt_retained_loose = gene_symbol %in% wt_retained_trace_loose$gene_symbol,
      in_wt_retained_strict = gene_symbol %in% wt_retained_trace_strict$gene_symbol
    )
  
  write.csv(fox_stage_row,
            file.path(outdir, "tables", "07_FOXP2_stage_profile_and_retained_status.csv"),
            row.names = FALSE)
  
  fox_stage_row_wt0 <- stage_means_wt0 %>%
    filter(gene_symbol == "FOXP2")
  
  write.csv(fox_stage_row_wt0,
            file.path(outdir, "tables", "07_FOXP2_stage_profile_WT0.csv"),
            row.names = FALSE)
  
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
  
  save_plot_pdf_png(p_fox_box,
                    "07_FOXP2_expression_boxplot",
                    width = 6.5, height = 4.8)
  
  fox_stage_long <- stage_means %>%
    filter(gene_symbol == "FOXP2") %>%
    select(gene_symbol, WT, CIN, Treat, Relapse) %>%
    pivot_longer(cols = c(WT, CIN, Treat, Relapse),
                 names_to = "Stage", values_to = "Expr") %>%
    mutate(Stage = factor(Stage, levels = stage_order))
  
  p_fox_line <- ggplot(fox_stage_long, aes(x = Stage, y = Expr, group = 1)) +
    geom_line(color = "#D73027", linewidth = 1.3) +
    geom_point(color = "#D73027", size = 3) +
    theme_bw(base_size = 13) +
    labs(
      title = "FOXP2 stage-mean trajectory",
      x = NULL,
      y = "Mean vst expression"
    )
  
  save_plot_pdf_png(p_fox_line,
                    "07_FOXP2_stage_mean_lineplot",
                    width = 5.5, height = 4.5)
  
  fox_stage_long_wt0 <- stage_means_wt0 %>%
    filter(gene_symbol == "FOXP2") %>%
    select(gene_symbol, WT, CIN, Treat, Relapse) %>%
    pivot_longer(cols = c(WT, CIN, Treat, Relapse),
                 names_to = "Stage", values_to = "Expr") %>%
    mutate(Stage = factor(Stage, levels = stage_order))
  
  p_fox_line_wt0 <- ggplot(fox_stage_long_wt0, aes(x = Stage, y = Expr, group = 1)) +
    geom_hline(yintercept = 0, linetype = 2, color = "grey50") +
    geom_line(color = "#D73027", linewidth = 1.3) +
    geom_point(color = "#D73027", size = 3) +
    theme_bw(base_size = 13) +
    labs(
      title = "FOXP2 stage-mean trajectory (WT = 0)",
      x = NULL,
      y = "Expression relative to WT"
    )
  
  save_plot_pdf_png(p_fox_line_wt0,
                    "07_FOXP2_stage_mean_lineplot_WT0",
                    width = 5.5, height = 4.5)
}

############################################################
# 20. summary interpretation
############################################################

summary_table <- gene_trajectory_table %>%
  mutate(
    interpretation = case_when(
      trajectory_category == "CIN_early_up" ~ "Early increase already present at CIN stage",
      trajectory_category == "Treat_peak" ~ "Induced most strongly at Treat stage",
      trajectory_category == "Relapse_specific" ~ "Specifically elevated in Relapse stage",
      trajectory_category == "Monotonic_up" ~ "Gradually increases from WT to Relapse",
      trajectory_category == "WT_based_retained_trace_loose" ~ "Upregulated from CIN onward and remains above WT through Treat and Relapse",
      trajectory_category == "WT_based_retained_trace_strict" ~ "CIN-initiated WT-referenced transcriptional trace retained through Treat and Relapse",
      TRUE ~ "No simple trajectory label"
    )
  )

write.csv(summary_table,
          file.path(outdir, "tables", "07_gene_trajectory_interpretation_table.csv"),
          row.names = FALSE)

############################################################
# 21. summary count
############################################################

summary_counts <- data.frame(
  set_name = c(
    "cin_up_genes",
    "cin_down_genes",
    "treat_peak_genes",
    "relapse_specific_genes",
    "monotonic_up_genes",
    "wt_retained_trace_loose",
    "wt_retained_trace_strict"
  ),
  n = c(
    nrow(cin_up_genes),
    nrow(cin_down_genes),
    nrow(treat_peak_genes),
    nrow(relapse_specific_genes),
    nrow(monotonic_up_genes),
    nrow(wt_retained_trace_loose),
    nrow(wt_retained_trace_strict)
  )
)

write.csv(summary_counts,
          file.path(outdir, "tables", "07_summary_counts.csv"),
          row.names = FALSE)

############################################################
# 22. sessionInfo
############################################################

writeLines(capture.output(sessionInfo()),
           file.path(outdir, "tables", "07_sessionInfo.txt"))

cat("=========================================\n")
cat("07_U251_4stage_gene_trajectory_and_history_trace_v3_WT0 finished.\n")
cat("FOXP2 status:", foxp2_status, "\n")
cat("Output dir:", outdir, "\n")
cat("=========================================\n")
