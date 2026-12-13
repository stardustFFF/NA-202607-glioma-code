############################################################
# 07_U251_senescence_history_trace_analysis.R
#
# 目的：
# 1) 定义 Treat 阶段的 senescence-like 峰值基因（treat_peak）
# 2) 定义 Treat 内 senHigh vs senLow 上调基因
# 3) 定义 Relapse 高表达基因（relapse_high）
# 4) 定义“历史痕迹基因”：
#    Treat 升高、Relapse 较 Treat 回落，但 Relapse 仍高于 WT/CIN
# 5) 用 overlap 结构说明：
#    Treat = senescence-like transition
#    Relapse = partial retention + reprogramming
# 6) 用自定义程序面板看 Relapse 的转向：
#    EMT / hypoxia / NF-kB / STAT3 / stemness / E2F-MYC reactivation
#
# 输入:
# 1) data/processed/rds/dds_251_4groups.rds
# 2) data/processed/gene_annotation.csv
# 3) outputs/senescence/251/tables/06_U251_senescence_ssgsea_matrix.csv
#
# 输出目录:
# outputs/senescence/251/history_trace/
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
  library(grid)
})

dir.create("outputs/senescence/251/history_trace", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/senescence/251/history_trace/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/senescence/251/history_trace/plots", showWarnings = FALSE, recursive = TRUE)

############################################################
# 1. 参数
############################################################

dds_file <- "data/processed/rds/dds_251_4groups.rds"
gene_anno_file <- "data/processed/gene_annotation.csv"
ssgsea_file <- "outputs/senescence/251/tables/06_U251_senescence_ssgsea_matrix.csv"

stage_order <- c("WT", "CIN", "Treat", "Relapse")

# 用单个senescence anchor定义 Treat 内 senHigh / senLow
anchor_set <- "REACTOME_CELLULAR_SENESCENCE"

# DE 阈值
padj_cutoff <- 0.05
lfc_cutoff <- 0.58   # ~1.5 fold

# 热图参数
top_n_heatmap <- 40
min_genes_for_heatmap <- 5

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

mean_by_group <- function(mat, sample_info, group_var = "sample_type") {
  out <- data.frame(gene_symbol = rownames(mat), stringsAsFactors = FALSE)
  groups <- unique(as.character(sample_info[[group_var]]))
  for (g in groups) {
    smp <- sample_info$sample_id[sample_info[[group_var]] == g]
    out[[g]] <- rowMeans(mat[, smp, drop = FALSE], na.rm = TRUE)
  }
  out
}

zscore_rows <- function(mat) {
  t(scale(t(mat)))
}

############################################################
# 3. 读取 dds 与样本信息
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
  "outputs/senescence/251/history_trace/tables/07_sample_info.csv",
  row.names = FALSE
)

cat("DDS loaded.\n")
print(table(dds$sample_type))
cat("\n")

############################################################
# 4. vst 与 gene symbol 表达矩阵
############################################################

vsd <- vst(dds, blind = FALSE)
vst_mat <- assay(vsd)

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

expr_df <- as.data.frame(vst_mat) %>%
  rownames_to_column("ensembl_gene_id") %>%
  left_join(
    gene_anno %>% select(ensembl_gene_id, all_of(symbol_col)),
    by = "ensembl_gene_id"
  )

colnames(expr_df)[colnames(expr_df) == symbol_col] <- "gene_symbol"

expr_df <- expr_df %>%
  filter(!is.na(gene_symbol), gene_symbol != "") %>%
  mutate(gene_symbol = toupper(gene_symbol))

expr_symbol_df <- expr_df %>%
  select(gene_symbol, all_of(sample_info$sample_id)) %>%
  as.data.frame()

expr_symbol_mat <- limma::avereps(
  x = as.matrix(expr_symbol_df[, -1, drop = FALSE]),
  ID = expr_symbol_df$gene_symbol
)
expr_symbol_mat <- expr_symbol_mat[, sample_info$sample_id, drop = FALSE]
mode(expr_symbol_mat) <- "numeric"

write.csv(
  as.data.frame(expr_symbol_mat) %>% rownames_to_column("gene_symbol"),
  "outputs/senescence/251/history_trace/tables/07_vst_symbol_matrix.csv",
  row.names = FALSE
)

############################################################
# 5. 读取06的ssGSEA结果，定义 Treat 内 senHigh / senLow
############################################################

if (!file.exists(ssgsea_file)) {
  stop("ssGSEA matrix file not found: ", ssgsea_file)
}

ssgsea_df <- read.csv(ssgsea_file, check.names = FALSE, stringsAsFactors = FALSE)

if (!"geneset_name" %in% colnames(ssgsea_df)) {
  stop("Column 'geneset_name' not found in ssGSEA matrix file")
}
if (!anchor_set %in% ssgsea_df$geneset_name) {
  stop("anchor_set not found in ssGSEA matrix: ", anchor_set)
}

anchor_scores <- ssgsea_df %>%
  filter(geneset_name == anchor_set) %>%
  pivot_longer(
    cols = -geneset_name,
    names_to = "sample_id",
    values_to = "anchor_score"
  ) %>%
  select(sample_id, anchor_score) %>%
  left_join(sample_info, by = "sample_id")

treat_anchor <- anchor_scores %>%
  filter(sample_type == "Treat") %>%
  arrange(anchor_score)

treat_median <- median(treat_anchor$anchor_score, na.rm = TRUE)

treat_anchor <- treat_anchor %>%
  mutate(
    sen_group = ifelse(anchor_score >= treat_median, "senHigh", "senLow"),
    sen_group = factor(sen_group, levels = c("senLow", "senHigh"))
  )

sample_info2 <- sample_info %>%
  left_join(
    treat_anchor %>% select(sample_id, anchor_score, sen_group),
    by = "sample_id"
  )

write.csv(
  treat_anchor,
  "outputs/senescence/251/history_trace/tables/07_Treat_anchor_score_senHigh_senLow.csv",
  row.names = FALSE
)

write.csv(
  sample_info2,
  "outputs/senescence/251/history_trace/tables/07_sample_info_with_anchor_and_sengroup.csv",
  row.names = FALSE
)

p_anchor <- ggplot(
  treat_anchor,
  aes(x = reorder(sample_id, anchor_score), y = anchor_score, fill = sen_group)
) +
  geom_col(width = 0.75) +
  geom_hline(yintercept = treat_median, linetype = 2, color = "black") +
  theme_bw(base_size = 13) +
  labs(
    title = paste0("Treat samples stratified by ", anchor_set),
    x = "Treat samples",
    y = "ssGSEA score"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.title = element_blank()
  )

ggsave(
  "outputs/senescence/251/history_trace/plots/07_Treat_anchor_score_grouping.pdf",
  p_anchor,
  width = 8.5,
  height = 5.2,
  limitsize = FALSE
)

ggsave(
  "outputs/senescence/251/history_trace/plots/07_Treat_anchor_score_grouping.png",
  p_anchor,
  width = 8.5,
  height = 5.2,
  dpi = 300,
  limitsize = FALSE
)

############################################################
# 6. 四阶段 DE 分析
############################################################

dds_stage <- dds
dds_stage$sample_type <- relevel(dds_stage$sample_type, ref = "WT")
design(dds_stage) <- ~ sample_type
dds_stage <- DESeq(dds_stage)

res_treat_vs_wt_raw <- make_res_df(
  dds_stage, c("sample_type", "Treat", "WT"),
  gene_anno, symbol_col, padj_cutoff, lfc_cutoff
)

res_relapse_vs_wt_raw <- make_res_df(
  dds_stage, c("sample_type", "Relapse", "WT"),
  gene_anno, symbol_col, padj_cutoff, lfc_cutoff
)

res_treat_vs_relapse_raw <- make_res_df(
  dds_stage, c("sample_type", "Treat", "Relapse"),
  gene_anno, symbol_col, padj_cutoff, lfc_cutoff
)

res_cin_vs_wt_raw <- make_res_df(
  dds_stage, c("sample_type", "CIN", "WT"),
  gene_anno, symbol_col, padj_cutoff, lfc_cutoff
)

# Relapse vs CIN: 重新设参考或者直接contrast
res_relapse_vs_cin_raw <- make_res_df(
  dds_stage, c("sample_type", "Relapse", "CIN"),
  gene_anno, symbol_col, padj_cutoff, lfc_cutoff
)

# collapse到symbol
res_treat_vs_wt <- collapse_de_to_symbol(res_treat_vs_wt_raw)
res_relapse_vs_wt <- collapse_de_to_symbol(res_relapse_vs_wt_raw)
res_treat_vs_relapse <- collapse_de_to_symbol(res_treat_vs_relapse_raw)
res_cin_vs_wt <- collapse_de_to_symbol(res_cin_vs_wt_raw)
res_relapse_vs_cin <- collapse_de_to_symbol(res_relapse_vs_cin_raw)

write.csv(res_treat_vs_wt_raw,      "outputs/senescence/251/history_trace/tables/07_Treat_vs_WT_raw.csv", row.names = FALSE)
write.csv(res_relapse_vs_wt_raw,    "outputs/senescence/251/history_trace/tables/07_Relapse_vs_WT_raw.csv", row.names = FALSE)
write.csv(res_treat_vs_relapse_raw, "outputs/senescence/251/history_trace/tables/07_Treat_vs_Relapse_raw.csv", row.names = FALSE)
write.csv(res_cin_vs_wt_raw,        "outputs/senescence/251/history_trace/tables/07_CIN_vs_WT_raw.csv", row.names = FALSE)
write.csv(res_relapse_vs_cin_raw,   "outputs/senescence/251/history_trace/tables/07_Relapse_vs_CIN_raw.csv", row.names = FALSE)

write.csv(res_treat_vs_wt,      "outputs/senescence/251/history_trace/tables/07_Treat_vs_WT_symbol.csv", row.names = FALSE)
write.csv(res_relapse_vs_wt,    "outputs/senescence/251/history_trace/tables/07_Relapse_vs_WT_symbol.csv", row.names = FALSE)
write.csv(res_treat_vs_relapse, "outputs/senescence/251/history_trace/tables/07_Treat_vs_Relapse_symbol.csv", row.names = FALSE)
write.csv(res_cin_vs_wt,        "outputs/senescence/251/history_trace/tables/07_CIN_vs_WT_symbol.csv", row.names = FALSE)
write.csv(res_relapse_vs_cin,   "outputs/senescence/251/history_trace/tables/07_Relapse_vs_CIN_symbol.csv", row.names = FALSE)

############################################################
# 7. Treat内部：senHigh vs senLow
############################################################

dds_treat <- dds[, dds$sample_type == "Treat"]
treat_meta <- sample_info2 %>%
  filter(sample_type == "Treat") %>%
  select(sample_id, sen_group)

dds_treat <- dds_treat[, treat_meta$sample_id]
colData(dds_treat)$sen_group <- factor(treat_meta$sen_group, levels = c("senLow", "senHigh"))

design(dds_treat) <- ~ sen_group
dds_treat <- DESeq(dds_treat)

res_senhigh_vs_senlow_raw <- make_res_df(
  dds_treat, c("sen_group", "senHigh", "senLow"),
  gene_anno, symbol_col, padj_cutoff, lfc_cutoff
)

res_senhigh_vs_senlow <- collapse_de_to_symbol(res_senhigh_vs_senlow_raw)

write.csv(
  res_senhigh_vs_senlow_raw,
  "outputs/senescence/251/history_trace/tables/07_Treat_senHigh_vs_senLow_raw.csv",
  row.names = FALSE
)

write.csv(
  res_senhigh_vs_senlow,
  "outputs/senescence/251/history_trace/tables/07_Treat_senHigh_vs_senLow_symbol.csv",
  row.names = FALSE
)

############################################################
# 8. 四阶段均值
############################################################

stage_means <- mean_by_group(expr_symbol_mat, sample_info, "sample_type") %>%
  mutate(
    max_stage = c("WT", "CIN", "Treat", "Relapse")[max.col(cbind(WT, CIN, Treat, Relapse), ties.method = "first")]
  )

write.csv(
  stage_means,
  "outputs/senescence/251/history_trace/tables/07_stage_mean_expression_by_symbol.csv",
  row.names = FALSE
)

############################################################
# 9. 定义关键基因集合
############################################################

# 9.1 Treat peak: Treat最高 + Treat vs WT上调 + Treat vs Relapse上调
treat_peak_genes <- stage_means %>%
  filter(max_stage == "Treat") %>%
  inner_join(
    res_treat_vs_wt %>%
      filter(de_label == "UP") %>%
      select(gene_symbol, log2FoldChange, padj) %>%
      rename(Treat_vs_WT_log2FC = log2FoldChange,
             Treat_vs_WT_padj = padj),
    by = "gene_symbol"
  ) %>%
  inner_join(
    res_treat_vs_relapse %>%
      filter(de_label == "UP") %>%
      select(gene_symbol, log2FoldChange, padj) %>%
      rename(Treat_vs_Relapse_log2FC = log2FoldChange,
             Treat_vs_Relapse_padj = padj),
    by = "gene_symbol"
  ) %>%
  mutate(
    Treat_peak_margin = Treat - pmax(WT, CIN, Relapse)
  ) %>%
  arrange(desc(Treat_peak_margin))

write.csv(
  treat_peak_genes,
  "outputs/senescence/251/history_trace/tables/07_treat_peak_genes.csv",
  row.names = FALSE
)

# 9.2 senHigh_up: Treat内 senHigh > senLow
senhigh_up_genes <- res_senhigh_vs_senlow %>%
  filter(de_label == "UP") %>%
  arrange(desc(log2FoldChange))

write.csv(
  senhigh_up_genes,
  "outputs/senescence/251/history_trace/tables/07_senHigh_up_genes.csv",
  row.names = FALSE
)

# 9.3 relapse_high: Relapse高于WT和CIN
relapse_high_genes <- stage_means %>%
  filter(Relapse > WT, Relapse > CIN) %>%
  inner_join(
    res_relapse_vs_wt %>%
      filter(de_label == "UP") %>%
      select(gene_symbol, log2FoldChange, padj) %>%
      rename(Relapse_vs_WT_log2FC = log2FoldChange,
             Relapse_vs_WT_padj = padj),
    by = "gene_symbol"
  ) %>%
  inner_join(
    res_relapse_vs_cin %>%
      filter(de_label == "UP") %>%
      select(gene_symbol, log2FoldChange, padj) %>%
      rename(Relapse_vs_CIN_log2FC = log2FoldChange,
             Relapse_vs_CIN_padj = padj),
    by = "gene_symbol"
  ) %>%
  arrange(desc(Relapse - pmax(WT, CIN)))

write.csv(
  relapse_high_genes,
  "outputs/senescence/251/history_trace/tables/07_relapse_high_genes.csv",
  row.names = FALSE
)

# 9.4 retained_trace: Treat升高、Relapse较Treat下降、但Relapse仍高于WT/CIN
retained_trace_genes <- stage_means %>%
  filter(Treat > Relapse, Relapse > WT, Relapse > CIN) %>%
  inner_join(
    res_treat_vs_wt %>%
      filter(de_label == "UP") %>%
      select(gene_symbol, log2FoldChange, padj) %>%
      rename(Treat_vs_WT_log2FC = log2FoldChange,
             Treat_vs_WT_padj = padj),
    by = "gene_symbol"
  ) %>%
  inner_join(
    res_treat_vs_relapse %>%
      filter(de_label == "UP") %>%
      select(gene_symbol, log2FoldChange, padj) %>%
      rename(Treat_vs_Relapse_log2FC = log2FoldChange,
             Treat_vs_Relapse_padj = padj),
    by = "gene_symbol"
  ) %>%
  inner_join(
    res_relapse_vs_wt %>%
      filter(de_label == "UP") %>%
      select(gene_symbol, log2FoldChange, padj) %>%
      rename(Relapse_vs_WT_log2FC = log2FoldChange,
             Relapse_vs_WT_padj = padj),
    by = "gene_symbol"
  ) %>%
  inner_join(
    res_relapse_vs_cin %>%
      filter(de_label == "UP") %>%
      select(gene_symbol, log2FoldChange, padj) %>%
      rename(Relapse_vs_CIN_log2FC = log2FoldChange,
             Relapse_vs_CIN_padj = padj),
    by = "gene_symbol"
  ) %>%
  mutate(
    Trace_strength = (Relapse - pmax(WT, CIN)) + (Treat - Relapse)
  ) %>%
  arrange(desc(Trace_strength))

write.csv(
  retained_trace_genes,
  "outputs/senescence/251/history_trace/tables/07_retained_trace_genes.csv",
  row.names = FALSE
)

# 9.5 overlap结构
overlap_treatpeak_senhigh <- intersect(treat_peak_genes$gene_symbol, senhigh_up_genes$gene_symbol)
overlap_treatpeak_relapse <- intersect(treat_peak_genes$gene_symbol, relapse_high_genes$gene_symbol)
overlap_senhigh_relapse <- intersect(senhigh_up_genes$gene_symbol, relapse_high_genes$gene_symbol)
overlap_all3 <- Reduce(intersect, list(
  treat_peak_genes$gene_symbol,
  senhigh_up_genes$gene_symbol,
  relapse_high_genes$gene_symbol
))

overlap_summary <- data.frame(
  set_name = c(
    "treat_peak_genes",
    "senHigh_up_genes",
    "relapse_high_genes",
    "retained_trace_genes",
    "treat_peak ∩ senHigh_up",
    "treat_peak ∩ relapse_high",
    "senHigh_up ∩ relapse_high",
    "treat_peak ∩ senHigh_up ∩ relapse_high"
  ),
  n = c(
    nrow(treat_peak_genes),
    nrow(senhigh_up_genes),
    nrow(relapse_high_genes),
    nrow(retained_trace_genes),
    length(overlap_treatpeak_senhigh),
    length(overlap_treatpeak_relapse),
    length(overlap_senhigh_relapse),
    length(overlap_all3)
  )
)

write.csv(
  overlap_summary,
  "outputs/senescence/251/history_trace/tables/07_overlap_summary.csv",
  row.names = FALSE
)

write.csv(
  data.frame(gene_symbol = overlap_treatpeak_senhigh),
  "outputs/senescence/251/history_trace/tables/07_overlap_treatpeak_senhigh.csv",
  row.names = FALSE
)
write.csv(
  data.frame(gene_symbol = overlap_treatpeak_relapse),
  "outputs/senescence/251/history_trace/tables/07_overlap_treatpeak_relapse.csv",
  row.names = FALSE
)
write.csv(
  data.frame(gene_symbol = overlap_senhigh_relapse),
  "outputs/senescence/251/history_trace/tables/07_overlap_senhigh_relapse.csv",
  row.names = FALSE
)
write.csv(
  data.frame(gene_symbol = overlap_all3),
  "outputs/senescence/251/history_trace/tables/07_overlap_all3.csv",
  row.names = FALSE
)

############################################################
# 10. Treat senHigh vs senLow volcano
############################################################

volcano_df <- res_senhigh_vs_senlow %>%
  mutate(
    neglog10_padj = -log10(padj),
    neglog10_padj = ifelse(is.infinite(neglog10_padj), NA, neglog10_padj),
    label = ifelse(
      gene_symbol %in% head(retained_trace_genes$gene_symbol, 10) |
        gene_symbol %in% head(overlap_all3, 10) |
        gene_symbol == "FOXP2",
      gene_symbol, NA
    )
  )

p_volcano <- ggplot(volcano_df, aes(x = log2FoldChange, y = neglog10_padj, color = de_label)) +
  geom_point(alpha = 0.8, size = 2) +
  scale_color_manual(values = c(UP = "#D73027", DOWN = "#4575B4", NS = "grey70")) +
  geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = 2, color = "grey40") +
  geom_hline(yintercept = -log10(padj_cutoff), linetype = 2, color = "grey40") +
  geom_text(
    data = subset(volcano_df, !is.na(label)),
    aes(label = label),
    size = 3,
    vjust = -0.3,
    check_overlap = TRUE
  ) +
  theme_bw(base_size = 13) +
  labs(
    title = paste0("Treat senHigh vs senLow (anchor: ", anchor_set, ")"),
    x = "log2FC (senHigh vs senLow)",
    y = "-log10(adjusted p value)",
    color = NULL
  )

ggsave(
  "outputs/senescence/251/history_trace/plots/07_Treat_senHigh_vs_senLow_volcano.pdf",
  p_volcano,
  width = 8.5,
  height = 6.2,
  limitsize = FALSE
)

ggsave(
  "outputs/senescence/251/history_trace/plots/07_Treat_senHigh_vs_senLow_volcano.png",
  p_volcano,
  width = 8.5,
  height = 6.2,
  dpi = 300,
  limitsize = FALSE
)

############################################################
# 11. retained_trace 热图
############################################################

retained_heatmap_genes <- retained_trace_genes %>%
  arrange(desc(Trace_strength)) %>%
  slice_head(n = top_n_heatmap) %>%
  pull(gene_symbol) %>%
  intersect(rownames(expr_symbol_mat))

if (length(retained_heatmap_genes) >= min_genes_for_heatmap) {
  plot_sample_info <- sample_info2 %>%
    mutate(
      treat_sen_group = ifelse(sample_type == "Treat", as.character(sen_group), "non-Treat"),
      treat_sen_group = factor(treat_sen_group, levels = c("non-Treat", "senLow", "senHigh"))
    ) %>%
    arrange(sample_type, treat_sen_group)
  
  heatmap_expr <- expr_symbol_mat[retained_heatmap_genes, plot_sample_info$sample_id, drop = FALSE]
  
  annotation_col <- plot_sample_info %>%
    select(sample_type, treat_sen_group) %>%
    as.data.frame()
  rownames(annotation_col) <- plot_sample_info$sample_id
  
  pdf(
    "outputs/senescence/251/history_trace/plots/07_retained_trace_heatmap.pdf",
    width = max(10, 0.6 * ncol(heatmap_expr) + 5),
    height = max(6, 0.35 * nrow(heatmap_expr) + 4)
  )
  pheatmap(
    heatmap_expr,
    scale = "row",
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    annotation_col = annotation_col,
    border_color = NA,
    fontsize = 11,
    fontsize_row = 10,
    fontsize_col = 10,
    main = "Retained senescence-history trace genes"
  )
  dev.off()
  
  png(
    "outputs/senescence/251/history_trace/plots/07_retained_trace_heatmap.png",
    width = max(2200, 220 * ncol(heatmap_expr) + 900),
    height = max(1600, 70 * nrow(heatmap_expr) + 800),
    res = 220
  )
  pheatmap(
    heatmap_expr,
    scale = "row",
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    annotation_col = annotation_col,
    border_color = NA,
    fontsize = 11,
    fontsize_row = 10,
    fontsize_col = 10,
    main = "Retained senescence-history trace genes"
  )
  dev.off()
}

############################################################
# 12. overlap类别总表
############################################################

gene_union <- unique(c(
  treat_peak_genes$gene_symbol,
  senhigh_up_genes$gene_symbol,
  relapse_high_genes$gene_symbol,
  retained_trace_genes$gene_symbol
))

overlap_category_table <- stage_means %>%
  filter(gene_symbol %in% gene_union) %>%
  mutate(
    in_treat_peak = gene_symbol %in% treat_peak_genes$gene_symbol,
    in_senHigh_up = gene_symbol %in% senhigh_up_genes$gene_symbol,
    in_relapse_high = gene_symbol %in% relapse_high_genes$gene_symbol,
    in_retained_trace = gene_symbol %in% retained_trace_genes$gene_symbol,
    overlap_pattern = paste0(
      ifelse(in_treat_peak, "TreatPeak", ""),
      ifelse(in_senHigh_up, ifelse(in_treat_peak, "|", ""), ""),
      ifelse(in_senHigh_up, "SenHigh", ""),
      ifelse(in_relapse_high, ifelse(in_treat_peak | in_senHigh_up, "|", ""), ""),
      ifelse(in_relapse_high, "RelapseHigh", ""),
      ifelse(in_retained_trace, ifelse(in_treat_peak | in_senHigh_up | in_relapse_high, "|", ""), ""),
      ifelse(in_retained_trace, "RetainedTrace", "")
    )
  ) %>%
  arrange(desc(in_retained_trace), desc(in_relapse_high), desc(in_senHigh_up), desc(in_treat_peak))

write.csv(
  overlap_category_table,
  "outputs/senescence/251/history_trace/tables/07_overlap_category_table.csv",
  row.names = FALSE
)

############################################################
# 13. 自定义“转向程序”panel
############################################################

program_panels <- list(
  EMT = c("VIM", "ZEB1", "ZEB2", "SNAI1", "SNAI2", "TWIST1", "FN1", "ITGA5", "CD44", "COL1A1"),
  HYPOXIA = c("HIF1A", "VEGFA", "LDHA", "SLC2A1", "CA9", "BNIP3", "PDK1", "PGK1"),
  NFKB = c("RELA", "NFKB1", "NFKBIA", "CXCL8", "CXCL2", "TNFAIP3", "ICAM1", "BIRC3"),
  STAT3 = c("STAT3", "SOCS3", "IL6", "OSMR", "JAK1", "BCL3", "PIM1"),
  STEMNESS = c("SOX2", "PROM1", "NES", "OLIG2", "POU3F2", "MSI1", "NANOG", "MYC"),
  E2F_MYC_REACTIVATION = c("E2F1", "E2F2", "E2F3", "CCNE1", "MCM2", "MCM4", "PCNA", "MYC", "MKI67", "CDK1")
)

program_score_list <- lapply(names(program_panels), function(prog) {
  genes <- intersect(program_panels[[prog]], rownames(expr_symbol_mat))
  if (length(genes) == 0) return(NULL)
  
  sub_mat <- expr_symbol_mat[genes, , drop = FALSE]
  sub_z <- zscore_rows(sub_mat)
  score <- colMeans(sub_z, na.rm = TRUE)
  
  data.frame(
    sample_id = names(score),
    program = prog,
    score = as.numeric(score),
    matched_n = length(genes),
    stringsAsFactors = FALSE
  )
}) %>%
  bind_rows()

program_score_long <- program_score_list %>%
  left_join(sample_info, by = "sample_id")

write.csv(
  program_score_long,
  "outputs/senescence/251/history_trace/tables/07_transition_program_scores_long.csv",
  row.names = FALSE
)

program_summary <- program_score_long %>%
  group_by(program, sample_type) %>%
  summarise(
    mean_score = mean(score, na.rm = TRUE),
    sd_score = sd(score, na.rm = TRUE),
    matched_n = max(matched_n, na.rm = TRUE),
    n = dplyr::n(),
    .groups = "drop"
  )

write.csv(
  program_summary,
  "outputs/senescence/251/history_trace/tables/07_transition_program_scores_summary.csv",
  row.names = FALSE
)

# 箱线图
p_prog_box <- ggplot(program_score_long, aes(x = sample_type, y = score, fill = sample_type)) +
  geom_boxplot(outlier.shape = NA, width = 0.65, alpha = 0.8) +
  geom_jitter(width = 0.12, size = 2, alpha = 0.85) +
  facet_wrap(~ program, scales = "free_y", ncol = 2) +
  theme_bw(base_size = 13) +
  labs(
    title = "Transition/reprogramming program scores across 4 stages",
    x = NULL,
    y = "Mean row-z score"
  ) +
  theme(
    legend.position = "none"
  )

ggsave(
  "outputs/senescence/251/history_trace/plots/07_transition_program_scores_boxplot.pdf",
  p_prog_box,
  width = 10,
  height = 9,
  limitsize = FALSE
)

ggsave(
  "outputs/senescence/251/history_trace/plots/07_transition_program_scores_boxplot.png",
  p_prog_box,
  width = 10,
  height = 9,
  dpi = 300,
  limitsize = FALSE
)

# group lineplot
p_prog_line <- ggplot(program_summary, aes(x = sample_type, y = mean_score, group = program, color = program)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.8) +
  theme_bw(base_size = 13) +
  labs(
    title = "Transition/reprogramming program trends",
    x = NULL,
    y = "Mean score",
    color = "Program"
  ) +
  theme(
    legend.position = "bottom",
    legend.box = "vertical"
  ) +
  guides(color = guide_legend(ncol = 1, byrow = TRUE))

ggsave(
  "outputs/senescence/251/history_trace/plots/07_transition_program_scores_lineplot.pdf",
  p_prog_line,
  width = 10,
  height = 7,
  limitsize = FALSE
)

ggsave(
  "outputs/senescence/251/history_trace/plots/07_transition_program_scores_lineplot.png",
  p_prog_line,
  width = 10,
  height = 7,
  dpi = 300,
  limitsize = FALSE
)

############################################################
# 14. FOXP2 与 retained trace / relapse history 的关系
############################################################


foxp2_status <- "FOXP2 not found."

if ("FOXP2" %in% rownames(expr_symbol_mat)) {
  foxp2_status <- "FOXP2 found."
  
  fox_df <- data.frame(
    sample_id = colnames(expr_symbol_mat),
    FOXP2_expr = as.numeric(expr_symbol_mat["FOXP2", ]),
    stringsAsFactors = FALSE
  ) %>%
    left_join(sample_info2, by = "sample_id")
  
  write.csv(
    fox_df,
    "outputs/senescence/251/history_trace/tables/07_FOXP2_expression.csv",
    row.names = FALSE
  )
  
  # Treat内：FOXP2 vs anchor
  treat_fox <- fox_df %>%
    filter(sample_type == "Treat") %>%
    select(sample_id, sample_type, FOXP2_expr, anchor_score, sen_group)
  
  if (nrow(treat_fox) >= 3 && "anchor_score" %in% colnames(treat_fox)) {
    cor_p <- safe_cor_test(treat_fox$anchor_score, treat_fox$FOXP2_expr, method = "pearson")
    cor_s <- safe_cor_test(treat_fox$anchor_score, treat_fox$FOXP2_expr, method = "spearman")
    
    cor_label <- paste0(
      "Pearson r = ", ifelse(is.null(cor_p), "NA", round(unname(cor_p$estimate), 3)),
      "\nPearson p = ", ifelse(is.null(cor_p), "NA", safe_p(cor_p$p.value)),
      "\nSpearman rho = ", ifelse(is.null(cor_s), "NA", round(unname(cor_s$estimate), 3)),
      "\nSpearman p = ", ifelse(is.null(cor_s), "NA", safe_p(cor_s$p.value))
    )
    
    xr <- range(treat_fox$anchor_score, na.rm = TRUE)
    yr <- range(treat_fox$FOXP2_expr, na.rm = TRUE)
    
    p_fox_anchor <- ggplot(treat_fox, aes(x = anchor_score, y = FOXP2_expr, color = sen_group)) +
      geom_point(size = 3.2) +
      geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.8) +
      theme_bw(base_size = 13) +
      labs(
        title = paste0("FOXP2 vs ", anchor_set, " in Treat"),
        x = paste0(anchor_set, " ssGSEA score"),
        y = "FOXP2 vst expression",
        color = NULL
      ) +
      annotate(
        "text",
        x = xr[1] + 0.02 * diff(xr),
        y = yr[2] - 0.02 * diff(yr),
        label = cor_label,
        hjust = 0,
        vjust = 1,
        size = 3.5
      )
    
    ggsave(
      "outputs/senescence/251/history_trace/plots/07_FOXP2_vs_anchor_in_Treat.pdf",
      p_fox_anchor,
      width = 7,
      height = 5.3,
      limitsize = FALSE
    )
    
    ggsave(
      "outputs/senescence/251/history_trace/plots/07_FOXP2_vs_anchor_in_Treat.png",
      p_fox_anchor,
      width = 7,
      height = 5.3,
      dpi = 300,
      limitsize = FALSE
    )
  } else {
    cat("Skipping FOXP2 vs anchor plot: anchor_score missing or too few Treat samples.\n")
  }
  
  # FOXP2 与 retained_trace genes 的 Treat内相关性
  retained_union <- retained_trace_genes$gene_symbol
  treat_samples <- sample_info$sample_id[sample_info$sample_type == "Treat"]
  
  if (length(retained_union) > 0) {
    fox_vec <- as.numeric(expr_symbol_mat["FOXP2", treat_samples])
    
    fox_retained_cor <- lapply(intersect(retained_union, rownames(expr_symbol_mat)), function(g) {
      x <- as.numeric(expr_symbol_mat[g, treat_samples])
      ct <- safe_cor_test(x, fox_vec, method = "spearman")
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
      fox_retained_cor,
      "outputs/senescence/251/history_trace/tables/07_FOXP2_vs_retained_trace_genes_in_Treat.csv",
      row.names = FALSE
    )
  }
}


############################################################
# 15. 历史痕迹解释总表
############################################################

history_summary_table <- stage_means %>%
  select(gene_symbol, WT, CIN, Treat, Relapse, max_stage) %>%
  left_join(
    res_treat_vs_wt %>%
      select(gene_symbol, log2FoldChange, padj, de_label) %>%
      rename(Treat_vs_WT_log2FC = log2FoldChange,
             Treat_vs_WT_padj = padj,
             Treat_vs_WT_label = de_label),
    by = "gene_symbol"
  ) %>%
  left_join(
    res_treat_vs_relapse %>%
      select(gene_symbol, log2FoldChange, padj, de_label) %>%
      rename(Treat_vs_Relapse_log2FC = log2FoldChange,
             Treat_vs_Relapse_padj = padj,
             Treat_vs_Relapse_label = de_label),
    by = "gene_symbol"
  ) %>%
  left_join(
    res_relapse_vs_wt %>%
      select(gene_symbol, log2FoldChange, padj, de_label) %>%
      rename(Relapse_vs_WT_log2FC = log2FoldChange,
             Relapse_vs_WT_padj = padj,
             Relapse_vs_WT_label = de_label),
    by = "gene_symbol"
  ) %>%
  left_join(
    res_relapse_vs_cin %>%
      select(gene_symbol, log2FoldChange, padj, de_label) %>%
      rename(Relapse_vs_CIN_log2FC = log2FoldChange,
             Relapse_vs_CIN_padj = padj,
             Relapse_vs_CIN_label = de_label),
    by = "gene_symbol"
  ) %>%
  mutate(
    is_treat_peak = gene_symbol %in% treat_peak_genes$gene_symbol,
    is_senHigh_up = gene_symbol %in% senhigh_up_genes$gene_symbol,
    is_relapse_high = gene_symbol %in% relapse_high_genes$gene_symbol,
    is_retained_trace = gene_symbol %in% retained_trace_genes$gene_symbol
  ) %>%
  arrange(desc(is_retained_trace), desc(is_relapse_high), desc(is_senHigh_up), desc(is_treat_peak),
          desc(Relapse), desc(Treat))

write.csv(
  history_summary_table,
  "outputs/senescence/251/history_trace/tables/07_history_summary_table.csv",
  row.names = FALSE
)

############################################################
# 16. sessionInfo
############################################################

writeLines(
  capture.output(sessionInfo()),
  "outputs/senescence/251/history_trace/tables/07_sessionInfo.txt"
)

cat("=========================================\n")
cat("07_U251_senescence_history_trace_analysis finished.\n")
cat("Anchor set:", anchor_set, "\n")
cat("FOXP2 status:", foxp2_status, "\n")
cat("Output dir: outputs/senescence/251/history_trace/\n")
cat("=========================================\n")
