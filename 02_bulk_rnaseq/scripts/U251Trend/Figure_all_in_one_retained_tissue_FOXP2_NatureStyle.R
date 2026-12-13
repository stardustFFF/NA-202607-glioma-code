############################################################
# Figure_all_in_one_retained_tissue_FOXP2_NatureStyle.R
############################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readxl)
  library(stringr)
  library(patchwork)
  library(pheatmap)
  library(cowplot)
  library(tibble)
  library(ggrepel)
  library(scales)
  library(grid)
  library(gridExtra)
})

setwd("R:/BulkSeq")

############################################################
# 1. 文件路径
############################################################

retained_file <- "outputs/senescence/251_4stage_gene_trace_v3_WT0/tables/07_WT_based_retained_trace_strict_genes.csv"
tissue_deg_file <- "R:/TissueBulk/DiffGenes/WT_High_vs_WT_Low.diffGenes.xlsx"

outdir <- "outputs/senescence/251_4stage_gene_trace_v3_WT0_all_in_one_nature_style"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

############################################################
# 2. 参数
############################################################

padj_cutoff <- 0.05
pvalue_cutoff <- 0.05
lfc_cutoff <- 0.58
highlight_gene <- "FOXP2"

heatmap_top_n <- 36
priority_top_n <- 20
evidence_top_n <- 15
volcano_label_n <- 12

############################################################
# 3. Nature/Cell 风格主题与颜色
############################################################

col_main_blue   <- "#4C78A8"
col_light_blue  <- "#AFCBE3"
col_main_red    <- "#C43C39"
col_light_red   <- "#E9B4B1"
col_orange      <- "#E39C37"
col_grey        <- "#BDBDBD"
col_dark        <- "#222222"
col_bg          <- "white"

theme_pub <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      panel.border = element_rect(color = "black", linewidth = 0.6),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold"),
      axis.title = element_text(color = "black"),
      axis.text = element_text(color = "black"),
      plot.title = element_text(face = "bold", hjust = 0, size = base_size + 1),
      legend.title = element_text(face = "bold"),
      legend.key = element_blank(),
      plot.background = element_rect(fill = "white", color = NA)
    )
}

############################################################
# 4. 工具函数
############################################################

standardize_gene_col <- function(df) {
  cn <- colnames(df)
  candidate_cols <- c(
    "gene_symbol", "gene", "Gene", "SYMBOL", "symbol",
    "GeneSymbol", "external_gene_name", "gene_name"
  )
  hit <- candidate_cols[candidate_cols %in% cn][1]
  if (is.na(hit)) stop("无法识别 gene symbol 列。")
  df %>%
    rename(gene_symbol = all_of(hit)) %>%
    mutate(gene_symbol = toupper(trimws(as.character(gene_symbol))))
}

standardize_lfc_col <- function(df) {
  cn <- colnames(df)
  candidate_cols <- c("log2FoldChange", "logFC", "avg_log2FC", "avg_logFC", "FoldChange", "LFC")
  hit <- candidate_cols[candidate_cols %in% cn][1]
  if (is.na(hit)) stop("无法识别 tissue logFC/log2FC 列。")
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
  if (all(is.na(x))) return(rep(0, length(x)))
  s <- sd(x, na.rm = TRUE)
  if (!is.finite(s) || s == 0) return(rep(0, length(x)))
  (x - mean(x, na.rm = TRUE)) / s
}

neglog10_safe <- function(x) {
  out <- suppressWarnings(-log10(x))
  out[is.infinite(out)] <- NA
  out
}

############################################################
# 5. 读取 retained
############################################################

retained_df <- read.csv(retained_file, check.names = FALSE, stringsAsFactors = FALSE) %>%
  standardize_gene_col() %>%
  distinct(gene_symbol, .keep_all = TRUE)

for (cc in c("WT", "CIN", "Treat", "Relapse")) {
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

############################################################
# 6. 读取 tissue DEG
############################################################

tissue_df <- read_excel(tissue_deg_file) %>%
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
    neglog10_tissue_pvalue = neglog10_safe(tissue_pvalue),
    neglog10_tissue_padj = neglog10_safe(tissue_padj)
  )

############################################################
# 7. 整合优先级
############################################################

builtin_tf <- c(
  "FOXP2","SOX2","MYC","TP53","STAT3","FOS","JUN","EGR1","KLF4","NFIA","NFIB",
  "TEAD1","TEAD2","TEAD3","TEAD4","SMAD3","SMAD4","RUNX1","RUNX2","BCL6","TCF4"
)

tf_df <- data.frame(
  gene_symbol = toupper(builtin_tf),
  is_builtin_TF = TRUE,
  stringsAsFactors = FALSE
)

priority_df <- retained_df %>%
  left_join(
    tissue_df %>%
      select(
        gene_symbol,
        tissue_log2FC, tissue_pvalue, tissue_padj,
        reported_sig, tf_family,
        tissue_sig_strict, tissue_sig_nominal, tissue_sig_reported,
        tissue_support_any, neglog10_tissue_pvalue, neglog10_tissue_padj
      ),
    by = "gene_symbol"
  ) %>%
  left_join(tf_df, by = "gene_symbol") %>%
  mutate(
    is_builtin_TF = ifelse(is.na(is_builtin_TF), FALSE, is_builtin_TF),
    is_tissue_TF = !is.na(tf_family) & tf_family != "",
    is_TF = is_builtin_TF | is_tissue_TF,
    in_tissue_table = !is.na(tissue_log2FC) | !is.na(tissue_pvalue) | !is.na(tissue_padj),
    
    direction_consistent_up_any =
      tissue_support_any &
      ((reported_sig == "up") | (!is.na(tissue_log2FC) & tissue_log2FC > 0)) &
      cin_gain > 0 & relapse_gain > 0,
    
    direction_consistent_up_strict =
      tissue_sig_strict &
      !is.na(tissue_log2FC) & tissue_log2FC > 0 &
      cin_gain > 0 & relapse_gain > 0
  ) %>%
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
      ifelse(direction_consistent_up_any, 2, 0) +
      ifelse(is_TF, 1, 0),
    
    priority_score =
      1.0 * z_cin_gain +
      1.0 * z_treat_gain +
      1.2 * z_relapse_gain +
      0.6 * z_retention_vs_treat +
      0.6 * z_retention_vs_cin +
      1.2 * ifelse(is.na(z_tissue_log2FC), 0, z_tissue_log2FC) +
      1.0 * ifelse(is.na(z_neglog10_tissue_pvalue), 0, z_neglog10_tissue_pvalue) +
      0.6 * ifelse(is.na(z_neglog10_tissue_padj), 0, z_neglog10_tissue_padj) +
      2.0 * ifelse(direction_consistent_up_any, 1, 0) +
      0.8 * ifelse(direction_consistent_up_strict, 1, 0) +
      0.8 * ifelse(is_TF, 1, 0)
  ) %>%
  arrange(desc(priority_score), desc(support_score), desc(relapse_gain)) %>%
  mutate(
    priority_rank = row_number(),
    foxp2_flag = ifelse(gene_symbol == highlight_gene, "FOXP2", "Other")
  )

write.csv(priority_df,
          file.path(outdir, "all_in_one_priority_table.csv"),
          row.names = FALSE)

############################################################
# 8. Panel A：workflow
############################################################

workflow_boxes <- data.frame(
  x = c(1.0, 1.0, 2.7, 4.3),
  y = c(2.6, 1.4, 2.0, 2.0),
  label = c(
    "Four-stage bulk RNA-seq
WT → CIN → Treat → Relapse",
    "Tissue senescence DEG
WT_High vs WT_Low",
    "Integrated retained–tissue
prioritization",
    "Top convergent
candidate"
  ),
  fill = c("#EAF2FA", "#FAF2E8", "#F2EEF9", "#F9E9E8")
)

arrow_df <- data.frame(
  x = c(1.55, 1.55, 3.25),
  y = c(2.6, 1.4, 2.0),
  xend = c(2.15, 2.15, 3.85),
  yend = c(2.2, 1.8, 2.0)
)

pA <- ggplot() +
  geom_rect(
    data = workflow_boxes,
    aes(xmin = x - 0.55, xmax = x + 0.55, ymin = y - 0.36, ymax = y + 0.36, fill = fill),
    color = "black", linewidth = 0.4
  ) +
  scale_fill_identity() +
  geom_segment(
    data = arrow_df,
    aes(x = x, y = y, xend = xend, yend = yend),
    arrow = arrow(length = unit(0.16, "cm")),
    linewidth = 0.55,
    color = col_dark
  ) +
  geom_text(
    data = workflow_boxes,
    aes(x = x, y = y, label = label),
    size = 3.2, lineheight = 0.95
  ) +
  annotate("text", x = 4.3, y = 1.42, label = highlight_gene,
           color = col_main_red, fontface = "bold", size = 4.2) +
  coord_cartesian(xlim = c(0.3, 4.9), ylim = c(0.7, 3.2), clip = "off") +
  theme_void() +
  labs(title = "A") +
  theme(
    plot.title = element_text(face = "bold", size = 13, hjust = 0)
  )

############################################################
# 9. Panel B：retained heatmap
############################################################

heatmap_n <- min(heatmap_top_n, nrow(priority_df))
heatmap_genes <- priority_df %>%
  arrange(desc(priority_score)) %>%
  slice_head(n = heatmap_n) %>%
  pull(gene_symbol)

if (!(highlight_gene %in% heatmap_genes) && highlight_gene %in% priority_df$gene_symbol) {
  heatmap_genes <- unique(c(highlight_gene, heatmap_genes))
  heatmap_genes <- heatmap_genes[seq_len(min(length(heatmap_genes), heatmap_top_n))]
}

heatmap_df <- retained_df %>%
  filter(gene_symbol %in% heatmap_genes) %>%
  distinct(gene_symbol, .keep_all = TRUE) %>%
  mutate(order_idx = match(gene_symbol, heatmap_genes)) %>%
  arrange(order_idx) %>%
  select(gene_symbol, WT, CIN, Treat, Relapse)

heatmap_mat <- heatmap_df %>%
  column_to_rownames("gene_symbol") %>%
  as.matrix()

heatmap_mat_z <- t(apply(heatmap_mat, 1, zscore_safe))
colnames(heatmap_mat_z) <- c("WT", "CIN", "Treat", "Relapse")

ann_col <- data.frame(
  Gene = ifelse(colnames(t(heatmap_mat_z)) == highlight_gene, "FOXP2", "Other")
)
rownames(ann_col) <- colnames(t(heatmap_mat_z))

ph <- pheatmap(
  t(heatmap_mat_z),
  cluster_rows = FALSE,
  cluster_cols = TRUE,
  color = colorRampPalette(c("#3B6FB6", "white", "#B9382F"))(100),
  border_color = NA,
  fontsize_row = 11,
  fontsize_col = 8.5,
  angle_col = 90,
  silent = TRUE
)

pB <- ggdraw() +
  draw_grob(ph$gtable, x = 0, y = 0, width = 1, height = 1) +
  draw_label("B", x = 0.01, y = 0.99, hjust = 0, vjust = 1, fontface = "bold", size = 13) +
  draw_label("WT-based retained trace genes", x = 0.09, y = 0.99, hjust = 0, vjust = 1, size = 11.5)

############################################################
# 10. Panel C：candidate narrowing
############################################################

narrow_df <- data.frame(
  step = factor(
    c("Retained", "In tissue table", "Tissue-supported", "Consistent UP"),
    levels = c("Retained", "In tissue table", "Tissue-supported", "Consistent UP")
  ),
  n = c(
    nrow(retained_df),
    sum(priority_df$in_tissue_table, na.rm = TRUE),
    sum(priority_df$tissue_support_any, na.rm = TRUE),
    sum(priority_df$direction_consistent_up_any, na.rm = TRUE)
  )
)

pC <- ggplot(narrow_df, aes(x = step, y = n)) +
  geom_col(width = 0.68, fill = c(col_light_blue, "#D8E6F2", "#F2D3A2", col_main_red)) +
  geom_text(aes(label = n), vjust = -0.35, size = 4, fontface = "bold") +
  labs(title = "C", x = NULL, y = "Gene count") +
  theme_pub(11) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    axis.text.x = element_text(angle = 20, hjust = 1)
  ) +
  expand_limits(y = max(narrow_df$n) * 1.15)

############################################################
# 11. Panel D：priority barplot
############################################################

bar_n <- min(priority_top_n, nrow(priority_df))
bar_df <- priority_df %>%
  slice_head(n = bar_n) %>%
  mutate(
    gene_symbol_plot = factor(gene_symbol, levels = rev(gene_symbol)),
    fill_group = ifelse(gene_symbol == highlight_gene, "FOXP2", "Other")
  )

pD <- ggplot(bar_df, aes(x = gene_symbol_plot, y = priority_score, fill = fill_group)) +
  geom_col(width = 0.72) +
  coord_flip() +
  scale_fill_manual(values = c("FOXP2" = col_main_red, "Other" = col_main_blue)) +
  geom_text(
    aes(label = ifelse(is_TF, "TF", "")),
    hjust = -0.18, size = 3.0
  ) +
  labs(title = "D", x = NULL, y = "Priority score") +
  theme_pub(11) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    legend.position = "none",
    axis.text.y = element_text(size = 9),
    panel.grid.major.y = element_blank()
  ) +
  expand_limits(y = max(bar_df$priority_score, na.rm = TRUE) * 1.12)

############################################################
# 12. Panel E：tissue volcano
############################################################

volcano_df <- tissue_df %>%
  mutate(
    in_retained = gene_symbol %in% retained_df$gene_symbol,
    in_overlap = gene_symbol %in% priority_df$gene_symbol[priority_df$tissue_support_any],
    in_consistent = gene_symbol %in% priority_df$gene_symbol[priority_df$direction_consistent_up_any],
    color_group = case_when(
      gene_symbol == highlight_gene ~ "FOXP2",
      in_consistent ~ "Consistent overlap",
      in_overlap ~ "Retained+tissue overlap",
      tissue_sig_strict ~ "Tissue strict DEG",
      tissue_sig_nominal | tissue_sig_reported ~ "Tissue nominal/reported",
      TRUE ~ "NS"
    ),
    label = case_when(
      gene_symbol == highlight_gene ~ gene_symbol,
      gene_symbol %in% head(priority_df$gene_symbol[priority_df$direction_consistent_up_any], volcano_label_n) ~ gene_symbol,
      TRUE ~ NA_character_
    )
  )

pE <- ggplot(volcano_df, aes(x = tissue_log2FC, y = neglog10_tissue_pvalue, color = color_group)) +
  geom_point(alpha = 0.85, size = 1.4) +
  geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = 2, linewidth = 0.4, color = "grey45") +
  geom_hline(yintercept = -log10(pvalue_cutoff), linetype = 2, linewidth = 0.4, color = "grey45") +
  ggrepel::geom_text_repel(
    data = subset(volcano_df, !is.na(label)),
    aes(label = label),
    size = 2.8,
    box.padding = 0.25,
    point.padding = 0.15,
    max.overlaps = 40,
    segment.color = "grey50"
  ) +
  scale_color_manual(values = c(
    "FOXP2" = col_main_red,
    "Consistent overlap" = col_orange,
    "Retained+tissue overlap" = "#F2C572",
    "Tissue strict DEG" = col_main_blue,
    "Tissue nominal/reported" = col_light_blue,
    "NS" = "grey82"
  )) +
  labs(title = "E", x = "Tissue log2FC", y = "-log10(p value)", color = NULL) +
  theme_pub(11) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    legend.position = "right",
    legend.text = element_text(size = 8.5)
  )

############################################################
# 13. Panel F：evidence heatmap
############################################################

evidence_n <- min(evidence_top_n, nrow(priority_df))
evidence_genes <- priority_df %>%
  slice_head(n = evidence_n) %>%
  pull(gene_symbol)

if (!(highlight_gene %in% evidence_genes) && highlight_gene %in% priority_df$gene_symbol) {
  evidence_genes <- unique(c(highlight_gene, evidence_genes))
  evidence_genes <- evidence_genes[seq_len(min(length(evidence_genes), evidence_top_n))]
}

evidence_df <- priority_df %>%
  filter(gene_symbol %in% evidence_genes) %>%
  distinct(gene_symbol, .keep_all = TRUE) %>%
  mutate(
    neglog10_tissue_pvalue = ifelse(is.na(neglog10_tissue_pvalue), 0, neglog10_tissue_pvalue)
  ) %>%
  select(
    gene_symbol,
    cin_gain, treat_gain, relapse_gain,
    tissue_log2FC, neglog10_tissue_pvalue,
    support_score, priority_score
  )

evidence_mat <- evidence_df %>%
  column_to_rownames("gene_symbol") %>%
  as.matrix()

evidence_mat_z <- apply(evidence_mat, 2, zscore_safe)

evidence_plot_df <- as.data.frame(evidence_mat_z) %>%
  rownames_to_column("gene_symbol") %>%
  pivot_longer(-gene_symbol, names_to = "feature", values_to = "value") %>%
  mutate(
    gene_symbol = factor(gene_symbol, levels = rev(evidence_df$gene_symbol)),
    feature = factor(feature, levels = colnames(evidence_mat))
  )

y_lv <- levels(evidence_plot_df$gene_symbol)
y_cols <- ifelse(y_lv == highlight_gene, col_main_red, "black")
y_faces <- ifelse(y_lv == highlight_gene, "bold", "plain")

pF <- ggplot(evidence_plot_df, aes(x = feature, y = gene_symbol, fill = value)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "white",
    high = "#B9382F",
    midpoint = 0,
    name = "Z-score"
  ) +
  labs(title = "F", x = NULL, y = NULL) +
  theme_pub(11) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    axis.text.x = element_text(angle = 35, hjust = 1),
    axis.text.y = element_text(color = y_cols, face = y_faces),
    panel.grid = element_blank()
  )

############################################################
# 14. 合并版式
############################################################

# 第一行：A + B
# 第二行：C + D
# 第三行：E + F

row1 <- pA + pB + plot_layout(widths = c(0.95, 2.1))
row2 <- pC + pD + plot_layout(widths = c(1.0, 1.35))
row3 <- pE + pF + plot_layout(widths = c(1.35, 1.0))

final_plot <- row1 / row2 / row3 +
  plot_layout(heights = c(1.0, 1.0, 1.15)) +
  plot_annotation(
    title = "Integrated retained-to-tissue prioritization identifies FOXP2 as a convergent candidate",
    theme = theme(
      plot.title = element_text(face = "bold", size = 15, hjust = 0.5)
    )
  )

############################################################
# 15. 保存
############################################################

ggsave(
  file.path(outdir, "Figure_all_in_one_retained_tissue_FOXP2_NatureStyle.pdf"),
  final_plot,
  width = 18,
  height = 14,
  limitsize = FALSE
)

ggsave(
  file.path(outdir, "Figure_all_in_one_retained_tissue_FOXP2_NatureStyle.png"),
  final_plot,
  width = 18,
  height = 14,
  dpi = 300,
  limitsize = FALSE
)

############################################################
# 16. 输出摘要
############################################################

summary_table <- data.frame(
  metric = c(
    "retained_total",
    "in_tissue_table",
    "tissue_supported_overlap",
    "consistent_up_overlap",
    "FOXP2_priority_rank"
  ),
  value = c(
    nrow(retained_df),
    sum(priority_df$in_tissue_table, na.rm = TRUE),
    sum(priority_df$tissue_support_any, na.rm = TRUE),
    sum(priority_df$direction_consistent_up_any, na.rm = TRUE),
    ifelse(any(priority_df$gene_symbol == highlight_gene),
           priority_df$priority_rank[priority_df$gene_symbol == highlight_gene][1], NA)
  )
)

write.csv(summary_table,
          file.path(outdir, "Figure_summary_table.csv"),
          row.names = FALSE)

cat("====================================================\n")
cat("Nature/Cell style all-in-one figure finished.\n")
cat("Output dir: ", outdir, "\n", sep = "")
cat("====================================================\n")
