############################################################
# 06_U251_4stage_senescence_program_dynamics.R
#
# 目的：
# 基于 WT -> CIN -> Treat -> Relapse 的完整时序，
# 分析 senescence-related gene sets 的动态变化，
# 不做 Treat 内部分层，不做 meta score。
#
# 输入:
# 1) data/processed/rds/dds_251_4groups.rds
# 2) data/processed/gene_annotation.csv
# 3) resource/geneset/geneset.csv
#
# 输出:
# outputs/senescence/251_4stage/
#   - symbol-level vst matrix
#   - geneset match summary
#   - ssGSEA matrix
#   - score long table
#   - group summary
#   - trajectory summary
#   - heatmap / boxplot / lineplot
#   - FOXP2 expression and correlation results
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

if (!requireNamespace("GSVA", quietly = TRUE)) {
  stop("Package 'GSVA' is required. Please install it first.")
}

dir.create("outputs/senescence/251_4stage", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/senescence/251_4stage/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/senescence/251_4stage/plots", showWarnings = FALSE, recursive = TRUE)

############################################################
# 1. 参数
############################################################

dds_file <- "data/processed/rds/dds_251_4groups.rds"
gene_anno_file <- "data/processed/gene_annotation.csv"
geneset_file <- "resource/geneset/geneset.csv"

stage_order <- c("WT", "CIN", "Treat", "Relapse")

target_sets <- c(
  "REACTOME_CELLULAR_SENESCENCE",
  "SAUL_SEN_MAYO",
  "FRIDMAN_SENESCENCE_UP",
  "REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE.RE11",
  "REACTOME_ONCOGENE_INDUCED_SENESCENCE",
  "WP_NAD_METABOLISM_IN_ONCOGENEINDUCED_SENESCENCE_AND_MITOCHONDRIAL_DYSFUNCTIONASSOCIATED_SENESCENCE",
  "FRIDMAN_SENESCENCE_DN"
)

up_sets <- c(
  "REACTOME_CELLULAR_SENESCENCE",
  "SAUL_SEN_MAYO",
  "FRIDMAN_SENESCENCE_UP",
  "REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE.RE11",
  "REACTOME_ONCOGENE_INDUCED_SENESCENCE",
  "WP_NAD_METABOLISM_IN_ONCOGENEINDUCED_SENESCENCE_AND_MITOCHONDRIAL_DYSFUNCTIONASSOCIATED_SENESCENCE"
)

dn_sets <- c("FRIDMAN_SENESCENCE_DN")

############################################################
# 2. 工具函数
############################################################
shorten_geneset_name <- function(x) {
  recode(
    x,
    "REACTOME_CELLULAR_SENESCENCE" = "Cellular_senescence",
    "SAUL_SEN_MAYO" = "SAUL_SEN_MAYO",
    "FRIDMAN_SENESCENCE_UP" = "Fridman_senescence_UP",
    "FRIDMAN_SENESCENCE_DN" = "Fridman_senescence_DN",
    "REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE.RE11" = "DNA_damage_telomere_senescence",
    "REACTOME_ONCOGENE_INDUCED_SENESCENCE" = "Oncogene_induced_senescence",
    "WP_NAD_METABOLISM_IN_ONCOGENEINDUCED_SENESCENCE_AND_MITOCHONDRIAL_DYSFUNCTIONASSOCIATED_SENESCENCE" = "NAD_OIS_MiDAS",
    .default = x
  )
}
wrap_labels <- function(x, width = 24) {
  vapply(x, function(s) paste(strwrap(s, width = width), collapse = "\n"), character(1))
}

safe_cor <- function(x, y, method = "spearman") {
  suppressWarnings(cor(x, y, method = method, use = "pairwise.complete.obs"))
}

safe_cor_test <- function(x, y, method = "spearman") {
  tryCatch(cor.test(x, y, method = method), error = function(e) NULL)
}

classify_geneset_trajectory <- function(wt, cin, treat, relapse, eps = 1e-8) {
  vals <- c(WT = wt, CIN = cin, Treat = treat, Relapse = relapse)
  max_stage <- names(vals)[which.max(vals)]
  min_stage <- names(vals)[which.min(vals)]
  
  increasing <- (wt <= cin + eps) && (cin <= treat + eps) && (treat <= relapse + eps)
  decreasing <- (wt >= cin - eps) && (cin >= treat - eps) && (treat >= relapse - eps)
  
  if (increasing && (relapse > wt + eps)) {
    return("monotonic_up")
  }
  if (decreasing && (wt > relapse + eps)) {
    return("monotonic_down")
  }
  if ((cin > wt + eps) && (treat <= cin + eps) && (relapse <= treat + eps || relapse <= cin + eps)) {
    return("early_increase")
  }
  if ((treat == max(vals)) && (treat > cin + eps) && (treat > wt + eps) && (treat > relapse + eps)) {
    if ((relapse > wt + eps) || (relapse > cin + eps)) {
      return("treat_peak_with_partial_retention")
    } else {
      return("treat_peak")
    }
  }
  if ((relapse == max(vals)) && (relapse > treat + eps) && (relapse > cin + eps) && (relapse > wt + eps)) {
    return("relapse_highest")
  }
  if ((cin > wt + eps) && (treat > cin + eps) && (relapse < treat - eps) && (relapse > wt + eps || relapse > cin + eps)) {
    return("increase_then_partial_fall")
  }
  if ((treat > wt + eps) && (treat > cin + eps) && (relapse > wt + eps) && (relapse > cin + eps) && (relapse < treat - eps)) {
    return("relapse_retained")
  }
  
  return(paste0("other_max_", max_stage, "_min_", min_stage))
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
  "outputs/senescence/251_4stage/tables/06_sample_info.csv",
  row.names = FALSE
)

cat("DDS loaded.\n")
cat("Genes:", nrow(dds), "\n")
cat("Samples:", ncol(dds), "\n")
print(table(dds$sample_type))
cat("\n")

############################################################
# 4. VST 标准化
############################################################

vsd <- vst(dds, blind = FALSE)
vst_mat <- assay(vsd)

cat("VST done.\n
")

############################################################
# 5. gene annotation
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

cat("Gene annotation loaded. symbol column =", symbol_col, "\n
")

############################################################
# 6. 构建 gene symbol 表达矩阵
############################################################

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
  "outputs/senescence/251_4stage/tables/06_vst_symbol_matrix.csv",
  row.names = FALSE
)

cat("Unique gene symbols:", nrow(expr_symbol_mat), "\n
")

############################################################
# 7. 读取 senescence genesets
############################################################

if (!file.exists(geneset_file)) stop("geneset file not found: ", geneset_file)

geneset_raw <- read.csv(
  geneset_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

missing_sets <- setdiff(target_sets, colnames(geneset_raw))
if (length(missing_sets) > 0) {
  cat("Warning: missing gene sets in geneset.csv:\n")
  print(missing_sets)
  cat("\n")
}

available_sets <- intersect(target_sets, colnames(geneset_raw))
if (length(available_sets) == 0) {
  stop("None of target_sets found in geneset.csv")
}

geneset_list <- lapply(available_sets, function(gs) {
  genes <- geneset_raw[[gs]]
  genes <- genes[!is.na(genes)]
  genes <- trimws(genes)
  genes <- genes[genes != ""]
  unique(toupper(genes))
})
names(geneset_list) <- available_sets

geneset_list_filtered <- lapply(geneset_list, function(gs) {
  intersect(gs, rownames(expr_symbol_mat))
})

geneset_info <- data.frame(
  geneset_name = names(geneset_list_filtered),
  original_n = sapply(geneset_list, length),
  matched_n = sapply(geneset_list_filtered, length),
  stringsAsFactors = FALSE
)

write.csv(
  geneset_info,
  "outputs/senescence/251_4stage/tables/06_geneset_match_summary.csv",
  row.names = FALSE
)

geneset_export <- bind_rows(lapply(names(geneset_list_filtered), function(gs) {
  data.frame(
    geneset_name = gs,
    gene_symbol = geneset_list_filtered[[gs]],
    stringsAsFactors = FALSE
  )
}))

write.csv(
  geneset_export,
  "outputs/senescence/251_4stage/tables/06_senescence_geneset_members_matched.csv",
  row.names = FALSE
)

geneset_list_final <- geneset_list_filtered[sapply(geneset_list_filtered, length) >= 5]

if (length(geneset_list_final) == 0) {
  stop("No gene set has >= 5 matched genes.")
}

cat("Gene sets retained for ssGSEA:\n")
print(names(geneset_list_final))
cat("\n")

############################################################
# 8. ssGSEA
############################################################

cat("Running ssGSEA...\n")

if (packageVersion("GSVA") >= "1.50.0") {
  ssgsea_par <- GSVA::ssgseaParam(
    exprData = expr_symbol_mat,
    geneSets = geneset_list_final,
    alpha = 0.25,
    normalize = TRUE
  )
  
  ssgsea_mat <- GSVA::gsva(
    ssgsea_par,
    verbose = FALSE
  )
  
} else {
  ssgsea_mat <- GSVA::gsva(
    expr = expr_symbol_mat,
    gset.idx.list = geneset_list_final,
    method = "ssgsea",
    kcdf = "Gaussian",
    abs.ranking = TRUE,
    ssgsea.norm = TRUE,
    verbose = FALSE
  )
}

write.csv(
  as.data.frame(ssgsea_mat) %>% rownames_to_column("geneset_name"),
  "outputs/senescence/251_4stage/tables/06_senescence_ssgsea_matrix.csv",
  row.names = FALSE
)

############################################################
# 9. 长表与组汇总
############################################################

score_long <- as.data.frame(ssgsea_mat) %>%
  rownames_to_column("geneset_name") %>%
  pivot_longer(
    cols = -geneset_name,
    names_to = "sample_id",
    values_to = "score"
  ) %>%
  left_join(sample_info, by = "sample_id") %>%
  mutate(
    sample_type = factor(sample_type, levels = stage_order),
    set_direction = case_when(
      geneset_name %in% up_sets ~ "UP",
      geneset_name %in% dn_sets ~ "DN",
      TRUE ~ "OTHER"
    )
  )

write.csv(
  score_long,
  "outputs/senescence/251_4stage/tables/06_senescence_score_long.csv",
  row.names = FALSE
)

score_group_summary <- score_long %>%
  group_by(geneset_name, sample_type, set_direction) %>%
  summarise(
    mean_score = mean(score, na.rm = TRUE),
    sd_score = sd(score, na.rm = TRUE),
    median_score = median(score, na.rm = TRUE),
    n = dplyr::n(),
    .groups = "drop"
  )

write.csv(
  score_group_summary,
  "outputs/senescence/251_4stage/tables/06_senescence_score_group_summary.csv",
  row.names = FALSE
)

############################################################
# 10. trajectory summary
############################################################

trajectory_summary <- score_group_summary %>%
  select(geneset_name, sample_type, mean_score, set_direction) %>%
  pivot_wider(names_from = sample_type, values_from = mean_score) %>%
  mutate(
    CIN_minus_WT = CIN - WT,
    Treat_minus_CIN = Treat - CIN,
    Relapse_minus_Treat = Relapse - Treat,
    Relapse_minus_WT = Relapse - WT,
    Treat_minus_WT = Treat - WT,
    Relapse_minus_CIN = Relapse - CIN,
    max_stage = c("WT", "CIN", "Treat", "Relapse")[max.col(cbind(WT, CIN, Treat, Relapse), ties.method = "first")],
    min_stage = c("WT", "CIN", "Treat", "Relapse")[max.col(cbind(-WT, -CIN, -Treat, -Relapse), ties.method = "first")],
    trajectory_class = mapply(
      classify_geneset_trajectory,
      WT, CIN, Treat, Relapse
    )
  ) %>%
  arrange(desc(Treat_minus_WT))

write.csv(
  trajectory_summary,
  "outputs/senescence/251_4stage/tables/06_senescence_trajectory_summary.csv",
  row.names = FALSE
)

trajectory_count <- trajectory_summary %>%
  count(trajectory_class, sort = TRUE)

write.csv(
  trajectory_count,
  "outputs/senescence/251_4stage/tables/06_senescence_trajectory_class_count.csv",
  row.names = FALSE
)

############################################################
# 11. sample-level heatmap
############################################################

heatmap_mat <- ssgsea_mat[, sample_info$sample_id, drop = FALSE]

# 原始名与显示名对照
heatmap_label_map <- data.frame(
  geneset_name = rownames(heatmap_mat),
  geneset_label = shorten_geneset_name(rownames(heatmap_mat)),
  stringsAsFactors = FALSE
)

write.csv(
  heatmap_label_map,
  "outputs/senescence/251_4stage/tables/06_heatmap_geneset_label_map.csv",
  row.names = FALSE
)

rownames(heatmap_mat) <- heatmap_label_map$geneset_label


annotation_col <- data.frame(
  sample_type = sample_info$sample_type
)
rownames(annotation_col) <- sample_info$sample_id

n_sets <- nrow(heatmap_mat)
n_samples <- ncol(heatmap_mat)

pdf(
  "outputs/senescence/251_4stage/plots/06_senescence_ssgsea_heatmap.pdf",
  width = max(12, 0.8 * n_samples + 6),
  height = max(6.5, 0.8 * n_sets + 3.5)
)

pheatmap(
  heatmap_mat,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  scale = "row",
  annotation_col = annotation_col,
  border_color = NA,
  fontsize = 11,
  fontsize_row = 9,
  fontsize_col = 10,
  main = "Senescence-related ssGSEA scores across WT -> CIN -> Treat -> Relapse"
)
dev.off()

png(
  "outputs/senescence/251_4stage/plots/06_senescence_ssgsea_heatmap.png",
  width = max(2600, 220 * n_samples + 1200),
  height = max(1700, 260 * n_sets + 800),
  res = 220
)

pheatmap(
  heatmap_mat,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  scale = "row",
  annotation_col = annotation_col,
  border_color = NA,
  fontsize = 11,
  fontsize_row = 9,
  fontsize_col = 10,
  main = "Senescence-related ssGSEA scores across WT -> CIN -> Treat -> Relapse"
)
dev.off()

############################################################
# 12. geneset boxplot
############################################################

p_box <- ggplot(score_long, aes(x = sample_type, y = score, fill = sample_type)) +
  geom_boxplot(outlier.shape = NA, width = 0.65, alpha = 0.8) +
  geom_jitter(width = 0.12, size = 2, alpha = 0.85) +
  facet_wrap(~ geneset_name, scales = "free_y", ncol = 2) +
  theme_bw(base_size = 13) +
  labs(
    title = "Senescence-related gene-set scores across WT -> CIN -> Treat -> Relapse",
    x = NULL,
    y = "ssGSEA score"
  ) +
  theme(
    strip.text = element_text(size = 10),
    legend.position = "none"
  )

ggsave(
  "outputs/senescence/251_4stage/plots/06_senescence_scores_boxplot.pdf",
  p_box,
  width = 12,
  height = 10,
  limitsize = FALSE
)

ggsave(
  "outputs/senescence/251_4stage/plots/06_senescence_scores_boxplot.png",
  p_box,
  width = 12,
  height = 10,
  dpi = 300,
  limitsize = FALSE
)

############################################################
# 13. geneset mean lineplot
############################################################

p_line_all <- ggplot(
  score_group_summary,
  aes(x = sample_type, y = mean_score, group = geneset_name, color = geneset_name)
) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.8) +
  theme_bw(base_size = 13) +
  labs(
    title = "Senescence-related gene-set dynamics across 4 stages",
    x = NULL,
    y = "Mean ssGSEA score",
    color = "Gene set"
  ) +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.text = element_text(size = 9)
  ) +
  guides(color = guide_legend(ncol = 1, byrow = TRUE))

ggsave(
  "outputs/senescence/251_4stage/plots/06_senescence_scores_group_lineplot.pdf",
  p_line_all,
  width = 12,
  height = 8,
  limitsize = FALSE
)

ggsave(
  "outputs/senescence/251_4stage/plots/06_senescence_scores_group_lineplot.png",
  p_line_all,
  width = 12,
  height = 8,
  dpi = 300,
  limitsize = FALSE
)

p_line_up <- score_group_summary %>%
  filter(set_direction == "UP") %>%
  ggplot(aes(x = sample_type, y = mean_score, group = geneset_name, color = geneset_name)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.8) +
  theme_bw(base_size = 13) +
  labs(
    title = "Senescence UP gene-set dynamics across 4 stages",
    x = NULL,
    y = "Mean ssGSEA score",
    color = "Gene set"
  ) +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.text = element_text(size = 9)
  )

ggsave(
  "outputs/senescence/251_4stage/plots/06_senescence_UP_scores_group_lineplot.pdf",
  p_line_up,
  width = 12,
  height = 7,
  limitsize = FALSE
)

ggsave(
  "outputs/senescence/251_4stage/plots/06_senescence_UP_scores_group_lineplot.png",
  p_line_up,
  width = 12,
  height = 7,
  dpi = 300,
  limitsize = FALSE
)

if (any(score_group_summary$set_direction == "DN")) {
  p_line_dn <- score_group_summary %>%
    filter(set_direction == "DN") %>%
    ggplot(aes(x = sample_type, y = mean_score, group = geneset_name, color = geneset_name)) +
    geom_line(linewidth = 1.1) +
    geom_point(size = 2.8) +
    theme_bw(base_size = 13) +
    labs(
      title = "Senescence DN gene-set dynamics across 4 stages",
      x = NULL,
      y = "Mean ssGSEA score",
      color = "Gene set"
    ) +
    theme(
      legend.position = "bottom"
    )
  
  ggsave(
    "outputs/senescence/251_4stage/plots/06_senescence_DN_scores_group_lineplot.pdf",
    p_line_dn,
    width = 8,
    height = 5.5,
    limitsize = FALSE
  )
  
  ggsave(
    "outputs/senescence/251_4stage/plots/06_senescence_DN_scores_group_lineplot.png",
    p_line_dn,
    width = 8,
    height = 5.5,
    dpi = 300,
    limitsize = FALSE
  )
}

############################################################
# 14. trajectory barplot
############################################################

p_traj_bar <- ggplot(trajectory_count, aes(x = reorder(trajectory_class, n), y = n, fill = trajectory_class)) +
  geom_col(width = 0.75) +
  coord_flip() +
  theme_bw(base_size = 13) +
  labs(
    title = "Trajectory classes of senescence-related gene sets",
    x = NULL,
    y = "Count"
  ) +
  theme(
    legend.position = "none"
  )

ggsave(
  "outputs/senescence/251_4stage/plots/06_senescence_trajectory_class_barplot.pdf",
  p_traj_bar,
  width = 8,
  height = 5.5,
  limitsize = FALSE
)

ggsave(
  "outputs/senescence/251_4stage/plots/06_senescence_trajectory_class_barplot.png",
  p_traj_bar,
  width = 8,
  height = 5.5,
  dpi = 300,
  limitsize = FALSE
)

############################################################
# 15. FOXP2 表达与相关性
############################################################

foxp2_status <- "FOXP2 not found."

if ("FOXP2" %in% rownames(expr_symbol_mat)) {
  foxp2_status <- "FOXP2 found."
  
  foxp2_df <- data.frame(
    sample_id = colnames(expr_symbol_mat),
    FOXP2_expr = as.numeric(expr_symbol_mat["FOXP2", ]),
    stringsAsFactors = FALSE
  ) %>%
    left_join(sample_info, by = "sample_id")
  
  write.csv(
    foxp2_df,
    "outputs/senescence/251_4stage/tables/06_FOXP2_expression.csv",
    row.names = FALSE
  )
  
  fox_group_summary <- foxp2_df %>%
    group_by(sample_type) %>%
    summarise(
      mean_expr = mean(FOXP2_expr, na.rm = TRUE),
      sd_expr = sd(FOXP2_expr, na.rm = TRUE),
      median_expr = median(FOXP2_expr, na.rm = TRUE),
      n = dplyr::n(),
      .groups = "drop"
    ) %>%
    mutate(
      CIN_minus_WT = mean_expr[sample_type == "CIN"] - mean_expr[sample_type == "WT"]
    )
  
  write.csv(
    fox_group_summary,
    "outputs/senescence/251_4stage/tables/06_FOXP2_group_summary.csv",
    row.names = FALSE
  )
  
  p_fox_box <- ggplot(foxp2_df, aes(x = sample_type, y = FOXP2_expr, fill = sample_type)) +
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
    "outputs/senescence/251_4stage/plots/06_FOXP2_expression_boxplot.pdf",
    p_fox_box,
    width = 6.5,
    height = 4.8,
    limitsize = FALSE
  )
  
  ggsave(
    "outputs/senescence/251_4stage/plots/06_FOXP2_expression_boxplot.png",
    p_fox_box,
    width = 6.5,
    height = 4.8,
    dpi = 300,
    limitsize = FALSE
  )
  
  p_fox_line <- foxp2_df %>%
    group_by(sample_type) %>%
    summarise(mean_expr = mean(FOXP2_expr, na.rm = TRUE), .groups = "drop") %>%
    ggplot(aes(x = sample_type, y = mean_expr, group = 1)) +
    geom_line(linewidth = 1.2, color = "#D95F02") +
    geom_point(size = 3, color = "#D95F02") +
    theme_bw(base_size = 13) +
    labs(
      title = "FOXP2 mean expression trajectory",
      x = NULL,
      y = "Mean FOXP2 vst expression"
    )
  
  ggsave(
    "outputs/senescence/251_4stage/plots/06_FOXP2_expression_lineplot.pdf",
    p_fox_line,
    width = 6.2,
    height = 4.6,
    limitsize = FALSE
  )
  
  ggsave(
    "outputs/senescence/251_4stage/plots/06_FOXP2_expression_lineplot.png",
    p_fox_line,
    width = 6.2,
    height = 4.6,
    dpi = 300,
    limitsize = FALSE
  )
  
  # FOXP2 vs geneset correlation across all samples
  foxp2_cor_df <- score_long %>%
    left_join(
      foxp2_df %>% select(sample_id, FOXP2_expr),
      by = "sample_id"
    ) %>%
    group_by(geneset_name) %>%
    summarise(
      pearson_r = safe_cor(FOXP2_expr, score, method = "pearson"),
      spearman_rho = safe_cor(FOXP2_expr, score, method = "spearman"),
      pearson_p = {
        tmp <- safe_cor_test(FOXP2_expr, score, method = "pearson")
        if (is.null(tmp)) NA else tmp$p.value
      },
      spearman_p = {
        tmp <- safe_cor_test(FOXP2_expr, score, method = "spearman")
        if (is.null(tmp)) NA else tmp$p.value
      },
      .groups = "drop"
    ) %>%
    mutate(
      pearson_fdr = p.adjust(pearson_p, method = "BH"),
      spearman_fdr = p.adjust(spearman_p, method = "BH")
    ) %>%
    arrange(desc(spearman_rho))
  
  write.csv(
    foxp2_cor_df,
    "outputs/senescence/251_4stage/tables/06_FOXP2_vs_senescence_scores_correlation.csv",
    row.names = FALSE
  )
  
  # FOXP2 vs stage index
  fox_stage_df <- foxp2_df %>%
    mutate(stage_index = c(1, 2, 3, 4)[match(sample_type, stage_order)])
  
  stage_cor_p <- safe_cor_test(fox_stage_df$stage_index, fox_stage_df$FOXP2_expr, method = "pearson")
  stage_cor_s <- safe_cor_test(fox_stage_df$stage_index, fox_stage_df$FOXP2_expr, method = "spearman")
  
  fox_stage_cor_table <- data.frame(
    metric = c("Pearson", "Spearman"),
    estimate = c(
      ifelse(is.null(stage_cor_p), NA, unname(stage_cor_p$estimate)),
      ifelse(is.null(stage_cor_s), NA, unname(stage_cor_s$estimate))
    ),
    p_value = c(
      ifelse(is.null(stage_cor_p), NA, stage_cor_p$p.value),
      ifelse(is.null(stage_cor_s), NA, stage_cor_s$p.value)
    )
  )
  
  write.csv(
    fox_stage_cor_table,
    "outputs/senescence/251_4stage/tables/06_FOXP2_vs_stage_index_correlation.csv",
    row.names = FALSE
  )
  
  # 每个geneset一张相关图
  for (gs in unique(score_long$geneset_name)) {
    sub_df <- score_long %>%
      filter(geneset_name == gs) %>%
      left_join(
        foxp2_df %>% select(sample_id, FOXP2_expr),
        by = "sample_id"
      )
    
    tmp_p <- safe_cor_test(sub_df$score, sub_df$FOXP2_expr, method = "pearson")
    tmp_s <- safe_cor_test(sub_df$score, sub_df$FOXP2_expr, method = "spearman")
    
    stat_label <- paste0(
      "Pearson r = ", ifelse(is.null(tmp_p), "NA", round(unname(tmp_p$estimate), 3)),
      "\nPearson p = ", ifelse(is.null(tmp_p), "NA", signif(tmp_p$p.value, 3)),
      "\nSpearman rho = ", ifelse(is.null(tmp_s), "NA", round(unname(tmp_s$estimate), 3)),
      "\nSpearman p = ", ifelse(is.null(tmp_s), "NA", signif(tmp_s$p.value, 3))
    )
    
    xr <- range(sub_df$score, na.rm = TRUE)
    yr <- range(sub_df$FOXP2_expr, na.rm = TRUE)
    
    p_tmp <- ggplot(sub_df, aes(x = score, y = FOXP2_expr, color = sample_type)) +
      geom_point(size = 3) +
      geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.8) +
      theme_bw(base_size = 12) +
      labs(
        title = paste0("FOXP2 vs ", gs),
        x = paste0(gs, " ssGSEA score"),
        y = "FOXP2 vst expression",
        color = "Stage"
      ) +
      annotate(
        "text",
        x = xr[1] + 0.02 * diff(xr),
        y = yr[2] - 0.02 * diff(yr),
        label = stat_label,
        hjust = 0,
        vjust = 1,
        size = 3.5
      )
    
    safe_name <- gsub("[^A-Za-z0-9]+", "_", gs)
    
    ggsave(
      file.path("outputs/senescence/251_4stage/plots", paste0("06_FOXP2_vs_", safe_name, ".pdf")),
      p_tmp,
      width = 7.2,
      height = 5.4,
      limitsize = FALSE
    )
    
    ggsave(
      file.path("outputs/senescence/251_4stage/plots", paste0("06_FOXP2_vs_", safe_name, ".png")),
      p_tmp,
      width = 7.2,
      height = 5.4,
      dpi = 300,
      limitsize = FALSE
    )
  }
}

############################################################
# 16. 简洁解释辅助表
############################################################

interpret_df <- trajectory_summary %>%
  mutate(
    interpretation = case_when(
      trajectory_class == "early_increase" ~ "Change appears already at CIN stage",
      trajectory_class == "treat_peak" ~ "Program peaks at Treat and drops afterwards",
      trajectory_class == "treat_peak_with_partial_retention" ~ "Program peaks at Treat and remains partially retained in Relapse",
      trajectory_class == "relapse_retained" ~ "Program is elevated in Treat and partly retained in Relapse",
      trajectory_class == "relapse_highest" ~ "Program reaches maximum in Relapse",
      trajectory_class == "monotonic_up" ~ "Program gradually increases across WT -> CIN -> Treat -> Relapse",
      trajectory_class == "monotonic_down" ~ "Program gradually decreases across WT -> CIN -> Treat -> Relapse",
      trajectory_class == "increase_then_partial_fall" ~ "Program rises before/through Treat and partially falls in Relapse",
      TRUE ~ "Complex or mixed trajectory"
    )
  )

write.csv(
  interpret_df,
  "outputs/senescence/251_4stage/tables/06_senescence_interpretation_table.csv",
  row.names = FALSE
)

############################################################
# 17. sessionInfo
############################################################

writeLines(
  capture.output(sessionInfo()),
  "outputs/senescence/251_4stage/tables/06_sessionInfo.txt"
)

cat("=========================================\n")
cat("06_U251_4stage_senescence_program_dynamics finished.\n")
cat("FOXP2 status:", foxp2_status, "\n")
cat("Output dir: outputs/senescence/251_4stage/\n")
cat("=========================================\n")
