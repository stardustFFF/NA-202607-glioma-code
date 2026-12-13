############################################################
# 08_U251_4stage_transition_program_summary.R
#
# 目的：
# 作为 06 + 07 的整合总结层，
# 基于 WT -> CIN -> Treat -> Relapse 的完整时序，
# 评估 transition / reprogramming related programs 的动态变化，
# 并整合 retained trace 与 relapse-specific signatures。
#
# 不做 Treat 内部分层，不做 senHigh/senLow。
#
# 输入:
# 1) outputs/senescence/251_4stage/tables/06_vst_symbol_matrix.csv
# 2) outputs/senescence/251_4stage_gene_trace/tables/07_retained_trace_genes.csv
# 3) outputs/senescence/251_4stage_gene_trace/tables/07_relapse_specific_genes.csv
# 4) outputs/senescence/251_4stage_gene_trace/tables/07_treat_peak_genes.csv
# 5) outputs/senescence/251_4stage_gene_trace/tables/07_cin_up_genes.csv
# 6) data/processed/rds/dds_251_4groups.rds
#
# 输出:
# outputs/senescence/251_4stage_transition_summary/
############################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
})

dir.create("outputs/senescence/251_4stage_transition_summary", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/senescence/251_4stage_transition_summary/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/senescence/251_4stage_transition_summary/plots", showWarnings = FALSE, recursive = TRUE)

############################################################
# 1. 参数
############################################################

dds_file <- "data/processed/rds/dds_251_4groups.rds"
vst_symbol_file <- "outputs/senescence/251_4stage/tables/06_vst_symbol_matrix.csv"

retained_trace_file <- "outputs/senescence/251_4stage_gene_trace/tables/07_retained_trace_genes.csv"
relapse_specific_file <- "outputs/senescence/251_4stage_gene_trace/tables/07_relapse_specific_genes.csv"
treat_peak_file <- "outputs/senescence/251_4stage_gene_trace/tables/07_treat_peak_genes.csv"
cin_up_file <- "outputs/senescence/251_4stage_gene_trace/tables/07_cin_up_genes.csv"

stage_order <- c("WT", "CIN", "Treat", "Relapse")

min_signature_gene_n <- 5
top_n_signature_heatmap <- 40

############################################################
# 2. 工具函数
############################################################
wrap_labels <- function(x, width = 24) {
  vapply(x, function(s) paste(strwrap(s, width = width), collapse = "\n"), character(1))
}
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
zscore_rows <- function(mat) {
  t(scale(t(mat)))
}

safe_cor <- function(x, y, method = "spearman") {
  suppressWarnings(cor(x, y, method = method, use = "pairwise.complete.obs"))
}

safe_cor_test <- function(x, y, method = "spearman") {
  tryCatch(cor.test(x, y, method = method), error = function(e) NULL)
}

make_program_score <- function(expr_mat, gene_vec) {
  gene_vec <- intersect(unique(gene_vec), rownames(expr_mat))
  if (length(gene_vec) == 0) return(NULL)
  sub_mat <- expr_mat[gene_vec, , drop = FALSE]
  sub_z <- zscore_rows(sub_mat)
  score <- colMeans(sub_z, na.rm = TRUE)
  list(score = score, genes = gene_vec)
}

make_boxplot <- function(df, title_text, out_prefix) {
  p <- ggplot(df, aes(x = sample_type, y = score, fill = sample_type)) +
    geom_boxplot(outlier.shape = NA, width = 0.65, alpha = 0.8) +
    geom_jitter(width = 0.12, size = 2, alpha = 0.85) +
    facet_wrap(~ signature, scales = "free_y", ncol = 2) +
    theme_bw(base_size = 13) +
    labs(
      title = title_text,
      x = NULL,
      y = "Mean row-z score"
    ) +
    theme(
      legend.position = "none",
      strip.text = element_text(size = 10)
    )
  
  ggsave(
    file.path("outputs/senescence/251_4stage_transition_summary/plots", paste0(out_prefix, ".pdf")),
    p,
    width = 10,
    height = 8.5,
    limitsize = FALSE
  )
  
  ggsave(
    file.path("outputs/senescence/251_4stage_transition_summary/plots", paste0(out_prefix, ".png")),
    p,
    width = 10,
    height = 8.5,
    dpi = 300,
    limitsize = FALSE
  )
}

make_lineplot <- function(df, title_text, out_prefix) {
  p <- ggplot(df, aes(x = sample_type, y = mean_score, group = signature, color = signature)) +
    geom_line(linewidth = 1.1) +
    geom_point(size = 2.8) +
    theme_bw(base_size = 13) +
    labs(
      title = title_text,
      x = NULL,
      y = "Mean score",
      color = NULL
    ) +
    theme(
      legend.position = "bottom",
      legend.box = "vertical",
      legend.text = element_text(size = 9)
    ) +
    guides(color = guide_legend(ncol = 1, byrow = TRUE))
  
  ggsave(
    file.path("outputs/senescence/251_4stage_transition_summary/plots", paste0(out_prefix, ".pdf")),
    p,
    width = 11,
    height = 7,
    limitsize = FALSE
  )
  
  ggsave(
    file.path("outputs/senescence/251_4stage_transition_summary/plots", paste0(out_prefix, ".png")),
    p,
    width = 11,
    height = 7,
    dpi = 300,
    limitsize = FALSE
  )
}

############################################################
# 3. 样本信息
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
  "outputs/senescence/251_4stage_transition_summary/tables/08_sample_info.csv",
  row.names = FALSE
)

############################################################
# 4. 读取 symbol-level vst 矩阵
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

expr_symbol_df <- expr_symbol_df %>%
  distinct(gene_symbol, .keep_all = TRUE)

rownames(expr_symbol_df) <- expr_symbol_df$gene_symbol
expr_symbol_mat <- as.matrix(expr_symbol_df[, sample_info$sample_id, drop = FALSE])
mode(expr_symbol_mat) <- "numeric"

write.csv(
  as.data.frame(expr_symbol_mat) %>% rownames_to_column("gene_symbol"),
  "outputs/senescence/251_4stage_transition_summary/tables/08_vst_symbol_matrix_used.csv",
  row.names = FALSE
)

############################################################
# 5. 读取 07 定义的关键 signature genes
############################################################

read_gene_set_file <- function(file_path, name_for_msg) {
  if (!file.exists(file_path)) stop(name_for_msg, " file not found: ", file_path)
  df <- read.csv(file_path, check.names = FALSE, stringsAsFactors = FALSE)
  if (!"gene_symbol" %in% colnames(df)) {
    stop("Column 'gene_symbol' not found in: ", file_path)
  }
  unique(toupper(df$gene_symbol))
}

retained_trace_genes <- read_gene_set_file(retained_trace_file, "retained_trace")
relapse_specific_genes <- read_gene_set_file(relapse_specific_file, "relapse_specific")
treat_peak_genes <- read_gene_set_file(treat_peak_file, "treat_peak")
cin_up_genes <- read_gene_set_file(cin_up_file, "cin_up")

signature_info <- data.frame(
  signature = c("Retained_trace", "Relapse_specific", "Treat_peak", "CIN_up"),
  input_n = c(
    length(retained_trace_genes),
    length(relapse_specific_genes),
    length(treat_peak_genes),
    length(cin_up_genes)
  ),
  matched_n = c(
    length(intersect(retained_trace_genes, rownames(expr_symbol_mat))),
    length(intersect(relapse_specific_genes, rownames(expr_symbol_mat))),
    length(intersect(treat_peak_genes, rownames(expr_symbol_mat))),
    length(intersect(cin_up_genes, rownames(expr_symbol_mat)))
  )
)

write.csv(
  signature_info,
  "outputs/senescence/251_4stage_transition_summary/tables/08_signature_match_summary.csv",
  row.names = FALSE
)

############################################################
# 6. 定义 transition / reprogramming programs
############################################################

program_panels <- list(
  EMT = c("VIM", "ZEB1", "ZEB2", "SNAI1", "SNAI2", "TWIST1", "FN1", "ITGA5", "CD44", "COL1A1"),
  HYPOXIA = c("HIF1A", "VEGFA", "LDHA", "SLC2A1", "CA9", "BNIP3", "PDK1", "PGK1"),
  NFKB = c("RELA", "NFKB1", "NFKBIA", "CXCL8", "CXCL2", "TNFAIP3", "ICAM1", "BIRC3"),
  STAT3 = c("STAT3", "SOCS3", "IL6", "OSMR", "JAK1", "BCL3", "PIM1"),
  STEMNESS = c("SOX2", "PROM1", "NES", "OLIG2", "POU3F2", "MSI1", "NANOG", "MYC"),
  E2F_MYC_REACTIVATION = c("E2F1", "E2F2", "E2F3", "CCNE1", "MCM2", "MCM4", "PCNA", "MYC", "MKI67", "CDK1"),
  DNA_DAMAGE_REPAIR = c("GADD45A", "CDKN1A", "DDB2", "RAD51", "BRCA1", "BRCA2", "CHEK1", "CHEK2", "ATM", "ATR"),
  INFLAMMATORY_SASP_LIKE = c("IL6", "CXCL8", "CXCL1", "CCL2", "TNFAIP3", "ICAM1", "MMP1", "MMP3", "SERPINE1"),
  QUIESCENCE_CELL_CYCLE_EXIT = c("CDKN1A", "CDKN2A", "RB1", "BTG2", "TGFB1", "FOXO3", "GAS1", "HES1")
)

program_match_info <- bind_rows(lapply(names(program_panels), function(pn) {
  genes_in <- unique(program_panels[[pn]])
  genes_match <- intersect(genes_in, rownames(expr_symbol_mat))
  data.frame(
    signature = pn,
    input_n = length(genes_in),
    matched_n = length(genes_match),
    stringsAsFactors = FALSE
  )
}))

write.csv(
  program_match_info,
  "outputs/senescence/251_4stage_transition_summary/tables/08_transition_program_match_summary.csv",
  row.names = FALSE
)

############################################################
# 7. 计算 transition program scores
############################################################

program_score_list <- lapply(names(program_panels), function(prog) {
  tmp <- make_program_score(expr_symbol_mat, program_panels[[prog]])
  if (is.null(tmp)) return(NULL)
  data.frame(
    sample_id = names(tmp$score),
    signature = prog,
    score = as.numeric(tmp$score),
    matched_n = length(tmp$genes),
    stringsAsFactors = FALSE
  )
}) %>%
  bind_rows()

program_score_long <- program_score_list %>%
  left_join(sample_info, by = "sample_id") %>%
  mutate(signature_type = "Transition_program")

write.csv(
  program_score_long,
  "outputs/senescence/251_4stage_transition_summary/tables/08_transition_program_scores_long.csv",
  row.names = FALSE
)

program_score_summary <- program_score_long %>%
  group_by(signature, sample_type, signature_type) %>%
  summarise(
    mean_score = mean(score, na.rm = TRUE),
    sd_score = sd(score, na.rm = TRUE),
    median_score = median(score, na.rm = TRUE),
    matched_n = max(matched_n, na.rm = TRUE),
    n = dplyr::n(),
    .groups = "drop"
  ) %>%
  mutate(
    CIN_minus_WT = mean_score[match(signature, signature)][sample_type == "CIN"][match(signature, signature[sample_type == "CIN"])] -
      mean_score[match(signature, signature)][sample_type == "WT"][match(signature, signature[sample_type == "WT"])]
  )

write.csv(
  program_score_summary,
  "outputs/senescence/251_4stage_transition_summary/tables/08_transition_program_scores_summary.csv",
  row.names = FALSE
)

############################################################
# 8. 计算 07 derived signatures 的 sample score
############################################################

signature_panels <- list(
  CIN_up_signature = cin_up_genes,
  Treat_peak_signature = treat_peak_genes,
  Retained_trace_signature = retained_trace_genes,
  Relapse_specific_signature = relapse_specific_genes
)

signature_score_list <- lapply(names(signature_panels), function(sig) {
  genes_use <- signature_panels[[sig]]
  genes_use <- intersect(genes_use, rownames(expr_symbol_mat))
  if (length(genes_use) < min_signature_gene_n) return(NULL)
  
  tmp <- make_program_score(expr_symbol_mat, genes_use)
  data.frame(
    sample_id = names(tmp$score),
    signature = sig,
    score = as.numeric(tmp$score),
    matched_n = length(tmp$genes),
    stringsAsFactors = FALSE
  )
}) %>%
  bind_rows()

signature_score_long <- signature_score_list %>%
  left_join(sample_info, by = "sample_id") %>%
  mutate(signature_type = "Trajectory_signature")

write.csv(
  signature_score_long,
  "outputs/senescence/251_4stage_transition_summary/tables/08_trajectory_signature_scores_long.csv",
  row.names = FALSE
)

signature_score_summary <- signature_score_long %>%
  group_by(signature, sample_type, signature_type) %>%
  summarise(
    mean_score = mean(score, na.rm = TRUE),
    sd_score = sd(score, na.rm = TRUE),
    median_score = median(score, na.rm = TRUE),
    matched_n = max(matched_n, na.rm = TRUE),
    n = dplyr::n(),
    .groups = "drop"
  )

write.csv(
  signature_score_summary,
  "outputs/senescence/251_4stage_transition_summary/tables/08_trajectory_signature_scores_summary.csv",
  row.names = FALSE
)

############################################################
# 9. 合并所有 summary score
############################################################

all_score_long <- bind_rows(
  program_score_long,
  signature_score_long
)

all_score_summary <- bind_rows(
  program_score_summary %>% select(signature, sample_type, signature_type, mean_score, sd_score, median_score, matched_n, n),
  signature_score_summary %>% select(signature, sample_type, signature_type, mean_score, sd_score, median_score, matched_n, n)
)

write.csv(
  all_score_long,
  "outputs/senescence/251_4stage_transition_summary/tables/08_all_scores_long.csv",
  row.names = FALSE
)

write.csv(
  all_score_summary,
  "outputs/senescence/251_4stage_transition_summary/tables/08_all_scores_summary.csv",
  row.names = FALSE
)

############################################################
# 10. trajectory signature 图
############################################################

if (nrow(signature_score_long) > 0) {
  make_boxplot(
    signature_score_long,
    "Trajectory-derived signatures across WT -> CIN -> Treat -> Relapse",
    "08_trajectory_signature_scores_boxplot"
  )
  
  make_lineplot(
    signature_score_summary,
    "Trajectory-derived signature dynamics across 4 stages",
    "08_trajectory_signature_scores_lineplot"
  )
}

############################################################
# 11. transition program 图
############################################################

if (nrow(program_score_long) > 0) {
  make_boxplot(
    program_score_long,
    "Transition / reprogramming program scores across WT -> CIN -> Treat -> Relapse",
    "08_transition_program_scores_boxplot"
  )
  
  make_lineplot(
    program_score_summary,
    "Transition / reprogramming program dynamics across 4 stages",
    "08_transition_program_scores_lineplot"
  )
}

############################################################
# 12. transition program summary heatmap
############################################################

if (nrow(program_score_summary) > 0) {
  heatmap_df <- program_score_summary %>%
    select(signature, sample_type, mean_score) %>%
    pivot_wider(names_from = sample_type, values_from = mean_score)
  
  heatmap_mat <- as.matrix(heatmap_df[, stage_order, drop = FALSE])
  prog_label_map <- data.frame(
    signature = heatmap_df$signature,
    signature_label = c(
      "EMT",
      "Hypoxia",
      "NF-kB",
      "STAT3",
      "Stemness",
      "E2F_MYC_reactivation",
      "DNA_damage_repair",
      "Inflammatory_SASP_like",
      "Quiescence_cell_cycle_exit"
    )[match(
      heatmap_df$signature,
      c(
        "EMT", "HYPOXIA", "NFKB", "STAT3", "STEMNESS",
        "E2F_MYC_REACTIVATION", "DNA_DAMAGE_REPAIR",
        "INFLAMMATORY_SASP_LIKE", "QUIESCENCE_CELL_CYCLE_EXIT"
      )
    )],
    stringsAsFactors = FALSE
  )
  
  prog_label_map$signature_label[is.na(prog_label_map$signature_label)] <- prog_label_map$signature[is.na(prog_label_map$signature_label)]
  
  write.csv(
    prog_label_map,
    "outputs/senescence/251_4stage_transition_summary/tables/08_transition_program_label_map.csv",
    row.names = FALSE
  )
  
  rownames(heatmap_mat) <- prog_label_map$signature_label
  
  
  pdf(
    "outputs/senescence/251_4stage_transition_summary/plots/08_transition_program_summary_heatmap.pdf",
    width = 8.5,
    height = 6.5
  )
  pheatmap(
    heatmap_mat,
    scale = "row",
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    border_color = NA,
    fontsize = 11,
    fontsize_row = 9,
    fontsize_col = 10,
    main = "Transition / reprogramming program dynamics"
  )
  
  dev.off()
  
  png(
    "outputs/senescence/251_4stage_transition_summary/plots/08_transition_program_summary_heatmap.png",
    width = 1800,
    height = 1400,
    res = 220
  )
  pheatmap(
    heatmap_mat,
    scale = "row",
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    border_color = NA,
    fontsize = 11,
    fontsize_row = 9,
    fontsize_col = 10,
    main = "Transition / reprogramming program dynamics"
  )
  dev.off()
}

############################################################
# 13. trajectory-derived signature heatmap
############################################################

if (nrow(signature_score_summary) > 0) {
  sig_heatmap_df <- signature_score_summary %>%
    select(signature, sample_type, mean_score) %>%
    pivot_wider(names_from = sample_type, values_from = mean_score)
  
  sig_heatmap_mat <- as.matrix(sig_heatmap_df[, stage_order, drop = FALSE])
  sig_label_map <- data.frame(
    signature = sig_heatmap_df$signature,
    signature_label = recode(
      sig_heatmap_df$signature,
      "CIN_up_signature" = "CIN_up",
      "Treat_peak_signature" = "Treat_peak",
      "Retained_trace_signature" = "Retained_trace",
      "Relapse_specific_signature" = "Relapse_specific",
      .default = sig_heatmap_df$signature
    ),
    stringsAsFactors = FALSE
  )
  
  write.csv(
    sig_label_map,
    "outputs/senescence/251_4stage_transition_summary/tables/08_trajectory_signature_label_map.csv",
    row.names = FALSE
  )
  
  rownames(sig_heatmap_mat) <- sig_label_map$signature_label
  
  pdf(
    "outputs/senescence/251_4stage_transition_summary/plots/08_trajectory_signature_summary_heatmap.pdf",
    width = 7.5,
    height = 5.5
  )
  pheatmap(
    sig_heatmap_mat,
    scale = "row",
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    border_color = NA,
    fontsize = 11,
    fontsize_row = 10,
    fontsize_col = 10,
    main = "Trajectory-derived signature dynamics"
  )
  dev.off()
  
  png(
    "outputs/senescence/251_4stage_transition_summary/plots/08_trajectory_signature_summary_heatmap.png",
    width = 1600,
    height = 1200,
    res = 220
  )
  pheatmap(
    sig_heatmap_mat,
    scale = "row",
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    border_color = NA,
    fontsize = 11,
    fontsize_row = 10,
    fontsize_col = 10,
    main = "Trajectory-derived signature dynamics"
  )
  dev.off()
}

############################################################
# 14. retained trace / relapse specific top gene heatmap
############################################################

rank_and_subset <- function(gene_vec, n_top = 40) {
  gene_vec <- intersect(unique(gene_vec), rownames(expr_symbol_mat))
  head(gene_vec, n_top)
}

retained_top <- rank_and_subset(retained_trace_genes, top_n_signature_heatmap)
relapse_top <- rank_and_subset(relapse_specific_genes, top_n_signature_heatmap)

plot_sample_info <- sample_info %>%
  arrange(sample_type)

annotation_col <- plot_sample_info %>%
  select(sample_type) %>%
  as.data.frame()
rownames(annotation_col) <- plot_sample_info$sample_id

if (length(retained_top) >= min_signature_gene_n) {
  mat_ret <- expr_symbol_mat[retained_top, plot_sample_info$sample_id, drop = FALSE]
  
  pdf(
    "outputs/senescence/251_4stage_transition_summary/plots/08_retained_trace_topgenes_heatmap.pdf",
    width = max(10, 0.65 * ncol(mat_ret) + 5),
    height = max(6, 0.35 * nrow(mat_ret) + 4)
  )
  pheatmap(
    mat_ret,
    scale = "row",
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    annotation_col = annotation_col,
    border_color = NA,
    fontsize = 11,
    fontsize_row = 9.5,
    fontsize_col = 10,
    main = "Top retained-trace genes"
  )
  dev.off()
}

if (length(relapse_top) >= min_signature_gene_n) {
  mat_rel <- expr_symbol_mat[relapse_top, plot_sample_info$sample_id, drop = FALSE]
  
  pdf(
    "outputs/senescence/251_4stage_transition_summary/plots/08_relapse_specific_topgenes_heatmap.pdf",
    width = max(10, 0.65 * ncol(mat_rel) + 5),
    height = max(6, 0.35 * nrow(mat_rel) + 4)
  )
  pheatmap(
    mat_rel,
    scale = "row",
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    annotation_col = annotation_col,
    border_color = NA,
    fontsize = 11,
    fontsize_row = 9.5,
    fontsize_col = 10,
    main = "Top relapse-specific genes"
  )
  dev.off()
}

############################################################
# 15. FOXP2 与 programs / signatures 的关系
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
    "outputs/senescence/251_4stage_transition_summary/tables/08_FOXP2_expression.csv",
    row.names = FALSE
  )
  
  fox_cor_df <- all_score_long %>%
    left_join(
      fox_df %>% select(sample_id, FOXP2_expr),
      by = "sample_id"
    ) %>%
    group_by(signature, signature_type) %>%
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
    fox_cor_df,
    "outputs/senescence/251_4stage_transition_summary/tables/08_FOXP2_vs_all_signatures_correlation.csv",
    row.names = FALSE
  )
  
  # 画 FOXP2 vs retained / relapse-specific / selected programs
  selected_to_plot <- c(
    "Retained_trace_signature",
    "Relapse_specific_signature",
    "Treat_peak_signature",
    "CIN_up_signature",
    "EMT",
    "HYPOXIA",
    "NFKB",
    "STAT3",
    "STEMNESS",
    "E2F_MYC_REACTIVATION"
  )
  
  selected_to_plot <- intersect(selected_to_plot, unique(all_score_long$signature))
  
  for (sig in selected_to_plot) {
    sub_df <- all_score_long %>%
      filter(signature == sig) %>%
      left_join(fox_df %>% select(sample_id, FOXP2_expr), by = "sample_id")
    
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
        title = paste0("FOXP2 vs ", sig),
        x = paste0(sig, " score"),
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
    
    safe_name <- gsub("[^A-Za-z0-9]+", "_", sig)
    
    ggsave(
      file.path("outputs/senescence/251_4stage_transition_summary/plots", paste0("08_FOXP2_vs_", safe_name, ".pdf")),
      p_tmp,
      width = 7.2,
      height = 5.4,
      limitsize = FALSE
    )
    
    ggsave(
      file.path("outputs/senescence/251_4stage_transition_summary/plots", paste0("08_FOXP2_vs_", safe_name, ".png")),
      p_tmp,
      width = 7.2,
      height = 5.4,
      dpi = 300,
      limitsize = FALSE
    )
  }
}

############################################################
# 16. 最终 narrative summary table
############################################################

# transition program summary reshape
prog_wide <- NULL
if (nrow(program_score_summary) > 0) {
  prog_wide <- program_score_summary %>%
    select(signature, sample_type, mean_score) %>%
    pivot_wider(names_from = sample_type, values_from = mean_score) %>%
    mutate(
      CIN_minus_WT = CIN - WT,
      Treat_minus_CIN = Treat - CIN,
      Relapse_minus_Treat = Relapse - Treat,
      Relapse_minus_WT = Relapse - WT,
      max_stage = c("WT", "CIN", "Treat", "Relapse")[max.col(cbind(WT, CIN, Treat, Relapse), ties.method = "first")]
    )
}

sig_wide <- NULL
if (nrow(signature_score_summary) > 0) {
  sig_wide <- signature_score_summary %>%
    select(signature, sample_type, mean_score) %>%
    pivot_wider(names_from = sample_type, values_from = mean_score) %>%
    mutate(
      CIN_minus_WT = CIN - WT,
      Treat_minus_CIN = Treat - CIN,
      Relapse_minus_Treat = Relapse - Treat,
      Relapse_minus_WT = Relapse - WT,
      max_stage = c("WT", "CIN", "Treat", "Relapse")[max.col(cbind(WT, CIN, Treat, Relapse), ties.method = "first")]
    )
}

final_narrative_summary <- bind_rows(
  if (!is.null(sig_wide)) {
    sig_wide %>%
      mutate(
        summary_type = "Trajectory_signature",
        interpretation = case_when(
          signature == "CIN_up_signature" ~ "Captures early transcriptional shift already emerging at CIN stage",
          signature == "Treat_peak_signature" ~ "Captures genes induced maximally at Treat stage",
          signature == "Retained_trace_signature" ~ "Captures historical trace retained from Treat into Relapse",
          signature == "Relapse_specific_signature" ~ "Captures relapse-acquired transcriptional program",
          TRUE ~ "Trajectory-derived signature"
        )
      )
  },
  if (!is.null(prog_wide)) {
    prog_wide %>%
      mutate(
        summary_type = "Transition_program",
        interpretation = case_when(
          max_stage == "CIN" ~ "Program is already prominent at CIN stage",
          max_stage == "Treat" ~ "Program is strongest at Treat stage",
          max_stage == "Relapse" ~ "Program is most prominent in Relapse stage",
          TRUE ~ "Program shows stage-associated variation"
        )
      )
  }
)

write.csv(
  final_narrative_summary,
  "outputs/senescence/251_4stage_transition_summary/tables/08_final_narrative_summary.csv",
  row.names = FALSE
)

############################################################
# 17. 建议写作用 summary text
############################################################

summary_lines <- c(
  "Suggested narrative framework:",
  "1) WT represents the original baseline state.",
  "2) CIN already shows an early transcriptional shift away from WT.",
  "3) Treat exhibits a strong induced transitional state, including senescence-associated components.",
  "4) Relapse is not simply equivalent to Treat, nor does it return to WT.",
  "5) Instead, Relapse retains part of the Treat-associated historical trace while acquiring additional reprogramming programs.",
  "6) Transition programs such as EMT, hypoxia, NF-kB, STAT3, stemness, or E2F/MYC reactivation can be used to describe the relapse-associated state.",
  paste0("FOXP2 status: ", foxp2_status)
)

writeLines(
  summary_lines,
  "outputs/senescence/251_4stage_transition_summary/tables/08_suggested_narrative.txt"
)

############################################################
# 18. sessionInfo
############################################################

writeLines(
  capture.output(sessionInfo()),
  "outputs/senescence/251_4stage_transition_summary/tables/08_sessionInfo.txt"
)

cat("=========================================\n")
cat("08_U251_4stage_transition_program_summary finished.\n")
cat("FOXP2 status:", foxp2_status, "\n")
cat("Output dir: outputs/senescence/251_4stage_transition_summary/\n")
cat("=========================================\n")
