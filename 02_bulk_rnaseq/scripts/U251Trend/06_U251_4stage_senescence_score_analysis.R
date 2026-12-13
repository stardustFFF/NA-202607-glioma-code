
############################################################
# 06_U251_4stage_senescence_score_analysis.R
# 基于 dds_251_4groups.rds 和 resource/geneset/geneset.csv
# 做 U251 四阶段 senescence score 分析
#
# 主线: WT -> CIN -> Treat -> Relapse
#
# 输入:
# 1) data/processed/rds/dds_251_4groups.rds
# 2) data/processed/gene_annotation.csv
# 3) resource/geneset/geneset.csv
#
# 输出:
# 1) 整理后的 senescence gene set 列表
# 2) ssGSEA score 矩阵
# 3) score 长表和 group summary
# 4) senescence score heatmap
# 5) 各 gene set 四阶段箱线图
# 6) UP / DN 分开的趋势图
# 7) FOXP2 表达趋势
# 8) FOXP2 与各 senescence gene set score 的相关性及散点图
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

if (!requireNamespace("GSVA", quietly = TRUE)) {
  stop("Package 'GSVA' is required. Please install it first.")
}

dir.create("outputs/senescence/251", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/senescence/251/plots", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/senescence/251/tables", showWarnings = FALSE, recursive = TRUE)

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

dn_sets <- c(
  "FRIDMAN_SENESCENCE_DN"
)

############################################################
# 2. 读取 dds
############################################################

if (!file.exists(dds_file)) {
  stop("dds file not found: ", dds_file)
}
dds <- readRDS(dds_file)

if (!"sample_type" %in% colnames(as.data.frame(colData(dds)))) {
  stop("sample_type not found in colData(dds)")
}

dds <- dds[, dds$sample_type %in% stage_order]
dds$sample_type <- factor(dds$sample_type, levels = stage_order)
dds <- dds[, order(dds$sample_type)]

cat("DDS loaded.\n")
cat("Genes:", nrow(dds), "\n")
cat("Samples:", ncol(dds), "\n")
cat("Stage table:\n")
print(table(dds$sample_type))
cat("\n")

sample_info <- as.data.frame(colData(dds)) %>%
  rownames_to_column("sample_id") %>%
  mutate(sample_type = factor(sample_type, levels = stage_order))

write.csv(
  sample_info,
  "outputs/senescence/251/tables/06_U251_sample_info.csv",
  row.names = FALSE
)

############################################################
# 3. vst 标准化
############################################################

vsd <- vst(dds, blind = FALSE)
vst_mat <- assay(vsd)

cat("VST matrix generated.\n
")

############################################################
# 4. 读取 gene annotation
############################################################

if (!file.exists(gene_anno_file)) {
  stop("gene annotation file not found: ", gene_anno_file)
}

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
  stop("No gene symbol column found in gene_annotation.csv. Need one of: gene_name / symbol / external_gene_name")
}

cat("Gene annotation loaded:", nrow(gene_anno), "rows
")
cat("Gene symbol column used:", symbol_col, "\n
")

############################################################
# 5. 表达矩阵映射到 gene symbol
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
  "outputs/senescence/251/tables/06_U251_vst_symbol_matrix.csv",
  row.names = FALSE
)

cat("Expression matrix mapped to gene symbols.\n")
cat("Unique gene symbols:", nrow(expr_symbol_mat), "\n
")

############################################################
# 6. 读取 geneset.csv（宽表格式）
############################################################

if (!file.exists(geneset_file)) {
  stop("geneset file not found: ", geneset_file)
}

geneset_raw <- read.csv(
  geneset_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

cat("Geneset file loaded.\n")
cat("Dimensions:", nrow(geneset_raw), "rows x", ncol(geneset_raw), "columns

")

missing_sets <- setdiff(target_sets, colnames(geneset_raw))
if (length(missing_sets) > 0) {
  cat("Warning: these target gene sets are not found in geneset.csv:\n")
  print(missing_sets)
  cat("\n")
}

available_sets <- intersect(target_sets, colnames(geneset_raw))
if (length(available_sets) == 0) {
  stop("None of the target senescence gene sets are found in geneset.csv")
}

geneset_list <- lapply(available_sets, function(gs) {
  genes <- geneset_raw[[gs]]
  genes <- genes[!is.na(genes)]
  genes <- trimws(genes)
  genes <- genes[genes != ""]
  genes <- unique(toupper(genes))
  genes
})
names(geneset_list) <- available_sets

geneset_list_filtered <- lapply(geneset_list, function(gs) {
  intersect(gs, rownames(expr_symbol_mat))
})

geneset_info <- data.frame(
  geneset_name = names(geneset_list),
  original_n = sapply(geneset_list, length),
  matched_n = sapply(geneset_list_filtered, length),
  stringsAsFactors = FALSE
)

write.csv(
  geneset_info,
  "outputs/senescence/251/tables/06_U251_geneset_match_summary.csv",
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
  "outputs/senescence/251/tables/06_U251_senescence_geneset_members_matched.csv",
  row.names = FALSE
)

cat("Gene set matching summary:\n")
print(geneset_info)
cat("\n")

geneset_list_final <- geneset_list_filtered[sapply(geneset_list_filtered, length) >= 5]

if (length(geneset_list_final) == 0) {
  stop("No gene set has >= 5 matched genes. Please check symbol mapping.")
}

cat("Gene sets retained for scoring:\n")
print(names(geneset_list_final))
cat("\n")

############################################################
# 7. ssGSEA 打分
############################################################

cat("Running ssGSEA...\n")

if (packageVersion("GSVA") >= "1.50.0") {
  cat("Using new GSVA API...\n")
  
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
  cat("Using classic GSVA API...\n")
  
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
  "outputs/senescence/251/tables/06_U251_senescence_ssgsea_matrix.csv",
  row.names = FALSE
)

############################################################
# 8. 整理成长表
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
  "outputs/senescence/251/tables/06_U251_senescence_score_long.csv",
  row.names = FALSE
)

score_group_summary <- score_long %>%
  group_by(geneset_name, sample_type, set_direction) %>%
  summarise(
    mean_score = mean(score, na.rm = TRUE),
    sd_score = sd(score, na.rm = TRUE),
    n = dplyr::n(),
    .groups = "drop"
  )

write.csv(
  score_group_summary,
  "outputs/senescence/251/tables/06_U251_senescence_score_group_summary.csv",
  row.names = FALSE
)

############################################################
# 9. 热图：sample-level score heatmap（放大版）
############################################################

heatmap_mat <- ssgsea_mat[, sample_info$sample_id, drop = FALSE]

annotation_col <- data.frame(
  sample_type = sample_info$sample_type
)
rownames(annotation_col) <- sample_info$sample_id

n_sets <- nrow(heatmap_mat)
n_samples <- ncol(heatmap_mat)

heatmap_width_pdf  <- max(10, 0.9 * n_samples + 4)
heatmap_height_pdf <- max(6, 0.9 * n_sets + 3)

heatmap_width_png  <- max(2200, 260 * n_samples + 800)
heatmap_height_png <- max(1800, 320 * n_sets + 700)

pdf(
  "outputs/senescence/251/plots/06_U251_senescence_ssgsea_heatmap.pdf",
  width = heatmap_width_pdf,
  height = heatmap_height_pdf
)

pheatmap(
  heatmap_mat,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  scale = "row",
  annotation_col = annotation_col,
  border_color = NA,
  fontsize = 12,
  fontsize_row = 11,
  fontsize_col = 11,
  cellwidth = max(24, 16 + 2 * n_samples),
  cellheight = max(24, 14 + 2 * n_sets),
  main = "U251 senescence-related ssGSEA scores"
)
dev.off()

png(
  "outputs/senescence/251/plots/06_U251_senescence_ssgsea_heatmap.png",
  width = heatmap_width_png,
  height = heatmap_height_png,
  res = 220
)

pheatmap(
  heatmap_mat,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  scale = "row",
  annotation_col = annotation_col,
  border_color = NA,
  fontsize = 12,
  fontsize_row = 11,
  fontsize_col = 11,
  cellwidth = max(24, 16 + 2 * n_samples),
  cellheight = max(24, 14 + 2 * n_sets),
  main = "U251 senescence-related ssGSEA scores"
)
dev.off()

############################################################
# 10. 单个 gene set 四阶段箱线图
############################################################

p_box <- ggplot(score_long, aes(x = sample_type, y = score, fill = sample_type)) +
  geom_boxplot(outlier.shape = NA, width = 0.65, alpha = 0.8) +
  geom_jitter(width = 0.12, size = 2.1, alpha = 0.85) +
  facet_wrap(~ geneset_name, scales = "free_y", ncol = 2) +
  theme_bw(base_size = 13) +
  labs(
    title = "U251 senescence-related ssGSEA scores across 4 stages",
    x = NULL,
    y = "ssGSEA score"
  ) +
  theme(
    strip.text = element_text(size = 10),
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "none"
  )

ggsave(
  "outputs/senescence/251/plots/06_U251_senescence_scores_boxplot.pdf",
  p_box,
  width = 12,
  height = 10,
  limitsize = FALSE
)

ggsave(
  "outputs/senescence/251/plots/06_U251_senescence_scores_boxplot.png",
  p_box,
  width = 12,
  height = 10,
  dpi = 300,
  limitsize = FALSE
)

############################################################
# 11. group mean 趋势图（拆成 UP / DN）
############################################################

score_group_up <- score_group_summary %>%
  filter(set_direction == "UP")

if (nrow(score_group_up) > 0) {
  p_line_up <- ggplot(
    score_group_up,
    aes(x = sample_type, y = mean_score, group = geneset_name, color = geneset_name)
  ) +
    geom_line(linewidth = 1.1) +
    geom_point(size = 2.8) +
    theme_bw(base_size = 13) +
    labs(
      title = "U251 senescence UP gene-set trends",
      x = NULL,
      y = "Mean ssGSEA score",
      color = "Gene set"
    ) +
    theme(
      axis.text.x = element_text(size = 11),
      plot.title = element_text(face = "bold", size = 14),
      legend.position = "bottom",
      legend.box = "vertical",
      legend.title = element_text(size = 11),
      legend.text = element_text(size = 9)
    ) +
    guides(color = guide_legend(ncol = 1, byrow = TRUE))
  
  ggsave(
    "outputs/senescence/251/plots/06_U251_senescence_UP_scores_group_lineplot.pdf",
    p_line_up,
    width = 12,
    height = 8,
    limitsize = FALSE
  )
  
  ggsave(
    "outputs/senescence/251/plots/06_U251_senescence_UP_scores_group_lineplot.png",
    p_line_up,
    width = 12,
    height = 8,
    dpi = 300,
    limitsize = FALSE
  )
}

score_group_dn <- score_group_summary %>%
  filter(set_direction == "DN")

if (nrow(score_group_dn) > 0) {
  p_line_dn <- ggplot(
    score_group_dn,
    aes(x = sample_type, y = mean_score, group = geneset_name, color = geneset_name)
  ) +
    geom_line(linewidth = 1.1) +
    geom_point(size = 2.8) +
    theme_bw(base_size = 13) +
    labs(
      title = "U251 senescence DN gene-set trends",
      x = NULL,
      y = "Mean ssGSEA score",
      color = "Gene set"
    ) +
    theme(
      axis.text.x = element_text(size = 11),
      plot.title = element_text(face = "bold", size = 14),
      legend.position = "bottom",
      legend.title = element_text(size = 11),
      legend.text = element_text(size = 9)
    )
  
  ggsave(
    "outputs/senescence/251/plots/06_U251_senescence_DN_scores_group_lineplot.pdf",
    p_line_dn,
    width = 8,
    height = 5.5,
    limitsize = FALSE
  )
  
  ggsave(
    "outputs/senescence/251/plots/06_U251_senescence_DN_scores_group_lineplot.png",
    p_line_dn,
    width = 8,
    height = 5.5,
    dpi = 300,
    limitsize = FALSE
  )
}

############################################################
# 12. FOXP2 表达分析
############################################################

foxp2_result <- NULL

if ("FOXP2" %in% rownames(expr_symbol_mat)) {
  foxp2_df <- data.frame(
    sample_id = colnames(expr_symbol_mat),
    FOXP2_expr = as.numeric(expr_symbol_mat["FOXP2", ]),
    stringsAsFactors = FALSE
  ) %>%
    left_join(sample_info, by = "sample_id")
  
  write.csv(
    foxp2_df,
    "outputs/senescence/251/tables/06_U251_FOXP2_expression.csv",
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
    theme(
      legend.position = "none"
    )
  
  ggsave(
    "outputs/senescence/251/plots/06_U251_FOXP2_expression_boxplot.pdf",
    p_fox_box,
    width = 6.5,
    height = 4.8,
    limitsize = FALSE
  )
  
  ggsave(
    "outputs/senescence/251/plots/06_U251_FOXP2_expression_boxplot.png",
    p_fox_box,
    width = 6.5,
    height = 4.8,
    dpi = 300,
    limitsize = FALSE
  )
  
  ##########################################################
  # 12.1 FOXP2 与各 gene set score 相关性表
  ##########################################################
  
  foxp2_cor_df <- score_long %>%
    left_join(
      foxp2_df %>% select(sample_id, FOXP2_expr),
      by = "sample_id"
    ) %>%
    group_by(geneset_name) %>%
    summarise(
      cor_pearson = suppressWarnings(cor(FOXP2_expr, score, method = "pearson", use = "pairwise.complete.obs")),
      cor_spearman = suppressWarnings(cor(FOXP2_expr, score, method = "spearman", use = "pairwise.complete.obs")),
      p_pearson = tryCatch(cor.test(FOXP2_expr, score, method = "pearson")$p.value, error = function(e) NA),
      p_spearman = tryCatch(cor.test(FOXP2_expr, score, method = "spearman")$p.value, error = function(e) NA),
      .groups = "drop"
    ) %>%
    arrange(desc(cor_spearman))
  
  write.csv(
    foxp2_cor_df,
    "outputs/senescence/251/tables/06_U251_FOXP2_vs_senescence_scores_correlation.csv",
    row.names = FALSE
  )
  
  ##########################################################
  # 12.2 FOXP2 与每个 gene set 的相关图（每张图带统计量）
  ##########################################################
  
  for (gs in unique(score_long$geneset_name)) {
    sub_df <- score_long %>%
      filter(geneset_name == gs) %>%
      left_join(
        foxp2_df %>% select(sample_id, FOXP2_expr),
        by = "sample_id"
      )
    
    tmp_pearson <- tryCatch(
      cor.test(sub_df$score, sub_df$FOXP2_expr, method = "pearson"),
      error = function(e) NULL
    )
    
    tmp_spearman <- tryCatch(
      cor.test(sub_df$score, sub_df$FOXP2_expr, method = "spearman"),
      error = function(e) NULL
    )
    
    stat_label <- paste0(
      "Pearson r = ", ifelse(is.null(tmp_pearson), "NA", round(unname(tmp_pearson$estimate), 3)),
      "\nPearson p = ", ifelse(is.null(tmp_pearson), "NA", signif(tmp_pearson$p.value, 3)),
      "\nSpearman rho = ", ifelse(is.null(tmp_spearman), "NA", round(unname(tmp_spearman$estimate), 3)),
      "\nSpearman p = ", ifelse(is.null(tmp_spearman), "NA", signif(tmp_spearman$p.value, 3))
    )
    
    x_rng <- range(sub_df$score, na.rm = TRUE)
    y_rng <- range(sub_df$FOXP2_expr, na.rm = TRUE)
    
    x_pos <- x_rng[1] + 0.02 * diff(x_rng)
    y_pos <- y_rng[2] - 0.02 * diff(y_rng)
    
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
        x = x_pos,
        y = y_pos,
        label = stat_label,
        hjust = 0,
        vjust = 1,
        size = 3.5
      )
    
    safe_name <- gsub("[^A-Za-z0-9]+", "_", gs)
    
    ggsave(
      file.path("outputs/senescence/251/plots", paste0("06_U251_FOXP2_vs_", safe_name, ".pdf")),
      p_tmp,
      width = 7.2,
      height = 5.4,
      limitsize = FALSE
    )
    
    ggsave(
      file.path("outputs/senescence/251/plots", paste0("06_U251_FOXP2_vs_", safe_name, ".png")),
      p_tmp,
      width = 7.2,
      height = 5.4,
      dpi = 300,
      limitsize = FALSE
    )
  }
  
  foxp2_result <- "FOXP2 found and analyzed."
  
} else {
  cat("FOXP2 not found in symbol-level expression matrix.\n")
  foxp2_result <- "FOXP2 not found."
}

############################################################
# 13. 输出一个简洁结论辅助表
############################################################

interpret_df <- score_group_summary %>%
  select(geneset_name, sample_type, mean_score, set_direction) %>%
  pivot_wider(names_from = sample_type, values_from = mean_score) %>%
  mutate(
    max_stage = c("WT", "CIN", "Treat", "Relapse")[max.col(cbind(WT, CIN, Treat, Relapse), ties.method = "first")],
    min_stage = c("WT", "CIN", "Treat", "Relapse")[max.col(cbind(-WT, -CIN, -Treat, -Relapse), ties.method = "first")],
    Treat_minus_WT = Treat - WT,
    Relapse_minus_WT = Relapse - WT,
    Relapse_minus_Treat = Relapse - Treat
  ) %>%
  arrange(desc(Treat_minus_WT))

write.csv(
  interpret_df,
  "outputs/senescence/251/tables/06_U251_senescence_score_interpretation_table.csv",
  row.names = FALSE
)

############################################################
# 14. sessionInfo
############################################################

writeLines(
  capture.output(sessionInfo()),
  "outputs/senescence/251/tables/06_sessionInfo.txt"
)

cat("=========================================\n")
cat("06_U251_4stage_senescence_score_analysis finished.\n")
cat("FOXP2 status:", foxp2_result, "\n")
cat("Main output directory: outputs/senescence/251/\n")
cat("=========================================\n")
