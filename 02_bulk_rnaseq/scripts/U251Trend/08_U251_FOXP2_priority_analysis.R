############################################################
# 08_U251_FOXP2_priority_analysis_final.R
#
# 目的：
# 1. 在 retained genes 中给 FOXP2 做 bulk priority ranking
# 2. 构建 retained program score
# 3. 用 geneset.csv 计算 senescence-related gene set scores
# 4. 评估 FOXP2 与 retained program / senescence gene-set scores 的关系
#
# 输入：
# outputs/senescence/251_4stage_gene_trace_v3_WT0/tables/07_stage_mean_expression_by_symbol.csv
# outputs/senescence/251_4stage_gene_trace_v3_WT0/tables/07_stage_mean_expression_WT0_reference.csv
# outputs/senescence/251_4stage_gene_trace_v3_WT0/tables/07_WT_based_retained_trace_strict_genes.csv
# outputs/senescence/251_4stage_gene_trace_v3_WT0/tables/07_sample_info.csv
# outputs/senescence/251_4stage/tables/06_vst_symbol_matrix.csv
# resource/geneset/geneset.csv
#
# 输出：
# outputs/senescence/251_4stage_foxp2_priority_final/
############################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(ggrepel)
  library(stringr)
  library(readr)
  library(purrr)
})

############################################################
# 1. 参数
############################################################

base_trace_dir <- "outputs/senescence/251_4stage_gene_trace_v3_WT0"
vst_symbol_file <- "outputs/senescence/251_4stage/tables/06_vst_symbol_matrix.csv"

stage_mean_file <- file.path(base_trace_dir, "tables", "07_stage_mean_expression_by_symbol.csv")
stage_mean_wt0_file <- file.path(base_trace_dir, "tables", "07_stage_mean_expression_WT0_reference.csv")
retained_file <- file.path(base_trace_dir, "tables", "07_WT_based_retained_trace_strict_genes.csv")
sample_info_file <- file.path(base_trace_dir, "tables", "07_sample_info.csv")

geneset_file <- "resource/geneset/geneset.csv"

outdir <- "outputs/senescence/251_4stage_foxp2_priority_final"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "tables"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "plots"), showWarnings = FALSE, recursive = TRUE)

stage_order <- c("WT", "CIN", "Treat", "Relapse")
fox_gene <- "FOXP2"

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

top_n_retained_program <- 20

############################################################
# 2. 工具函数
############################################################

save_plot_pdf_png <- function(plot_obj, filename_base, width = 7, height = 5, dpi = 300) {
  ggsave(file.path(outdir, "plots", paste0(filename_base, ".pdf")),
         plot_obj, width = width, height = height, limitsize = FALSE)
  ggsave(file.path(outdir, "plots", paste0(filename_base, ".png")),
         plot_obj, width = width, height = height, dpi = dpi, limitsize = FALSE)
}

to_z <- function(x) {
  x <- as.numeric(x)
  s <- sd(x, na.rm = TRUE)
  m <- mean(x, na.rm = TRUE)
  if (!is.finite(s) || s == 0) return(rep(0, length(x)))
  (x - m) / s
}

safe_rank_desc <- function(x) {
  rank(-as.numeric(x), ties.method = "min", na.last = "keep")
}

safe_cor <- function(x, y, method = "spearman") {
  x <- as.numeric(x)
  y <- as.numeric(y)
  keep <- is.finite(x) & is.finite(y)
  x <- x[keep]
  y <- y[keep]
  if (length(x) < 3) {
    return(list(cor = NA_real_, p = NA_real_, n = length(x)))
  }
  ct <- suppressWarnings(cor.test(x, y, method = method))
  list(cor = unname(ct$estimate), p = ct$p.value, n = length(x))
}

shorten_geneset_name <- function(x) {
  recode(
    x,
    "REACTOME_CELLULAR_SENESCENCE" = "Cellular_senescence",
    "SAUL_SEN_MAYO" = "SAUL_SEN_MAYO",
    "FRIDMAN_SENESCENCE_UP" = "Fridman_senescence_UP",
    "FRIDMAN_SENESCENCE_DN" = "Fridman_senescence_DN",
    "REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE_RE11" = "DNA_damage_telomere_senescence",
    "REACTOME_ONCOGENE_INDUCED_SENESCENCE" = "Oncogene_induced_senescence",
    "WP_NAD_METABOLISM_IN_ONCOGENEINDUCED_SENESCENCE_AND_MITOCHONDRIAL_DYSFUNCTIONASSOCIATED_SENESCENCE" = "NAD_OIS_MiDAS",
    .default = x
  )
}


wrap_labels <- function(x, width = 24) {
  vapply(x, function(s) paste(strwrap(s, width = width), collapse = "\n"), character(1))
}

clean_names_simple <- function(x) {
  x %>%
    trimws() %>%
    tolower() %>%
    gsub("[^a-z0-9]+", "_", .) %>%
    gsub("^_+|_+$", "", .)
}

read_geneset_flexible <- function(file) {
  df1 <- tryCatch(
    read.csv(file, check.names = FALSE, stringsAsFactors = FALSE),
    error = function(e) NULL
  )
  if (!is.null(df1) && ncol(df1) > 1) return(df1)
  
  df2 <- tryCatch(
    read.delim(file, check.names = FALSE, stringsAsFactors = FALSE),
    error = function(e) NULL
  )
  if (!is.null(df2) && ncol(df2) > 1) return(df2)
  
  df3 <- tryCatch(
    read.csv2(file, check.names = FALSE, stringsAsFactors = FALSE),
    error = function(e) NULL
  )
  if (!is.null(df3) && ncol(df3) > 1) return(df3)
  
  if (!is.null(df1)) return(df1)
  stop("Failed to read geneset file.")
}

detect_geneset_cols <- function(df) {
  cn_raw <- colnames(df)
  cn <- clean_names_simple(cn_raw)
  
  set_candidates <- c(
    "geneset", "set_name", "term", "gs_name", "pathway", "collection",
    "name", "signature", "geneset_name", "gene_set", "set"
  )
  
  gene_candidates <- c(
    "gene_symbol", "gene", "symbol", "genes", "gene_name",
    "member", "feature", "hgnc_symbol", "external_gene_name"
  )
  
  set_idx <- match(set_candidates, cn)
  gene_idx <- match(gene_candidates, cn)
  
  set_idx <- set_idx[!is.na(set_idx)][1]
  gene_idx <- gene_idx[!is.na(gene_idx)][1]
  
  list(
    set_col = if (!is.na(set_idx)) cn_raw[set_idx] else NA_character_,
    gene_col = if (!is.na(gene_idx)) cn_raw[gene_idx] else NA_character_,
    clean_colnames = cn
  )
}

calc_mean_score <- function(expr_mat, genes) {
  genes_use <- intersect(rownames(expr_mat), unique(toupper(genes)))
  if (length(genes_use) == 0) {
    return(rep(NA_real_, ncol(expr_mat)))
  }
  colMeans(expr_mat[genes_use, , drop = FALSE], na.rm = TRUE)
}

############################################################
# 3. 读取核心数据
############################################################

required_files <- c(stage_mean_file, stage_mean_wt0_file, retained_file, sample_info_file, vst_symbol_file)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0) {
  stop("Missing required files:\n", paste(missing_files, collapse = "\n"))
}

stage_means <- read.csv(stage_mean_file, check.names = FALSE, stringsAsFactors = FALSE)
stage_means_wt0 <- read.csv(stage_mean_wt0_file, check.names = FALSE, stringsAsFactors = FALSE)
retained_df <- read.csv(retained_file, check.names = FALSE, stringsAsFactors = FALSE)
sample_info <- read.csv(sample_info_file, check.names = FALSE, stringsAsFactors = FALSE)
expr_symbol_df <- read.csv(vst_symbol_file, check.names = FALSE, stringsAsFactors = FALSE)

if (!"gene_symbol" %in% colnames(stage_means)) stop("stage_means missing gene_symbol")
if (!"gene_symbol" %in% colnames(stage_means_wt0)) stop("stage_means_wt0 missing gene_symbol")
if (!"gene_symbol" %in% colnames(retained_df)) stop("retained_df missing gene_symbol")
if (!"gene_symbol" %in% colnames(expr_symbol_df)) stop("expr_symbol_df missing gene_symbol")
if (!"sample_id" %in% colnames(sample_info)) stop("sample_info missing sample_id")
if (!"sample_type" %in% colnames(sample_info)) stop("sample_info missing sample_type")

stage_means$gene_symbol <- toupper(stage_means$gene_symbol)
stage_means_wt0$gene_symbol <- toupper(stage_means_wt0$gene_symbol)
retained_df$gene_symbol <- toupper(retained_df$gene_symbol)
expr_symbol_df$gene_symbol <- toupper(expr_symbol_df$gene_symbol)

sample_info$sample_type <- factor(sample_info$sample_type, levels = stage_order)

expr_symbol_df <- expr_symbol_df %>% distinct(gene_symbol, .keep_all = TRUE)
rownames(expr_symbol_df) <- expr_symbol_df$gene_symbol

expr_sample_ids <- sample_info$sample_id[sample_info$sample_id %in% colnames(expr_symbol_df)]
if (length(expr_sample_ids) == 0) {
  stop("No sample_id from sample_info matched expression matrix columns.")
}

expr_symbol_mat <- as.matrix(expr_symbol_df[, expr_sample_ids, drop = FALSE])
mode(expr_symbol_mat) <- "numeric"

cat("Expression matrix columns matched in sample_info: ",
    length(expr_sample_ids), "/", ncol(expr_symbol_df) - 1, "\n")

if (!(fox_gene %in% rownames(expr_symbol_mat))) {
  stop("FOXP2 not found in expression matrix.")
}

############################################################
# 4. retained genes 内部优先级打分
############################################################

retained_rank_df <- retained_df

# 若 stage 列不存在，则从 stage_means 补
need_stage_cols <- !all(c("WT", "CIN", "Treat", "Relapse") %in% colnames(retained_rank_df))
if (need_stage_cols) {
  retained_rank_df <- retained_rank_df %>%
    left_join(stage_means %>% select(gene_symbol, WT, CIN, Treat, Relapse), by = "gene_symbol")
}

# 统一转数值
for (cc in intersect(c("WT", "CIN", "Treat", "Relapse"), colnames(retained_rank_df))) {
  retained_rank_df[[cc]] <- as.numeric(retained_rank_df[[cc]])
}

# 只有在列不存在时才创建，避免覆盖已有正确列
if (!"cin_gain" %in% colnames(retained_rank_df)) {
  retained_rank_df$cin_gain <- retained_rank_df$CIN - retained_rank_df$WT
}
if (!"treat_gain" %in% colnames(retained_rank_df)) {
  retained_rank_df$treat_gain <- retained_rank_df$Treat - retained_rank_df$WT
}
if (!"relapse_gain" %in% colnames(retained_rank_df)) {
  retained_rank_df$relapse_gain <- retained_rank_df$Relapse - retained_rank_df$WT
}
if (!"retention_vs_treat" %in% colnames(retained_rank_df)) {
  retained_rank_df$retention_vs_treat <- ifelse(
    (retained_rank_df$Treat - retained_rank_df$WT) > 0,
    (retained_rank_df$Relapse - retained_rank_df$WT) / (retained_rank_df$Treat - retained_rank_df$WT),
    NA_real_
  )
}
if (!"retention_vs_cin" %in% colnames(retained_rank_df)) {
  retained_rank_df$retention_vs_cin <- ifelse(
    (retained_rank_df$CIN - retained_rank_df$WT) > 0,
    (retained_rank_df$Relapse - retained_rank_df$WT) / (retained_rank_df$CIN - retained_rank_df$WT),
    NA_real_
  )
}

# 若已有 gain 列，但你怀疑保留的是错误的常数，也可强制重算
# 为确保最终正确，这里直接强制重算一遍
retained_rank_df$cin_gain <- retained_rank_df$CIN - retained_rank_df$WT
retained_rank_df$treat_gain <- retained_rank_df$Treat - retained_rank_df$WT
retained_rank_df$relapse_gain <- retained_rank_df$Relapse - retained_rank_df$WT
retained_rank_df$retention_vs_treat <- ifelse(
  (retained_rank_df$Treat - retained_rank_df$WT) > 0,
  (retained_rank_df$Relapse - retained_rank_df$WT) / (retained_rank_df$Treat - retained_rank_df$WT),
  NA_real_
)
retained_rank_df$retention_vs_cin <- ifelse(
  (retained_rank_df$CIN - retained_rank_df$WT) > 0,
  (retained_rank_df$Relapse - retained_rank_df$WT) / (retained_rank_df$CIN - retained_rank_df$WT),
  NA_real_
)

retained_rank_df <- retained_rank_df %>%
  mutate(
    z_cin_gain = to_z(cin_gain),
    z_treat_gain = to_z(treat_gain),
    z_relapse_gain = to_z(relapse_gain),
    z_retention_vs_treat = to_z(retention_vs_treat),
    z_retention_vs_cin = to_z(retention_vs_cin),
    priority_score_bulk =
      z_cin_gain +
      z_treat_gain +
      z_relapse_gain +
      0.5 * z_retention_vs_treat +
      0.5 * z_retention_vs_cin,
    rank_cin_gain = safe_rank_desc(cin_gain),
    rank_treat_gain = safe_rank_desc(treat_gain),
    rank_relapse_gain = safe_rank_desc(relapse_gain),
    rank_retention_vs_treat = safe_rank_desc(retention_vs_treat),
    rank_retention_vs_cin = safe_rank_desc(retention_vs_cin),
    rank_priority_score_bulk = safe_rank_desc(priority_score_bulk)
  ) %>%
  arrange(rank_priority_score_bulk, rank_relapse_gain, rank_cin_gain)

write.csv(retained_rank_df,
          file.path(outdir, "tables", "08_retained_gene_priority_ranking_bulk_fixed.csv"),
          row.names = FALSE)

fox_bulk_rank <- retained_rank_df %>% filter(gene_symbol == fox_gene)
write.csv(fox_bulk_rank,
          file.path(outdir, "tables", "08_FOXP2_bulk_priority_summary_fixed.csv"),
          row.names = FALSE)

############################################################
# 5. retained program score
############################################################

n_top_retained <- min(top_n_retained_program, nrow(retained_rank_df))

top_retained_genes <- retained_rank_df %>%
  arrange(rank_priority_score_bulk) %>%
  slice_head(n = n_top_retained) %>%
  pull(gene_symbol) %>%
  intersect(rownames(expr_symbol_mat))

if (length(top_retained_genes) == 0) {
  stop("No retained genes found in expression matrix.")
}

write.csv(data.frame(gene_symbol = top_retained_genes),
          file.path(outdir, "tables", "08_top_retained_genes_used_for_program_score.csv"),
          row.names = FALSE)

retained_program_score <- colMeans(expr_symbol_mat[top_retained_genes, , drop = FALSE], na.rm = TRUE)

sample_score_df <- data.frame(
  sample_id = colnames(expr_symbol_mat),
  sample_type = sample_info$sample_type[match(colnames(expr_symbol_mat), sample_info$sample_id)],
  FOXP2_expr = as.numeric(expr_symbol_mat[fox_gene, ]),
  retained_program_score = as.numeric(retained_program_score),
  stringsAsFactors = FALSE
)

############################################################
# 6. geneset 读取与打分（适配宽表格式）
############################################################

if (!file.exists(geneset_file)) {
  stop("geneset file not found: ", geneset_file)
}

geneset_df_raw <- tryCatch(
  read.csv(geneset_file, check.names = FALSE, stringsAsFactors = FALSE),
  error = function(e) NULL
)

if (is.null(geneset_df_raw)) {
  stop("Failed to read geneset file: ", geneset_file)
}

cat("==== DEBUG geneset file ====\n")
cat("geneset_file:", geneset_file, "\n")
cat("dim:", paste(dim(geneset_df_raw), collapse = " x "), "\n")
print(head(geneset_df_raw, 3))
print(colnames(geneset_df_raw))
cat("============================\n")

# 宽表 -> 长表
# 每一列是一个 geneset，列内每个非空单元格是一个 gene
geneset_df <- geneset_df_raw %>%
  mutate(row_id__tmp = seq_len(n())) %>%
  pivot_longer(
    cols = -row_id__tmp,
    names_to = "geneset",
    values_to = "gene_symbol"
  ) %>%
  select(-row_id__tmp) %>%
  mutate(
    geneset = as.character(geneset),
    gene_symbol = toupper(trimws(as.character(gene_symbol)))
  ) %>%
  filter(
    !is.na(geneset),
    !is.na(gene_symbol),
    geneset != "",
    gene_symbol != "",
    gene_symbol != "NA"
  ) %>%
  distinct()

# 统一 geneset 名字，解决空格/点号等不一致问题
normalize_gs_name <- function(x) {
  x %>%
    trimws() %>%
    gsub("\\.+", ".", .) %>%
    gsub("\\s+", "_", .)
}

geneset_df <- geneset_df %>%
  mutate(geneset = normalize_gs_name(geneset))

target_sets_norm <- normalize_gs_name(target_sets)
up_sets_norm <- normalize_gs_name(up_sets)
dn_sets_norm <- normalize_gs_name(dn_sets)

# 只保留目标集
geneset_df <- geneset_df %>%
  filter(geneset %in% target_sets_norm)

if (nrow(geneset_df) == 0) {
  stop(
    paste0(
      "No target gene sets matched in geneset file after normalization.\n",
      "Available geneset columns are:\n",
      paste(normalize_gs_name(colnames(geneset_df_raw)), collapse = "\n"), "\n
",
      "Expected target sets are:\n",
      paste(target_sets_norm, collapse = "\n")
    )
  )
}

write.csv(geneset_df,
          file.path(outdir, "tables", "08_geneset_members_filtered.csv"),
          row.names = FALSE)

# 每个 geneset 的打分
geneset_score_list <- list()

for (gs in target_sets_norm) {
  gs_genes <- geneset_df %>%
    filter(geneset == gs) %>%
    pull(gene_symbol) %>%
    unique()
  
  if (length(gs_genes) == 0) next
  
  score_raw <- calc_mean_score(expr_symbol_mat, gs_genes)
  
  # DN 集取反：让高分统一表示“更 senescence-like”
  if (gs %in% dn_sets_norm) {
    score_raw <- -score_raw
  }
  
  geneset_score_list[[gs]] <- data.frame(
    sample_id = colnames(expr_symbol_mat),
    geneset = gs,
    score = as.numeric(score_raw),
    stringsAsFactors = FALSE
  )
}

geneset_score_long <- bind_rows(geneset_score_list)

if (nrow(geneset_score_long) == 0) {
  stop("No geneset scores were generated.")
}

geneset_score_long <- geneset_score_long %>%
  left_join(sample_info, by = "sample_id") %>%
  mutate(
    geneset_short = shorten_geneset_name(geneset),
    geneset_short_wrap = wrap_labels(geneset_short, width = 22)
  )

write.csv(geneset_score_long,
          file.path(outdir, "tables", "08_geneset_scores_long.csv"),
          row.names = FALSE)

geneset_score_wide <- geneset_score_long %>%
  select(sample_id, geneset_short, score) %>%
  distinct() %>%
  pivot_wider(names_from = geneset_short, values_from = score)

sample_score_df <- sample_score_df %>%
  left_join(geneset_score_wide, by = "sample_id")

write.csv(sample_score_df,
          file.path(outdir, "tables", "08_sample_scores_with_genesets.csv"),
          row.names = FALSE)


############################################################
# 7. FOXP2 与各 geneset score 的相关性
############################################################

geneset_cor_table <- geneset_score_long %>%
  left_join(sample_score_df %>% select(sample_id, FOXP2_expr), by = "sample_id") %>%
  group_by(geneset, geneset_short, geneset_short_wrap) %>%
  summarise(
    cor = safe_cor(FOXP2_expr, score)$cor,
    p.value = safe_cor(FOXP2_expr, score)$p,
    n = safe_cor(FOXP2_expr, score)$n,
    .groups = "drop"
  ) %>%
  arrange(desc(cor))

write.csv(geneset_cor_table,
          file.path(outdir, "tables", "08_FOXP2_geneset_correlations.csv"),
          row.names = FALSE)

############################################################
# 8. retained program 与 FOXP2 相关性
############################################################

cor_retained <- safe_cor(sample_score_df$FOXP2_expr, sample_score_df$retained_program_score)

retained_cor_table <- data.frame(
  x = "FOXP2_expr",
  y = "retained_program_score",
  cor = cor_retained$cor,
  p.value = cor_retained$p,
  n = cor_retained$n,
  stringsAsFactors = FALSE
)

write.csv(retained_cor_table,
          file.path(outdir, "tables", "08_FOXP2_retained_program_correlation.csv"),
          row.names = FALSE)

############################################################
# 9. FOXP2 stage trajectory
############################################################

fox_stage <- stage_means %>% filter(gene_symbol == fox_gene)
fox_stage_wt0 <- stage_means_wt0 %>% filter(gene_symbol == fox_gene)

write.csv(fox_stage,
          file.path(outdir, "tables", "08_FOXP2_stage_means.csv"),
          row.names = FALSE)
write.csv(fox_stage_wt0,
          file.path(outdir, "tables", "08_FOXP2_stage_means_WT0.csv"),
          row.names = FALSE)

fox_long <- fox_stage %>%
  select(gene_symbol, WT, CIN, Treat, Relapse) %>%
  pivot_longer(cols = c(WT, CIN, Treat, Relapse),
               names_to = "Stage", values_to = "Expr") %>%
  mutate(Stage = factor(Stage, levels = stage_order))

p1 <- ggplot(fox_long, aes(x = Stage, y = Expr, group = 1)) +
  geom_line(color = "#D73027", linewidth = 1.2) +
  geom_point(color = "#D73027", size = 3) +
  theme_bw(base_size = 13) +
  labs(title = "FOXP2 stage-mean trajectory", x = NULL, y = "Mean vst expression")

save_plot_pdf_png(p1, "08_FOXP2_stage_mean_trajectory", width = 5.4, height = 4.4)

fox_long_wt0 <- fox_stage_wt0 %>%
  select(gene_symbol, WT, CIN, Treat, Relapse) %>%
  pivot_longer(cols = c(WT, CIN, Treat, Relapse),
               names_to = "Stage", values_to = "Expr") %>%
  mutate(Stage = factor(Stage, levels = stage_order))

p2 <- ggplot(fox_long_wt0, aes(x = Stage, y = Expr, group = 1)) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey50") +
  geom_line(color = "#D73027", linewidth = 1.2) +
  geom_point(color = "#D73027", size = 3) +
  theme_bw(base_size = 13) +
  labs(title = "FOXP2 trajectory relative to WT", x = NULL, y = "Expression relative to WT")

save_plot_pdf_png(p2, "08_FOXP2_stage_mean_trajectory_WT0", width = 5.4, height = 4.4)

############################################################
# 10. retained genes 中 FOXP2 的位置图
############################################################

plot_df_pos <- retained_rank_df %>%
  mutate(label = ifelse(gene_symbol == fox_gene, gene_symbol, NA))

p3 <- ggplot(plot_df_pos, aes(x = cin_gain, y = relapse_gain)) +
  geom_point(color = "grey70", alpha = 0.8, size = 2) +
  geom_point(data = subset(plot_df_pos, gene_symbol == fox_gene),
             color = "#D73027", size = 3.5) +
  geom_text_repel(aes(label = label), na.rm = TRUE, size = 4) +
  theme_bw(base_size = 13) +
  labs(
    title = "FOXP2 position among retained genes",
    x = "CIN - WT",
    y = "Relapse - WT"
  )

save_plot_pdf_png(p3, "08_FOXP2_position_among_retained", width = 6.2, height = 5.2)

############################################################
# 11. retained genes bulk priority ranking
############################################################

plot_df_rank <- retained_rank_df %>%
  arrange(rank_priority_score_bulk) %>%
  mutate(order_id = row_number(),
         is_fox = gene_symbol == fox_gene)

p4 <- ggplot(plot_df_rank, aes(x = order_id, y = priority_score_bulk)) +
  geom_point(aes(color = is_fox), size = 2.4) +
  scale_color_manual(values = c(`TRUE` = "#D73027", `FALSE` = "grey70")) +
  geom_text_repel(
    data = subset(plot_df_rank, is_fox),
    aes(label = gene_symbol),
    size = 4
  ) +
  theme_bw(base_size = 13) +
  theme(legend.position = "none") +
  labs(
    title = "Bulk priority ranking within retained genes",
    x = "Rank order",
    y = "Bulk priority score"
  )

save_plot_pdf_png(p4, "08_retained_genes_bulk_priority_ranking_fixed", width = 6.8, height = 5.0)

############################################################
# 12. FOXP2 vs retained program score
############################################################

cor_retained_text <- paste0(
  "Spearman rho = ", round(cor_retained$cor, 3),
  "\nP = ", signif(cor_retained$p, 3)
)

p5 <- ggplot(sample_score_df, aes(x = FOXP2_expr, y = retained_program_score, color = sample_type)) +
  geom_point(size = 3, alpha = 0.9) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.8) +
  annotate("text", x = Inf, y = -Inf, label = cor_retained_text,
           hjust = 1.05, vjust = -0.5, size = 4) +
  theme_bw(base_size = 13) +
  labs(
    title = "FOXP2 expression vs retained program score",
    x = "FOXP2 expression",
    y = paste0("Retained program score (top ", length(top_retained_genes), " genes)"),
    color = NULL
  )

save_plot_pdf_png(p5, "08_FOXP2_vs_retained_program_score", width = 6.8, height = 5.2)

############################################################
# 13. FOXP2 与各 geneset score 相关性柱图
############################################################

plot_gene_sets <- geneset_cor_table %>%
  arrange(cor) %>%
  mutate(
    label_p = paste0("P=", signif(p.value, 2)),
    hjust_val = ifelse(cor >= 0, -0.1, 1.1)
  )

p6 <- ggplot(plot_gene_sets, aes(x = reorder(geneset_short_wrap, cor), y = cor)) +
  geom_col(fill = "#4C78A8") +
  geom_text(aes(label = label_p, hjust = hjust_val), size = 3.2) +
  coord_flip() +
  theme_bw(base_size = 12) +
  labs(
    title = "Correlation between FOXP2 and senescence-related gene-set scores",
    x = NULL,
    y = "Spearman correlation"
  )

save_plot_pdf_png(p6, "08_FOXP2_vs_geneset_scores_correlation_barplot", width = 9.0, height = 5.8)

############################################################
# 14. 选择最相关 geneset 画散点
############################################################

best_set_row <- geneset_cor_table %>%
  filter(!is.na(cor)) %>%
  arrange(desc(cor)) %>%
  slice(1)

if (nrow(best_set_row) == 1) {
  best_set <- best_set_row$geneset[1]
  best_set_short <- best_set_row$geneset_short[1]
  
  best_df <- geneset_score_long %>%
    filter(geneset == best_set) %>%
    select(sample_id, sample_type, score) %>%
    left_join(sample_score_df %>% select(sample_id, FOXP2_expr), by = "sample_id")
  
  cor_best <- safe_cor(best_df$FOXP2_expr, best_df$score)
  
  cor_best_text <- paste0(
    "Spearman rho = ", round(cor_best$cor, 3),
    "\nP = ", signif(cor_best$p, 3)
  )
  
  p7 <- ggplot(best_df, aes(x = FOXP2_expr, y = score, color = sample_type)) +
    geom_point(size = 3, alpha = 0.9) +
    geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.8) +
    annotate("text", x = Inf, y = -Inf, label = cor_best_text,
             hjust = 1.05, vjust = -0.5, size = 4) +
    theme_bw(base_size = 13) +
    labs(
      title = paste0("FOXP2 vs ", best_set_short, " score"),
      x = "FOXP2 expression",
      y = paste0(best_set_short, " score"),
      color = NULL
    )
  
  save_plot_pdf_png(p7, "08_FOXP2_vs_best_geneset_score", width = 6.8, height = 5.2)
}

############################################################
# 15. geneset 在四阶段中的整体分布
############################################################

p8 <- ggplot(geneset_score_long, aes(x = sample_type, y = score, fill = sample_type)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.15, size = 1.6, alpha = 0.8) +
  facet_wrap(~ geneset_short_wrap, scales = "free_y") +
  theme_bw(base_size = 12) +
  labs(
    title = "Senescence-related gene-set scores across stages",
    x = NULL,
    y = "Gene-set score"
  ) +
  theme(legend.position = "none")

save_plot_pdf_png(p8, "08_geneset_scores_across_stages", width = 12, height = 7)

############################################################
# 16. 汇总表
############################################################

summary_table <- fox_bulk_rank %>%
  transmute(
    gene_symbol,
    WT,
    CIN,
    Treat,
    Relapse,
    cin_gain,
    treat_gain,
    relapse_gain,
    retention_vs_treat,
    retention_vs_cin,
    priority_score_bulk,
    rank_cin_gain,
    rank_treat_gain,
    rank_relapse_gain,
    rank_retention_vs_treat,
    rank_retention_vs_cin,
    rank_priority_score_bulk
  )

write.csv(summary_table,
          file.path(outdir, "tables", "08_FOXP2_priority_key_summary_fixed.csv"),
          row.names = FALSE)

############################################################
# 17. sessionInfo
############################################################

writeLines(capture.output(sessionInfo()),
           file.path(outdir, "tables", "08_sessionInfo.txt"))

cat("===========================================\n")
cat("08_U251_FOXP2_priority_analysis_final finished.\n")
cat("Output dir:", outdir, "\n")
cat("FOXP2 found in retained genes:", fox_gene %in% retained_rank_df$gene_symbol, "\n")
cat("Top retained genes used:", length(top_retained_genes), "\n")
cat("Gene sets scored:", length(unique(geneset_score_long$geneset)), "\n")
cat("===========================================\n")

