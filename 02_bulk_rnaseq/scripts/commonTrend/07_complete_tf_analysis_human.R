############################################################
# 07_complete_tf_analysis_human.R
# 人数据：按阶段 + 按趋势 的完整 TF enrichment 分析
# 使用 DoRothEA regulon
############################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(stringr)
  library(tidyr)
  library(forcats)
  library(purrr)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

if (!requireNamespace("dorothea", quietly = TRUE)) {
  stop("Package 'dorothea' is not installed. Please install it first.")
}

suppressPackageStartupMessages({
  library(dorothea)
})

############################################################
# 0. 输出目录
############################################################

dir.create("outputs/tf_analysis", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/tf_analysis/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/tf_analysis/plots", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/tf_analysis/summary_tables", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/tf_analysis/summary_plots", recursive = TRUE, showWarnings = FALSE)

############################################################
# 1. 参数
############################################################

input_file <- "outputs/tables/common_trend/05_all_gene_trends_enhanced.csv"

# ---------- 你根据自己的05文件调整这里 ----------
# 阶段列名（如果你文件中列名不同，就改这里）
col_cin_up      <- "cin_up"
col_cin_down    <- "cin_down"
col_treat_up    <- "treat_up"
col_treat_down  <- "treat_down"
col_relapse_up  <- "relapse_up"
col_relapse_down<- "relapse_down"

# 趋势列名
col_common_up              <- "is_common_up"
col_common_down            <- "is_common_down"
col_rise_fall              <- "is_rise_fall_common"
col_cin_specific_up        <- "is_cin_specific_up_common"
col_treat_specific_up      <- "is_treat_specific_up_common"
col_relapse_specific_up    <- "is_relapse_specific_up_common"
# -------------------------------------------------

dorothea_confidence <- c("A", "B", "C")

min_tf_target_size <- 10
max_tf_target_size <- 500
padj_cutoff <- 0.05
min_overlap_sig <- 2
top_n_plot <- 10

# 是否同时分析 down 集合
include_down_sets <- TRUE

stage_set_order <- c(
  "CIN_Up", "CIN_Down",
  "Treat_Up", "Treat_Down",
  "Relapse_Up", "Relapse_Down"
)

trend_set_order <- c(
  "Common_Up",
  "Common_Down",
  "Rise_Fall",
  "CIN_Specific_Up",
  "Treat_Specific_Up",
  "Relapse_Specific_Up"
)

gene_set_colors <- c(
  "CIN_Up" = "#D73027",
  "CIN_Down" = "#4575B4",
  "Treat_Up" = "#E6550D",
  "Treat_Down" = "#3182BD",
  "Relapse_Up" = "#7B3294",
  "Relapse_Down" = "#008837",
  "Common_Up" = "#D73027",
  "Common_Down" = "#4575B4",
  "Rise_Fall" = "#FDAE61",
  "CIN_Specific_Up" = "#66BD63",
  "Treat_Specific_Up" = "#1B9E77",
  "Relapse_Specific_Up" = "#984EA3"
)

############################################################
# 2. 检查输入
############################################################

cat("====================================\n")
cat("Step 1: Checking input
")
cat("Input file:", input_file, "\n")
cat("Exists:", file.exists(input_file), "\n")

if (!file.exists(input_file)) {
  stop("Input file not found: ", input_file)
}

df <- read_csv(input_file, show_col_types = FALSE)
cat("Input dimension:", nrow(df), "x", ncol(df), "\n")

if (!"ensembl_gene_id" %in% colnames(df)) {
  stop("Column 'ensembl_gene_id' not found in input file.")
}

write.csv(
  data.frame(colnames = colnames(df)),
  "outputs/tf_analysis/tables/07_input_column_names.csv",
  row.names = FALSE
)

############################################################
# 3. ENSEMBL -> SYMBOL / ENTREZ 映射
############################################################

cat("====================================\n")
cat("Step 2: Mapping gene IDs
")

df <- df %>%
  mutate(ensembl_clean = sub("\\..*$", "", ensembl_gene_id))

id_map <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(df$ensembl_clean),
  keytype = "ENSEMBL",
  columns = c("ENSEMBL", "SYMBOL", "ENTREZID")
) %>%
  as.data.frame() %>%
  filter(!is.na(ENSEMBL)) %>%
  distinct(ENSEMBL, SYMBOL, .keep_all = TRUE)

df2 <- df %>%
  left_join(id_map, by = c("ensembl_clean" = "ENSEMBL")) %>%
  mutate(
    SYMBOL = str_to_upper(SYMBOL)
  )

cat("Mapped SYMBOL:", sum(!is.na(df2$SYMBOL) & df2$SYMBOL != ""), "\n")

write.csv(
  df2,
  "outputs/tf_analysis/tables/07_input_with_symbol_mapping.csv",
  row.names = FALSE
)

############################################################
# 4. 构建gene sets辅助函数
############################################################

cat("====================================\n")
cat("Step 3: Building gene sets
")

safe_get_symbols <- function(data, flag_col) {
  if (!flag_col %in% colnames(data)) {
    warning("Column not found: ", flag_col)
    return(character(0))
  }
  
  data %>%
    filter(.data[[flag_col]] %in% TRUE, !is.na(SYMBOL), SYMBOL != "") %>%
    pull(SYMBOL) %>%
    unique() %>%
    str_to_upper()
}

############################################################
# 5. 构建阶段gene sets
############################################################

stage_gene_sets <- list(
  CIN_Up = safe_get_symbols(df2, col_cin_up),
  CIN_Down = safe_get_symbols(df2, col_cin_down),
  Treat_Up = safe_get_symbols(df2, col_treat_up),
  Treat_Down = safe_get_symbols(df2, col_treat_down),
  Relapse_Up = safe_get_symbols(df2, col_relapse_up),
  Relapse_Down = safe_get_symbols(df2, col_relapse_down)
)

if (!include_down_sets) {
  stage_gene_sets <- stage_gene_sets[c("CIN_Up", "Treat_Up", "Relapse_Up")]
}

stage_summary <- data.frame(
  gene_set = names(stage_gene_sets),
  set_type = "Stage",
  n_genes = sapply(stage_gene_sets, length),
  stringsAsFactors = FALSE
)

############################################################
# 6. 构建趋势gene sets
############################################################

trend_gene_sets <- list(
  Common_Up = safe_get_symbols(df2, col_common_up),
  Common_Down = safe_get_symbols(df2, col_common_down),
  Rise_Fall = safe_get_symbols(df2, col_rise_fall),
  CIN_Specific_Up = safe_get_symbols(df2, col_cin_specific_up),
  Treat_Specific_Up = safe_get_symbols(df2, col_treat_specific_up),
  Relapse_Specific_Up = safe_get_symbols(df2, col_relapse_specific_up)
)

trend_summary <- data.frame(
  gene_set = names(trend_gene_sets),
  set_type = "Trend",
  n_genes = sapply(trend_gene_sets, length),
  stringsAsFactors = FALSE
)

gene_set_summary <- bind_rows(stage_summary, trend_summary)

write.csv(
  gene_set_summary,
  "outputs/tf_analysis/tables/07_gene_set_sizes_all.csv",
  row.names = FALSE
)

print(gene_set_summary)

############################################################
# 7. 加载DoRothEA regulon
############################################################

cat("====================================\n")
cat("Step 4: Loading DoRothEA regulon
")

dorothea_tbl <- NULL

if (exists("dorothea_hs", where = asNamespace("dorothea"), inherits = FALSE)) {
  dorothea_tbl <- get("dorothea_hs", envir = asNamespace("dorothea"))
} else if (exists("dorothea_hs", inherits = TRUE)) {
  dorothea_tbl <- get("dorothea_hs")
} else {
  data("dorothea_hs", package = "dorothea", envir = environment())
  if (exists("dorothea_hs")) dorothea_tbl <- get("dorothea_hs")
}

if (is.null(dorothea_tbl)) {
  stop("Failed to load dorothea_hs.")
}

regulon_raw <- dorothea_tbl %>%
  as.data.frame() %>%
  transmute(
    tf = as.character(tf),
    target = as.character(target),
    confidence = as.character(confidence),
    mor = if ("mor" %in% colnames(.)) mor else NA
  ) %>%
  filter(
    !is.na(tf), tf != "",
    !is.na(target), target != "",
    confidence %in% dorothea_confidence
  ) %>%
  mutate(
    tf = str_to_upper(tf),
    target = str_to_upper(target)
  ) %>%
  distinct()

cat("Regulon rows after confidence filter:", nrow(regulon_raw), "\n")
cat("Unique TFs:", n_distinct(regulon_raw$tf), "\n")

############################################################
# 8. 背景基因与regulon过滤
############################################################

cat("====================================\n")
cat("Step 5: Filtering regulon by background
")

background_genes <- df2 %>%
  filter(!is.na(SYMBOL), SYMBOL != "") %>%
  pull(SYMBOL) %>%
  unique() %>%
  str_to_upper()

cat("Background size:", length(background_genes), "\n")

regulon_bg <- regulon_raw %>%
  filter(target %in% background_genes)

tf_sizes <- regulon_bg %>%
  count(tf, name = "target_size") %>%
  filter(target_size >= min_tf_target_size, target_size <= max_tf_target_size)

regulon_bg <- regulon_bg %>%
  semi_join(tf_sizes, by = "tf")

cat("TFs retained:", n_distinct(regulon_bg$tf), "\n")

write.csv(
  tf_sizes,
  "outputs/tf_analysis/tables/07_dorothea_tf_sizes_after_filter.csv",
  row.names = FALSE
)

write.csv(
  regulon_bg,
  "outputs/tf_analysis/tables/07_dorothea_regulon_used.csv",
  row.names = FALSE
)

############################################################
# 9. TF enrichment函数
############################################################

run_tf_enrichment <- function(query_genes, regulon_bg, background_genes, gene_set_name, set_type) {
  query_genes <- unique(str_to_upper(query_genes))
  query_genes <- intersect(query_genes, background_genes)
  
  if (length(query_genes) == 0) return(NULL)
  
  tf_list <- split(regulon_bg$target, regulon_bg$tf)
  
  res <- lapply(names(tf_list), function(tf_name) {
    tf_targets <- unique(tf_list[[tf_name]])
    
    a <- length(intersect(query_genes, tf_targets))
    b <- length(setdiff(query_genes, tf_targets))
    c <- length(setdiff(tf_targets, query_genes))
    d <- length(setdiff(background_genes, union(query_genes, tf_targets)))
    
    mat <- matrix(c(a, b, c, d), nrow = 2)
    
    pval <- tryCatch(
      fisher.test(mat, alternative = "greater")$p.value,
      error = function(e) NA_real_
    )
    
    overlap_genes <- sort(intersect(query_genes, tf_targets))
    
    data.frame(
      gene_set = gene_set_name,
      set_type = set_type,
      TF = tf_name,
      overlap = a,
      query_size = length(query_genes),
      tf_target_size = length(tf_targets),
      background_size = length(background_genes),
      pvalue = pval,
      overlap_genes = paste(overlap_genes, collapse = "/"),
      stringsAsFactors = FALSE
    )
  })
  
  bind_rows(res) %>%
    mutate(
      padj = p.adjust(pvalue, method = "BH"),
      gene_ratio = overlap / query_size,
      tf_ratio = overlap / tf_target_size,
      neg_log10_padj = -log10(padj)
    ) %>%
    arrange(padj, desc(overlap), TF)
}

############################################################
# 10. 批量运行函数
############################################################

run_gene_set_collection <- function(gene_sets, set_type_label, file_prefix) {
  all_results <- list()
  summary_list <- list()
  
  for (gs in names(gene_sets)) {
    cat("\n------------------------------------\n")
    cat("Running:", set_type_label, "-", gs, "\n")
    cat("Gene count:", length(gene_sets[[gs]]), "\n")
    
    res <- run_tf_enrichment(
      query_genes = gene_sets[[gs]],
      regulon_bg = regulon_bg,
      background_genes = background_genes,
      gene_set_name = gs,
      set_type = set_type_label
    )
    
    if (is.null(res) || nrow(res) == 0) {
      summary_list[[gs]] <- data.frame(
        gene_set = gs,
        set_type = set_type_label,
        n_query = length(gene_sets[[gs]]),
        n_sig_tf = 0,
        best_padj = NA_real_,
        stringsAsFactors = FALSE
      )
      next
    }
    
    write.csv(
      res,
      file.path("outputs/tf_analysis/tables", paste0(file_prefix, "_", gs, "_TF_all.csv")),
      row.names = FALSE
    )
    
    sig_res <- res %>%
      filter(!is.na(padj), padj <= padj_cutoff, overlap >= min_overlap_sig)
    
    if (nrow(sig_res) > 0) {
      write.csv(
        sig_res,
        file.path("outputs/tf_analysis/tables", paste0(file_prefix, "_", gs, "_TF_sig.csv")),
        row.names = FALSE
      )
    }
    
    best_padj_val <- suppressWarnings(min(res$padj, na.rm = TRUE))
    if (!is.finite(best_padj_val)) best_padj_val <- NA_real_
    
    summary_list[[gs]] <- data.frame(
      gene_set = gs,
      set_type = set_type_label,
      n_query = length(gene_sets[[gs]]),
      n_sig_tf = sum(res$padj <= padj_cutoff, na.rm = TRUE),
      best_padj = best_padj_val,
      stringsAsFactors = FALSE
    )
    
    all_results[[gs]] <- res
  }
  
  list(
    all = bind_rows(all_results),
    summary = bind_rows(summary_list)
  )
}

############################################################
# 11. 跑阶段 + 趋势 TF富集
############################################################

cat("====================================\n")
cat("Step 6: Running stage-based TF enrichment
")

stage_res <- run_gene_set_collection(
  gene_sets = stage_gene_sets,
  set_type_label = "Stage",
  file_prefix = "07_stage"
)

cat("====================================\n")
cat("Step 7: Running trend-based TF enrichment
")

trend_res <- run_gene_set_collection(
  gene_sets = trend_gene_sets,
  set_type_label = "Trend",
  file_prefix = "07_trend"
)

all_tf_res <- bind_rows(stage_res$all, trend_res$all)
all_tf_summary <- bind_rows(stage_res$summary, trend_res$summary)

write.csv(
  all_tf_res,
  "outputs/tf_analysis/tables/07_all_tf_enrichment_merged.csv",
  row.names = FALSE
)

write.csv(
  all_tf_summary,
  "outputs/tf_analysis/tables/07_all_tf_enrichment_summary.csv",
  row.names = FALSE
)

############################################################
# 12. 显著结果与top摘要
############################################################

tf_sig_all <- all_tf_res %>%
  filter(!is.na(padj), padj <= padj_cutoff, overlap >= min_overlap_sig)

write.csv(
  tf_sig_all,
  "outputs/tf_analysis/tables/07_all_tf_enrichment_sig_merged.csv",
  row.names = FALSE
)

top1_tf <- all_tf_res %>%
  filter(!is.na(padj)) %>%
  group_by(set_type, gene_set) %>%
  arrange(padj, desc(overlap)) %>%
  slice_head(n = 1) %>%
  ungroup()

write.csv(
  top1_tf,
  "outputs/tf_analysis/summary_tables/07_top1_tf_summary.csv",
  row.names = FALSE
)

top_tf_each <- all_tf_res %>%
  filter(!is.na(padj)) %>%
  group_by(set_type, gene_set) %>%
  arrange(padj, desc(overlap)) %>%
  slice_head(n = top_n_plot) %>%
  ungroup()

write.csv(
  top_tf_each,
  "outputs/tf_analysis/summary_tables/07_top_tf_each_gene_set.csv",
  row.names = FALSE
)

############################################################
# 13. 绘图函数
############################################################

save_plot <- function(p, file_stub, width = 9, height = 6) {
  ggsave(paste0(file_stub, ".pdf"), p, width = width, height = height)
  ggsave(paste0(file_stub, ".png"), p, width = width, height = height, dpi = 300)
}

make_count_barplot <- function(summary_df, set_type_name, set_order, outfile_stub) {
  subdf <- summary_df %>%
    filter(set_type == set_type_name) %>%
    mutate(gene_set = factor(gene_set, levels = set_order))
  
  if (nrow(subdf) == 0) return(NULL)
  
  p <- ggplot(subdf, aes(x = gene_set, y = n_sig_tf, fill = gene_set)) +
    geom_col(width = 0.7) +
    scale_fill_manual(values = gene_set_colors, drop = FALSE) +
    theme_bw(base_size = 12) +
    labs(
      title = paste0(set_type_name, "-based significant TF counts"),
      x = NULL,
      y = "Significant TF count"
    ) +
    theme(
      axis.text.x = element_text(angle = 35, hjust = 1),
      legend.position = "none",
      plot.title = element_text(hjust = 0.5)
    )
  
  save_plot(p, outfile_stub, width = 9, height = 5)
}

make_bubble_plot <- function(sig_df, set_type_name, set_order, outfile_stub, title_txt) {
  subdf <- sig_df %>%
    filter(set_type == set_type_name) %>%
    mutate(gene_set = factor(gene_set, levels = set_order))
  
  if (nrow(subdf) == 0) return(NULL)
  
  topdf <- subdf %>%
    group_by(gene_set) %>%
    arrange(padj, desc(overlap)) %>%
    slice_head(n = top_n_plot) %>%
    ungroup()
  
  if (nrow(topdf) == 0) return(NULL)
  
  topdf$TF <- factor(topdf$TF, levels = rev(unique(topdf$TF)))
  
  p <- ggplot(topdf, aes(x = gene_set, y = TF)) +
    geom_point(aes(size = overlap, color = neg_log10_padj)) +
    scale_color_gradient(low = "#74ADD1", high = "#D73027") +
    theme_bw(base_size = 12) +
    labs(
      title = title_txt,
      x = NULL,
      y = "TF",
      size = "Overlap",
      color = "-log10(adj.P)"
    ) +
    theme(
      axis.text.x = element_text(angle = 35, hjust = 1),
      plot.title = element_text(hjust = 0.5)
    )
  
  save_plot(p, outfile_stub, width = 10, height = 8)
}

make_faceted_barplot <- function(sig_df, set_type_name, set_order, outfile_stub, title_txt) {
  subdf <- sig_df %>%
    filter(set_type == set_type_name) %>%
    mutate(gene_set = factor(gene_set, levels = set_order))
  
  if (nrow(subdf) == 0) return(NULL)
  
  topdf <- subdf %>%
    group_by(gene_set) %>%
    arrange(padj, desc(overlap)) %>%
    slice_head(n = top_n_plot) %>%
    ungroup() %>%
    mutate(TF = forcats::fct_reorder(TF, neg_log10_padj))
  
  if (nrow(topdf) == 0) return(NULL)
  
  p <- ggplot(topdf, aes(x = neg_log10_padj, y = TF, fill = gene_set)) +
    geom_col() +
    facet_wrap(~ gene_set, scales = "free_y", ncol = 2) +
    scale_fill_manual(values = gene_set_colors, drop = FALSE) +
    theme_bw(base_size = 11) +
    labs(
      title = title_txt,
      x = "-log10(adj.P)",
      y = NULL
    ) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5),
      strip.background = element_rect(fill = "grey95"),
      strip.text = element_text(face = "bold")
    )
  
  save_plot(p, outfile_stub, width = 12, height = 10)
}

############################################################
# 14. 阶段分析图
############################################################

cat("====================================\n")
cat("Step 8: Plotting stage-based figures
")

make_count_barplot(
  all_tf_summary,
  set_type_name = "Stage",
  set_order = stage_set_order,
  outfile_stub = "outputs/tf_analysis/plots/07_stage_tf_count_barplot"
)

make_bubble_plot(
  tf_sig_all,
  set_type_name = "Stage",
  set_order = stage_set_order,
  outfile_stub = "outputs/tf_analysis/plots/07_stage_top_tf_bubble",
  title_txt = "Top enriched TFs across stage-based gene sets"
)

make_faceted_barplot(
  tf_sig_all,
  set_type_name = "Stage",
  set_order = stage_set_order,
  outfile_stub = "outputs/tf_analysis/plots/07_stage_top_tf_faceted_barplot",
  title_txt = "Top enriched TFs by stage-based gene sets"
)

############################################################
# 15. 趋势分析图
############################################################

cat("====================================\n")
cat("Step 9: Plotting trend-based figures
")

make_count_barplot(
  all_tf_summary,
  set_type_name = "Trend",
  set_order = trend_set_order,
  outfile_stub = "outputs/tf_analysis/plots/07_trend_tf_count_barplot"
)

make_bubble_plot(
  tf_sig_all,
  set_type_name = "Trend",
  set_order = trend_set_order,
  outfile_stub = "outputs/tf_analysis/plots/07_trend_top_tf_bubble",
  title_txt = "Top enriched TFs across trend-based gene sets"
)

make_faceted_barplot(
  tf_sig_all,
  set_type_name = "Trend",
  set_order = trend_set_order,
  outfile_stub = "outputs/tf_analysis/plots/07_trend_top_tf_faceted_barplot",
  title_txt = "Top enriched TFs by trend-based gene sets"
)

############################################################
# 16. 总览图：Stage + Trend 合并
############################################################

cat("====================================\n")
cat("Step 10: Plotting merged overview
")

overview_df <- all_tf_summary %>%
  mutate(
    best_signal = -log10(best_padj),
    best_signal = ifelse(is.infinite(best_signal), NA, best_signal)
  )

p_overview <- ggplot(overview_df, aes(x = gene_set, y = set_type)) +
  geom_point(aes(size = n_sig_tf, color = best_signal)) +
  scale_color_gradient(low = "#BDBDBD", high = "#D73027", na.value = "grey85") +
  theme_bw(base_size = 12) +
  labs(
    title = "TF enrichment overview across all gene sets",
    x = NULL,
    y = NULL,
    size = "N significant TFs",
    color = "-log10(best adj.P)"
  ) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    plot.title = element_text(hjust = 0.5)
  )

save_plot(
  p_overview,
  "outputs/tf_analysis/summary_plots/07_tf_enrichment_overview",
  width = 10,
  height = 4
)

############################################################
# 17. Top1 TF标注图
############################################################

if (nrow(top1_tf) > 0) {
  top1_tf2 <- top1_tf %>%
    mutate(
      label = paste0(TF, "\n(", overlap, " genes)")
    )
  
  p_top1 <- ggplot(top1_tf2, aes(x = gene_set, y = -log10(padj), fill = gene_set)) +
    geom_col(width = 0.7) +
    geom_text(aes(label = label), angle = 90, hjust = -0.05, size = 3) +
    scale_fill_manual(values = gene_set_colors, drop = FALSE) +
    facet_wrap(~ set_type, scales = "free_x") +
    theme_bw(base_size = 12) +
    labs(
      title = "Top TF for each gene set",
      x = NULL,
      y = "-log10(adj.P)"
    ) +
    theme(
      axis.text.x = element_text(angle = 35, hjust = 1),
      legend.position = "none",
      plot.title = element_text(hjust = 0.5)
    )
  
  save_plot(
    p_top1,
    "outputs/tf_analysis/summary_plots/07_top1_tf_barplot",
    width = 12,
    height = 7
  )
}

############################################################
# 18. sessionInfo
############################################################

writeLines(
  capture.output(sessionInfo()),
  "outputs/tf_analysis/tables/07_sessionInfo.txt"
)

cat("====================================\n")
cat("All TF analysis done.\n")
