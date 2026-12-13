############################################################
# 05_common_trend_across_celllines_enhanced.R
# 基于 03 输出的 group mean VST 表，提取 251 / 87 两个细胞系
# 在 WT -> CIN -> Treat -> Relapse 过程中的共同变化趋势
# 增强版：增加先升后降 / 先降后升 / CIN特异 / Treat特异 / Relapse特异
############################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(ggplot2)
  library(rlang)
})

dir.create("outputs/tables/common_trend", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/plots/common_trend", showWarnings = FALSE, recursive = TRUE)

############################################################
# 1. 参数
############################################################

group_order <- c("WT", "CIN", "Treat", "Relapse")

# 持续趋势阈值
min_delta <- 1.0
rho_cutoff <- 0.6

# 单调容忍度
mono_tolerance <- 0

# 峰/谷特异模式阈值
peak_delta <- 0.8

# 热图最多显示基因数
top_n_heatmap <- 50

# 趋势折线图显示基因数
top_n_lineplot <- 12

############################################################
# 2. 文件路径
############################################################

group_mean_251_file <- "outputs/tables/251/03_vst_group_mean_251.csv"
group_mean_87_file  <- "outputs/tables/87/03_vst_group_mean_87.csv"

vsd_251_file <- "data/processed/rds/vsd_251_4groups.rds"
vsd_87_file  <- "data/processed/rds/vsd_87_4groups.rds"

anno_file <- "data/processed/gene_annotation.csv"

############################################################
# 3. 工具函数
############################################################

is_monotonic_up <- function(x, tol = 0) {
  all(diff(x) >= -tol)
}

is_monotonic_down <- function(x, tol = 0) {
  all(diff(x) <= tol)
}

make_display_name <- function(gene_name, ensembl_gene_id) {
  out <- ifelse(!is.na(gene_name) & gene_name != "", gene_name, ensembl_gene_id)
  make.unique(out)
}

read_group_mean_table <- function(file, cell_tag) {
  if (!file.exists(file)) return(NULL)
  
  df <- read.csv(file, check.names = FALSE, stringsAsFactors = FALSE)
  
  required_cols <- c("ensembl_gene_id", "WT", "CIN", "Treat", "Relapse")
  miss_cols <- setdiff(required_cols, colnames(df))
  if (length(miss_cols) > 0) {
    stop("Group mean file missing columns in ", file, ": ", paste(miss_cols, collapse = ", "))
  }
  
  keep_cols <- intersect(
    c("ensembl_gene_id", "gene_name", "WT", "CIN", "Treat", "Relapse"),
    colnames(df)
  )
  df <- df[, keep_cols, drop = FALSE]
  
  colnames(df)[colnames(df) %in% c("WT", "CIN", "Treat", "Relapse")] <-
    paste0(cell_tag, "_", c("WT", "CIN", "Treat", "Relapse"))
  
  df
}

get_group_mean_from_vsd <- function(vsd_file, cell_tag, group_order) {
  if (!file.exists(vsd_file)) {
    stop("Neither group mean file nor vsd file found for cell line ", cell_tag)
  }
  
  obj <- readRDS(vsd_file)
  expr_mat <- assay(obj)
  meta_df <- as.data.frame(colData(obj))
  
  if (!("sample_type" %in% colnames(meta_df))) {
    stop("sample_type not found in colData: ", vsd_file)
  }
  
  meta_df$sample_id <- rownames(meta_df)
  meta_df$sample_type <- factor(meta_df$sample_type, levels = group_order)
  meta_df <- meta_df %>% filter(sample_id %in% colnames(expr_mat))
  expr_mat <- expr_mat[, meta_df$sample_id, drop = FALSE]
  
  mean_list <- lapply(group_order, function(g) {
    smp <- meta_df$sample_id[meta_df$sample_type == g]
    if (length(smp) == 0) {
      rep(NA_real_, nrow(expr_mat))
    } else if (length(smp) == 1) {
      as.numeric(expr_mat[, smp])
    } else {
      rowMeans(expr_mat[, smp, drop = FALSE], na.rm = TRUE)
    }
  })
  
  mean_df <- as.data.frame(mean_list, stringsAsFactors = FALSE)
  colnames(mean_df) <- paste0(cell_tag, "_", group_order)
  mean_df$ensembl_gene_id <- rownames(expr_mat)
  mean_df <- mean_df %>% relocate(ensembl_gene_id)
  
  mean_df
}

load_or_build_group_mean <- function(group_mean_file, vsd_file, cell_tag, group_order) {
  if (file.exists(group_mean_file)) {
    message("Using group mean file: ", group_mean_file)
    return(read_group_mean_table(group_mean_file, cell_tag))
  } else {
    message("Group mean file not found, fallback to vsd: ", vsd_file)
    return(get_group_mean_from_vsd(vsd_file, cell_tag, group_order))
  }
}

calc_trend_metrics_one_cellline <- function(df, prefix, tol = 0) {
  wt  <- df[[paste0(prefix, "_WT")]]
  cin <- df[[paste0(prefix, "_CIN")]]
  trt <- df[[paste0(prefix, "_Treat")]]
  rel <- df[[paste0(prefix, "_Relapse")]]
  
  stage_num <- c(1, 2, 3, 4)
  mat4 <- cbind(wt, cin, trt, rel)
  
  rho_vec <- apply(mat4, 1, function(x) {
    if (any(is.na(x))) return(NA_real_)
    suppressWarnings(cor(stage_num, x, method = "spearman"))
  })
  
  mono_up_vec <- apply(mat4, 1, function(x) {
    if (any(is.na(x))) return(NA)
    is_monotonic_up(x, tol = tol)
  })
  
  mono_down_vec <- apply(mat4, 1, function(x) {
    if (any(is.na(x))) return(NA)
    is_monotonic_down(x, tol = tol)
  })
  
  out <- data.frame(
    delta = rel - wt,
    rho = rho_vec,
    mono_up = mono_up_vec,
    mono_down = mono_down_vec,
    stringsAsFactors = FALSE
  )
  
  colnames(out) <- c(
    paste0("delta_", prefix),
    paste0("rho_", prefix),
    paste0("mono_up_", prefix),
    paste0("mono_down_", prefix)
  )
  
  out
}

build_heatmap_matrix <- function(df) {
  mat <- as.matrix(df[, c(
    "251_WT", "251_CIN", "251_Treat", "251_Relapse",
    "87_WT", "87_CIN", "87_Treat", "87_Relapse"
  )])
  
  rownames(mat) <- df$display_name
  mat_z <- t(scale(t(mat)))
  mat_z[is.na(mat_z)] <- 0
  mat_z
}

plot_heatmap_base <- function(mat, outfile, main_txt = "Heatmap") {
  if (!requireNamespace("pheatmap", quietly = TRUE)) {
    message("Package 'pheatmap' not installed, skip: ", outfile)
    return(NULL)
  }
  
  pheatmap::pheatmap(
    mat,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    scale = "none",
    color = colorRampPalette(c("#4575B4", "white", "#D73027"))(100),
    fontsize_row = 7,
    fontsize_col = 10,
    main = main_txt,
    filename = outfile,
    width = 8,
    height = 10
  )
}

plot_top_trend_lines <- function(df, gene_set_name, outfile_prefix, top_n = 12) {
  if (nrow(df) == 0) return(NULL)
  
  top_df <- df %>%
    mutate(
      mean_abs_signal = rowMeans(
        cbind(
          abs(.data[["251_Relapse"]] - .data[["251_WT"]]),
          abs(.data[["87_Relapse"]] - .data[["87_WT"]])
        ),
        na.rm = TRUE
      )
    ) %>%
    arrange(desc(mean_abs_signal)) %>%
    head(top_n)
  
  long_df <- top_df %>%
    select(
      display_name,
      all_of(c(
        "251_WT", "251_CIN", "251_Treat", "251_Relapse",
        "87_WT", "87_CIN", "87_Treat", "87_Relapse"
      ))
    ) %>%
    pivot_longer(
      cols = -display_name,
      names_to = "cell_stage",
      values_to = "expr"
    ) %>%
    separate(cell_stage, into = c("cell_line", "stage"), sep = "_", remove = TRUE) %>%
    mutate(stage = factor(stage, levels = c("WT", "CIN", "Treat", "Relapse")))
  
  p <- ggplot(long_df, aes(x = stage, y = expr, group = cell_line, color = cell_line)) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2) +
    facet_wrap(~ display_name, scales = "free_y") +
    theme_bw(base_size = 12) +
    labs(
      title = paste0("Top ", top_n, " genes: ", gene_set_name),
      x = NULL,
      y = "Mean VST expression"
    )
  
  ggsave(paste0(outfile_prefix, ".pdf"), p, width = 11, height = 8)
  ggsave(paste0(outfile_prefix, ".png"), p, width = 11, height = 8, dpi = 300)
}

############################################################
# 4. 模式判定函数
############################################################

is_rise_fall <- function(wt, cin, trt, rel, delta = 0.8) {
  peak_mid <- pmax(cin, trt)
  (peak_mid - wt >= delta) & (peak_mid - rel >= delta)
}

is_fall_rise <- function(wt, cin, trt, rel, delta = 0.8) {
  valley_mid <- pmin(cin, trt)
  (wt - valley_mid >= delta) & (rel - valley_mid >= delta)
}

is_cin_specific_up <- function(wt, cin, trt, rel, delta = 0.8) {
  (cin - wt >= delta) & (cin - trt >= delta) & (cin - rel >= delta)
}

is_cin_specific_down <- function(wt, cin, trt, rel, delta = 0.8) {
  (wt - cin >= delta) & (trt - cin >= delta) & (rel - cin >= delta)
}

is_treat_specific_up <- function(wt, cin, trt, rel, delta = 0.8) {
  (trt - wt >= delta) & (trt - cin >= delta) & (trt - rel >= delta)
}

is_treat_specific_down <- function(wt, cin, trt, rel, delta = 0.8) {
  (wt - trt >= delta) & (cin - trt >= delta) & (rel - trt >= delta)
}

is_relapse_specific_up <- function(wt, cin, trt, rel, delta = 0.8) {
  (rel - wt >= delta) & (rel - cin >= delta) & (rel - trt >= delta)
}

is_relapse_specific_down <- function(wt, cin, trt, rel, delta = 0.8) {
  (wt - rel >= delta) & (cin - rel >= delta) & (trt - rel >= delta)
}

############################################################
# 5. 读取数据
############################################################

mean_251 <- load_or_build_group_mean(
  group_mean_file = group_mean_251_file,
  vsd_file = vsd_251_file,
  cell_tag = "251",
  group_order = group_order
)

mean_87 <- load_or_build_group_mean(
  group_mean_file = group_mean_87_file,
  vsd_file = vsd_87_file,
  cell_tag = "87",
  group_order = group_order
)

gene_anno <- NULL
if (file.exists(anno_file)) {
  gene_anno <- read.csv(
    anno_file,
    check.names = FALSE,
    stringsAsFactors = FALSE
  ) %>%
    distinct(ensembl_gene_id, .keep_all = TRUE)
}

############################################################
# 6. 合并 251 / 87
############################################################

trend_df <- mean_251 %>%
  full_join(mean_87, by = "ensembl_gene_id", suffix = c(".251", ".87"))

if ("gene_name.251" %in% colnames(trend_df) || "gene_name.87" %in% colnames(trend_df)) {
  trend_df$gene_name <- dplyr::coalesce(
    if ("gene_name.251" %in% colnames(trend_df)) trend_df$gene_name.251 else NA_character_,
    if ("gene_name.87" %in% colnames(trend_df)) trend_df$gene_name.87 else NA_character_
  )
  
  trend_df <- trend_df %>%
    select(-any_of(c("gene_name.251", "gene_name.87")))
}

if (!("gene_name" %in% colnames(trend_df)) && !is.null(gene_anno)) {
  if ("gene_name" %in% colnames(gene_anno)) {
    trend_df <- trend_df %>%
      left_join(gene_anno[, c("ensembl_gene_id", "gene_name")], by = "ensembl_gene_id")
  }
}

trend_df$display_name <- make_display_name(
  gene_name = if ("gene_name" %in% colnames(trend_df)) trend_df$gene_name else rep(NA, nrow(trend_df)),
  ensembl_gene_id = trend_df$ensembl_gene_id
)

############################################################
# 7. 计算基础趋势指标
############################################################

metrics_251 <- calc_trend_metrics_one_cellline(trend_df, "251", tol = mono_tolerance)
metrics_87  <- calc_trend_metrics_one_cellline(trend_df, "87", tol = mono_tolerance)

trend_df <- bind_cols(trend_df, metrics_251, metrics_87)

############################################################
# 8. 计算增强趋势分类布尔列
############################################################

# 251
trend_df$rise_fall_251 <- is_rise_fall(
  trend_df[["251_WT"]], trend_df[["251_CIN"]], trend_df[["251_Treat"]], trend_df[["251_Relapse"]],
  delta = peak_delta
)

trend_df$fall_rise_251 <- is_fall_rise(
  trend_df[["251_WT"]], trend_df[["251_CIN"]], trend_df[["251_Treat"]], trend_df[["251_Relapse"]],
  delta = peak_delta
)

trend_df$cin_specific_up_251 <- is_cin_specific_up(
  trend_df[["251_WT"]], trend_df[["251_CIN"]], trend_df[["251_Treat"]], trend_df[["251_Relapse"]],
  delta = peak_delta
)

trend_df$cin_specific_down_251 <- is_cin_specific_down(
  trend_df[["251_WT"]], trend_df[["251_CIN"]], trend_df[["251_Treat"]], trend_df[["251_Relapse"]],
  delta = peak_delta
)

trend_df$treat_specific_up_251 <- is_treat_specific_up(
  trend_df[["251_WT"]], trend_df[["251_CIN"]], trend_df[["251_Treat"]], trend_df[["251_Relapse"]],
  delta = peak_delta
)

trend_df$treat_specific_down_251 <- is_treat_specific_down(
  trend_df[["251_WT"]], trend_df[["251_CIN"]], trend_df[["251_Treat"]], trend_df[["251_Relapse"]],
  delta = peak_delta
)

trend_df$relapse_specific_up_251 <- is_relapse_specific_up(
  trend_df[["251_WT"]], trend_df[["251_CIN"]], trend_df[["251_Treat"]], trend_df[["251_Relapse"]],
  delta = peak_delta
)

trend_df$relapse_specific_down_251 <- is_relapse_specific_down(
  trend_df[["251_WT"]], trend_df[["251_CIN"]], trend_df[["251_Treat"]], trend_df[["251_Relapse"]],
  delta = peak_delta
)

# 87
trend_df$rise_fall_87 <- is_rise_fall(
  trend_df[["87_WT"]], trend_df[["87_CIN"]], trend_df[["87_Treat"]], trend_df[["87_Relapse"]],
  delta = peak_delta
)

trend_df$fall_rise_87 <- is_fall_rise(
  trend_df[["87_WT"]], trend_df[["87_CIN"]], trend_df[["87_Treat"]], trend_df[["87_Relapse"]],
  delta = peak_delta
)

trend_df$cin_specific_up_87 <- is_cin_specific_up(
  trend_df[["87_WT"]], trend_df[["87_CIN"]], trend_df[["87_Treat"]], trend_df[["87_Relapse"]],
  delta = peak_delta
)

trend_df$cin_specific_down_87 <- is_cin_specific_down(
  trend_df[["87_WT"]], trend_df[["87_CIN"]], trend_df[["87_Treat"]], trend_df[["87_Relapse"]],
  delta = peak_delta
)

trend_df$treat_specific_up_87 <- is_treat_specific_up(
  trend_df[["87_WT"]], trend_df[["87_CIN"]], trend_df[["87_Treat"]], trend_df[["87_Relapse"]],
  delta = peak_delta
)

trend_df$treat_specific_down_87 <- is_treat_specific_down(
  trend_df[["87_WT"]], trend_df[["87_CIN"]], trend_df[["87_Treat"]], trend_df[["87_Relapse"]],
  delta = peak_delta
)

trend_df$relapse_specific_up_87 <- is_relapse_specific_up(
  trend_df[["87_WT"]], trend_df[["87_CIN"]], trend_df[["87_Treat"]], trend_df[["87_Relapse"]],
  delta = peak_delta
)

trend_df$relapse_specific_down_87 <- is_relapse_specific_down(
  trend_df[["87_WT"]], trend_df[["87_CIN"]], trend_df[["87_Treat"]], trend_df[["87_Relapse"]],
  delta = peak_delta
)

############################################################
# 9. 定义共同趋势基因集
############################################################

common_up <- trend_df %>%
  filter(
    !is.na(delta_251), !is.na(delta_87),
    !is.na(rho_251), !is.na(rho_87),
    delta_251 >= min_delta,
    delta_87 >= min_delta,
    rho_251 >= rho_cutoff,
    rho_87 >= rho_cutoff
  ) %>%
  mutate(mean_delta = (delta_251 + delta_87) / 2) %>%
  arrange(desc(mean_delta))

common_down <- trend_df %>%
  filter(
    !is.na(delta_251), !is.na(delta_87),
    !is.na(rho_251), !is.na(rho_87),
    delta_251 <= -min_delta,
    delta_87 <= -min_delta,
    rho_251 <= -rho_cutoff,
    rho_87 <= -rho_cutoff
  ) %>%
  mutate(mean_delta = (delta_251 + delta_87) / 2) %>%
  arrange(mean_delta)

strict_common_up <- trend_df %>%
  filter(
    mono_up_251 == TRUE,
    mono_up_87 == TRUE,
    delta_251 > 0,
    delta_87 > 0
  ) %>%
  mutate(mean_delta = (delta_251 + delta_87) / 2) %>%
  arrange(desc(mean_delta))

strict_common_down <- trend_df %>%
  filter(
    mono_down_251 == TRUE,
    mono_down_87 == TRUE,
    delta_251 < 0,
    delta_87 < 0
  ) %>%
  mutate(mean_delta = (delta_251 + delta_87) / 2) %>%
  arrange(mean_delta)

rise_fall_common <- trend_df %>%
  filter(rise_fall_251 == TRUE, rise_fall_87 == TRUE) %>%
  mutate(
    pattern_score = rowMeans(
      cbind(
        pmax(.data[["251_CIN"]], .data[["251_Treat"]]) - pmax(.data[["251_WT"]], .data[["251_Relapse"]]),
        pmax(.data[["87_CIN"]], .data[["87_Treat"]]) - pmax(.data[["87_WT"]], .data[["87_Relapse"]])
      ),
      na.rm = TRUE
    )
  ) %>%
  arrange(desc(pattern_score))

fall_rise_common <- trend_df %>%
  filter(fall_rise_251 == TRUE, fall_rise_87 == TRUE) %>%
  mutate(
    pattern_score = rowMeans(
      cbind(
        pmin(.data[["251_WT"]], .data[["251_Relapse"]]) - pmin(.data[["251_CIN"]], .data[["251_Treat"]]),
        pmin(.data[["87_WT"]], .data[["87_Relapse"]]) - pmin(.data[["87_CIN"]], .data[["87_Treat"]])
      ),
      na.rm = TRUE
    )
  ) %>%
  arrange(desc(pattern_score))

cin_specific_up_common <- trend_df %>%
  filter(cin_specific_up_251 == TRUE, cin_specific_up_87 == TRUE) %>%
  mutate(
    pattern_score = rowMeans(
      cbind(
        .data[["251_CIN"]] - pmax(.data[["251_WT"]], .data[["251_Treat"]], .data[["251_Relapse"]]),
        .data[["87_CIN"]] - pmax(.data[["87_WT"]], .data[["87_Treat"]], .data[["87_Relapse"]])
      ),
      na.rm = TRUE
    )
  ) %>%
  arrange(desc(pattern_score))

cin_specific_down_common <- trend_df %>%
  filter(cin_specific_down_251 == TRUE, cin_specific_down_87 == TRUE) %>%
  mutate(
    pattern_score = rowMeans(
      cbind(
        pmin(.data[["251_WT"]], .data[["251_Treat"]], .data[["251_Relapse"]]) - .data[["251_CIN"]],
        pmin(.data[["87_WT"]], .data[["87_Treat"]], .data[["87_Relapse"]]) - .data[["87_CIN"]]
      ),
      na.rm = TRUE
    )
  ) %>%
  arrange(desc(pattern_score))

treat_specific_up_common <- trend_df %>%
  filter(treat_specific_up_251 == TRUE, treat_specific_up_87 == TRUE) %>%
  mutate(
    pattern_score = rowMeans(
      cbind(
        .data[["251_Treat"]] - pmax(.data[["251_WT"]], .data[["251_CIN"]], .data[["251_Relapse"]]),
        .data[["87_Treat"]] - pmax(.data[["87_WT"]], .data[["87_CIN"]], .data[["87_Relapse"]])
      ),
      na.rm = TRUE
    )
  ) %>%
  arrange(desc(pattern_score))

treat_specific_down_common <- trend_df %>%
  filter(treat_specific_down_251 == TRUE, treat_specific_down_87 == TRUE) %>%
  mutate(
    pattern_score = rowMeans(
      cbind(
        pmin(.data[["251_WT"]], .data[["251_CIN"]], .data[["251_Relapse"]]) - .data[["251_Treat"]],
        pmin(.data[["87_WT"]], .data[["87_CIN"]], .data[["87_Relapse"]]) - .data[["87_Treat"]]
      ),
      na.rm = TRUE
    )
  ) %>%
  arrange(desc(pattern_score))

relapse_specific_up_common <- trend_df %>%
  filter(relapse_specific_up_251 == TRUE, relapse_specific_up_87 == TRUE) %>%
  mutate(
    pattern_score = rowMeans(
      cbind(
        .data[["251_Relapse"]] - pmax(.data[["251_WT"]], .data[["251_CIN"]], .data[["251_Treat"]]),
        .data[["87_Relapse"]] - pmax(.data[["87_WT"]], .data[["87_CIN"]], .data[["87_Treat"]])
      ),
      na.rm = TRUE
    )
  ) %>%
  arrange(desc(pattern_score))

relapse_specific_down_common <- trend_df %>%
  filter(relapse_specific_down_251 == TRUE, relapse_specific_down_87 == TRUE) %>%
  mutate(
    pattern_score = rowMeans(
      cbind(
        pmin(.data[["251_WT"]], .data[["251_CIN"]], .data[["251_Treat"]]) - .data[["251_Relapse"]],
        pmin(.data[["87_WT"]], .data[["87_CIN"]], .data[["87_Treat"]]) - .data[["87_Relapse"]]
      ),
      na.rm = TRUE
    )
  ) %>%
  arrange(desc(pattern_score))

############################################################
# 10. 给总表加统一分类
############################################################

trend_df <- trend_df %>%
  mutate(
    is_common_up = ensembl_gene_id %in% common_up$ensembl_gene_id,
    is_common_down = ensembl_gene_id %in% common_down$ensembl_gene_id,
    is_strict_common_up = ensembl_gene_id %in% strict_common_up$ensembl_gene_id,
    is_strict_common_down = ensembl_gene_id %in% strict_common_down$ensembl_gene_id,
    is_rise_fall_common = ensembl_gene_id %in% rise_fall_common$ensembl_gene_id,
    is_fall_rise_common = ensembl_gene_id %in% fall_rise_common$ensembl_gene_id,
    is_cin_specific_up_common = ensembl_gene_id %in% cin_specific_up_common$ensembl_gene_id,
    is_cin_specific_down_common = ensembl_gene_id %in% cin_specific_down_common$ensembl_gene_id,
    is_treat_specific_up_common = ensembl_gene_id %in% treat_specific_up_common$ensembl_gene_id,
    is_treat_specific_down_common = ensembl_gene_id %in% treat_specific_down_common$ensembl_gene_id,
    is_relapse_specific_up_common = ensembl_gene_id %in% relapse_specific_up_common$ensembl_gene_id,
    is_relapse_specific_down_common = ensembl_gene_id %in% relapse_specific_down_common$ensembl_gene_id
  )

trend_df$trend_class <- "Other"

trend_df$trend_class[trend_df$is_common_up] <- "Common_Up"
trend_df$trend_class[trend_df$is_common_down] <- "Common_Down"
trend_df$trend_class[trend_df$is_strict_common_up] <- "Strict_Common_Up"
trend_df$trend_class[trend_df$is_strict_common_down] <- "Strict_Common_Down"

trend_df$trend_class[trend_df$is_rise_fall_common] <- "Rise_Fall"
trend_df$trend_class[trend_df$is_fall_rise_common] <- "Fall_Rise"

trend_df$trend_class[trend_df$is_cin_specific_up_common] <- "CIN_Specific_Up"
trend_df$trend_class[trend_df$is_cin_specific_down_common] <- "CIN_Specific_Down"

trend_df$trend_class[trend_df$is_treat_specific_up_common] <- "Treat_Specific_Up"
trend_df$trend_class[trend_df$is_treat_specific_down_common] <- "Treat_Specific_Down"

trend_df$trend_class[trend_df$is_relapse_specific_up_common] <- "Relapse_Specific_Up"
trend_df$trend_class[trend_df$is_relapse_specific_down_common] <- "Relapse_Specific_Down"

############################################################
# 11. 输出表格
############################################################

write.csv(
  trend_df,
  "outputs/tables/common_trend/05_all_gene_trends_enhanced.csv",
  row.names = FALSE
)

write.csv(common_up,
          "outputs/tables/common_trend/05_common_up_genes.csv",
          row.names = FALSE)

write.csv(common_down,
          "outputs/tables/common_trend/05_common_down_genes.csv",
          row.names = FALSE)

write.csv(strict_common_up,
          "outputs/tables/common_trend/05_strict_common_up_genes.csv",
          row.names = FALSE)

write.csv(strict_common_down,
          "outputs/tables/common_trend/05_strict_common_down_genes.csv",
          row.names = FALSE)

write.csv(rise_fall_common,
          "outputs/tables/common_trend/05_rise_fall_common_genes.csv",
          row.names = FALSE)

write.csv(fall_rise_common,
          "outputs/tables/common_trend/05_fall_rise_common_genes.csv",
          row.names = FALSE)

write.csv(cin_specific_up_common,
          "outputs/tables/common_trend/05_cin_specific_up_common_genes.csv",
          row.names = FALSE)

write.csv(cin_specific_down_common,
          "outputs/tables/common_trend/05_cin_specific_down_common_genes.csv",
          row.names = FALSE)

write.csv(treat_specific_up_common,
          "outputs/tables/common_trend/05_treat_specific_up_common_genes.csv",
          row.names = FALSE)

write.csv(treat_specific_down_common,
          "outputs/tables/common_trend/05_treat_specific_down_common_genes.csv",
          row.names = FALSE)

write.csv(relapse_specific_up_common,
          "outputs/tables/common_trend/05_relapse_specific_up_common_genes.csv",
          row.names = FALSE)

write.csv(relapse_specific_down_common,
          "outputs/tables/common_trend/05_relapse_specific_down_common_genes.csv",
          row.names = FALSE)

summary_df <- data.frame(
  category = c(
    "All_genes",
    "Common_Up",
    "Common_Down",
    "Strict_Common_Up",
    "Strict_Common_Down",
    "Rise_Fall",
    "Fall_Rise",
    "CIN_Specific_Up",
    "CIN_Specific_Down",
    "Treat_Specific_Up",
    "Treat_Specific_Down",
    "Relapse_Specific_Up",
    "Relapse_Specific_Down"
  ),
  n_genes = c(
    nrow(trend_df),
    nrow(common_up),
    nrow(common_down),
    nrow(strict_common_up),
    nrow(strict_common_down),
    nrow(rise_fall_common),
    nrow(fall_rise_common),
    nrow(cin_specific_up_common),
    nrow(cin_specific_down_common),
    nrow(treat_specific_up_common),
    nrow(treat_specific_down_common),
    nrow(relapse_specific_up_common),
    nrow(relapse_specific_down_common)
  ),
  stringsAsFactors = FALSE
)

write.csv(
  summary_df,
  "outputs/tables/common_trend/05_common_trend_summary_enhanced.csv",
  row.names = FALSE
)

print(summary_df)

############################################################
# 12. 热图
############################################################

plot_one_heatmap <- function(df, file, title_txt, top_n = 50) {
  if (nrow(df) == 0) return(NULL)
  
  plot_df <- df %>% head(top_n)
  mat <- build_heatmap_matrix(plot_df)
  plot_heatmap_base(mat, file, title_txt)
}

plot_one_heatmap(
  common_up,
  "outputs/plots/common_trend/05_heatmap_common_up.pdf",
  "Common Up Trend",
  top_n = top_n_heatmap
)

plot_one_heatmap(
  common_down,
  "outputs/plots/common_trend/05_heatmap_common_down.pdf",
  "Common Down Trend",
  top_n = top_n_heatmap
)

plot_one_heatmap(
  rise_fall_common,
  "outputs/plots/common_trend/05_heatmap_rise_fall.pdf",
  "Rise-Fall Trend",
  top_n = top_n_heatmap
)

plot_one_heatmap(
  fall_rise_common,
  "outputs/plots/common_trend/05_heatmap_fall_rise.pdf",
  "Fall-Rise Trend",
  top_n = top_n_heatmap
)

plot_one_heatmap(
  cin_specific_up_common,
  "outputs/plots/common_trend/05_heatmap_cin_specific_up.pdf",
  "CIN Specific Up",
  top_n = top_n_heatmap
)

plot_one_heatmap(
  treat_specific_up_common,
  "outputs/plots/common_trend/05_heatmap_treat_specific_up.pdf",
  "Treat Specific Up",
  top_n = top_n_heatmap
)

plot_one_heatmap(
  relapse_specific_up_common,
  "outputs/plots/common_trend/05_heatmap_relapse_specific_up.pdf",
  "Relapse Specific Up",
  top_n = top_n_heatmap
)

############################################################
# 13. top genes 趋势折线图
############################################################

plot_top_trend_lines(
  common_up,
  "Common Up",
  "outputs/plots/common_trend/05_top_common_up_trend",
  top_n = top_n_lineplot
)

plot_top_trend_lines(
  common_down,
  "Common Down",
  "outputs/plots/common_trend/05_top_common_down_trend",
  top_n = top_n_lineplot
)

plot_top_trend_lines(
  rise_fall_common,
  "Rise-Fall",
  "outputs/plots/common_trend/05_top_rise_fall_trend",
  top_n = top_n_lineplot
)

plot_top_trend_lines(
  fall_rise_common,
  "Fall-Rise",
  "outputs/plots/common_trend/05_top_fall_rise_trend",
  top_n = top_n_lineplot
)

plot_top_trend_lines(
  cin_specific_up_common,
  "CIN Specific Up",
  "outputs/plots/common_trend/05_top_cin_specific_up_trend",
  top_n = top_n_lineplot
)

plot_top_trend_lines(
  treat_specific_up_common,
  "Treat Specific Up",
  "outputs/plots/common_trend/05_top_treat_specific_up_trend",
  top_n = top_n_lineplot
)

plot_top_trend_lines(
  relapse_specific_up_common,
  "Relapse Specific Up",
  "outputs/plots/common_trend/05_top_relapse_specific_up_trend",
  top_n = top_n_lineplot
)

############################################################
# 14. sessionInfo
############################################################

writeLines(
  capture.output(sessionInfo()),
  "outputs/tables/common_trend/05_sessionInfo.txt"
)
