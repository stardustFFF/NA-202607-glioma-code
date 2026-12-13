# ============================================================
# 03D_senescence_score_survival_extended_analysis.R
#
# 功能：
# 基于 03C2 输出的 sample-level senescence scores + clinic 表，
# 系统评估 malignant-cell senescence score 与 OS/PFS 预后的关系。
#
# 包括：
# 1. 连续 Cox：单个 gene set score
# 2. Spearman：score vs survival time
# 3. 散点图：score vs OS/PFS time
# 4. High/Low score 分组 survival time 箱线图
# 5. Integrated Senescence Score
# 6. Integrated score Cox / Spearman / KM
# 7. Cox forest plot
# 8. Short vs Long survival group score comparison
#
# 注意：
# OS_event: 1 = death, 0 = censored/alive
# PFS_event: 1 = relapse/progression, 0 = censored/no relapse
# ============================================================

rm(list = ls())
gc()

options(stringsAsFactors = FALSE)
set.seed(1234)

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(survival)
  library(survminer)
})

cat("=================================================\n")
cat("03D Senescence Score Extended Survival Analysis
")
cat("=================================================\n")

# =================================================
# 0. 参数区：路径沿用 03C2
# =================================================

proj_dir <- "R:/SY_IDHwtScRNA"

input_root <- file.path(
  proj_dir,
  "03_results", "malignant_analysis",
  "03C2_malignant_geneset_score_survival_KM"
)

input_table <- file.path(
  input_root,
  "tables",
  "sample_level_geneset_scores_with_clinic_for_survival.csv"
)

out_root <- file.path(
  proj_dir,
  "03_results", "malignant_analysis",
  "03D_senescence_score_survival_extended_analysis"
)

table_dir <- file.path(out_root, "tables")
plot_dir <- file.path(out_root, "plots")

cox_plot_dir <- file.path(plot_dir, "01_cox_forest")
scatter_dir <- file.path(plot_dir, "02_score_vs_survival_time_scatter")
box_dir <- file.path(plot_dir, "03_score_group_survival_time_boxplot")
km_dir <- file.path(plot_dir, "04_integrated_score_KM")
shortlong_dir <- file.path(plot_dir, "05_short_long_survival_score_comparison")
integrated_dir <- file.path(plot_dir, "06_integrated_score_summary")

dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cox_plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(scatter_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(box_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(km_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(shortlong_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(integrated_dir, recursive = TRUE, showWarnings = FALSE)

# 是否使用 malignant cell 数量过滤
use_malignant_cell_filter <- TRUE

# 每个 KM/箱线图分组最少样本数
min_samples_per_group <- 2

# survival time 必须 > 0
min_surv_time <- 0

# =================================================
# 1. 工具函数
# =================================================

safe_filename <- function(x) {
  x <- gsub("[^A-Za-z0-9_\\-]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  return(x)
}

short_score_name_one <- function(x) {
  
  x0 <- x
  
  x0 <- gsub("^GS_", "", x0)
  x0 <- gsub("_mean$", "", x0)
  x0 <- gsub("_median$", "", x0)
  x0 <- gsub("_z_reverse$", "", x0)
  x0 <- gsub("_z$", "", x0)
  
  if (x == "Integrated_Senescence_Score" || x0 == "Integrated_Senescence_Score") {
    return("Integrated senescence")
  }
  
  if (grepl("REACTOME_CELLULAR_SENESCENCE", x0)) {
    return("Cellular senescence")
  }
  
  if (grepl("SAUL_SEN_MAYO", x0)) {
    return("Mayo senescence")
  }
  
  if (grepl("FRIDMAN_SENESCENCE_UP", x0)) {
    return("Fridman UP")
  }
  
  if (grepl("FRIDMAN_SENESCENCE_DN", x0)) {
    return("Fridman DN")
  }
  
  if (grepl("DNA_DAMAGE_TELOMERE_STRESS", x0)) {
    return("DNA damage/telomere")
  }
  
  if (grepl("REACTOME_ONCOGENE_INDUCED_SENESCENCE", x0)) {
    return("Oncogene-induced")
  }
  
  if (grepl("WP_NAD_METABOLISM", x0)) {
    return("NAD/OIS/mitochondrial")
  }
  
  x0 <- gsub("_", " ", x0)
  
  if (nchar(x0) > 35) {
    x0 <- paste0(substr(x0, 1, 35), "...")
  }
  
  return(x0)
}

short_score_name <- function(x) {
  vapply(x, short_score_name_one, character(1))
}

wrap_label <- function(x, width = 28) {
  vapply(
    x,
    function(xx) paste(strwrap(xx, width = width), collapse = "\n"),
    character(1)
  )
}


wrap_label <- function(x, width = 28) {
  sapply(x, function(xx) paste(strwrap(xx, width = width), collapse = "\n"))
}

format_p <- function(p) {
  ifelse(
    is.na(p),
    "NA",
    ifelse(p < 0.001, "<0.001", signif(p, 3))
  )
}

# -------------------------------------------------
# 安全保存 ggplot
# -------------------------------------------------
save_ggplot_safe <- function(p, filename_base, width = 6, height = 5, dpi = 300) {
  
  png_file <- paste0(filename_base, ".png")
  pdf_file <- paste0(filename_base, ".pdf")
  
  tryCatch({
    ggsave(
      filename = png_file,
      plot = p,
      width = width,
      height = height,
      dpi = dpi
    )
  }, error = function(e) {
    warning("保存 PNG 失败：", png_file, " ; ", e$message)
  })
  
  tryCatch({
    ggsave(
      filename = pdf_file,
      plot = p,
      width = width,
      height = height
    )
  }, error = function(e) {
    warning("保存 PDF 失败：", pdf_file, " ; ", e$message)
  })
}

# -------------------------------------------------
# 安全保存 ggsurvplot
# -------------------------------------------------
save_ggsurvplot_safe <- function(p, filename_base, width = 7, height = 7, dpi = 300) {
  
  png_file <- paste0(filename_base, ".png")
  pdf_file <- paste0(filename_base, ".pdf")
  
  tryCatch({
    png(
      filename = png_file,
      width = width,
      height = height,
      units = "in",
      res = dpi
    )
    print(p)
    dev.off()
  }, error = function(e) {
    if (dev.cur() != 1) dev.off()
    warning("保存 PNG 失败：", png_file, " ; ", e$message)
  })
  
  tryCatch({
    pdf(
      file = pdf_file,
      width = width,
      height = height
    )
    print(p)
    dev.off()
  }, error = function(e) {
    if (dev.cur() != 1) dev.off()
    warning("保存 PDF 失败：", pdf_file, " ; ", e$message)
  })
}

# =================================================
# 2. 读取 03C2 输出表
# =================================================

cat("=================================================\n")
cat("读取 sample-level score + clinic 表
")
cat("=================================================\n")

cat("输入文件：", input_table, "\n")

if (!file.exists(input_table)) {
  stop("找不到输入文件：", input_table)
}

surv_df <- read.csv(input_table, check.names = FALSE, stringsAsFactors = FALSE)

cat("输入表维度：", nrow(surv_df), " x ", ncol(surv_df), "\n", sep = "")
cat("列名：\n")
print(colnames(surv_df))
cat("\n")

need_cols <- c(
  "sample_id",
  "OS_time",
  "OS_event",
  "PFS_time",
  "PFS_event",
  "pass_min_malignant_cell_filter"
)

missing_cols <- setdiff(need_cols, colnames(surv_df))

if (length(missing_cols) > 0) {
  stop("输入表缺少必要列：", paste(missing_cols, collapse = ", "))
}

# 数值化生存变量
surv_df <- surv_df %>%
  mutate(
    OS_time = suppressWarnings(as.numeric(OS_time)),
    OS_event = suppressWarnings(as.numeric(OS_event)),
    PFS_time = suppressWarnings(as.numeric(PFS_time)),
    PFS_event = suppressWarnings(as.numeric(PFS_event)),
    pass_min_malignant_cell_filter = as.logical(pass_min_malignant_cell_filter)
  )

# usable 标记重新生成，避免上一步读入类型问题
surv_df <- surv_df %>%
  mutate(
    usable_for_OS = !is.na(OS_time) & !is.na(OS_event) &
      OS_time > min_surv_time & OS_event %in% c(0, 1),
    usable_for_PFS = !is.na(PFS_time) & !is.na(PFS_event) &
      PFS_time > min_surv_time & PFS_event %in% c(0, 1)
  )

if (use_malignant_cell_filter) {
  surv_df_analysis <- surv_df %>%
    filter(pass_min_malignant_cell_filter)
} else {
  surv_df_analysis <- surv_df
}

cat("总样本数：", nrow(surv_df), "\n")
cat("用于分析样本数，考虑 malignant cell filter 后：", nrow(surv_df_analysis), "\n")

cat("OS 可用样本数：", sum(surv_df_analysis$usable_for_OS, na.rm = TRUE), "\n")
cat("PFS 可用样本数：", sum(surv_df_analysis$usable_for_PFS, na.rm = TRUE), "\n")

cat("OS_event 分布：\n")
print(table(surv_df_analysis$OS_event[surv_df_analysis$usable_for_OS], useNA = "ifany"))

cat("PFS_event 分布：\n")
print(table(surv_df_analysis$PFS_event[surv_df_analysis$usable_for_PFS], useNA = "ifany"))
cat("\n")

# 自动识别 gene set score mean 列
score_cols_mean <- grep("^GS_.*_mean$", colnames(surv_df_analysis), value = TRUE)

if (length(score_cols_mean) == 0) {
  stop("没有识别到任何 ^GS_.*_mean$ 的 score 列")
}

cat("识别到的 mean score 列：\n")
print(score_cols_mean)
cat("\n")

# 确保 score 数值化
for (sc in score_cols_mean) {
  surv_df_analysis[[sc]] <- suppressWarnings(as.numeric(surv_df_analysis[[sc]]))
}

write.csv(
  surv_df_analysis,
  file = file.path(table_dir, "analysis_input_sample_level_scores_with_clinic.csv"),
  row.names = FALSE
)

# =================================================
# 3. 连续 Cox 分析：单个 gene set score
# =================================================

cat("=================================================\n")
cat("连续 Cox 分析：单个 gene set score
")
cat("=================================================\n")

run_continuous_cox <- function(data, time_col, event_col, score_cols, survival_type = "OS") {
  
  res_list <- list()
  
  for (sc in score_cols) {
    
    df <- data %>%
      select(sample_id, all_of(time_col), all_of(event_col), all_of(sc)) %>%
      rename(
        surv_time = all_of(time_col),
        surv_event = all_of(event_col),
        score = all_of(sc)
      ) %>%
      mutate(
        surv_time = suppressWarnings(as.numeric(surv_time)),
        surv_event = suppressWarnings(as.numeric(surv_event)),
        score = suppressWarnings(as.numeric(score)),
        score_z = as.numeric(scale(score))
      ) %>%
      filter(
        !is.na(surv_time),
        !is.na(surv_event),
        !is.na(score_z),
        surv_time > min_surv_time,
        surv_event %in% c(0, 1)
      )
    
    if (nrow(df) < 5 || length(unique(df$score_z)) < 2) {
      res_list[[sc]] <- data.frame(
        survival_type = survival_type,
        score_col = sc,
        n = nrow(df),
        n_event = sum(df$surv_event == 1, na.rm = TRUE),
        HR = NA_real_,
        HR_lower95 = NA_real_,
        HR_upper95 = NA_real_,
        p_value = NA_real_,
        status = "skip_too_few_samples_or_constant_score",
        stringsAsFactors = FALSE
      )
      next
    }
    
    fit <- tryCatch({
      coxph(Surv(surv_time, surv_event) ~ score_z, data = df)
    }, error = function(e) {
      warning("coxph error: ", survival_type, " ", sc, " ; ", e$message)
      return(NULL)
    })
    
    if (is.null(fit)) {
      res_list[[sc]] <- data.frame(
        survival_type = survival_type,
        score_col = sc,
        n = nrow(df),
        n_event = sum(df$surv_event == 1, na.rm = TRUE),
        HR = NA_real_,
        HR_lower95 = NA_real_,
        HR_upper95 = NA_real_,
        p_value = NA_real_,
        status = "cox_error",
        stringsAsFactors = FALSE
      )
      next
    }
    
    sm <- summary(fit)
    
    res_list[[sc]] <- data.frame(
      survival_type = survival_type,
      score_col = sc,
      n = nrow(df),
      n_event = sum(df$surv_event == 1, na.rm = TRUE),
      HR = sm$coefficients[1, "exp(coef)"],
      HR_lower95 = sm$conf.int[1, "lower .95"],
      HR_upper95 = sm$conf.int[1, "upper .95"],
      p_value = sm$coefficients[1, "Pr(>|z|)"],
      status = "OK",
      stringsAsFactors = FALSE
    )
  }
  
  res <- bind_rows(res_list)
  res$p_adj_BH <- p.adjust(res$p_value, method = "BH")
  return(res)
}

cox_os <- run_continuous_cox(
  data = surv_df_analysis,
  time_col = "OS_time",
  event_col = "OS_event",
  score_cols = score_cols_mean,
  survival_type = "OS"
)

cox_pfs <- run_continuous_cox(
  data = surv_df_analysis,
  time_col = "PFS_time",
  event_col = "PFS_event",
  score_cols = score_cols_mean,
  survival_type = "PFS"
)

cox_all <- bind_rows(cox_os, cox_pfs)

write.csv(
  cox_all,
  file = file.path(table_dir, "01_continuous_cox_results_single_senescence_scores.csv"),
  row.names = FALSE
)

cat("连续 Cox 结果：\n")
print(cox_all)
cat("\n")

# =================================================
# 4. 构建 Integrated Senescence Score
# =================================================

cat("=================================================\n")
cat("构建 Integrated Senescence Score
")
cat("=================================================\n")

sen_score_cols <- score_cols_mean

# 默认认为包含 DN 的 signature 是反向
dn_cols <- grep("DN", sen_score_cols, value = TRUE)
up_cols <- setdiff(sen_score_cols, dn_cols)

cat("正向 UP score 列：\n")
print(up_cols)
cat("\n")

cat("反向 DN score 列：\n")
print(dn_cols)
cat("\n")

surv_df_integrated <- surv_df_analysis

# 正向 score z-score
for (sc in up_cols) {
  new_col <- paste0(sc, "_z")
  surv_df_integrated[[new_col]] <- as.numeric(scale(surv_df_integrated[[sc]]))
}

# DN score 反向 z-score
for (sc in dn_cols) {
  new_col <- paste0(sc, "_z_reverse")
  surv_df_integrated[[new_col]] <- -as.numeric(scale(surv_df_integrated[[sc]]))
}

integrated_z_cols <- c(
  paste0(up_cols, "_z"),
  paste0(dn_cols, "_z_reverse")
)

surv_df_integrated$Integrated_Senescence_Score <- rowMeans(
  surv_df_integrated[, integrated_z_cols, drop = FALSE],
  na.rm = TRUE
)

# 如果全 NA，改成 NA
surv_df_integrated$Integrated_Senescence_Score[
  is.nan(surv_df_integrated$Integrated_Senescence_Score)
] <- NA_real_

write.csv(
  surv_df_integrated,
  file = file.path(table_dir, "02_sample_level_integrated_senescence_score_with_clinic.csv"),
  row.names = FALSE
)

cat("Integrated_Senescence_Score summary：\n")
print(summary(surv_df_integrated$Integrated_Senescence_Score))
cat("\n")

# Integrated score 在 sample 中分布图
p_integrated_dist <- ggplot(
  surv_df_integrated,
  aes(x = reorder(sample_id, Integrated_Senescence_Score), y = Integrated_Senescence_Score)
) +
  geom_col(fill = "#D95F02", alpha = 0.8) +
  coord_flip() +
  theme_bw(base_size = 12) +
  labs(
    title = "Integrated Senescence Score by sample",
    x = "Sample",
    y = "Integrated Senescence Score"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

save_ggplot_safe(
  p_integrated_dist,
  file.path(integrated_dir, "Integrated_Senescence_Score_by_sample"),
  width = 7,
  height = 5
)

# =================================================
# 5. Integrated score Cox 分析
# =================================================

cat("=================================================\n")
cat("Integrated score Cox 分析
")
cat("=================================================\n")

run_integrated_cox <- function(data, time_col, event_col, survival_type = "OS") {
  
  df <- data %>%
    select(sample_id, all_of(time_col), all_of(event_col), Integrated_Senescence_Score) %>%
    rename(
      surv_time = all_of(time_col),
      surv_event = all_of(event_col),
      score = Integrated_Senescence_Score
    ) %>%
    mutate(
      surv_time = suppressWarnings(as.numeric(surv_time)),
      surv_event = suppressWarnings(as.numeric(surv_event)),
      score = suppressWarnings(as.numeric(score)),
      score_z = as.numeric(scale(score))
    ) %>%
    filter(
      !is.na(surv_time),
      !is.na(surv_event),
      !is.na(score_z),
      surv_time > min_surv_time,
      surv_event %in% c(0, 1)
    )
  
  if (nrow(df) < 5 || length(unique(df$score_z)) < 2) {
    return(data.frame(
      survival_type = survival_type,
      score_col = "Integrated_Senescence_Score",
      n = nrow(df),
      n_event = sum(df$surv_event == 1, na.rm = TRUE),
      HR = NA_real_,
      HR_lower95 = NA_real_,
      HR_upper95 = NA_real_,
      p_value = NA_real_,
      status = "skip",
      stringsAsFactors = FALSE
    ))
  }
  
  fit <- tryCatch({
    coxph(Surv(surv_time, surv_event) ~ score_z, data = df)
  }, error = function(e) {
    warning("Integrated Cox error: ", survival_type, " ; ", e$message)
    return(NULL)
  })
  
  if (is.null(fit)) {
    return(data.frame(
      survival_type = survival_type,
      score_col = "Integrated_Senescence_Score",
      n = nrow(df),
      n_event = sum(df$surv_event == 1, na.rm = TRUE),
      HR = NA_real_,
      HR_lower95 = NA_real_,
      HR_upper95 = NA_real_,
      p_value = NA_real_,
      status = "cox_error",
      stringsAsFactors = FALSE
    ))
  }
  
  sm <- summary(fit)
  
  data.frame(
    survival_type = survival_type,
    score_col = "Integrated_Senescence_Score",
    n = nrow(df),
    n_event = sum(df$surv_event == 1, na.rm = TRUE),
    HR = sm$coefficients[1, "exp(coef)"],
    HR_lower95 = sm$conf.int[1, "lower .95"],
    HR_upper95 = sm$conf.int[1, "upper .95"],
    p_value = sm$coefficients[1, "Pr(>|z|)"],
    status = "OK",
    stringsAsFactors = FALSE
  )
}

cox_integrated_os <- run_integrated_cox(
  surv_df_integrated,
  time_col = "OS_time",
  event_col = "OS_event",
  survival_type = "OS"
)

cox_integrated_pfs <- run_integrated_cox(
  surv_df_integrated,
  time_col = "PFS_time",
  event_col = "PFS_event",
  survival_type = "PFS"
)

cox_integrated_all <- bind_rows(cox_integrated_os, cox_integrated_pfs)
cox_integrated_all$p_adj_BH <- p.adjust(cox_integrated_all$p_value, method = "BH")

write.csv(
  cox_integrated_all,
  file = file.path(table_dir, "03_continuous_cox_results_integrated_senescence_score.csv"),
  row.names = FALSE
)

print(cox_integrated_all)
cat("\n")

# =================================================
# 6. Spearman 相关分析：score vs OS/PFS time
# =================================================

cat("=================================================\n")
cat("Spearman 相关分析：score vs survival time
")
cat("=================================================\n")

run_survival_correlation <- function(data, time_col, score_cols, survival_type = "OS") {
  
  res_list <- list()
  
  for (sc in score_cols) {
    
    df <- data %>%
      select(sample_id, all_of(time_col), all_of(sc)) %>%
      rename(
        surv_time = all_of(time_col),
        score = all_of(sc)
      ) %>%
      mutate(
        surv_time = suppressWarnings(as.numeric(surv_time)),
        score = suppressWarnings(as.numeric(score))
      ) %>%
      filter(
        !is.na(surv_time),
        !is.na(score),
        surv_time > min_surv_time
      )
    
    if (nrow(df) < 5 || length(unique(df$score)) < 2) {
      res_list[[sc]] <- data.frame(
        survival_type = survival_type,
        score_col = sc,
        n = nrow(df),
        spearman_rho = NA_real_,
        p_value = NA_real_,
        status = "skip",
        stringsAsFactors = FALSE
      )
      next
    }
    
    ct <- suppressWarnings(cor.test(df$score, df$surv_time, method = "spearman"))
    
    res_list[[sc]] <- data.frame(
      survival_type = survival_type,
      score_col = sc,
      n = nrow(df),
      spearman_rho = unname(ct$estimate),
      p_value = ct$p.value,
      status = "OK",
      stringsAsFactors = FALSE
    )
  }
  
  res <- bind_rows(res_list)
  res$p_adj_BH <- p.adjust(res$p_value, method = "BH")
  return(res)
}

cor_score_cols <- c(score_cols_mean, "Integrated_Senescence_Score")

cor_os <- run_survival_correlation(
  data = surv_df_integrated %>% filter(usable_for_OS),
  time_col = "OS_time",
  score_cols = cor_score_cols,
  survival_type = "OS"
)

cor_pfs <- run_survival_correlation(
  data = surv_df_integrated %>% filter(usable_for_PFS),
  time_col = "PFS_time",
  score_cols = cor_score_cols,
  survival_type = "PFS"
)

cor_all <- bind_rows(cor_os, cor_pfs)

write.csv(
  cor_all,
  file = file.path(table_dir, "04_spearman_correlation_score_survival_time.csv"),
  row.names = FALSE
)

print(cor_all)
cat("\n")

# =================================================
# 7. 散点图：score vs OS/PFS time
# =================================================

cat("=================================================\n")
cat("绘制 score vs OS/PFS time 散点图
")
cat("=================================================\n")

plot_score_vs_survival_time <- function(data, time_col, score_col, survival_type, output_dir) {
  
  df <- data %>%
    select(sample_id, all_of(time_col), all_of(score_col)) %>%
    rename(
      surv_time = all_of(time_col),
      score = all_of(score_col)
    ) %>%
    mutate(
      surv_time = suppressWarnings(as.numeric(surv_time)),
      score = suppressWarnings(as.numeric(score))
    ) %>%
    filter(
      !is.na(surv_time),
      !is.na(score),
      surv_time > min_surv_time
    )
  
  if (nrow(df) < 5 || length(unique(df$score)) < 2) {
    return(NULL)
  }
  
  ct <- suppressWarnings(cor.test(df$score, df$surv_time, method = "spearman"))
  
  rho <- round(unname(ct$estimate), 3)
  pval <- format_p(ct$p.value)
  score_label <- short_score_name(score_col)
  p <- ggplot(df, aes(x = score, y = surv_time)) +
    geom_point(size = 3, color = "#2C7BB6") +
    geom_smooth(method = "lm", se = TRUE, color = "#D7191C", fill = "grey80") +
    geom_text(
      aes(label = sample_id),
      size = 3,
      vjust = -0.7,
      check_overlap = TRUE
    ) +
    theme_bw(base_size = 12) +
    labs(
      title = paste0(survival_type, " time vs senescence score"),
      subtitle = paste0(score_label, "; Spearman rho = ", rho, ", p = ", pval),
      x = score_label,
      y = paste0(survival_type, " time")
    ) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5)
    )
  
  fname <- paste0(survival_type, "_scatter_", safe_filename(score_col))
  
  save_ggplot_safe(
    p,
    file.path(output_dir, fname),
    width = 6,
    height = 5
  )
  
  return(p)
}

for (sc in cor_score_cols) {
  
  plot_score_vs_survival_time(
    data = surv_df_integrated %>% filter(usable_for_OS),
    time_col = "OS_time",
    score_col = sc,
    survival_type = "OS",
    output_dir = scatter_dir
  )
  
  plot_score_vs_survival_time(
    data = surv_df_integrated %>% filter(usable_for_PFS),
    time_col = "PFS_time",
    score_col = sc,
    survival_type = "PFS",
    output_dir = scatter_dir
  )
}

# =================================================
# 8. High/Low score 分组后 OS/PFS 时间箱线图
# =================================================

cat("=================================================\n")
cat("绘制 High/Low score 分组后的 survival time 箱线图
")
cat("=================================================\n")

plot_group_survival_time_box <- function(data, time_col, score_col, survival_type, output_dir) {
  
  df <- data %>%
    select(sample_id, all_of(time_col), all_of(score_col)) %>%
    rename(
      surv_time = all_of(time_col),
      score = all_of(score_col)
    ) %>%
    mutate(
      surv_time = suppressWarnings(as.numeric(surv_time)),
      score = suppressWarnings(as.numeric(score))
    ) %>%
    filter(
      !is.na(surv_time),
      !is.na(score),
      surv_time > min_surv_time
    )
  
  if (nrow(df) < 5 || length(unique(df$score)) < 2) {
    return(NULL)
  }
  
  cutoff <- median(df$score, na.rm = TRUE)
  
  df <- df %>%
    mutate(
      score_group = ifelse(score >= cutoff, "High", "Low"),
      score_group = factor(score_group, levels = c("Low", "High"))
    )
  
  group_tab <- table(df$score_group)
  
  if (any(group_tab < min_samples_per_group)) {
    return(NULL)
  }
  
  wt <- suppressWarnings(wilcox.test(surv_time ~ score_group, data = df))
  score_label <- short_score_name(score_col)
  p <- ggplot(df, aes(x = score_group, y = surv_time, fill = score_group)) +
    geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.7) +
    geom_jitter(width = 0.12, size = 3, aes(color = score_group)) +
    geom_text(
      aes(label = sample_id),
      size = 3,
      vjust = -0.7,
      check_overlap = TRUE
    ) +
    scale_fill_manual(values = c("Low" = "#377EB8", "High" = "#E41A1C")) +
    scale_color_manual(values = c("Low" = "#377EB8", "High" = "#E41A1C")) +
    theme_bw(base_size = 12) +
    labs(
      title = paste0(survival_type, " time by score group"),
      subtitle = paste0(score_label, "; Wilcoxon p = ", format_p(wt$p.value)),
      x = "Score group",
      y = paste0(survival_type, " time")
    ) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5)
    )
  
  fname <- paste0(survival_type, "_box_", safe_filename(score_col))
  
  save_ggplot_safe(
    p,
    file.path(output_dir, fname),
    width = 5,
    height = 5
  )
  
  return(p)
}

for (sc in cor_score_cols) {
  
  plot_group_survival_time_box(
    data = surv_df_integrated %>% filter(usable_for_OS),
    time_col = "OS_time",
    score_col = sc,
    survival_type = "OS",
    output_dir = box_dir
  )
  
  plot_group_survival_time_box(
    data = surv_df_integrated %>% filter(usable_for_PFS),
    time_col = "PFS_time",
    score_col = sc,
    survival_type = "PFS",
    output_dir = box_dir
  )
}

# =================================================
# 9. Integrated score 的 KM plot
# =================================================

cat("=================================================\n")
cat("Integrated score KM plot
")
cat("=================================================\n")

plot_integrated_km <- function(data, time_col, event_col, survival_type, output_dir) {
  
  df <- data %>%
    select(sample_id, all_of(time_col), all_of(event_col), Integrated_Senescence_Score) %>%
    rename(
      surv_time = all_of(time_col),
      surv_event = all_of(event_col),
      score = Integrated_Senescence_Score
    ) %>%
    mutate(
      surv_time = suppressWarnings(as.numeric(surv_time)),
      surv_event = suppressWarnings(as.numeric(surv_event)),
      score = suppressWarnings(as.numeric(score))
    ) %>%
    filter(
      !is.na(surv_time),
      !is.na(surv_event),
      !is.na(score),
      surv_time > min_surv_time,
      surv_event %in% c(0, 1)
    )
  
  if (nrow(df) < 5 || length(unique(df$score)) < 2) {
    return(data.frame(
      survival_type = survival_type,
      score_col = "Integrated_Senescence_Score",
      n_total = nrow(df),
      n_low = NA_integer_,
      n_high = NA_integer_,
      n_event = sum(df$surv_event == 1, na.rm = TRUE),
      cutoff = NA_real_,
      logrank_p = NA_real_,
      status = "skip",
      stringsAsFactors = FALSE
    ))
  }
  
  cutoff <- median(df$score, na.rm = TRUE)
  
  df <- df %>%
    mutate(
      score_group = ifelse(score >= cutoff, "High", "Low"),
      score_group = factor(score_group, levels = c("Low", "High"))
    )
  
  group_tab <- table(df$score_group)
  n_low <- ifelse("Low" %in% names(group_tab), as.integer(group_tab[["Low"]]), 0L)
  n_high <- ifelse("High" %in% names(group_tab), as.integer(group_tab[["High"]]), 0L)
  
  if (n_low < min_samples_per_group || n_high < min_samples_per_group) {
    return(data.frame(
      survival_type = survival_type,
      score_col = "Integrated_Senescence_Score",
      n_total = nrow(df),
      n_low = n_low,
      n_high = n_high,
      n_event = sum(df$surv_event == 1, na.rm = TRUE),
      cutoff = cutoff,
      logrank_p = NA_real_,
      status = "skip_too_few_group_samples",
      stringsAsFactors = FALSE
    ))
  }
  
  fit <- tryCatch({
    survfit(Surv(surv_time, surv_event) ~ score_group, data = df)
  }, error = function(e) {
    warning("survfit error: ", survival_type, " ; ", e$message)
    return(NULL)
  })
  
  if (is.null(fit)) {
    return(data.frame(
      survival_type = survival_type,
      score_col = "Integrated_Senescence_Score",
      n_total = nrow(df),
      n_low = n_low,
      n_high = n_high,
      n_event = sum(df$surv_event == 1, na.rm = TRUE),
      cutoff = cutoff,
      logrank_p = NA_real_,
      status = "survfit_error",
      stringsAsFactors = FALSE
    ))
  }
  
  sdif <- tryCatch({
    survdiff(Surv(surv_time, surv_event) ~ score_group, data = df)
  }, error = function(e) NULL)
  
  p_logrank <- NA_real_
  
  if (!is.null(sdif)) {
    p_logrank <- 1 - pchisq(sdif$chisq, df = length(sdif$n) - 1)
  }
  
  p <- tryCatch({
    ggsurvplot(
      fit,
      data = df,
      pval = TRUE,
      risk.table = TRUE,
      conf.int = FALSE,
      palette = c("#377EB8", "#E41A1C"),
      legend.title = "Integrated score",
      legend.labs = c("Low", "High"),
      xlab = paste0(survival_type, " time"),
      ylab = paste0(survival_type, " probability"),
      title = paste0(
        survival_type,
        " KM by Integrated Senescence Score
High vs Low by median cutoff"
      ),
      risk.table.height = 0.25,
      ggtheme = theme_bw(base_size = 12)
    )
  }, error = function(e) {
    warning("ggsurvplot error: ", survival_type, " ; ", e$message)
    return(NULL)
  })
  
  if (!is.null(p)) {
    save_ggsurvplot_safe(
      p,
      file.path(output_dir, paste0(survival_type, "_KM_Integrated_Senescence_Score")),
      width = 7,
      height = 7
    )
  }
  
  data.frame(
    survival_type = survival_type,
    score_col = "Integrated_Senescence_Score",
    n_total = nrow(df),
    n_low = n_low,
    n_high = n_high,
    n_event = sum(df$surv_event == 1, na.rm = TRUE),
    cutoff = cutoff,
    logrank_p = p_logrank,
    status = "OK",
    stringsAsFactors = FALSE
  )
}

km_integrated_os <- plot_integrated_km(
  data = surv_df_integrated %>% filter(usable_for_OS),
  time_col = "OS_time",
  event_col = "OS_event",
  survival_type = "OS",
  output_dir = km_dir
)

km_integrated_pfs <- plot_integrated_km(
  data = surv_df_integrated %>% filter(usable_for_PFS),
  time_col = "PFS_time",
  event_col = "PFS_event",
  survival_type = "PFS",
  output_dir = km_dir
)

km_integrated_all <- bind_rows(km_integrated_os, km_integrated_pfs)
km_integrated_all$logrank_p_adj_BH <- p.adjust(km_integrated_all$logrank_p, method = "BH")

write.csv(
  km_integrated_all,
  file = file.path(table_dir, "05_KM_results_integrated_senescence_score.csv"),
  row.names = FALSE
)

print(km_integrated_all)
cat("\n")

# =================================================
# 10. Cox forest plot：单个 gene set + Integrated
# =================================================

cat("=================================================\n")
cat("绘制 Cox forest plot
")
cat("=================================================\n")

cox_forest_df <- bind_rows(
  cox_all,
  cox_integrated_all
) %>%
  filter(status == "OK") %>%
  mutate(
    score_short = short_score_name(score_col),
    score_short_wrap = wrap_label(score_short, width = 26),
    p_label = paste0("p=", format_p(p_value))
  )

write.csv(
  cox_forest_df,
  file = file.path(table_dir, "06_cox_forest_plot_input.csv"),
  row.names = FALSE
)

if (nrow(cox_forest_df) > 0) {
  
  p_forest <- ggplot(
    cox_forest_df,
    aes(
      x = HR,
      y = reorder(score_short_wrap, HR),
      xmin = HR_lower95,
      xmax = HR_upper95,
      color = survival_type
    )
  ) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "grey45") +
    geom_point(size = 2.8) +
    geom_errorbarh(height = 0.18, linewidth = 0.6) +
    scale_x_log10() +
    theme_bw(base_size = 10) +
    labs(
      title = "Continuous Cox analysis",
      subtitle = "Hazard ratio per 1 SD increase of senescence score",
      x = "Hazard ratio, log scale",
      y = NULL,
      color = "Endpoint"
    ) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
      plot.subtitle = element_text(hjust = 0.5, size = 10),
      axis.text.y = element_text(size = 8),
      axis.text.x = element_text(size = 9),
      legend.position = "right",
      plot.margin = margin(10, 15, 10, 10)
    )
  
  save_ggplot_safe(
    p_forest,
    file.path(cox_plot_dir, "Forest_continuous_Cox_senescence_scores"),
    width = 8,
    height = 5.5
  )
  
  # 分 OS/PFS 分面
  p_forest_facet <- ggplot(
    cox_forest_df,
    aes(
      x = HR,
      y = reorder(score_short_wrap, HR),
      xmin = HR_lower95,
      xmax = HR_upper95
    )
  ) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "grey45") +
    geom_point(size = 2.6, color = "#D95F02") +
    geom_errorbarh(height = 0.18, linewidth = 0.6, color = "#D95F02") +
    facet_wrap(~survival_type, scales = "free_y", ncol = 2) +
    scale_x_log10() +
    theme_bw(base_size = 10) +
    labs(
      title = "Continuous Cox analysis by endpoint",
      subtitle = "Hazard ratio per 1 SD increase",
      x = "Hazard ratio, log scale",
      y = NULL
    ) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
      plot.subtitle = element_text(hjust = 0.5, size = 10),
      axis.text.y = element_text(size = 7.5),
      axis.text.x = element_text(size = 8.5),
      strip.text = element_text(face = "bold", size = 10),
      plot.margin = margin(10, 15, 10, 10)
    )
  save_ggplot_safe(
    p_forest_facet,
    file.path(cox_plot_dir, "Forest_continuous_Cox_senescence_scores_facet"),
    width = 9,
    height = 5.5
  )
}
# =================================================
# 简洁版 forest plot，更适合展示
# =================================================

cox_forest_simple_df <- cox_forest_df %>%
  mutate(
    score_short = sapply(score_col, short_score_name),
    score_short_wrap = wrap_label(score_short, width = 24)
  )

p_forest_simple <- ggplot(
  cox_forest_simple_df,
  aes(
    x = HR,
    y = reorder(score_short_wrap, HR),
    xmin = HR_lower95,
    xmax = HR_upper95,
    color = survival_type
  )
) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey45") +
  geom_point(size = 2.8) +
  geom_errorbarh(height = 0.18, linewidth = 0.6) +
  scale_x_log10() +
  scale_color_manual(values = c("OS" = "#E41A1C", "PFS" = "#377EB8")) +
  theme_bw(base_size = 10) +
  labs(
    title = "Senescence score and prognosis",
    subtitle = "Continuous Cox model",
    x = "Hazard ratio per 1 SD increase",
    y = NULL,
    color = "Endpoint"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
    plot.subtitle = element_text(hjust = 0.5, size = 10),
    axis.text.y = element_text(size = 8),
    axis.text.x = element_text(size = 9),
    legend.position = "right",
    plot.margin = margin(10, 15, 10, 10)
  )

save_ggplot_safe(
  p_forest_simple,
  file.path(cox_plot_dir, "Forest_senescence_score_prognosis_simple"),
  width = 7.5,
  height = 5.2
)
# =================================================
# 11. Short vs Long survival group score comparison
# =================================================

cat("=================================================\n")
cat("Short vs Long survival group score comparison
")
cat("=================================================\n")

compare_short_long_survival <- function(data, time_col, score_cols, survival_type, output_dir) {
  
  df0 <- data %>%
    mutate(
      surv_time_tmp = suppressWarnings(as.numeric(.data[[time_col]]))
    ) %>%
    filter(
      !is.na(surv_time_tmp),
      surv_time_tmp > min_surv_time
    )
  
  if (nrow(df0) < 5) {
    return(data.frame())
  }
  
  cutoff_time <- median(df0$surv_time_tmp, na.rm = TRUE)
  
  df0 <- df0 %>%
    mutate(
      survival_group = ifelse(
        surv_time_tmp <= cutoff_time,
        paste0("Short_", survival_type),
        paste0("Long_", survival_type)
      ),
      survival_group = factor(
        survival_group,
        levels = c(paste0("Long_", survival_type), paste0("Short_", survival_type))
      )
    )
  
  res_list <- list()
  
  for (sc in score_cols) {
    
    df <- df0 %>%
      select(sample_id, survival_group, all_of(sc)) %>%
      rename(score = all_of(sc)) %>%
      mutate(score = suppressWarnings(as.numeric(score))) %>%
      filter(!is.na(score))
    
    if (nrow(df) < 5 || length(unique(df$score)) < 2) {
      res_list[[sc]] <- data.frame(
        survival_type = survival_type,
        score_col = sc,
        n = nrow(df),
        cutoff_time = cutoff_time,
        p_value = NA_real_,
        status = "skip",
        stringsAsFactors = FALSE
      )
      next
    }
    
    group_tab <- table(df$survival_group)
    
    if (any(group_tab < min_samples_per_group)) {
      res_list[[sc]] <- data.frame(
        survival_type = survival_type,
        score_col = sc,
        n = nrow(df),
        cutoff_time = cutoff_time,
        p_value = NA_real_,
        status = "skip_too_few_group_samples",
        stringsAsFactors = FALSE
      )
      next
    }
    
    wt <- suppressWarnings(wilcox.test(score ~ survival_group, data = df))
    
    p <- ggplot(df, aes(x = survival_group, y = score, fill = survival_group)) +
      geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.55) +
      geom_jitter(width = 0.12, size = 3) +
      geom_text(
        aes(label = sample_id),
        size = 3,
        vjust = -0.7,
        check_overlap = TRUE
      ) +
      scale_fill_manual(
        values = setNames(
          c("#377EB8", "#E41A1C"),
          c(paste0("Long_", survival_type), paste0("Short_", survival_type))
        )
      ) +
      theme_bw(base_size = 12) +
      labs(
        title = paste0(short_score_name(sc), " in Long vs Short ", survival_type),
        subtitle = paste0(
          "Cutoff = median ",
          survival_type,
          " time = ",
          round(cutoff_time, 1),
          "; Wilcoxon p = ",
          format_p(wt$p.value)
        ),
        x = NULL,
        y = short_score_name(sc)
      ) +
      theme(
        legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5)
      )
    
    fname <- paste0(survival_type, "_ShortLong_", safe_filename(sc))
    
    save_ggplot_safe(
      p,
      file.path(output_dir, fname),
      width = 5.5,
      height = 5
    )
    
    res_list[[sc]] <- data.frame(
      survival_type = survival_type,
      score_col = sc,
      n = nrow(df),
      cutoff_time = cutoff_time,
      p_value = wt$p.value,
      status = "OK",
      stringsAsFactors = FALSE
    )
  }
  
  res <- bind_rows(res_list)
  res$p_adj_BH <- p.adjust(res$p_value, method = "BH")
  return(res)
}

shortlong_score_cols <- c(score_cols_mean, "Integrated_Senescence_Score")

shortlong_os <- compare_short_long_survival(
  data = surv_df_integrated %>% filter(usable_for_OS),
  time_col = "OS_time",
  score_cols = shortlong_score_cols,
  survival_type = "OS",
  output_dir = shortlong_dir
)

shortlong_pfs <- compare_short_long_survival(
  data = surv_df_integrated %>% filter(usable_for_PFS),
  time_col = "PFS_time",
  score_cols = shortlong_score_cols,
  survival_type = "PFS",
  output_dir = shortlong_dir
)

shortlong_all <- bind_rows(shortlong_os, shortlong_pfs)

write.csv(
  shortlong_all,
  file = file.path(table_dir, "07_short_long_survival_group_score_comparison.csv"),
  row.names = FALSE
)

print(shortlong_all)
cat("\n")

# =================================================
# 12. 汇总推荐结果表
# =================================================

cat("=================================================\n")
cat("汇总结果，辅助选择展示指标
")
cat("=================================================\n")

# Cox 汇总
cox_summary_for_choice <- bind_rows(
  cox_all,
  cox_integrated_all
) %>%
  mutate(
    analysis = "Continuous Cox",
    direction = case_when(
      is.na(HR) ~ NA_character_,
      HR > 1 ~ "Higher score = higher risk / worse prognosis",
      HR < 1 ~ "Higher score = lower risk / better prognosis",
      TRUE ~ "Neutral"
    ),
    score_short = short_score_name(score_col)
  ) %>%
  select(
    analysis,
    survival_type,
    score_col,
    score_short,
    n,
    n_event,
    HR,
    HR_lower95,
    HR_upper95,
    p_value,
    p_adj_BH,
    direction,
    status
  )

write.csv(
  cox_summary_for_choice,
  file = file.path(table_dir, "08_summary_for_choice_cox.csv"),
  row.names = FALSE
)

# Spearman 汇总
cor_summary_for_choice <- cor_all %>%
  mutate(
    analysis = "Spearman score vs survival time",
    direction = case_when(
      is.na(spearman_rho) ~ NA_character_,
      spearman_rho < 0 ~ "Higher score = shorter survival time / worse prognosis",
      spearman_rho > 0 ~ "Higher score = longer survival time / better prognosis",
      TRUE ~ "Neutral"
    ),
    score_short = short_score_name(score_col)
  ) %>%
  select(
    analysis,
    survival_type,
    score_col,
    score_short,
    n,
    spearman_rho,
    p_value,
    p_adj_BH,
    direction,
    status
  )

write.csv(
  cor_summary_for_choice,
  file = file.path(table_dir, "09_summary_for_choice_spearman.csv"),
  row.names = FALSE
)

# 综合排序：优先看未校正 p，小样本探索性
choice_table <- full_join(
  cox_summary_for_choice %>%
    select(
      survival_type,
      score_col,
      cox_n = n,
      cox_HR = HR,
      cox_p = p_value,
      cox_p_adj_BH = p_adj_BH,
      cox_direction = direction,
      cox_status = status
    ),
  cor_summary_for_choice %>%
    select(
      survival_type,
      score_col,
      cor_n = n,
      spearman_rho,
      cor_p = p_value,
      cor_p_adj_BH = p_adj_BH,
      cor_direction = direction,
      cor_status = status
    ),
  by = c("survival_type", "score_col")
) %>%
  mutate(
    score_short = short_score_name(score_col),
    cox_worse_direction = !is.na(cox_HR) & cox_HR > 1,
    cor_worse_direction = !is.na(spearman_rho) & spearman_rho < 0,
    both_support_worse = cox_worse_direction & cor_worse_direction,
    min_p = pmin(cox_p, cor_p, na.rm = TRUE)
  ) %>%
  arrange(survival_type, min_p)

write.csv(
  choice_table,
  file = file.path(table_dir, "10_integrated_choice_table_all_methods.csv"),
  row.names = FALSE
)

cat("综合选择表预览：\n")
print(choice_table)
cat("\n")

# =================================================
# 13. 输出 sessionInfo
# =================================================

writeLines(
  capture.output(sessionInfo()),
  con = file.path(out_root, "sessionInfo_03D.txt")
)

cat("=================================================\n")
cat("03D 分析完成
")
cat("输出目录：", out_root, "\n")
cat("主要结果文件：\n")
cat("1. ", file.path(table_dir, "01_continuous_cox_results_single_senescence_scores.csv"), "\n", sep = "")
cat("2. ", file.path(table_dir, "02_sample_level_integrated_senescence_score_with_clinic.csv"), "\n", sep = "")
cat("3. ", file.path(table_dir, "03_continuous_cox_results_integrated_senescence_score.csv"), "\n", sep = "")
cat("4. ", file.path(table_dir, "04_spearman_correlation_score_survival_time.csv"), "\n", sep = "")
cat("5. ", file.path(table_dir, "05_KM_results_integrated_senescence_score.csv"), "\n", sep = "")
cat("6. ", file.path(table_dir, "10_integrated_choice_table_all_methods.csv"), "\n", sep = "")
cat("主要图片目录：\n")
cat("1. ", cox_plot_dir, "\n", sep = "")
cat("2. ", scatter_dir, "\n", sep = "")
cat("3. ", box_dir, "\n", sep = "")
cat("4. ", km_dir, "\n", sep = "")
cat("5. ", shortlong_dir, "\n", sep = "")
cat("=================================================\n")

