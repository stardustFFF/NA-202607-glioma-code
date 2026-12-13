# ============================================================
# 03C2_malignant_geneset_score_survival_KM.R
#
# 功能：
# 1. 读取 03B 注释后的 Seurat 对象
# 2. 提取 malignant 肿瘤细胞
# 3. 读取 geneset.csv
# 4. 对 malignant cells 进行基因集评分
# 5. 汇总到 sample 层面
# 6. 整合 clinic.xlsx 临床信息
# 7. 自动进行 OS/PFS KM plot
#
# 注意：
# - OS_event: 1 = death, 0 = censored/alive
# - PFS_event: 1 = relapse/progression, 0 = censored/no relapse
# ============================================================

rm(list = ls())
gc()

options(stringsAsFactors = FALSE)
set.seed(1234)

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(dplyr)
  library(ggplot2)
  library(readr)
  library(tidyr)
  library(readxl)
  library(survival)
  library(survminer)
})

cat("=================================================\n")
cat("03C2 Malignant Gene Set Scoring + Survival KM
")
cat("=================================================\n")

# =================================================
# 0. 参数区
# =================================================
proj_dir <- "R:/SY_IDHwtScRNA"

final_tag_03A03B <- "d50_res0p4_minpct025_logfc025_wilcox"

input_rds <- file.path(
  proj_dir,
  "03_results", "annotation",
  "03B_manual_annotation_d50_res0p4",
  "rds",
  paste0("GBM_merged_manual_annotated_", final_tag_03A03B, ".rds")
)

geneset_file <- file.path(proj_dir, "01_data", "geneset.csv")
clinic_file <- file.path(proj_dir, "01_data", "clinic.xlsx")

out_root <- file.path(
  proj_dir,
  "03_results", "malignant_analysis",
  "03C2_malignant_geneset_score_survival_KM"
)

plot_dir <- file.path(out_root, "plots")
table_dir <- file.path(out_root, "tables")
rds_dir <- file.path(out_root, "rds")
km_plot_dir <- file.path(plot_dir, "KM_plots")
km_os_dir <- file.path(km_plot_dir, "OS")
km_pfs_dir <- file.path(km_plot_dir, "PFS")

dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(rds_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(km_plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(km_os_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(km_pfs_dir, recursive = TRUE, showWarnings = FALSE)

malignant_col <- "malignancy_class"

min_genes_per_set <- 3
module_score_prefix <- "GS"

# 每个样本最少 malignant cell 数
min_malignant_cells_per_sample <- 20

# KM 分组方式：median
km_cut_method <- "median"

# KM 每组最少样本数，过少自动跳过
min_samples_per_km_group <- 2

# =================================================
# 工具函数
# =================================================

safe_filename <- function(x) {
  x <- gsub("[^A-Za-z0-9_\\-]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  return(x)
}

# 计算 log-rank p 值
get_logrank_p <- function(time, event, group) {
  df <- data.frame(time = time, event = event, group = group)
  df <- df[complete.cases(df), , drop = FALSE]
  
  if (nrow(df) < 4) {
    return(NA_real_)
  }
  
  if (length(unique(df$group)) < 2) {
    return(NA_real_)
  }
  
  tab_group <- table(df$group)
  if (any(tab_group < min_samples_per_km_group)) {
    return(NA_real_)
  }
  
  fit_diff <- tryCatch({
    survival::survdiff(Surv(time, event) ~ group, data = df)
  }, error = function(e) {
    return(NULL)
  })
  
  if (is.null(fit_diff)) {
    return(NA_real_)
  }
  
  p <- 1 - pchisq(fit_diff$chisq, df = length(fit_diff$n) - 1)
  return(p)
}

# 安全 KM 作图函数
plot_km_safe <- function(
    data,
    time_col,
    event_col,
    score_col,
    output_dir,
    survival_type = c("OS", "PFS"),
    min_group_n = 2
) {
  survival_type <- match.arg(survival_type)
  
  needed_cols <- c(time_col, event_col, score_col, "sample_id")
  missing_cols <- setdiff(needed_cols, colnames(data))
  
  if (length(missing_cols) > 0) {
    warning("KM 跳过 ", score_col, "，缺少列：", paste(missing_cols, collapse = ", "))
    return(data.frame(
      survival_type = survival_type,
      score_col = score_col,
      n_total = NA_integer_,
      n_low = NA_integer_,
      n_high = NA_integer_,
      n_event = NA_integer_,
      cutoff = NA_real_,
      logrank_p = NA_real_,
      status = paste0("missing columns: ", paste(missing_cols, collapse = ", ")),
      stringsAsFactors = FALSE
    ))
  }
  
  df <- data %>%
    dplyr::select(sample_id, all_of(time_col), all_of(event_col), all_of(score_col)) %>%
    dplyr::rename(
      surv_time = all_of(time_col),
      surv_event = all_of(event_col),
      score = all_of(score_col)
    ) %>%
    dplyr::mutate(
      surv_time = suppressWarnings(as.numeric(surv_time)),
      surv_event = suppressWarnings(as.numeric(surv_event)),
      score = suppressWarnings(as.numeric(score))
    ) %>%
    dplyr::filter(
      !is.na(surv_time),
      !is.na(surv_event),
      !is.na(score),
      surv_time > 0,
      surv_event %in% c(0, 1)
    )
  
  n_total <- nrow(df)
  n_event <- sum(df$surv_event == 1, na.rm = TRUE)
  
  if (n_total < 4) {
    return(data.frame(
      survival_type = survival_type,
      score_col = score_col,
      n_total = n_total,
      n_low = NA_integer_,
      n_high = NA_integer_,
      n_event = n_event,
      cutoff = NA_real_,
      logrank_p = NA_real_,
      status = "skip: too few valid samples",
      stringsAsFactors = FALSE
    ))
  }
  
  if (length(unique(df$score)) < 2) {
    return(data.frame(
      survival_type = survival_type,
      score_col = score_col,
      n_total = n_total,
      n_low = NA_integer_,
      n_high = NA_integer_,
      n_event = n_event,
      cutoff = NA_real_,
      logrank_p = NA_real_,
      status = "skip: score has less than 2 unique values",
      stringsAsFactors = FALSE
    ))
  }
  
  cutoff <- median(df$score, na.rm = TRUE)
  
  df <- df %>%
    dplyr::mutate(
      score_group = ifelse(score >= cutoff, "High", "Low"),
      score_group = factor(score_group, levels = c("Low", "High"))
    )
  
  group_tab <- table(df$score_group)
  n_low <- ifelse("Low" %in% names(group_tab), as.integer(group_tab[["Low"]]), 0L)
  n_high <- ifelse("High" %in% names(group_tab), as.integer(group_tab[["High"]]), 0L)
  
  if (n_low < min_group_n || n_high < min_group_n) {
    return(data.frame(
      survival_type = survival_type,
      score_col = score_col,
      n_total = n_total,
      n_low = n_low,
      n_high = n_high,
      n_event = n_event,
      cutoff = cutoff,
      logrank_p = NA_real_,
      status = "skip: too few samples in one group",
      stringsAsFactors = FALSE
    ))
  }
  
  fit <- tryCatch({
    survival::survfit(Surv(surv_time, surv_event) ~ score_group, data = df)
  }, error = function(e) {
    warning("survfit error for ", score_col, ": ", e$message)
    return(NULL)
  })
  
  if (is.null(fit)) {
    return(data.frame(
      survival_type = survival_type,
      score_col = score_col,
      n_total = n_total,
      n_low = n_low,
      n_high = n_high,
      n_event = n_event,
      cutoff = cutoff,
      logrank_p = NA_real_,
      status = "skip: survfit error",
      stringsAsFactors = FALSE
    ))
  }
  
  p_logrank <- get_logrank_p(df$surv_time, df$surv_event, df$score_group)
  
  title_now <- paste0(
    survival_type, " KM: ", score_col,
    "\nHigh vs Low by median cutoff"
  )
  
  p <- tryCatch({
    survminer::ggsurvplot(
      fit,
      data = df,
      pval = TRUE,
      risk.table = TRUE,
      conf.int = FALSE,
      palette = c("#377EB8", "#E41A1C"),
      legend.title = "Score group",
      legend.labs = c("Low", "High"),
      xlab = paste0(survival_type, " time"),
      ylab = paste0(survival_type, " probability"),
      title = title_now,
      risk.table.height = 0.25,
      ggtheme = theme_bw(base_size = 12)
    )
  }, error = function(e) {
    warning("ggsurvplot error for ", score_col, ": ", e$message)
    return(NULL)
  })
  
  if (!is.null(p)) {
    fname <- paste0(survival_type, "_KM_", safe_filename(score_col), "_medianHighLow")
    
    png_file <- file.path(output_dir, paste0(fname, ".png"))
    pdf_file <- file.path(output_dir, paste0(fname, ".pdf"))
    
    tryCatch({
      png(
        filename = png_file,
        width = 7,
        height = 7,
        units = "in",
        res = 300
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
        width = 7,
        height = 7
      )
      print(p)
      dev.off()
    }, error = function(e) {
      if (dev.cur() != 1) dev.off()
      warning("保存 PDF 失败：", pdf_file, " ; ", e$message)
    })
  }
  
  return(data.frame(
    survival_type = survival_type,
    score_col = score_col,
    n_total = n_total,
    n_low = n_low,
    n_high = n_high,
    n_event = n_event,
    cutoff = cutoff,
    logrank_p = p_logrank,
    status = "OK",
    stringsAsFactors = FALSE
  ))
}


# =================================================
# 1. 读取 Seurat 对象
# =================================================
cat("=================================================\n")
cat("读取 03B Seurat 对象
")
cat("=================================================\n")

cat("输入对象：", input_rds, "\n")

if (!file.exists(input_rds)) {
  stop("找不到输入对象：", input_rds)
}

seu <- readRDS(input_rds)

cat("对象类别：", class(seu), "\n")
cat("细胞数：", ncol(seu), "\n")
cat("基因数：", nrow(seu), "\n")
cat("默认 assay：", DefaultAssay(seu), "\n
")

need_cols <- c(malignant_col, "sample_id")
missing_cols <- setdiff(need_cols, colnames(seu@meta.data))

if (length(missing_cols) > 0) {
  stop("Seurat meta.data 缺少以下列：", paste(missing_cols, collapse = ", "))
}

cat("malignancy_class 分布：\n")
print(table(seu@meta.data[[malignant_col]], useNA = "ifany"))
cat("\n")

# =================================================
# 2. 提取 malignant cells
# =================================================
cat("=================================================\n")
cat("提取 malignant cells
")
cat("=================================================\n")

malignant_cells <- rownames(seu@meta.data)[seu@meta.data[[malignant_col]] == "malignant"]

if (length(malignant_cells) == 0) {
  stop("没有找到 malignancy_class == 'malignant' 的细胞")
}

seu_mal <- subset(seu, cells = malignant_cells)
DefaultAssay(seu_mal) <- "RNA"

cat("恶性细胞数：", ncol(seu_mal), "\n")
cat("恶性细胞样本分布：\n")
print(table(seu_mal$sample_id))
cat("\n")

rm(seu)
gc()

# =================================================
# 2.5 读取并整理 clinic.xlsx
# =================================================
cat("=================================================\n")
cat("读取并整理临床信息 clinic.xlsx
")
cat("=================================================\n")

cat("临床信息文件：", clinic_file, "\n")

if (!file.exists(clinic_file)) {
  stop("找不到临床信息文件：", clinic_file)
}

clinic_raw <- readxl::read_xlsx(clinic_file)
clinic_raw <- as.data.frame(clinic_raw, stringsAsFactors = FALSE)

cat("临床表维度：", nrow(clinic_raw), " x ", ncol(clinic_raw), "\n", sep = "")
cat("临床表原始列名：\n")
print(colnames(clinic_raw))
cat("\n")

need_clinic_cols <- c(
  "sample ID",
  "grade",
  "histology",
  "patient ID",
  "性别",
  "age",
  "PFS",
  "OS",
  "Relapse_status",
  "OS_status"
)

missing_clinic_cols <- setdiff(need_clinic_cols, colnames(clinic_raw))

if (length(missing_clinic_cols) > 0) {
  stop("clinic.xlsx 缺少以下必要列：", paste(missing_clinic_cols, collapse = ", "))
}

clinic_clean <- clinic_raw

clinic_clean$sample_id <- trimws(as.character(clinic_clean[["sample ID"]]))
clinic_clean$patient_id <- trimws(as.character(clinic_clean[["patient ID"]]))

clinic_clean$grade_clean <- as.character(clinic_clean[["grade"]])
clinic_clean$histology_clean <- as.character(clinic_clean[["histology"]])
clinic_clean$sex <- as.character(clinic_clean[["性别"]])
clinic_clean$age_numeric <- suppressWarnings(as.numeric(clinic_clean[["age"]]))

if ("name" %in% colnames(clinic_clean)) {
  clinic_clean$patient_name <- as.character(clinic_clean[["name"]])
}

if ("diagnosis" %in% colnames(clinic_clean)) {
  clinic_clean$diagnosis_text <- as.character(clinic_clean[["diagnosis"]])
}

if ("就诊时原发/复发" %in% colnames(clinic_clean)) {
  clinic_clean$primary_recurrent_status <- as.character(clinic_clean[["就诊时原发/复发"]])
}

if ("RT" %in% colnames(clinic_clean)) {
  clinic_clean$RT_status <- as.character(clinic_clean[["RT"]])
}

if ("Chemo" %in% colnames(clinic_clean)) {
  clinic_clean$Chemo_status <- as.character(clinic_clean[["Chemo"]])
}

if ("chemo_detail" %in% colnames(clinic_clean)) {
  clinic_clean$chemo_detail_clean <- as.character(clinic_clean[["chemo_detail"]])
}

if ("Relapse" %in% colnames(clinic_clean)) {
  clinic_clean$Relapse_record <- as.character(clinic_clean[["Relapse"]])
}

if ("Relapse time" %in% colnames(clinic_clean)) {
  clinic_clean$Relapse_date <- as.character(clinic_clean[["Relapse time"]])
}

if ("dead_date" %in% colnames(clinic_clean)) {
  clinic_clean$dead_date_clean <- as.character(clinic_clean[["dead_date"]])
}

if ("随访时间" %in% colnames(clinic_clean)) {
  clinic_clean$followup_date <- as.character(clinic_clean[["随访时间"]])
}

if ("最后复查时间及情况" %in% colnames(clinic_clean)) {
  clinic_clean$last_followup_note <- as.character(clinic_clean[["最后复查时间及情况"]])
}

# 生存变量标准化
clinic_clean$PFS_time <- suppressWarnings(as.numeric(clinic_clean[["PFS"]]))
clinic_clean$OS_time <- suppressWarnings(as.numeric(clinic_clean[["OS"]]))

clinic_clean$PFS_event <- suppressWarnings(as.numeric(clinic_clean[["Relapse_status"]]))
clinic_clean$OS_event <- suppressWarnings(as.numeric(clinic_clean[["OS_status"]]))

clinic_clean$PFS_event <- ifelse(clinic_clean$PFS_event %in% c(0, 1), clinic_clean$PFS_event, NA)
clinic_clean$OS_event <- ifelse(clinic_clean$OS_event %in% c(0, 1), clinic_clean$OS_event, NA)

clinic_clean <- clinic_clean %>%
  dplyr::filter(!is.na(sample_id), sample_id != "")

dup_sample <- clinic_clean$sample_id[duplicated(clinic_clean$sample_id)]

if (length(dup_sample) > 0) {
  warning(
    "临床表中存在重复 sample_id，将保留第一条记录。重复 sample_id：",
    paste(unique(dup_sample), collapse = ", ")
  )
  
  clinic_clean <- clinic_clean %>%
    dplyr::group_by(sample_id) %>%
    dplyr::slice(1) %>%
    dplyr::ungroup()
}

write.csv(
  clinic_clean,
  file = file.path(table_dir, "clinic_clean_for_survival.csv"),
  row.names = FALSE
)

cat("整理后的临床表已保存：\n")
cat(file.path(table_dir, "clinic_clean_for_survival.csv"), "\n
")

cat("clinic sample_id 数量：", length(unique(clinic_clean$sample_id)), "\n")
cat("clinic sample_id：\n")
print(sort(unique(clinic_clean$sample_id)))
cat("\n")

cat("OS_event 分布：\n")
print(table(clinic_clean$OS_event, useNA = "ifany"))
cat("\n")

cat("PFS_event 分布：\n")
print(table(clinic_clean$PFS_event, useNA = "ifany"))
cat("\n")

cat("OS_time summary：\n")
print(summary(clinic_clean$OS_time))
cat("\n")

cat("PFS_time summary：\n")
print(summary(clinic_clean$PFS_time))
cat("\n")

# =================================================
# 3. 读取 geneset.csv
# =================================================
cat("=================================================\n")
cat("读取基因集文件 geneset.csv
")
cat("=================================================\n")

cat("基因集文件：", geneset_file, "\n")

if (!file.exists(geneset_file)) {
  stop("找不到基因集文件：", geneset_file)
}

geneset_df <- readr::read_csv(geneset_file, show_col_types = FALSE)
geneset_df <- as.data.frame(geneset_df, stringsAsFactors = FALSE)

cat("基因集文件维度：", nrow(geneset_df), " x ", ncol(geneset_df), "\n", sep = "")
cat("原始列名：\n")
print(colnames(geneset_df))
cat("\n")

geneset_list_raw <- lapply(colnames(geneset_df), function(set_name) {
  gs <- geneset_df[[set_name]]
  gs <- trimws(as.character(gs))
  gs <- unique(gs[!is.na(gs) & gs != "" & gs != "NA"])
  return(gs)
})

names(geneset_list_raw) <- colnames(geneset_df)
geneset_list_raw <- geneset_list_raw[sapply(geneset_list_raw, length) > 0]

if (length(geneset_list_raw) == 0) {
  stop("未从 geneset.csv 中解析出任何有效基因集")
}

clean_set_names <- names(geneset_list_raw)
clean_set_names <- gsub("[^A-Za-z0-9_]+", "_", clean_set_names)
clean_set_names <- gsub("_+", "_", clean_set_names)
clean_set_names <- gsub("^_|_$", "", clean_set_names)
clean_set_names <- make.unique(clean_set_names)

geneset_list <- geneset_list_raw
names(geneset_list) <- clean_set_names

geneset_name_map <- data.frame(
  original_name = names(geneset_list_raw),
  clean_name = names(geneset_list),
  stringsAsFactors = FALSE
)

write.csv(
  geneset_name_map,
  file = file.path(table_dir, "geneset_name_mapping.csv"),
  row.names = FALSE
)

cat("清理后的 gene set 名称：\n")
print(names(geneset_list))
cat("\n")

# =================================================
# 4. 匹配 gene set genes 到 RNA assay
# =================================================
cat("=================================================\n")
cat("匹配 gene set genes 到 Seurat RNA assay
")
cat("=================================================\n")

genes_in_obj <- rownames(seu_mal[["RNA"]])

geneset_list_filtered <- lapply(geneset_list, function(gs) {
  intersect(gs, genes_in_obj)
})

geneset_stat <- data.frame(
  geneset = names(geneset_list_filtered),
  n_input = sapply(geneset_list, length),
  n_matched = sapply(geneset_list_filtered, length),
  stringsAsFactors = FALSE
)

write.csv(
  geneset_stat,
  file = file.path(table_dir, "geneset_match_stat.csv"),
  row.names = FALSE
)

cat("基因集匹配统计：\n")
print(geneset_stat)
cat("\n")

geneset_list_use <- geneset_list_filtered[sapply(geneset_list_filtered, length) >= min_genes_per_set]

if (length(geneset_list_use) == 0) {
  stop("没有任何 gene set 在对象中匹配到至少 ", min_genes_per_set, " 个基因")
}

cat("最终用于评分的 gene set 数量：", length(geneset_list_use), "\n")
cat("用于评分的 gene set：\n")
print(names(geneset_list_use))
cat("\n")

# =================================================
# 5. AddModuleScore 评分
# =================================================
cat("=================================================\n")
cat("进行 malignant cell gene set scoring
")
cat("=================================================\n")

# 确保 RNA data 层存在
seu_mal <- NormalizeData(seu_mal, assay = "RNA", verbose = FALSE)

score_name_map <- data.frame(
  geneset = names(geneset_list_use),
  score_column = NA_character_,
  n_matched = sapply(geneset_list_use, length),
  stringsAsFactors = FALSE
)

for (i in seq_along(geneset_list_use)) {
  set_name <- names(geneset_list_use)[i]
  genes_now <- geneset_list_use[[set_name]]
  genes_now <- intersect(genes_now, rownames(seu_mal[["RNA"]]))
  
  if (length(genes_now) < min_genes_per_set) {
    warning("跳过 gene set：", set_name, "，匹配基因数不足：", length(genes_now))
    next
  }
  
  prefix_now <- paste0(module_score_prefix, "_", set_name, "_")
  
  cat("AddModuleScore: ", set_name, " (", length(genes_now), " genes)\n", sep = "")
  
  seu_mal <- AddModuleScore(
    object = seu_mal,
    features = list(genes_now),
    name = prefix_now,
    assay = "RNA",
    search = FALSE
  )
  
  old_col <- paste0(prefix_now, "1")
  new_col <- paste0(module_score_prefix, "_", set_name)
  
  if (old_col %in% colnames(seu_mal@meta.data)) {
    seu_mal@meta.data[[new_col]] <- seu_mal@meta.data[[old_col]]
    score_name_map$score_column[i] <- new_col
  } else {
    warning("未找到 AddModuleScore 生成的列：", old_col)
  }
}

score_name_map <- score_name_map[!is.na(score_name_map$score_column), , drop = FALSE]

write.csv(
  score_name_map,
  file = file.path(table_dir, "geneset_score_column_mapping.csv"),
  row.names = FALSE
)

score_cols <- score_name_map$score_column

if (length(score_cols) == 0) {
  stop("未成功生成任何 gene set score 列")
}

cat("生成的评分列：\n")
print(score_cols)
cat("\n")

cat("检查评分列 summary：\n")
for (sc in score_cols) {
  cat("\n", sc, "\n", sep = "")
  print(summary(seu_mal@meta.data[[sc]]))
  cat("NA 数量：", sum(is.na(seu_mal@meta.data[[sc]])), "\n")
}

# =================================================
# 6. 输出 cell-level score 表
# =================================================
cat("=================================================\n")
cat("输出 malignant cell-level gene set scores
")
cat("=================================================\n")

cell_score_df <- seu_mal@meta.data %>%
  as.data.frame() %>%
  dplyr::mutate(cell_id = rownames(.)) %>%
  dplyr::select(cell_id, sample_id, all_of(score_cols))

write.csv(
  cell_score_df,
  file = file.path(table_dir, "malignant_cell_level_geneset_scores.csv"),
  row.names = FALSE
)

# =================================================
# 7. 汇总到 sample-level
# =================================================
cat("=================================================\n")
cat("汇总 sample-level scores
")
cat("=================================================\n")

score_df <- seu_mal@meta.data %>%
  as.data.frame() %>%
  dplyr::select(sample_id, all_of(score_cols))

sample_cell_count <- score_df %>%
  dplyr::group_by(sample_id) %>%
  dplyr::summarise(
    n_malignant_cells = dplyr::n(),
    .groups = "drop"
  )

sample_score_mean <- score_df %>%
  dplyr::group_by(sample_id) %>%
  dplyr::summarise(
    dplyr::across(all_of(score_cols), ~mean(.x, na.rm = TRUE)),
    .groups = "drop"
  )

sample_score_median <- score_df %>%
  dplyr::group_by(sample_id) %>%
  dplyr::summarise(
    dplyr::across(all_of(score_cols), ~median(.x, na.rm = TRUE)),
    .groups = "drop"
  )

# mean / median 列重命名
colnames(sample_score_mean)[colnames(sample_score_mean) %in% score_cols] <-
  paste0(colnames(sample_score_mean)[colnames(sample_score_mean) %in% score_cols], "_mean")

colnames(sample_score_median)[colnames(sample_score_median) %in% score_cols] <-
  paste0(colnames(sample_score_median)[colnames(sample_score_median) %in% score_cols], "_median")

score_cols_mean <- paste0(score_cols, "_mean")
score_cols_median <- paste0(score_cols, "_median")

sample_score_survival <- sample_cell_count %>%
  dplyr::left_join(sample_score_mean, by = "sample_id") %>%
  dplyr::left_join(sample_score_median, by = "sample_id") %>%
  dplyr::mutate(
    pass_min_malignant_cell_filter = n_malignant_cells >= min_malignant_cells_per_sample
  )

write.csv(
  sample_score_mean,
  file = file.path(table_dir, "sample_level_geneset_scores_mean.csv"),
  row.names = FALSE
)

write.csv(
  sample_score_median,
  file = file.path(table_dir, "sample_level_geneset_scores_median.csv"),
  row.names = FALSE
)

write.csv(
  sample_score_survival,
  file = file.path(table_dir, "sample_level_geneset_scores_for_survival_without_clinic.csv"),
  row.names = FALSE
)

cat("sample-level score 表完成。\n")
cat("样本数：", nrow(sample_score_survival), "\n")
cat("\n")

# =================================================
# 8. 合并 clinic 信息
# =================================================
cat("=================================================\n")
cat("合并 sample-level gene set score 和 clinic 信息
")
cat("=================================================\n")

scrna_samples <- sort(unique(sample_score_survival$sample_id))
clinic_samples <- sort(unique(clinic_clean$sample_id))

samples_in_scrna_not_clinic <- setdiff(scrna_samples, clinic_samples)
samples_in_clinic_not_scrna <- setdiff(clinic_samples, scrna_samples)

cat("scRNA malignant score 表样本数：", length(scrna_samples), "\n")
cat("clinic 表样本数：", length(clinic_samples), "\n
")

cat("存在于 scRNA 但不在 clinic 的样本：\n")
print(samples_in_scrna_not_clinic)
cat("\n")

cat("存在于 clinic 但不在 scRNA 的样本：\n")
print(samples_in_clinic_not_scrna)
cat("\n")

sample_match_check <- data.frame(
  sample_id = union(scrna_samples, clinic_samples),
  in_scrna_score = union(scrna_samples, clinic_samples) %in% scrna_samples,
  in_clinic = union(scrna_samples, clinic_samples) %in% clinic_samples,
  stringsAsFactors = FALSE
)

write.csv(
  sample_match_check,
  file = file.path(table_dir, "sample_id_match_check_scrna_vs_clinic.csv"),
  row.names = FALSE
)

sample_score_survival_clinic <- sample_score_survival %>%
  dplyr::left_join(clinic_clean, by = "sample_id") %>%
  dplyr::mutate(
    usable_for_OS = !is.na(OS_time) & !is.na(OS_event) & OS_time > 0 & OS_event %in% c(0, 1),
    usable_for_PFS = !is.na(PFS_time) & !is.na(PFS_event) & PFS_time > 0 & PFS_event %in% c(0, 1),
    usable_for_OS_and_cell_filter = usable_for_OS & pass_min_malignant_cell_filter,
    usable_for_PFS_and_cell_filter = usable_for_PFS & pass_min_malignant_cell_filter
  )

write.csv(
  sample_score_survival_clinic,
  file = file.path(table_dir, "sample_level_geneset_scores_with_clinic_for_survival.csv"),
  row.names = FALSE
)

cat("合并后的生存分析表已保存：\n")
cat(file.path(table_dir, "sample_level_geneset_scores_with_clinic_for_survival.csv"), "\n
")

cat("合并后表格维度：", nrow(sample_score_survival_clinic), " x ", ncol(sample_score_survival_clinic), "\n", sep = "")

cat("usable_for_OS 分布：\n")
print(table(sample_score_survival_clinic$usable_for_OS, useNA = "ifany"))
cat("\n")

cat("usable_for_PFS 分布：\n")
print(table(sample_score_survival_clinic$usable_for_PFS, useNA = "ifany"))
cat("\n")

cat("pass_min_malignant_cell_filter 分布：\n")
print(table(sample_score_survival_clinic$pass_min_malignant_cell_filter, useNA = "ifany"))
cat("\n")

# =================================================
# 9. 输出 sample-level score heatmap-like table
# =================================================
cat("=================================================\n")
cat("输出 sample-level score 简表
")
cat("=================================================\n")

sample_score_simple <- sample_score_survival_clinic %>%
  dplyr::select(
    sample_id,
    n_malignant_cells,
    pass_min_malignant_cell_filter,
    OS_time,
    OS_event,
    PFS_time,
    PFS_event,
    usable_for_OS,
    usable_for_PFS,
    all_of(score_cols_mean),
    all_of(score_cols_median)
  )

write.csv(
  sample_score_simple,
  file = file.path(table_dir, "sample_level_scores_survival_simple.csv"),
  row.names = FALSE
)

# =================================================
# 10. KM Plot: OS and PFS
# =================================================
cat("=================================================\n")
cat("进行 OS / PFS KM Plot
")
cat("=================================================\n")

# 优先用 mean score 做 KM
km_score_cols <- score_cols_mean

# 只保留实际存在的列
km_score_cols <- km_score_cols[km_score_cols %in% colnames(sample_score_survival_clinic)]

cat("用于 KM 的 score 列：\n")
print(km_score_cols)
cat("\n")

if (length(km_score_cols) == 0) {
  warning("没有可用于 KM 的 score 列，跳过 KM 分析。")
} else {
  
  # OS 数据：自动排除空值，并应用 malignant cell 数过滤
  os_data <- sample_score_survival_clinic %>%
    dplyr::filter(
      usable_for_OS,
      pass_min_malignant_cell_filter
    )
  
  # PFS 数据：自动排除空值，并应用 malignant cell 数过滤
  pfs_data <- sample_score_survival_clinic %>%
    dplyr::filter(
      usable_for_PFS,
      pass_min_malignant_cell_filter
    )
  
  cat("OS KM 可用样本数：", nrow(os_data), "\n")
  cat("PFS KM 可用样本数：", nrow(pfs_data), "\n")
  
  write.csv(
    os_data,
    file = file.path(table_dir, "KM_input_OS_samples.csv"),
    row.names = FALSE
  )
  
  write.csv(
    pfs_data,
    file = file.path(table_dir, "KM_input_PFS_samples.csv"),
    row.names = FALSE
  )
  
  km_result_list <- list()
  
  for (sc in km_score_cols) {
    cat("KM OS: ", sc, "\n", sep = "")
    
    res_os <- plot_km_safe(
      data = os_data,
      time_col = "OS_time",
      event_col = "OS_event",
      score_col = sc,
      output_dir = km_os_dir,
      survival_type = "OS",
      min_group_n = min_samples_per_km_group
    )
    
    cat("KM PFS: ", sc, "\n", sep = "")
    
    res_pfs <- plot_km_safe(
      data = pfs_data,
      time_col = "PFS_time",
      event_col = "PFS_event",
      score_col = sc,
      output_dir = km_pfs_dir,
      survival_type = "PFS",
      min_group_n = min_samples_per_km_group
    )
    
    km_result_list[[paste0("OS_", sc)]] <- res_os
    km_result_list[[paste0("PFS_", sc)]] <- res_pfs
  }
  
  km_result_df <- dplyr::bind_rows(km_result_list)
  
  km_result_df <- km_result_df %>%
    dplyr::mutate(
      logrank_p_adj_BH = p.adjust(logrank_p, method = "BH")
    )
  
  write.csv(
    km_result_df,
    file = file.path(table_dir, "KM_logrank_results_all_scores.csv"),
    row.names = FALSE
  )
  
  cat("KM log-rank 结果已保存：\n")
  cat(file.path(table_dir, "KM_logrank_results_all_scores.csv"), "\n
")
  
  cat("KM 结果预览：\n")
  print(km_result_df)
  cat("\n")
}

# =================================================
# 11. 每个 sample 的 gene set score 可视化
# =================================================
cat("=================================================\n")
cat("输出 gene set score by sample violin plots
")
cat("=================================================\n")

geneset_plot_dir <- file.path(plot_dir, "geneset_scores_by_sample")
dir.create(geneset_plot_dir, recursive = TRUE, showWarnings = FALSE)

for (sc in score_cols) {
  p <- VlnPlot(
    seu_mal,
    features = sc,
    group.by = "sample_id",
    pt.size = 0
  ) +
    ggtitle(paste0(sc, " in malignant cells by sample")) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1),
      axis.title.x = element_blank()
    )
  
  ggsave(
    filename = file.path(geneset_plot_dir, paste0("VlnPlot_sample_", safe_filename(sc), ".png")),
    plot = p,
    width = 10,
    height = 5,
    dpi = 300
  )
  
  ggsave(
    filename = file.path(geneset_plot_dir, paste0("VlnPlot_sample_", safe_filename(sc), ".pdf")),
    plot = p,
    width = 10,
    height = 5
  )
}

# =================================================
# 12. 保存 scoring 后 malignant 对象
# =================================================
cat("=================================================\n")
cat("保存 scored malignant Seurat 对象
")
cat("=================================================\n")

output_rds <- file.path(rds_dir, "GBM_malignant_geneset_scored.rds")
tmp_rds <- paste0(output_rds, ".tmp")

cat("保存对象：", output_rds, "\n")

saveRDS(seu_mal, tmp_rds)
file.rename(tmp_rds, output_rds)

cat("回读验证 RDS...\n")
test_obj <- readRDS(output_rds)
rm(test_obj)
gc()

cat("RDS 验证成功。\n")

# =================================================
# 13. sessionInfo
# =================================================
writeLines(
  capture.output(sessionInfo()),
  con = file.path(out_root, "sessionInfo_03C2.txt")
)

cat("=================================================\n")
cat("03C2 完成
")
cat("输出目录：", out_root, "\n")
cat("主要输出文件：\n")
cat("1. ", file.path(table_dir, "sample_level_geneset_scores_with_clinic_for_survival.csv"), "\n", sep = "")
cat("2. ", file.path(table_dir, "KM_logrank_results_all_scores.csv"), "\n", sep = "")
cat("3. ", km_os_dir, "\n", sep = "")
cat("4. ", km_pfs_dir, "\n", sep = "")
cat("=================================================\n")
