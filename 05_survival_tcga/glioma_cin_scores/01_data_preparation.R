# 01_data_preparation.R - 数据准备和预处理

library(tidyverse)
library(TCGAbiolinks)
library(SummarizedExperiment)

cat(strrep("=", 80), "\n")
cat("步骤1: 数据准备和预处理\n")
cat(strrep("=", 80), "\n\n")

dir.create("data/raw/TCGA", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("figures", recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# 1.1 检查数据文件
# ============================================================================

cat("1.1 检查数据文件...
")

required_files <- c(
  lgg_expr = "data/raw/TCGA/TCGA_LGG_expression_matrix.rds",
  gbm_expr = "data/raw/TCGA/TCGA_GBM_expression_matrix.rds",
  lgg_clin = "data/raw/TCGA/TCGA_LGG_clinical.csv",
  gbm_clin = "data/raw/TCGA/TCGA_GBM_clinical.csv"
)

files_exist <- sapply(required_files, file.exists)

if (!all(files_exist)) {
  cat("  以下文件缺失:
")
  for (f in names(files_exist)[!files_exist]) {
    cat("    -", required_files[f], "
")
  }
  cat("\n  请先运行: source('00_download_TCGA_with_GDC_tool.R')
\n")
  stop("数据文件缺失")
} else {
  cat("  ✓ 所有必需文件已就绪
\n")
}

# ==== 1.2 加载表达数据 ============================================================================

cat("1.2 加载表达数据...
")

# 读取manifest，建立UUID到sampleid的映射
lgg_manifest <- read.table("data/raw/TCGA/lgg_manifest.txt", header = TRUE, sep = "	", stringsAsFactors = FALSE)
gbm_manifest <- read.table("data/raw/TCGA/gbm_manifest.txt", header = TRUE, sep = "	", stringsAsFactors = FALSE)

# 加载表达数据并替换列名
lgg_expr <- readRDS(required_files["lgg_expr"])
gbm_expr <- readRDS(required_files["gbm_expr"])

# 用manifest映射UUID -> sampleid
rename_by_manifest <- function(expr, manifest) {
  uuid_to_sample <- setNames(manifest$sampleid, manifest$id)
  current_ids <- colnames(expr)
  matched <- current_ids %in% names(uuid_to_sample)
  cat("  UUID匹配:", sum(matched), "/", length(current_ids), "\n")
  colnames(expr)[matched] <- uuid_to_sample[current_ids[matched]]
  return(expr)
}

lgg_expr <- rename_by_manifest(lgg_expr, lgg_manifest)
gbm_expr <- rename_by_manifest(gbm_expr, gbm_manifest)

cat("  LGG表达矩阵:", nrow(lgg_expr), "基因 x", ncol(lgg_expr), "样本\n")
cat("  LGG样本ID示例:", paste(head(colnames(lgg_expr), 3), collapse = ", "), "
")
cat("  GBM表达矩阵:", nrow(gbm_expr), "基因 x", ncol(gbm_expr), "样本
")
cat("  GBM样本ID示例:", paste(head(colnames(gbm_expr), 3), collapse = ", "), "
")

cat("  LGG表达矩阵:", nrow(lgg_expr), "基因 x", ncol(lgg_expr), "样本\n")

cat("  GBM表达矩阵:", nrow(gbm_expr), "基因 x", ncol(gbm_expr), "样本
")

# 合并数据
common_genes <- intersect(rownames(lgg_expr), rownames(gbm_expr))
cat("  共同基因数:", length(common_genes), "\n")
# 完全重建索引的安全合并函数
safe_merge_expression <- function(lgg_expr, gbm_expr) {
  
  cat("
=== 安全合并表达数据 ===
")
  
  # 步骤1: 确保数据是矩阵格式
  cat("\n1. 转换数据格式...
")
  if (!is.matrix(lgg_expr)) {
    lgg_expr <- as.matrix(lgg_expr)
  }
  if (!is.matrix(gbm_expr)) {
    gbm_expr <- as.matrix(gbm_expr)
  }
  
  cat("  LGG:", class(lgg_expr), dim(lgg_expr)[1], "x", dim(lgg_expr)[2], "\n")
  cat("  GBM:", class(gbm_expr), dim(gbm_expr)[1], "x", dim(gbm_expr)[2], "\n")
  
  # 步骤2: 获取并清理行名
  cat("
2. 清理基因ID...
")
  
  lgg_genes <- rownames(lgg_expr)
  gbm_genes <- rownames(gbm_expr)
  
  # 移除 NA 和空字符串
  if (any(is.na(lgg_genes))) {
    cat("  移除 LGG 中的 NA 行名\n")
    lgg_expr <- lgg_expr[!is.na(lgg_genes), ]
    lgg_genes <- rownames(lgg_expr)
  }
  
  if (any(is.na(gbm_genes))) {
    cat("  移除 GBM 中的 NA 行名\n")
    gbm_expr <- gbm_expr[!is.na(gbm_genes), ]
    gbm_genes <- rownames(gbm_expr)
  }
  
  if (any(lgg_genes == "")) {
    cat("  移除 LGG 中的空行名
")
    lgg_expr <- lgg_expr[lgg_genes != "", ]
    lgg_genes <- rownames(lgg_expr)
  }
  
  if (any(gbm_genes == "")) {
    cat("  移除 GBM 中的空行名
")
    gbm_expr <- gbm_expr[gbm_genes != "", ]
    gbm_genes <- rownames(gbm_expr)
  }
  
  # 移除版本号
  if (any(grepl("\\.", lgg_genes))) {
    cat("  移除 LGG 版本号
")
    lgg_genes_clean <- sub("\\..*", "", lgg_genes)
    
    # 处理重复
    if (any(duplicated(lgg_genes_clean))) {
      cat("  处理 LGG 重复基因
")
      keep <- !duplicated(lgg_genes_clean)
      lgg_expr <- lgg_expr[keep, ]
      lgg_genes_clean <- lgg_genes_clean[keep]
    }
    
    rownames(lgg_expr) <- lgg_genes_clean
    lgg_genes <- lgg_genes_clean
  }
  
  if (any(grepl("\\.", gbm_genes))) {
    cat("  移除 GBM 版本号\n")
    gbm_genes_clean <- sub("\\..*", "", gbm_genes)
    
    # 处理重复
    if (any(duplicated(gbm_genes_clean))) {
      cat("  处理 GBM 重复基因
")
      keep <- !duplicated(gbm_genes_clean)
      gbm_expr <- gbm_expr[keep, ]
      gbm_genes_clean <- gbm_genes_clean[keep]
    }
    
    rownames(gbm_expr) <- gbm_genes_clean
    gbm_genes <- gbm_genes_clean
  }
  
  cat("  清理后:\n")
  cat("    LGG:", length(lgg_genes), "基因
")
  cat("    GBM:", length(gbm_genes), "基因\n")
  
  # 步骤3: 找到真正的共同基因
  cat("
3. 查找共同基因...
")
  
  common_genes <- intersect(lgg_genes, gbm_genes)
  cat("  共同基因数:", length(common_genes), "\n")
  
  if (length(common_genes) == 0) {
    cat("  ✗ 没有共同基因！
")
    cat("  LGG 示例:", paste(head(lgg_genes, 5), collapse = ", "), "
")
    cat("  GBM 示例:", paste(head(gbm_genes, 5), collapse = ", "), "\n")
    return(NULL)
  }
  
  # 步骤4: 验证所有共同基因都可以索引
  cat("
4. 验证基因索引...
")
  
  # 双重检查
  valid_in_lgg <- common_genes %in% rownames(lgg_expr)
  valid_in_gbm <- common_genes %in% rownames(gbm_expr)
  
  cat("  在 LGG 中有效:", sum(valid_in_lgg), "/", length(common_genes), "
")
  cat("  在 GBM 中有效:", sum(valid_in_gbm), "/", length(common_genes), "
")
  
  # 只保留在两个数据集中都有效的基因
  valid_genes <- common_genes[valid_in_lgg & valid_in_gbm]
  
  if (length(valid_genes) < length(common_genes)) {
    cat("  警告: 移除了", length(common_genes) - length(valid_genes), "个无效基因
")
  }
  
  cat("  最终有效基因数:", length(valid_genes), "\n")
  
  if (length(valid_genes) == 0) {
    cat("  ✗ 没有有效的共同基因！
")
    return(NULL)
  }
  
  # 步骤5: 使用数字索引而不是名称索引
  cat("
5. 提取数据（使用数字索引）...
")
  
  # 获取基因在各自矩阵中的位置
  lgg_idx <- match(valid_genes, rownames(lgg_expr))
  gbm_idx <- match(valid_genes, rownames(gbm_expr))
  
  # 检查是否有 NA
  if (any(is.na(lgg_idx))) {
    cat("  ✗ LGG 索引中有 NA
")
    return(NULL)
  }
  if (any(is.na(gbm_idx))) {
    cat("  ✗ GBM 索引中有 NA
")
    return(NULL)
  }
  
  # 使用数字索引提取
  lgg_subset <- lgg_expr[lgg_idx, , drop = FALSE]
  gbm_subset <- gbm_expr[gbm_idx, , drop = FALSE]
  
  # 确保行名正确
  rownames(lgg_subset) <- valid_genes
  rownames(gbm_subset) <- valid_genes
  
  cat("  ✓ LGG 子集:", nrow(lgg_subset), "x", ncol(lgg_subset), "
")
  cat("  ✓ GBM 子集:", nrow(gbm_subset), "x", ncol(gbm_subset), "\n")
  
  # 步骤6: 合并
  cat("
6. 合并数据...
")
  
  combined_expr <- cbind(lgg_subset, gbm_subset)
  
  cat("  ✓ 合并完成:", nrow(combined_expr), "基因 x", ncol(combined_expr), "样本
")
  
  # 步骤7: 创建样本信息
  sample_info <- data.frame(
    sample_id = colnames(combined_expr),
    dataset = c(rep("LGG", ncol(lgg_subset)), rep("GBM", ncol(gbm_subset))),
    tumor_type = c(rep("Lower Grade Glioma", ncol(lgg_subset)), 
                   rep("Glioblastoma", ncol(gbm_subset))),
    stringsAsFactors = FALSE
  )
  
  # 返回结果
  return(list(
    expression = combined_expr,
    sample_info = sample_info,
    n_genes = nrow(combined_expr),
    n_samples = ncol(combined_expr),
    n_lgg = ncol(lgg_subset),
    n_gbm = ncol(gbm_subset)
  ))
}

# 使用函数
result <- safe_merge_expression(lgg_expr, gbm_expr)

if (!is.null(result)) {
  combined_expr <- result$expression
  sample_info <- result$sample_info
  
  # 保存
  saveRDS(combined_expr, "data/processed/TCGA_combined_expression.rds")
  write.csv(sample_info, "data/processed/TCGA_sample_info.csv", row.names = FALSE)
  
  cat("
=== 成功 ===
")
  cat("基因数:", result$n_genes, "
")
  cat("样本数:", result$n_samples, "
")
  cat("  LGG:", result$n_lgg, "
")
  cat("  GBM:", result$n_gbm, "
")
} else {
  cat("
✗ 合并失败\n")
}
# 最简单的逐步方法
cat("
=== 简单逐步合并 ===
")

# 步骤1: 清理行名
cat("1. 清理行名...
")
rownames(lgg_expr) <- sub("\\..*", "", rownames(lgg_expr))
rownames(gbm_expr) <- sub("\\..*", "", rownames(gbm_expr))

# 步骤2: 移除重复
cat("2. 移除重复...
")
lgg_expr <- lgg_expr[!duplicated(rownames(lgg_expr)), ]
gbm_expr <- gbm_expr[!duplicated(rownames(gbm_expr)), ]

cat("  LGG:", nrow(lgg_expr), "基因
")
cat("  GBM:", nrow(gbm_expr), "基因\n")

# 步骤3: 找共同基因
cat("3. 找共同基因...
")
common_genes <- intersect(rownames(lgg_expr), rownames(gbm_expr))
cat("  共同基因:", length(common_genes), "
")

# 步骤4: 使用 match 获取索引
cat("4. 获取索引位置...
")
lgg_idx <- match(common_genes, rownames(lgg_expr))
gbm_idx <- match(common_genes, rownames(gbm_expr))

cat("  LGG 索引范围:", min(lgg_idx), "-", max(lgg_idx), "
")
cat("  GBM 索引范围:", min(gbm_idx), "-", max(gbm_idx), "
")
cat("  LGG 索引中的 NA:", sum(is.na(lgg_idx)), "
")
cat("  GBM 索引中的 NA:", sum(is.na(gbm_idx)), "
")

# 步骤5: 提取（使用数字索引）
cat("5. 提取数据...
")
lgg_subset <- lgg_expr[lgg_idx, ]
gbm_subset <- gbm_expr[gbm_idx, ]

cat("  LGG 子集:", nrow(lgg_subset), "x", ncol(lgg_subset), "\n")
cat("  GBM 子集:", nrow(gbm_subset), "x", ncol(gbm_subset), "
")

# 步骤6: 设置行名
cat("6. 设置行名...
")
rownames(lgg_subset) <- common_genes
rownames(gbm_subset) <- common_genes

# 步骤7: 合并
cat("7. 合并...
")
combined_expr <- cbind(lgg_subset, gbm_subset)

cat("  ✓ 完成:", nrow(combined_expr), "x", ncol(combined_expr), "
")

# 保存
saveRDS(combined_expr, "data/processed/TCGA_combined_expression.rds")
cat("✓ 已保存
")


# === 1.3 加载临床数据============================================================================

cat("1.3 加载临床数据...
")

clinical_lgg <- read.csv(required_files["lgg_clin"], stringsAsFactors = FALSE)
clinical_gbm <- read.csv(required_files["gbm_clin"], stringsAsFactors = FALSE)

# 标准化临床数据
standardize_clinical <- function(clinical_df, project) {
  clinical_df %>%
    mutate(
      sample_id = submitter_id,
      project = project,
      age = as.numeric(age_at_diagnosis) / 365.25,
      gender = case_when(
        gender == "male"   ~ "Male",
        gender == "female" ~ "Female",
        TRUE ~ NA_character_
      ),
      vital_status = case_when(
        vital_status == "Alive" ~ 0,
        vital_status == "Dead"  ~ 1,
        TRUE ~ NA_real_
      ),
      OS_days = as.numeric(days_to_death),
      OS_days = ifelse(is.na(OS_days),
                       as.numeric(days_to_last_follow_up), OS_days),
      OS_months = OS_days / 30.44,
      OS_status = vital_status
    ) %>%
    select(sample_id, project, age, gender, vital_status,
           OS_days, OS_months, OS_status, everything())
}

clinical_lgg_std[] <- lapply(clinical_lgg_std, as.character)
clinical_gbm_std[] <- lapply(clinical_gbm_std, as.character)
clinical_combined <- bind_rows(clinical_lgg_std, clinical_gbm_std)

cat("  合并后临床数据:", nrow(clinical_combined), "样本
\n")


# =1.4 获取分子分型信息============================================================================

cat("\n1.4 获取分子分型信息...\n")

tryCatch({
  # 获取数据
  lgg_subtype <- TCGAquery_subtype(tumor = "LGG")
  gbm_subtype <- TCGAquery_subtype(tumor = "GBM")
  
  cat("  LGG:", nrow(lgg_subtype), "样本
")
  cat("  GBM:", nrow(gbm_subtype), "样本
")
  
  # 处理 LGG 数据
  lgg_molecular <- lgg_subtype %>%
    select(
      sample_id = patient,
      IDH_status = IDH.status,
      codeletion_1p19q = X1p.19q.codeletion,
      IDH_codel_subtype = IDH.codel.subtype,
      histology = Histology,
      grade = Grade,
      MGMT_status = MGMT.promoter.status,
      TERT_status = TERT.promoter.status,
      ATRX_status = ATRX.status,
      transcriptome_subtype = Transcriptome.Subtype,
      methylation_cluster = Supervised.DNA.Methylation.Cluster
    ) %>%
    mutate(project = "TCGA-LGG")
  
  # 处理 GBM 数据
  gbm_molecular <- gbm_subtype %>%
    select(
      sample_id = patient,
      IDH_status = IDH.status,
      codeletion_1p19q = X1p.19q.codeletion,
      IDH_codel_subtype = IDH.codel.subtype,
      histology = Histology,
      grade = Grade,
      MGMT_status = MGMT.promoter.status,
      TERT_status = TERT.promoter.status,
      ATRX_status = ATRX.status,
      transcriptome_subtype = Transcriptome.Subtype,
      methylation_cluster = Supervised.DNA.Methylation.Cluster
    ) %>%
    mutate(project = "TCGA-GBM")
  
  # 合并
  molecular_info <- bind_rows(lgg_molecular, gbm_molecular)
  
  cat("  ✓ 分子分型数据:", nrow(molecular_info), "样本
")
  
  # 显示统计
  cat("\n  IDH 状态分布:
")
  print(table(molecular_info$IDH_status, molecular_info$project, useNA = "ifany"))
  
  cat("
  1p/19q 共缺失分布:
")
  print(table(molecular_info$codeletion_1p19q, molecular_info$project, useNA = "ifany"))
  
  cat("
  IDH-Codel 亚型分布:
")
  print(table(molecular_info$IDH_codel_subtype, molecular_info$project, useNA = "ifany"))
  
  # 标准化样本ID（截取前12位）
  molecular_info <- molecular_info %>%
    mutate(sample_id = substr(sample_id, 1, 12))
  
  clinical_combined <- clinical_combined %>%
    mutate(sample_id = substr(sample_id, 1, 12))
  
  # 合并到临床数据
  clinical_combined <- clinical_combined %>%
    left_join(
      molecular_info %>% select(-project),
      by = "sample_id",
      suffix = c("", "_molecular")
    )
  
  cat("\n  ✓ 分子分型信息已添加到临床数据
")
  
  # 检查合并结果
  n_with_idh <- sum(!is.na(clinical_combined$IDH_status))
  cat("    有IDH状态的样本:", n_with_idh, "/", nrow(clinical_combined), "
")
  
}, error = function(e) {
  cat("  ✗ 分子分型数据获取失败:", e$message, "
")
  cat("  添加空的分子标记列...
")
  
  clinical_combined <- clinical_combined %>%
    mutate(
      IDH_status = NA_character_,
      codeletion_1p19q = NA_character_,
      IDH_codel_subtype = NA_character_,
      MGMT_status = NA_character_,
      TERT_status = NA_character_,
      ATRX_status = NA_character_,
      transcriptome_subtype = NA_character_,
      methylation_cluster = NA_character_
    )
  
  cat("  ✓ 已添加空列\n")
})

# 保存合并后的临床数据
cat("
保存临床数据...
")

# 确保目录存在
if (!dir.exists("data/processed")) {
  dir.create("data/processed", recursive = TRUE)
}

# 保存为多种格式
write.csv(clinical_combined, "data/processed/TCGA_clinical_combined.csv", 
          row.names = FALSE)
saveRDS(clinical_combined, "data/processed/TCGA_clinical_combined.rds")

cat("  ✓ CSV:", "data/processed/TCGA_clinical_combined.csv\n")
cat("  ✓ RDS:", "data/processed/TCGA_clinical_combined.rds
")

# 显示最终数据摘要
cat("
=== 临床数据摘要 ===
")
cat("总样本数:", nrow(clinical_combined), "
")
cat("总列数:", ncol(clinical_combined), "
")

# 按项目统计
if ("project" %in% names(clinical_combined)) {
  cat("\n按项目分布:
")
  print(table(clinical_combined$project))
}

# IDH状态统计
if ("IDH_status" %in% names(clinical_combined)) {
  cat("
IDH 状态:\n")
  idh_table <- table(clinical_combined$IDH_status, useNA = "ifany")
  print(idh_table)
  
  if ("project" %in% names(clinical_combined)) {
    cat("
按项目的 IDH 状态:\n")
    print(table(clinical_combined$project, clinical_combined$IDH_status, useNA = "ifany"))
  }
}

# 1p/19q共缺失统计
if ("codeletion_1p19q" %in% names(clinical_combined)) {
  cat("
1p/19q 共缺失:
")
  print(table(clinical_combined$codeletion_1p19q, useNA = "ifany"))
}

# IDH-Codel亚型统计
if ("IDH_codel_subtype" %in% names(clinical_combined)) {
  cat("
IDH-Codel 亚型:
")
  print(table(clinical_combined$IDH_codel_subtype, useNA = "ifany"))
}

# MGMT启动子甲基化状态
if ("MGMT_status" %in% names(clinical_combined)) {
  cat("\nMGMT 启动子状态:
")
  print(table(clinical_combined$MGMT_status, useNA = "ifany"))
}

cat("
✓ 临床数据处理完成\n")


# =1.5 数据质控============================================================================

cat("\n1.5 数据质控...\n")

# 标准化样本ID，只保留肿瘤样本（类型编码01-09）
sample_barcodes  <- colnames(combined_expr)
sample_type_code <- substr(sample_barcodes, 14, 15)
tumor_idx        <- sample_type_code %in% sprintf("%02d", 1:9)
combined_expr    <- combined_expr[, tumor_idx]

# 截短为12位患者ID并去重
colnames(combined_expr) <- substr(colnames(combined_expr), 1, 12)
combined_expr <- combined_expr[, !duplicated(colnames(combined_expr))]
cat("  肿瘤样本数:", ncol(combined_expr), "\n")

# 匹配临床数据
common_samples  <- intersect(colnames(combined_expr),
                             clinical_combined$sample_id)
cat("  表达和临床数据共同样本:", length(common_samples), "\n")

combined_expr_filtered <- combined_expr[, common_samples]
clinical_filtered <- clinical_combined %>%
  filter(sample_id %in% common_samples)

# 过滤低表达基因（至少10%样本中表达量>1）
gene_detection_rate <- rowMeans(combined_expr_filtered > 1)
# 只保留实际存在的基因
genes_keep <- genes_keep[genes_keep %in% rownames(combined_expr_filtered)]
cat("  实际可用基因数:", length(genes_keep), "
")

combined_expr_filtered <- combined_expr_filtered[genes_keep, ]
cat("  过滤低表达基因后:", nrow(combined_expr_filtered), "基因\n")

# 过滤缺失关键临床信息的样本
clinical_filtered <- clinical_filtered %>%
  filter(
    !is.na(OS_months), !is.na(OS_status),
    OS_months > 0, !is.na(age), age > 0
  )

common_samples_final   <- intersect(colnames(combined_expr_filtered),
                                    clinical_filtered$sample_id)
combined_expr_final    <- combined_expr_filtered[, common_samples_final]
clinical_final         <- clinical_filtered %>%
  filter(sample_id %in% common_samples_final) %>%
  arrange(match(sample_id, colnames(combined_expr_final)))

cat("  最终样本数:", ncol(combined_expr_final), "\n")
cat("  最终基因数:", nrow(combined_expr_final), "\n")

# ============================================================================
# 1.6 保存处理后的数据
# ============================================================================

cat("\n1.6 保存处理后的数据...\n")

saveRDS(combined_expr_final, "data/processed/expression_matrix.rds")
write.csv(combined_expr_final, "data/processed/expression_matrix.csv")

saveRDS(clinical_final, "data/processed/clinical_data.rds")
write.csv(clinical_final, "data/processed/clinical_data.csv",
          row.names = FALSE)

data_summary <- list(
  n_samples        = ncol(combined_expr_final),
  n_genes          = nrow(combined_expr_final),
  sample_ids       = colnames(combined_expr_final),
  gene_names       = rownames(combined_expr_final),
  clinical_vars    = colnames(clinical_final),
  projects         = table(clinical_final$project),
  idh_status       = table(clinical_final$IDH_status, useNA = "ifany"),
  grade            = table(clinical_final$grade,      useNA = "ifany"),
  gender           = table(clinical_final$gender,     useNA = "ifany"),
  vital_status     = table(clinical_final$OS_status),
  median_followup = as.numeric(median(clinical_final$OS_months, na.rm = TRUE)),
  age_range        = range(as.numeric(clinical_final$age,        na.rm = TRUE))
)

saveRDS(data_summary, "data/processed/data_summary.rds")

cat("\n数据摘要:\n")
cat("  样本数:", data_summary$n_samples, "\n")
cat("  基因数:", data_summary$n_genes, "\n")
cat("  项目分布:\n"); print(data_summary$projects)
cat("  IDH状态分布:\n"); print(data_summary$idh_status)
cat("  肿瘤分级分布:\n"); print(data_summary$grade)
cat("  性别分布:\n"); print(data_summary$gender)
cat("  中位随访时间:", round(data_summary$median_followup, 2), "月\n")
cat("  年龄范围:", round(data_summary$age_range[1], 1), "-",
    round(data_summary$age_range[2], 1), "岁\n")

# ============================================================================
# 1.7 生成质控报告图
# ============================================================================

cat("\n1.7 生成质控报告图...\n")

pdf("figures/01_Data_QC_report.pdf", width = 14, height = 10)
par(mfrow = c(2, 3))

barplot(table(clinical_final$project),
        col  = c("#E69F00", "#56B4E9"),
        main = "Sample Distribution by Project",
        ylab = "Number of Samples", las = 2)

barplot(table(clinical_final$IDH_status),
        col  = c("#009E73", "#F0E442"),
        main = "IDH Mutation Status",
        ylab = "Number of Samples")

barplot(table(clinical_final$grade),
        col  = rainbow(length(unique(na.omit(clinical_final$grade)))),
        main = "Tumor Grade Distribution",
        ylab = "Number of Samples")

hist(clinical_final$age, breaks = 30, col = "#0072B2",
     main = "Age Distribution",
     xlab = "Age (years)", ylab = "Frequency")

hist(clinical_final$OS_months, breaks = 50, col = "#D55E00",
     main = "Overall Survival Distribution",
     xlab = "OS (months)", ylab = "Frequency")

set.seed(42)
sample_cols <- sample(ncol(combined_expr_final),
                      min(50, ncol(combined_expr_final)))
sample_rows <- sample(nrow(combined_expr_final),
                      min(100, nrow(combined_expr_final)))

boxplot(combined_expr_final[sample_rows, sample_cols],
        col      = "#CC79A7",
        main     = "Gene Expression Distribution (Sample)",
        ylab     = "log2(FPKM-UQ + 1)",
        xlab     = "Samples",
        las      = 2,
        cex.axis = 0.5,
        outline  = FALSE)

dev.off()

cat(strrep("=", 80), "
")
cat("数据准备和预处理完成！
")
cat(strrep("=", 80), "
")
cat("输出文件:\n")
cat("  - data/processed/expression_matrix.rds
")
cat("  - data/processed/clinical_data.rds
")
cat("  - data/processed/data_summary.rds
")
cat("  - figures/01_Data_QC_report.pdf
")
cat("\n下一步: 运行 02_score_calculation.R 进行评分计算
\n")
