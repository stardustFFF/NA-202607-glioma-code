rm(list = ls())
options(stringsAsFactors = FALSE)

# =========================
# 0. Packages
# =========================
pkg_needed <- c("data.table", "dplyr", "tidyr", "ggplot2")
pkg_install <- pkg_needed[!sapply(pkg_needed, requireNamespace, quietly = TRUE)]
if(length(pkg_install) > 0){
  install.packages(pkg_install)
}

library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)

# =========================
# 1. File paths
# =========================
base_dir <- "R:/GLASS"
res_dir  <- file.path(base_dir, "resource")
out_dir  <- file.path(base_dir, "outputs", "FOXP2_paired")
if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

tpm_file   <- file.path(res_dir, "gene_tpm_matrix_all_samples.tsv")
clin_file  <- file.path(res_dir, "clinic_infor.csv")
pair_file  <- file.path(res_dir, "tumor_pairs.tsv")

# =========================
# 2. Read data
# =========================
cat("Reading data...\n")

tpm_raw  <- fread(tpm_file, data.table = FALSE)
clin_raw <- fread(clin_file, data.table = FALSE)
pairs_raw <- fread(pair_file, data.table = FALSE)

cat("TPM dim: ", dim(tpm_raw), "\n")
cat("Clin dim:", dim(clin_raw), "\n")
cat("Pair dim:", dim(pairs_raw), "\n")

cat("\nClinical columns:\n")
print(colnames(clin_raw))

cat("\nPair columns:\n")
print(colnames(pairs_raw))

# =========================
# 3. Build expression matrix
# =========================
# 默认第一列是gene symbol
gene_col <- colnames(tpm_raw)[1]

expr_df <- tpm_raw
rownames(expr_df) <- expr_df[[gene_col]]
expr_df[[gene_col]] <- NULL
expr_mat <- as.matrix(expr_df)
mode(expr_mat) <- "numeric"

cat("\nExpression matrix dim:", dim(expr_mat), "\n")

# =========================
# 4. Find FOXP2
# =========================
foxp2_candidates <- c("FOXP2", "Foxp2", "foxp2")
foxp2_gene <- foxp2_candidates[foxp2_candidates %in% rownames(expr_mat)][1]

if(length(foxp2_gene) == 0 || is.na(foxp2_gene)){
  stop("Cannot find FOXP2 in TPM matrix rownames.")
}
cat("FOXP2 found as:", foxp2_gene, "\n")

# =========================
# 5. Convert TPM colnames to sample_barcode-like IDs
# =========================
# 例如:
# GLSS.CU.R005.TP.01R.LOURPF -> GLSS-CU-R005-TP
convert_expr_to_sample_barcode <- function(x){
  sapply(strsplit(x, "\\."), function(v){
    if(length(v) >= 4){
      paste(v[1:4], collapse = "-")
    } else {
      NA_character_
    }
  })
}

expr_map <- data.frame(
  expr_colname = colnames(expr_mat),
  sample_barcode = convert_expr_to_sample_barcode(colnames(expr_mat)),
  stringsAsFactors = FALSE
)

cat("\nExample expression ID mapping:\n")
print(head(expr_map))

# 去重检查
dup_sample_barcode <- expr_map$sample_barcode[duplicated(expr_map$sample_barcode)]
if(length(dup_sample_barcode) > 0){
  cat("\nWarning: duplicated sample_barcode after expression ID conversion.\n")
  print(unique(dup_sample_barcode)[1:min(10, length(unique(dup_sample_barcode)))])
}

# =========================
# 6. Prepare clinical table
# =========================
# 只保留有效sample_barcode
clin_use <- clin_raw %>%
  filter(!is.na(sample_barcode), sample_barcode != "")

# 与表达矩阵匹配
clin_expr <- clin_use %>%
  inner_join(expr_map, by = "sample_barcode")

cat("\nMatched clinical-expression samples:", nrow(clin_expr), "\n")
print(head(clin_expr[, c("case_barcode", "sample_barcode", "expr_colname", "surgery_number",
                         "histology", "grade", "idh_status", "who_classification")]))

# =========================
# 7. Prepare pairs
# =========================
# 按你的截图，配对方向一般是:
# sample_type_a = TP
# sample_type_b = R1 / R2 ...
# 我们保留所有 TP vs recurrence 的配对

pairs_use <- pairs_raw %>%
  filter(!is.na(case_barcode), case_barcode != "") %>%
  filter(sample_type_a == "TP" & grepl("^R", sample_type_b))

cat("\nTP vs Recurrence pairs:", nrow(pairs_use), "\n")

# 用 case_barcode + sample_type 构建 sample_barcode
pairs_meta <- pairs_use %>%
  transmute(
    case_barcode = case_barcode,
    primary_sample_barcode   = paste(case_barcode, sample_type_a, sep = "-"),
    recurrent_sample_barcode = paste(case_barcode, sample_type_b, sep = "-"),
    recurrence_type = sample_type_b,
    tumor_pair_barcode = tumor_pair_barcode
  )

cat("\nExample pair metadata:\n")
print(head(pairs_meta))

# =========================
# 8. Match pair barcodes to clinical-expression table
# =========================
primary_map <- clin_expr %>%
  dplyr::select(
    case_barcode,
    primary_sample_barcode = sample_barcode,
    primary_expr_colname   = expr_colname,
    primary_surgery_number = surgery_number,
    primary_histology      = histology,
    primary_grade          = grade,
    primary_idh_status     = idh_status,
    primary_codel_status   = codel_status,
    primary_who            = who_classification
  )

recurrent_map <- clin_expr %>%
  dplyr::select(
    case_barcode,
    recurrent_sample_barcode = sample_barcode,
    recurrent_expr_colname   = expr_colname,
    recurrent_surgery_number = surgery_number,
    recurrent_histology      = histology,
    recurrent_grade          = grade,
    recurrent_idh_status     = idh_status,
    recurrent_codel_status   = codel_status,
    recurrent_who            = who_classification
  )

pair_expr <- pairs_meta %>%
  left_join(primary_map, by = c("case_barcode", "primary_sample_barcode")) %>%
  left_join(recurrent_map, by = c("case_barcode", "recurrent_sample_barcode"))

cat("\nMatched pair table preview:\n")
print(head(pair_expr))

# 保留原发和复发都能在表达矩阵里找到的配对
pair_expr2 <- pair_expr %>%
  filter(!is.na(primary_expr_colname), !is.na(recurrent_expr_colname))

cat("\nNumber of matched RNA paired samples:", nrow(pair_expr2), "\n")

if(nrow(pair_expr2) == 0){
  stop("No matched paired RNA samples found. Please re-check barcode format.")
}

# =========================
# 9. Extract FOXP2 expression
# =========================
pair_expr2$FOXP2_primary_TPM <- expr_mat[foxp2_gene, pair_expr2$primary_expr_colname]
pair_expr2$FOXP2_recurrent_TPM <- expr_mat[foxp2_gene, pair_expr2$recurrent_expr_colname]

pair_expr2 <- pair_expr2 %>%
  mutate(
    FOXP2_primary_log2TPM   = log2(FOXP2_primary_TPM + 1),
    FOXP2_recurrent_log2TPM = log2(FOXP2_recurrent_TPM + 1),
    delta_TPM = FOXP2_recurrent_TPM - FOXP2_primary_TPM,
    delta_log2TPM = FOXP2_recurrent_log2TPM - FOXP2_primary_log2TPM
  )

# =========================
# 10. Paired statistics
# =========================
wilcox_raw <- wilcox.test(pair_expr2$FOXP2_primary_TPM,
                          pair_expr2$FOXP2_recurrent_TPM,
                          paired = TRUE, exact = FALSE)

ttest_raw <- t.test(pair_expr2$FOXP2_primary_TPM,
                    pair_expr2$FOXP2_recurrent_TPM,
                    paired = TRUE)

wilcox_log <- wilcox.test(pair_expr2$FOXP2_primary_log2TPM,
                          pair_expr2$FOXP2_recurrent_log2TPM,
                          paired = TRUE, exact = FALSE)

ttest_log <- t.test(pair_expr2$FOXP2_primary_log2TPM,
                    pair_expr2$FOXP2_recurrent_log2TPM,
                    paired = TRUE)

stat_res <- data.frame(
  n_pairs = nrow(pair_expr2),
  mean_primary_TPM = mean(pair_expr2$FOXP2_primary_TPM, na.rm = TRUE),
  mean_recurrent_TPM = mean(pair_expr2$FOXP2_recurrent_TPM, na.rm = TRUE),
  median_primary_TPM = median(pair_expr2$FOXP2_primary_TPM, na.rm = TRUE),
  median_recurrent_TPM = median(pair_expr2$FOXP2_recurrent_TPM, na.rm = TRUE),
  mean_delta_TPM = mean(pair_expr2$delta_TPM, na.rm = TRUE),
  median_delta_TPM = median(pair_expr2$delta_TPM, na.rm = TRUE),
  mean_delta_log2TPM = mean(pair_expr2$delta_log2TPM, na.rm = TRUE),
  median_delta_log2TPM = median(pair_expr2$delta_log2TPM, na.rm = TRUE),
  wilcox_p_raw = wilcox_raw$p.value,
  ttest_p_raw = ttest_raw$p.value,
  wilcox_p_log2 = wilcox_log$p.value,
  ttest_p_log2 = ttest_log$p.value
)

cat("\nFOXP2 statistics:\n")
print(stat_res)

# =========================
# 11. Save paired table
# =========================
write.csv(pair_expr2,
          file = file.path(out_dir, "FOXP2_paired_results.csv"),
          row.names = FALSE)

write.csv(stat_res,
          file = file.path(out_dir, "FOXP2_paired_statistics.csv"),
          row.names = FALSE)

# =========================
# 12. Make long format for plotting
# =========================
plot_df <- pair_expr2 %>%
  dplyr::select(
    case_barcode,
    recurrence_type,
    primary_expr_colname,
    recurrent_expr_colname,
    FOXP2_primary_TPM,
    FOXP2_recurrent_TPM,
    FOXP2_primary_log2TPM,
    FOXP2_recurrent_log2TPM,
    primary_histology,
    recurrent_histology,
    primary_grade,
    recurrent_grade,
    primary_idh_status,
    recurrent_idh_status
  ) %>%
  pivot_longer(
    cols = c(FOXP2_primary_TPM, FOXP2_recurrent_TPM,
             FOXP2_primary_log2TPM, FOXP2_recurrent_log2TPM),
    names_to = "variable",
    values_to = "value"
  )

# 分开 raw 和 log
plot_raw <- bind_rows(
  pair_expr2 %>%
    transmute(
      case_barcode,
      stage = "Primary",
      FOXP2 = FOXP2_primary_TPM,
      recurrence_type,
      histology = primary_histology,
      grade = primary_grade,
      idh_status = primary_idh_status
    ),
  pair_expr2 %>%
    transmute(
      case_barcode,
      stage = "Recurrent",
      FOXP2 = FOXP2_recurrent_TPM,
      recurrence_type,
      histology = recurrent_histology,
      grade = recurrent_grade,
      idh_status = recurrent_idh_status
    )
)

plot_log <- bind_rows(
  pair_expr2 %>%
    transmute(
      case_barcode,
      stage = "Primary",
      FOXP2 = FOXP2_primary_log2TPM,
      recurrence_type,
      histology = primary_histology,
      grade = primary_grade,
      idh_status = primary_idh_status
    ),
  pair_expr2 %>%
    transmute(
      case_barcode,
      stage = "Recurrent",
      FOXP2 = FOXP2_recurrent_log2TPM,
      recurrence_type,
      histology = recurrent_histology,
      grade = recurrent_grade,
      idh_status = recurrent_idh_status
    )
)

# =========================
# 13. Plot paired raw TPM
# =========================
p1 <- ggplot(plot_raw, aes(x = stage, y = FOXP2, group = case_barcode)) +
  geom_line(color = "grey70", alpha = 0.8) +
  geom_point(aes(color = stage), size = 2.5) +
  scale_color_manual(values = c("Primary" = "#1f77b4", "Recurrent" = "#d62728")) +
  theme_bw(base_size = 13) +
  labs(
    title = "FOXP2 expression in GLASS paired samples",
    subtitle = paste0("Raw TPM | n = ", nrow(pair_expr2),
                      " | paired Wilcoxon p = ", signif(wilcox_raw$p.value, 3)),
    x = "",
    y = "FOXP2 TPM"
  ) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold")
  )

ggsave(file.path(out_dir, "FOXP2_paired_rawTPM.png"), p1, width = 6, height = 5, dpi = 300)
ggsave(file.path(out_dir, "FOXP2_paired_rawTPM.pdf"), p1, width = 6, height = 5)

# =========================
# 14. Plot paired log2(TPM+1)
# =========================
p2 <- ggplot(plot_log, aes(x = stage, y = FOXP2, group = case_barcode)) +
  geom_line(color = "grey70", alpha = 0.8) +
  geom_point(aes(color = stage), size = 2.5) +
  scale_color_manual(values = c("Primary" = "#1f77b4", "Recurrent" = "#d62728")) +
  theme_bw(base_size = 13) +
  labs(
    title = "FOXP2 expression in GLASS paired samples",
    subtitle = paste0("log2(TPM+1) | n = ", nrow(pair_expr2),
                      " | paired Wilcoxon p = ", signif(wilcox_log$p.value, 3)),
    x = "",
    y = "log2(FOXP2 TPM + 1)"
  ) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold")
  )
p2
ggsave(file.path(out_dir, "FOXP2_paired_log2TPM.png"), p2, width = 6, height = 5, dpi = 300)
ggsave(file.path(out_dir, "FOXP2_paired_log2TPM.pdf"), p2, width = 6, height = 5)

# =========================
# 15. Boxplot + paired line
# =========================
p3 <- ggplot(plot_log, aes(x = stage, y = FOXP2, fill = stage)) +
  geom_boxplot(width = 0.55, alpha = 0.5, outlier.shape = NA) +
  geom_line(aes(group = case_barcode), color = "grey70", alpha = 0.7) +
  geom_point(aes(color = stage), size = 2) +
  scale_fill_manual(values = c("Primary" = "#1f77b4", "Recurrent" = "#d62728")) +
  scale_color_manual(values = c("Primary" = "#1f77b4", "Recurrent" = "#d62728")) +
  theme_bw(base_size = 13) +
  labs(
    title = "Paired comparison of FOXP2 expression",
    subtitle = paste0("Wilcoxon p = ", signif(wilcox_log$p.value, 3),
                      "; paired t test p = ", signif(ttest_log$p.value, 3)),
    x = "",
    y = "log2(FOXP2 TPM + 1)"
  ) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold")
  )
p3
ggsave(file.path(out_dir, "FOXP2_boxplot_log2TPM.png"), p3, width = 6, height = 5, dpi = 300)
ggsave(file.path(out_dir, "FOXP2_boxplot_log2TPM.pdf"), p3, width = 6, height = 5)

# =========================
# 16. Delta barplot
# =========================
delta_df <- pair_expr2 %>%
  dplyr::select(case_barcode, delta_log2TPM) %>%
  mutate(direction = ifelse(delta_log2TPM > 0, "Up in recurrent", "Down in recurrent"))

p4 <- ggplot(delta_df, aes(x = reorder(case_barcode, delta_log2TPM), y = delta_log2TPM, fill = direction)) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(values = c("Up in recurrent" = "#d62728", "Down in recurrent" = "#1f77b4")) +
  theme_bw(base_size = 12) +
  labs(
    title = "FOXP2 change per patient",
    x = "Case",
    y = "Recurrent - Primary [log2(TPM+1)]"
  ) +
  theme(plot.title = element_text(face = "bold"))
p4
ggsave(file.path(out_dir, "FOXP2_delta_barplot.png"), p4, width = 7, height = 8, dpi = 300)
ggsave(file.path(out_dir, "FOXP2_delta_barplot.pdf"), p4, width = 7, height = 8)

# =========================
# 17. Optional subtype summaries
# =========================
subtype_summary <- pair_expr2 %>%
  group_by(primary_who) %>%
  summarise(
    n = n(),
    mean_primary = mean(FOXP2_primary_log2TPM, na.rm = TRUE),
    mean_recurrent = mean(FOXP2_recurrent_log2TPM, na.rm = TRUE),
    mean_delta = mean(delta_log2TPM, na.rm = TRUE),
    median_delta = median(delta_log2TPM, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(subtype_summary,
          file = file.path(out_dir, "FOXP2_summary_by_primary_WHO.csv"),
          row.names = FALSE)

cat("\nDone. Results saved to:\n", out_dir, "\n")
