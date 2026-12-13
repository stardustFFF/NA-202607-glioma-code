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
out_dir  <- file.path(base_dir, "outputs", "NTRK2_paired_by_IDHstatus_and_stage")
if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

tpm_file  <- file.path(res_dir, "gene_tpm_matrix_all_samples.tsv")
clin_file <- file.path(res_dir, "clinic_infor.csv")
pair_file <- file.path(res_dir, "tumor_pairs.tsv")

# =========================
# 2. Read data
# =========================
cat("Reading data...\n")
tpm_raw   <- fread(tpm_file, data.table = FALSE)
clin_raw  <- fread(clin_file, data.table = FALSE)
pairs_raw <- fread(pair_file, data.table = FALSE)

cat("TPM dim: ", dim(tpm_raw), "\n")
cat("Clin dim:", dim(clin_raw), "\n")
cat("Pair dim:", dim(pairs_raw), "\n")

# =========================
# 3. Build expression matrix
# =========================
gene_col <- colnames(tpm_raw)[1]

expr_df <- tpm_raw
rownames(expr_df) <- expr_df[[gene_col]]
expr_df[[gene_col]] <- NULL
expr_mat <- as.matrix(expr_df)
mode(expr_mat) <- "numeric"

cat("\nExpression matrix dim:", dim(expr_mat), "\n")

# =========================
# 4. Find NTRK2
# =========================
NTRK2_candidates <- c("NTRK2", "NTRK2", "NTRK2")
NTRK2_gene <- NTRK2_candidates[NTRK2_candidates %in% rownames(expr_mat)][1]

if(length(NTRK2_gene) == 0 || is.na(NTRK2_gene)){
  stop("Cannot find NTRK2 in TPM matrix rownames.")
}
cat("NTRK2 found as:", NTRK2_gene, "\n")

# =========================
# 5. Convert expression colnames to sample_barcode-like
# =========================
# Example:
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

cat("\nExample expr_map:\n")
print(head(expr_map, 10))

# =========================
# 6. Clinical table with IDH grouping from idh_status
# =========================
if(!"idh_status" %in% colnames(clin_raw)){
  stop("Column 'idh_status' not found in clinic_infor.csv")
}

clin_use <- clin_raw %>%
  filter(!is.na(sample_barcode), sample_barcode != "") %>%
  mutate(
    IDH_group = case_when(
      idh_status == "IDHmut" ~ "IDHmut",
      idh_status == "IDHwt"  ~ "IDHwt",
      TRUE ~ NA_character_
    )
  )

cat("\nIDH status counts in clin_use:\n")
print(table(clin_use$idh_status, useNA = "ifany"))

cat("\nIDH group counts in clin_use:\n")
print(table(clin_use$IDH_group, useNA = "ifany"))

clin_expr <- clin_use %>%
  inner_join(expr_map, by = "sample_barcode")

cat("\nMatched clinical-expression samples:", nrow(clin_expr), "\n")
cat("\nIDH group counts in clin_expr:\n")
print(table(clin_expr$IDH_group, useNA = "ifany"))

# =========================
# 7. Build TP vs recurrence pair metadata
# =========================
pairs_use <- pairs_raw %>%
  filter(!is.na(case_barcode), case_barcode != "") %>%
  filter(sample_type_a == "TP" & sample_type_b %in% c("R1", "R2", "R3", "R4"))

cat("\nTP vs recurrence pairs:", nrow(pairs_use), "\n")
cat("\nRecurrence stage distribution:\n")
print(table(pairs_use$sample_type_b, useNA = "ifany"))

pairs_meta <- pairs_use %>%
  transmute(
    case_barcode = case_barcode,
    primary_stage = sample_type_a,
    recurrence_type = sample_type_b,
    primary_sample_barcode   = paste(case_barcode, sample_type_a, sep = "-"),
    recurrent_sample_barcode = paste(case_barcode, sample_type_b, sep = "-"),
    comparison_label = paste(sample_type_a, sample_type_b, sep = "_vs_"),
    tumor_pair_barcode = tumor_pair_barcode
  )

cat("\nExample pairs_meta:\n")
print(head(pairs_meta, 10))

# =========================
# 8. Map primary / recurrent to expression columns
# =========================
primary_map <- clin_expr %>%
  dplyr::select(
    case_barcode,
    primary_sample_barcode = sample_barcode,
    primary_expr_colname   = expr_colname,
    primary_surgery_number = surgery_number,
    primary_histology      = histology,
    primary_grade          = grade,
    primary_who            = who_classification,
    primary_idh_status     = idh_status,
    primary_IDH_group      = IDH_group
  )

recurrent_map <- clin_expr %>%
  dplyr::select(
    case_barcode,
    recurrent_sample_barcode = sample_barcode,
    recurrent_expr_colname   = expr_colname,
    recurrent_surgery_number = surgery_number,
    recurrent_histology      = histology,
    recurrent_grade          = grade,
    recurrent_who            = who_classification,
    recurrent_idh_status     = idh_status,
    recurrent_IDH_group      = IDH_group
  )

pair_expr <- pairs_meta %>%
  left_join(primary_map, by = c("case_barcode", "primary_sample_barcode")) %>%
  left_join(recurrent_map, by = c("case_barcode", "recurrent_sample_barcode"))

pair_expr2 <- pair_expr %>%
  filter(!is.na(primary_expr_colname), !is.na(recurrent_expr_colname))

cat("\nMatched RNA pairs:", nrow(pair_expr2), "\n")

if(nrow(pair_expr2) == 0){
  stop("No matched RNA paired samples found.")
}

# =========================
# 9. Define pair-level IDH group by idh_status
# =========================
pair_expr2 <- pair_expr2 %>%
  mutate(
    pair_IDH_group = case_when(
      !is.na(primary_IDH_group) & !is.na(recurrent_IDH_group) &
        primary_IDH_group == recurrent_IDH_group ~ primary_IDH_group,
      !is.na(primary_IDH_group) ~ primary_IDH_group,
      !is.na(recurrent_IDH_group) ~ recurrent_IDH_group,
      TRUE ~ NA_character_
    )
  ) %>%
  filter(pair_IDH_group %in% c("IDHwt", "IDHmut"))

cat("\nPair-level IDH group counts:\n")
print(table(pair_expr2$pair_IDH_group, useNA = "ifany"))

cat("\nPair-level stage counts:\n")
print(table(pair_expr2$recurrence_type, useNA = "ifany"))

cat("\nIDH by stage counts:\n")
print(table(pair_expr2$pair_IDH_group, pair_expr2$recurrence_type, useNA = "ifany"))

# =========================
# 10. Extract NTRK2 expression
# =========================
pair_expr2$NTRK2_primary_TPM   <- expr_mat[NTRK2_gene, pair_expr2$primary_expr_colname]
pair_expr2$NTRK2_recurrent_TPM <- expr_mat[NTRK2_gene, pair_expr2$recurrent_expr_colname]

pair_expr2 <- pair_expr2 %>%
  mutate(
    NTRK2_primary_log2TPM   = log2(NTRK2_primary_TPM + 1),
    NTRK2_recurrent_log2TPM = log2(NTRK2_recurrent_TPM + 1),
    delta_TPM               = NTRK2_recurrent_TPM - NTRK2_primary_TPM,
    delta_log2TPM           = NTRK2_recurrent_log2TPM - NTRK2_primary_log2TPM
  )

write.csv(pair_expr2,
          file = file.path(out_dir, "NTRK2_all_matched_pairs_with_IDHstatus_and_stage.csv"),
          row.names = FALSE)

# =========================
# 11. Plot preview + save
# =========================
preview_and_save <- function(p, file_prefix, out_dir, width = 6, height = 5, dpi = 300){
  print(p)
  readline(prompt = paste0("Previewed: ", file_prefix, ". Press [Enter] to save..."))
  ggsave(file.path(out_dir, paste0(file_prefix, ".png")), p, width = width, height = height, dpi = dpi)
  ggsave(file.path(out_dir, paste0(file_prefix, ".pdf")), p, width = width, height = height)
}

# =========================
# 12. Analysis function: by IDH group and recurrence stage
# =========================
run_NTRK2_by_group_stage <- function(dat, group_name, stage_name, out_dir){
  
  cat("\n=====================================\n")
  cat("Running subgroup:", group_name, "| Stage:", stage_name, "\n")
  cat("=====================================\n")
  
  subdat <- dat %>%
    filter(pair_IDH_group == group_name,
           recurrence_type == stage_name)
  
  cat("Number of pairs:", nrow(subdat), "\n")
  
  if(nrow(subdat) < 2){
    cat("Too few pairs in subgroup:", group_name, stage_name, ". Skip.\n")
    return(NULL)
  }
  
  # paired statistics
  wilcox_raw <- wilcox.test(subdat$NTRK2_primary_TPM,
                            subdat$NTRK2_recurrent_TPM,
                            paired = TRUE, exact = FALSE)
  
  ttest_raw <- t.test(subdat$NTRK2_primary_TPM,
                      subdat$NTRK2_recurrent_TPM,
                      paired = TRUE)
  
  wilcox_log <- wilcox.test(subdat$NTRK2_primary_log2TPM,
                            subdat$NTRK2_recurrent_log2TPM,
                            paired = TRUE, exact = FALSE)
  
  ttest_log <- t.test(subdat$NTRK2_primary_log2TPM,
                      subdat$NTRK2_recurrent_log2TPM,
                      paired = TRUE)
  
  stat_res <- data.frame(
    subgroup = group_name,
    recurrence_stage = stage_name,
    comparison = paste0("TP_vs_", stage_name),
    n_pairs = nrow(subdat),
    mean_primary_TPM = mean(subdat$NTRK2_primary_TPM, na.rm = TRUE),
    mean_recurrent_TPM = mean(subdat$NTRK2_recurrent_TPM, na.rm = TRUE),
    median_primary_TPM = median(subdat$NTRK2_primary_TPM, na.rm = TRUE),
    median_recurrent_TPM = median(subdat$NTRK2_recurrent_TPM, na.rm = TRUE),
    mean_delta_TPM = mean(subdat$delta_TPM, na.rm = TRUE),
    median_delta_TPM = median(subdat$delta_TPM, na.rm = TRUE),
    mean_delta_log2TPM = mean(subdat$delta_log2TPM, na.rm = TRUE),
    median_delta_log2TPM = median(subdat$delta_log2TPM, na.rm = TRUE),
    wilcox_p_raw = wilcox_raw$p.value,
    ttest_p_raw = ttest_raw$p.value,
    wilcox_p_log2 = wilcox_log$p.value,
    ttest_p_log2 = ttest_log$p.value
  )
  
  print(stat_res)
  
  prefix <- paste0("NTRK2_", group_name, "_TP_vs_", stage_name)
  
  write.csv(subdat,
            file = file.path(out_dir, paste0(prefix, "_pairs.csv")),
            row.names = FALSE)
  
  write.csv(stat_res,
            file = file.path(out_dir, paste0(prefix, "_statistics.csv")),
            row.names = FALSE)
  
  # plotting data
  plot_raw <- bind_rows(
    subdat %>%
      transmute(
        case_barcode,
        stage = "TP",
        NTRK2 = NTRK2_primary_TPM
      ),
    subdat %>%
      transmute(
        case_barcode,
        stage = stage_name,
        NTRK2 = NTRK2_recurrent_TPM
      )
  ) %>%
    mutate(stage = factor(stage, levels = c("TP", stage_name)))
  
  plot_log <- bind_rows(
    subdat %>%
      transmute(
        case_barcode,
        stage = "TP",
        NTRK2 = NTRK2_primary_log2TPM
      ),
    subdat %>%
      transmute(
        case_barcode,
        stage = stage_name,
        NTRK2 = NTRK2_recurrent_log2TPM
      )
  ) %>%
    mutate(stage = factor(stage, levels = c("TP", stage_name)))
  
  # 1. paired raw TPM
  p1 <- ggplot(plot_raw, aes(x = stage, y = NTRK2, group = case_barcode)) +
    geom_line(color = "grey70", alpha = 0.8) +
    geom_point(aes(color = stage), size = 2.5) +
    scale_color_manual(values = c("TP" = "#1f77b4", stage_name = "#d62728")) +
    theme_bw(base_size = 13) +
    labs(
      title = paste0("NTRK2 paired expression - ", group_name, " - TP vs ", stage_name),
      subtitle = paste0("Raw TPM | n = ", nrow(subdat),
                        " | paired Wilcoxon p = ", signif(wilcox_raw$p.value, 3)),
      x = "",
      y = "NTRK2 TPM"
    ) +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold")
    )
  
  preview_and_save(
    p1,
    file_prefix = paste0(prefix, "_rawTPM"),
    out_dir = out_dir,
    width = 6, height = 5
  )
  
  # 2. paired log2TPM
  p2 <- ggplot(plot_log, aes(x = stage, y = NTRK2, group = case_barcode)) +
    geom_line(color = "grey70", alpha = 0.8) +
    geom_point(aes(color = stage), size = 2.5) +
    scale_color_manual(values = c("TP" = "#1f77b4", stage_name = "#d62728")) +
    theme_bw(base_size = 13) +
    labs(
      title = paste0("NTRK2 paired expression - ", group_name, " - TP vs ", stage_name),
      subtitle = paste0("log2(TPM+1) | n = ", nrow(subdat),
                        " | paired Wilcoxon p = ", signif(wilcox_log$p.value, 3)),
      x = "",
      y = "log2(NTRK2 TPM + 1)"
    ) +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold")
    )
  
  preview_and_save(
    p2,
    file_prefix = paste0(prefix, "_log2TPM"),
    out_dir = out_dir,
    width = 6, height = 5
  )
  
  # 3. boxplot
  p3 <- ggplot(plot_log, aes(x = stage, y = NTRK2, fill = stage)) +
    geom_boxplot(width = 0.55, alpha = 0.5, outlier.shape = NA) +
    geom_line(aes(group = case_barcode), color = "grey70", alpha = 0.7) +
    geom_point(aes(color = stage), size = 2) +
    scale_fill_manual(values = c("TP" = "#1f77b4", stage_name = "#d62728")) +
    scale_color_manual(values = c("TP" = "#1f77b4", stage_name = "#d62728")) +
    theme_bw(base_size = 13) +
    labs(
      title = paste0("NTRK2 paired comparison - ", group_name, " - TP vs ", stage_name),
      subtitle = paste0("Wilcoxon p = ", signif(wilcox_log$p.value, 3),
                        "; paired t test p = ", signif(ttest_log$p.value, 3)),
      x = "",
      y = "log2(NTRK2 TPM + 1)"
    ) +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold")
    )
  
  preview_and_save(
    p3,
    file_prefix = paste0(prefix, "_boxplot_log2TPM"),
    out_dir = out_dir,
    width = 6, height = 5
  )
  
  # 4. delta barplot
  delta_df <- subdat %>%
    dplyr::select(case_barcode, delta_log2TPM) %>%
    mutate(direction = ifelse(delta_log2TPM > 0, "Up in recurrence", "Down in recurrence"))
  
  p4 <- ggplot(delta_df, aes(x = reorder(case_barcode, delta_log2TPM), y = delta_log2TPM, fill = direction)) +
    geom_col() +
    coord_flip() +
    scale_fill_manual(values = c("Up in recurrence" = "#d62728", "Down in recurrence" = "#1f77b4")) +
    theme_bw(base_size = 12) +
    labs(
      title = paste0("NTRK2 change per patient - ", group_name, " - TP vs ", stage_name),
      x = "Case",
      y = paste0(stage_name, " - TP [log2(TPM+1)]")
    ) +
    theme(plot.title = element_text(face = "bold"))
  
  preview_and_save(
    p4,
    file_prefix = paste0(prefix, "_delta_barplot"),
    out_dir = out_dir,
    width = 7, height = 8
  )
  
  return(stat_res)
}

# =========================
# 13. Run all analyses
# =========================
idh_groups <- c("IDHwt", "IDHmut")
stages <- c("R1", "R2", "R3", "R4")

all_stats <- list()
k <- 1

for(g in idh_groups){
  for(s in stages){
    res <- run_NTRK2_by_group_stage(pair_expr2, g, s, out_dir)
    if(!is.null(res)){
      all_stats[[k]] <- res
      k <- k + 1
    }
  }
}

# =========================
# 14. Save combined statistics
# =========================
if(length(all_stats) > 0){
  all_stats_df <- bind_rows(all_stats)
  write.csv(all_stats_df,
            file = file.path(out_dir, "NTRK2_statistics_all_IDHstatus_stage_groups.csv"),
            row.names = FALSE)
  cat("\nCombined statistics saved.\n")
} else {
  cat("\nNo subgroup had enough pairs for analysis.\n")
}

cat("\nAll done.\n")
cat("Results saved to:\n", out_dir, "\n")
