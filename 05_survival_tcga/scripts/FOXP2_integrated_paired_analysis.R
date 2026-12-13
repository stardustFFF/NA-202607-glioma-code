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
out_dir  <- file.path(base_dir, "outputs", "FOXP2_integrated_paired_analysis")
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
# 4. Find FOXP2
# =========================
foxp2_candidates <- c("FOXP2", "Foxp2", "foxp2")
foxp2_gene <- foxp2_candidates[foxp2_candidates %in% rownames(expr_mat)][1]

if(length(foxp2_gene) == 0 || is.na(foxp2_gene)){
  stop("Cannot find FOXP2 in TPM matrix rownames.")
}
cat("FOXP2 found as:", foxp2_gene, "\n")

# =========================
# 5. Convert expression colnames to sample_barcode-like
# =========================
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
# 6. Helper functions for treatment evidence
# =========================
is_nonempty_text <- function(x){
  x2 <- trimws(as.character(x))
  !is.na(x2) & x2 != "" & !(tolower(x2) %in% c("na", "nan", "none", "0", "false"))
}

to_num <- function(x){
  suppressWarnings(as.numeric(as.character(x)))
}

is_true_flag <- function(x){
  as.character(x) %in% c("1", "true", "TRUE", "T")
}

# =========================
# 7. Clinical table with IDH grouping and treatment status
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
    ),
    
    tmz_flag = is_true_flag(treatment_tmz),
    concurrent_tmz_flag = is_true_flag(treatment_concurrent_tmz),
    rt_flag = is_true_flag(treatment_radiotherapy),
    
    radiation_dose_flag = ifelse(!is.na(to_num(treatment_radiation_dose_gy)) &
                                   to_num(treatment_radiation_dose_gy) > 0, TRUE, FALSE),
    
    radiation_fraction_flag = ifelse(!is.na(to_num(treatment_radiation_fractions)) &
                                       to_num(treatment_radiation_fractions) > 0, TRUE, FALSE),
    
    radiation_other_flag = is_nonempty_text(treatment_radiation_other),
    chemo_other_flag = is_nonempty_text(treatment_chemotherapy_other),
    
    chemo_cycles_flag = ifelse(!is.na(to_num(treatment_chemotherapy_other_cycles)) &
                                 to_num(treatment_chemotherapy_other_cycles) > 0, TRUE, FALSE),
    
    comments_treatment_flag = grepl(
      "tmz|temozolomide|imrt|ebrt|proton|radiation|radiotherapy|bevacizumab|avastin|pembrolizumab|nivolumab|lomustine|pcv|irinotecan|optune|carboplatin|immun|dcvax|galunisertib|lapatinib|buparlisib|macitentan|isotretinoin|gamma-knife|stereotactic|srs",
      tolower(ifelse(is.na(comments), "", comments))
    ),
    
    any_treatment_evidence = tmz_flag |
      concurrent_tmz_flag |
      rt_flag |
      radiation_dose_flag |
      radiation_fraction_flag |
      radiation_other_flag |
      chemo_other_flag |
      chemo_cycles_flag |
      comments_treatment_flag,
    
    treatment_status = case_when(
      any_treatment_evidence ~ "Treated_before_surgery",
      TRUE ~ "No_documented_treatment"
    )
  )

cat("\nIDH status counts in clin_use:\n")
print(table(clin_use$idh_status, useNA = "ifany"))

cat("\nIDH group counts in clin_use:\n")
print(table(clin_use$IDH_group, useNA = "ifany"))

cat("\nTreatment status counts in clin_use:\n")
print(table(clin_use$treatment_status, useNA = "ifany"))

clin_expr <- clin_use %>%
  inner_join(expr_map, by = "sample_barcode")

cat("\nMatched clinical-expression samples:", nrow(clin_expr), "\n")
cat("\nIDH group counts in clin_expr:\n")
print(table(clin_expr$IDH_group, useNA = "ifany"))

cat("\nTreatment status counts in clin_expr:\n")
print(table(clin_expr$treatment_status, useNA = "ifany"))

# =========================
# 8. Build TP vs recurrence pair metadata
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

# =========================
# 9. Map primary / recurrent to expression columns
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
    primary_IDH_group      = IDH_group,
    primary_treatment_status = treatment_status,
    primary_any_treatment_evidence = any_treatment_evidence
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
    recurrent_IDH_group      = IDH_group,
    recurrent_treatment_status = treatment_status,
    recurrent_any_treatment_evidence = any_treatment_evidence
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
# 10. Define pair-level IDH group and treatment group
# =========================
pair_expr2 <- pair_expr2 %>%
  mutate(
    pair_IDH_group = case_when(
      !is.na(primary_IDH_group) & !is.na(recurrent_IDH_group) &
        primary_IDH_group == recurrent_IDH_group ~ primary_IDH_group,
      !is.na(primary_IDH_group) ~ primary_IDH_group,
      !is.na(recurrent_IDH_group) ~ recurrent_IDH_group,
      TRUE ~ NA_character_
    ),
    
    recurrence_after_treatment = recurrent_any_treatment_evidence,
    
    recurrence_treatment_group = case_when(
      recurrence_after_treatment ~ "Treated_recurrence",
      TRUE ~ "No_documented_treatment_before_recurrence"
    )
  ) %>%
  filter(pair_IDH_group %in% c("IDHwt", "IDHmut"))

cat("\nPair-level IDH group counts:\n")
print(table(pair_expr2$pair_IDH_group, useNA = "ifany"))

cat("\nPair-level stage counts:\n")
print(table(pair_expr2$recurrence_type, useNA = "ifany"))

cat("\nRecurrence treatment group counts:\n")
print(table(pair_expr2$recurrence_treatment_group, useNA = "ifany"))

cat("\nIDH by stage counts:\n")
print(table(pair_expr2$pair_IDH_group, pair_expr2$recurrence_type, useNA = "ifany"))

cat("\nIDH by stage by treatment counts:\n")
print(table(pair_expr2$pair_IDH_group,
            pair_expr2$recurrence_type,
            pair_expr2$recurrence_treatment_group,
            useNA = "ifany"))

# =========================
# 11. Extract FOXP2 expression
# =========================
pair_expr2$FOXP2_primary_TPM   <- expr_mat[foxp2_gene, pair_expr2$primary_expr_colname]
pair_expr2$FOXP2_recurrent_TPM <- expr_mat[foxp2_gene, pair_expr2$recurrent_expr_colname]

pair_expr2 <- pair_expr2 %>%
  mutate(
    FOXP2_primary_log2TPM   = log2(FOXP2_primary_TPM + 1),
    FOXP2_recurrent_log2TPM = log2(FOXP2_recurrent_TPM + 1),
    delta_TPM               = FOXP2_recurrent_TPM - FOXP2_primary_TPM,
    delta_log2TPM           = FOXP2_recurrent_log2TPM - FOXP2_primary_log2TPM
  )

write.csv(pair_expr2,
          file = file.path(out_dir, "FOXP2_all_matched_pairs_with_annotations.csv"),
          row.names = FALSE)

# =========================
# 12. Save plot helper
# =========================
save_plot_both <- function(p, file_prefix, out_dir, width = 6, height = 5, dpi = 300){
  ggsave(file.path(out_dir, paste0(file_prefix, ".png")), p, width = width, height = height, dpi = dpi)
  ggsave(file.path(out_dir, paste0(file_prefix, ".pdf")), p, width = width, height = height)
}

# =========================
# 13. Analysis function
# =========================
run_foxp2_by_group_stage <- function(dat, group_name, stage_name, out_dir, analysis_label){
  
  subdat <- dat %>%
    filter(pair_IDH_group == group_name,
           recurrence_type == stage_name)
  
  cat("\n-----------------------------------\n")
  cat("Analysis set:", analysis_label, "\n")
  cat("Subgroup:", group_name, "| Stage:", stage_name, "\n")
  cat("Pairs:", nrow(subdat), "\n")
  cat("-----------------------------------\n")
  
  if(nrow(subdat) < 2){
    cat("Too few pairs. Skip.\n")
    return(NULL)
  }
  
  # stats
  wilcox_raw <- wilcox.test(subdat$FOXP2_primary_TPM,
                            subdat$FOXP2_recurrent_TPM,
                            paired = TRUE, exact = FALSE)
  
  ttest_raw <- t.test(subdat$FOXP2_primary_TPM,
                      subdat$FOXP2_recurrent_TPM,
                      paired = TRUE)
  
  wilcox_log <- wilcox.test(subdat$FOXP2_primary_log2TPM,
                            subdat$FOXP2_recurrent_log2TPM,
                            paired = TRUE, exact = FALSE)
  
  ttest_log <- t.test(subdat$FOXP2_primary_log2TPM,
                      subdat$FOXP2_recurrent_log2TPM,
                      paired = TRUE)
  
  stat_res <- data.frame(
    analysis_set = analysis_label,
    subgroup = group_name,
    recurrence_stage = stage_name,
    comparison = paste0("TP_vs_", stage_name),
    n_pairs = nrow(subdat),
    mean_primary_TPM = mean(subdat$FOXP2_primary_TPM, na.rm = TRUE),
    mean_recurrent_TPM = mean(subdat$FOXP2_recurrent_TPM, na.rm = TRUE),
    median_primary_TPM = median(subdat$FOXP2_primary_TPM, na.rm = TRUE),
    median_recurrent_TPM = median(subdat$FOXP2_recurrent_TPM, na.rm = TRUE),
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
  
  prefix <- paste0("FOXP2_", analysis_label, "_", group_name, "_TP_vs_", stage_name)
  
  # save pair data and stats
  write.csv(subdat,
            file = file.path(out_dir, paste0(prefix, "_pairs.csv")),
            row.names = FALSE)
  
  write.csv(stat_res,
            file = file.path(out_dir, paste0(prefix, "_statistics.csv")),
            row.names = FALSE)
  
  # plotting data
  plot_raw <- bind_rows(
    subdat %>%
      transmute(case_barcode, stage = "TP", FOXP2 = FOXP2_primary_TPM),
    subdat %>%
      transmute(case_barcode, stage = stage_name, FOXP2 = FOXP2_recurrent_TPM)
  ) %>%
    mutate(stage = factor(stage, levels = c("TP", stage_name)))
  
  plot_log <- bind_rows(
    subdat %>%
      transmute(case_barcode, stage = "TP", FOXP2 = FOXP2_primary_log2TPM),
    subdat %>%
      transmute(case_barcode, stage = stage_name, FOXP2 = FOXP2_recurrent_log2TPM)
  ) %>%
    mutate(stage = factor(stage, levels = c("TP", stage_name)))
  
  # 1. raw paired plot
  p1 <- ggplot(plot_raw, aes(x = stage, y = FOXP2, group = case_barcode)) +
    geom_line(color = "grey70", alpha = 0.8) +
    geom_point(aes(color = stage), size = 2.5) +
    scale_color_manual(values = c("TP" = "#1f77b4", stage_name = "#d62728")) +
    theme_bw(base_size = 13) +
    labs(
      title = paste0("FOXP2 paired expression - ", analysis_label, " - ", group_name, " - TP vs ", stage_name),
      subtitle = paste0("Raw TPM | n = ", nrow(subdat),
                        " | paired Wilcoxon p = ", signif(wilcox_raw$p.value, 3)),
      x = "",
      y = "FOXP2 TPM"
    ) +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold")
    )
  
  save_plot_both(p1, paste0(prefix, "_rawTPM"), out_dir, width = 6, height = 5)
  
  # 2. log2 paired plot
  p2 <- ggplot(plot_log, aes(x = stage, y = FOXP2, group = case_barcode)) +
    geom_line(color = "grey70", alpha = 0.8) +
    geom_point(aes(color = stage), size = 2.5) +
    scale_color_manual(values = c("TP" = "#1f77b4", stage_name = "#d62728")) +
    theme_bw(base_size = 13) +
    labs(
      title = paste0("FOXP2 paired expression - ", analysis_label, " - ", group_name, " - TP vs ", stage_name),
      subtitle = paste0("log2(TPM+1) | n = ", nrow(subdat),
                        " | paired Wilcoxon p = ", signif(wilcox_log$p.value, 3)),
      x = "",
      y = "log2(FOXP2 TPM + 1)"
    ) +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold")
    )
  
  save_plot_both(p2, paste0(prefix, "_log2TPM"), out_dir, width = 6, height = 5)
  
  # 3. boxplot
  p3 <- ggplot(plot_log, aes(x = stage, y = FOXP2, fill = stage)) +
    geom_boxplot(width = 0.55, alpha = 0.5, outlier.shape = NA) +
    geom_line(aes(group = case_barcode), color = "grey70", alpha = 0.7) +
    geom_point(aes(color = stage), size = 2) +
    scale_fill_manual(values = c("TP" = "#1f77b4", stage_name = "#d62728")) +
    scale_color_manual(values = c("TP" = "#1f77b4", stage_name = "#d62728")) +
    theme_bw(base_size = 13) +
    labs(
      title = paste0("FOXP2 paired comparison - ", analysis_label, " - ", group_name, " - TP vs ", stage_name),
      subtitle = paste0("Wilcoxon p = ", signif(wilcox_log$p.value, 3),
                        "; paired t test p = ", signif(ttest_log$p.value, 3)),
      x = "",
      y = "log2(FOXP2 TPM + 1)"
    ) +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold")
    )
  
  save_plot_both(p3, paste0(prefix, "_boxplot_log2TPM"), out_dir, width = 6, height = 5)
  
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
      title = paste0("FOXP2 change per patient - ", analysis_label, " - ", group_name, " - TP vs ", stage_name),
      x = "Case",
      y = paste0(stage_name, " - TP [log2(TPM+1)]")
    ) +
    theme(plot.title = element_text(face = "bold"))
  
  save_plot_both(p4, paste0(prefix, "_delta_barplot"), out_dir, width = 7, height = 8)
  
  return(stat_res)
}

# =========================
# 14. Analysis runner
# =========================
run_analysis_set <- function(dat, analysis_label, out_dir){
  idh_groups <- c("IDHwt", "IDHmut")
  stages <- c("R1", "R2", "R3", "R4")
  
  stats_list <- list()
  k <- 1
  
  for(g in idh_groups){
    for(s in stages){
      res <- run_foxp2_by_group_stage(dat, g, s, out_dir, analysis_label)
      if(!is.null(res)){
        stats_list[[k]] <- res
        k <- k + 1
      }
    }
  }
  
  if(length(stats_list) > 0){
    stats_df <- bind_rows(stats_list)
    write.csv(stats_df,
              file = file.path(out_dir, paste0("FOXP2_statistics_", analysis_label, ".csv")),
              row.names = FALSE)
    return(stats_df)
  } else {
    cat("\nNo valid subgroup-stage results for:", analysis_label, "\n")
    return(NULL)
  }
}

# =========================
# 15. Build the 3 analysis sets
# =========================
all_recurrence_dat <- pair_expr2

treated_recurrence_dat <- pair_expr2 %>%
  filter(recurrence_after_treatment == TRUE)

treated_first_recurrence_dat <- pair_expr2 %>%
  filter(recurrence_after_treatment == TRUE,
         recurrence_type == "R1")

write.csv(all_recurrence_dat,
          file = file.path(out_dir, "dataset_all_recurrence.csv"),
          row.names = FALSE)

write.csv(treated_recurrence_dat,
          file = file.path(out_dir, "dataset_treated_recurrence.csv"),
          row.names = FALSE)

write.csv(treated_first_recurrence_dat,
          file = file.path(out_dir, "dataset_treated_first_recurrence_TP_vs_R1.csv"),
          row.names = FALSE)

cat("\nDataset sizes:\n")
cat("All recurrence:", nrow(all_recurrence_dat), "\n")
cat("Treated recurrence:", nrow(treated_recurrence_dat), "\n")
cat("Treated first recurrence (TP vs R1):", nrow(treated_first_recurrence_dat), "\n")

# =========================
# 16. Run all 3 analysis sets
# =========================
stats_all <- run_analysis_set(all_recurrence_dat, "all_recurrence", out_dir)

stats_treated <- run_analysis_set(treated_recurrence_dat, "treated_recurrence", out_dir)

stats_treated_r1 <- run_analysis_set(treated_first_recurrence_dat, "treated_first_recurrence", out_dir)

# =========================
# 17. Combine all statistics
# =========================
combined_stats <- bind_rows(stats_all, stats_treated, stats_treated_r1)

if(!is.null(combined_stats) && nrow(combined_stats) > 0){
  write.csv(combined_stats,
            file = file.path(out_dir, "FOXP2_statistics_combined_all_analysis_sets.csv"),
            row.names = FALSE)
}

cat("\nAll done.\n")
cat("Results saved to:\n", out_dir, "\n")
