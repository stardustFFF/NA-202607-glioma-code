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
# 1. Paths
# =========================
base_dir <- "R:/GLASS"
res_dir  <- file.path(base_dir, "resource")
out_dir  <- file.path(base_dir, "outputs", "FOXP2_stagewise_expression")
if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

tpm_file  <- file.path(res_dir, "gene_tpm_matrix_all_samples.tsv")
clin_file <- file.path(res_dir, "clinic_infor.csv")

# =========================
# 2. Read data
# =========================
cat("Reading data...\n")
tpm_raw  <- fread(tpm_file, data.table = FALSE)
clin_raw <- fread(clin_file, data.table = FALSE)

cat("TPM dim: ", dim(tpm_raw), "\n")
cat("Clin dim:", dim(clin_raw), "\n")

# =========================
# 3. Build expression matrix
# =========================
gene_col <- colnames(tpm_raw)[1]

expr_df <- tpm_raw
rownames(expr_df) <- expr_df[[gene_col]]
expr_df[[gene_col]] <- NULL
expr_mat <- as.matrix(expr_df)
mode(expr_mat) <- "numeric"

# =========================
# 4. Find FOXP2
# =========================
foxp2_candidates <- c("FOXP2", "Foxp2", "foxp2")
foxp2_gene <- foxp2_candidates[foxp2_candidates %in% rownames(expr_mat)][1]

if(length(foxp2_gene) == 0 || is.na(foxp2_gene)){
  stop("Cannot find FOXP2 in expression matrix.")
}
cat("FOXP2 found as:", foxp2_gene, "\n")

# =========================
# 5. Convert expression colnames to sample_barcode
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

# =========================
# 6. Helper functions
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
# 7. Build clinical-expression table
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
    
    stage = case_when(
      grepl("-TP$", sample_barcode) ~ "TP",
      grepl("-R1$", sample_barcode) ~ "R1",
      grepl("-R2$", sample_barcode) ~ "R2",
      grepl("-R3$", sample_barcode) ~ "R3",
      grepl("-R4$", sample_barcode) ~ "R4",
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

clin_expr <- clin_use %>%
  inner_join(expr_map, by = "sample_barcode") %>%
  filter(IDH_group %in% c("IDHwt", "IDHmut"),
         stage %in% c("TP", "R1", "R2", "R3", "R4"))

cat("\nMatched stage-aware samples:", nrow(clin_expr), "\n")
cat("\nStage distribution:\n")
print(table(clin_expr$stage, useNA = "ifany"))

cat("\nIDH by stage:\n")
print(table(clin_expr$IDH_group, clin_expr$stage, useNA = "ifany"))

# =========================
# 8. Add FOXP2 expression
# =========================
clin_expr$FOXP2_TPM <- expr_mat[foxp2_gene, clin_expr$expr_colname]
clin_expr$FOXP2_log2TPM <- log2(clin_expr$FOXP2_TPM + 1)

write.csv(clin_expr,
          file = file.path(out_dir, "FOXP2_stagewise_all_samples_annotated.csv"),
          row.names = FALSE)

# =========================
# 9. Build treated-stage dataset
#    TP全部保留；R1-R4只保留治疗后复发
# =========================
clin_expr_treated_stage <- clin_expr %>%
  filter(
    stage == "TP" |
      (stage %in% c("R1", "R2", "R3", "R4") & any_treatment_evidence == TRUE)
  )

write.csv(clin_expr_treated_stage,
          file = file.path(out_dir, "FOXP2_stagewise_treated_recurrence_annotated.csv"),
          row.names = FALSE)

cat("\nTreated-stage dataset distribution:\n")
print(table(clin_expr_treated_stage$IDH_group, clin_expr_treated_stage$stage, useNA = "ifany"))

# =========================
# 10. Plot save helper
# =========================
save_plot_both <- function(p, file_prefix, out_dir, width = 7, height = 5, dpi = 300){
  ggsave(file.path(out_dir, paste0(file_prefix, ".png")), p, width = width, height = height, dpi = dpi)
  ggsave(file.path(out_dir, paste0(file_prefix, ".pdf")), p, width = width, height = height)
}

# =========================
# 11. Stagewise plotting function
# =========================
plot_stagewise_set <- function(dat, set_name, out_dir){
  
  dat <- dat %>%
    mutate(stage = factor(stage, levels = c("TP", "R1", "R2", "R3", "R4")))
  
  # summary table
  summary_df <- dat %>%
    group_by(IDH_group, stage) %>%
    summarise(
      n = n(),
      mean_FOXP2_TPM = mean(FOXP2_TPM, na.rm = TRUE),
      median_FOXP2_TPM = median(FOXP2_TPM, na.rm = TRUE),
      mean_FOXP2_log2TPM = mean(FOXP2_log2TPM, na.rm = TRUE),
      median_FOXP2_log2TPM = median(FOXP2_log2TPM, na.rm = TRUE),
      .groups = "drop"
    )
  
  write.csv(summary_df,
            file = file.path(out_dir, paste0("FOXP2_stagewise_summary_", set_name, ".csv")),
            row.names = FALSE)
  
  # 1. boxplot
  p1 <- ggplot(dat, aes(x = stage, y = FOXP2_log2TPM, fill = stage)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.6, width = 0.7) +
    geom_jitter(width = 0.15, size = 1.2, alpha = 0.6) +
    facet_wrap(~ IDH_group, scales = "fixed") +
    scale_fill_manual(values = c(
      "TP" = "#1f77b4",
      "R1" = "#d62728",
      "R2" = "#ff7f0e",
      "R3" = "#9467bd",
      "R4" = "#2ca02c"
    )) +
    theme_bw(base_size = 13) +
    labs(
      title = paste0("FOXP2 expression across stages - ", set_name),
      x = "Disease stage",
      y = "log2(FOXP2 TPM + 1)"
    ) +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold")
    )
  
  save_plot_both(p1, paste0("FOXP2_stagewise_boxplot_", set_name), out_dir, width = 8, height = 5)
  
  # 2. violin + boxplot
  p2 <- ggplot(dat, aes(x = stage, y = FOXP2_log2TPM, fill = stage)) +
    geom_violin(trim = FALSE, alpha = 0.5) +
    geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white") +
    facet_wrap(~ IDH_group, scales = "fixed") +
    scale_fill_manual(values = c(
      "TP" = "#1f77b4",
      "R1" = "#d62728",
      "R2" = "#ff7f0e",
      "R3" = "#9467bd",
      "R4" = "#2ca02c"
    )) +
    theme_bw(base_size = 13) +
    labs(
      title = paste0("FOXP2 distribution across stages - ", set_name),
      x = "Disease stage",
      y = "log2(FOXP2 TPM + 1)"
    ) +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold")
    )
  
  save_plot_both(p2, paste0("FOXP2_stagewise_violin_", set_name), out_dir, width = 8, height = 5)
  
  # 3. mean ± SE line plot
  stat_df <- dat %>%
    group_by(IDH_group, stage) %>%
    summarise(
      n = n(),
      mean = mean(FOXP2_log2TPM, na.rm = TRUE),
      sd = sd(FOXP2_log2TPM, na.rm = TRUE),
      se = sd / sqrt(n),
      .groups = "drop"
    )
  
  p3 <- ggplot(stat_df, aes(x = stage, y = mean, group = IDH_group, color = IDH_group)) +
    geom_line(size = 1) +
    geom_point(size = 3) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.15) +
    theme_bw(base_size = 13) +
    labs(
      title = paste0("FOXP2 mean trend across stages - ", set_name),
      x = "Disease stage",
      y = "Mean log2(FOXP2 TPM + 1)",
      color = "IDH group"
    ) +
    scale_color_manual(values = c("IDHwt" = "#d62728", "IDHmut" = "#1f77b4")) +
    theme(plot.title = element_text(face = "bold"))
  
  save_plot_both(p3, paste0("FOXP2_stagewise_mean_trend_", set_name), out_dir, width = 7, height = 5)
  
  # 4. patient trajectory plot
  traj_dat <- dat %>%
    group_by(case_barcode) %>%
    filter(n() >= 2) %>%
    ungroup()
  
  if(nrow(traj_dat) > 0){
    p4 <- ggplot(traj_dat, aes(x = stage, y = FOXP2_log2TPM, group = case_barcode)) +
      geom_line(alpha = 0.25, color = "grey50") +
      geom_point(aes(color = stage), size = 1.5, alpha = 0.8) +
      facet_wrap(~ IDH_group, scales = "fixed") +
      scale_color_manual(values = c(
        "TP" = "#1f77b4",
        "R1" = "#d62728",
        "R2" = "#ff7f0e",
        "R3" = "#9467bd",
        "R4" = "#2ca02c"
      )) +
      theme_bw(base_size = 13) +
      labs(
        title = paste0("FOXP2 patient trajectories across stages - ", set_name),
        x = "Disease stage",
        y = "log2(FOXP2 TPM + 1)"
      ) +
      theme(
        legend.position = "right",
        plot.title = element_text(face = "bold")
      )
    
    save_plot_both(p4, paste0("FOXP2_stagewise_trajectory_", set_name), out_dir, width = 9, height = 6)
  }
  
  # 5. spaghetti + mean overlay
  if(nrow(traj_dat) > 0){
    p5 <- ggplot(traj_dat, aes(x = stage, y = FOXP2_log2TPM, group = case_barcode)) +
      geom_line(alpha = 0.15, color = "grey60") +
      stat_summary(aes(group = 1), fun = mean, geom = "line", color = "red", size = 1.2) +
      stat_summary(aes(group = 1), fun = mean, geom = "point", color = "red", size = 2.5) +
      facet_wrap(~ IDH_group, scales = "fixed") +
      theme_bw(base_size = 13) +
      labs(
        title = paste0("FOXP2 trajectories with mean trend - ", set_name),
        x = "Disease stage",
        y = "log2(FOXP2 TPM + 1)"
      ) +
      theme(plot.title = element_text(face = "bold"))
    
    save_plot_both(p5, paste0("FOXP2_stagewise_spaghetti_mean_", set_name), out_dir, width = 9, height = 6)
  }
}

# =========================
# 12. Run
# =========================
plot_stagewise_set(clin_expr, "all_samples", out_dir)
plot_stagewise_set(clin_expr_treated_stage, "treated_recurrence_only", out_dir)

cat("\nAll done.\n")
cat("Results saved to:\n", out_dir, "\n")
