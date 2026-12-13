rm(list = ls())
options(stringsAsFactors = FALSE)

# =========================
# 0. Packages
# =========================
pkg_needed <- c("data.table", "dplyr", "tidyr", "ggplot2", "survival", "survminer")
pkg_install <- pkg_needed[!sapply(pkg_needed, requireNamespace, quietly = TRUE)]
if(length(pkg_install) > 0){
  install.packages(pkg_install)
}

library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(survival)
library(survminer)

# =========================
# 1. Paths
# =========================
base_dir <- "R:/GLASS"
res_dir  <- file.path(base_dir, "resource")
out_dir  <- file.path(base_dir, "outputs", "NTRK2_OS_PFS_prognosis_integrated")
if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

tpm_file  <- file.path(res_dir, "gene_tpm_matrix_all_samples.tsv")
clin_file <- file.path(res_dir, "clinic_infor.csv")
pair_file <- file.path(res_dir, "tumor_pairs.tsv")
os_file   <- file.path(res_dir, "OS.csv")

# =========================
# 2. Read data
# =========================
cat("Reading data...\n")
tpm_raw   <- fread(tpm_file, data.table = FALSE)
clin_raw  <- fread(clin_file, data.table = FALSE)
pairs_raw <- fread(pair_file, data.table = FALSE)
os_raw    <- fread(os_file, data.table = FALSE)

cat("TPM dim: ", dim(tpm_raw), "\n")
cat("Clin dim:", dim(clin_raw), "\n")
cat("Pair dim:", dim(pairs_raw), "\n")
cat("OS dim:  ", dim(os_raw), "\n")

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
# 4. Find NTRK2
# =========================
NTRK2_candidates <- c("NTRK2", "NTRK2", "NTRK2")
NTRK2_gene <- NTRK2_candidates[NTRK2_candidates %in% rownames(expr_mat)][1]

if(length(NTRK2_gene) == 0 || is.na(NTRK2_gene)){
  stop("Cannot find NTRK2 in expression matrix.")
}
cat("NTRK2 found as:", NTRK2_gene, "\n")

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
# 6. Helpers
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

make_binary_event <- function(x){
  x2 <- tolower(trimws(as.character(x)))
  case_when(
    x2 %in% c("dead", "deceased", "1", "true", "progressed", "progression", "recurred", "event", "yes") ~ 1,
    x2 %in% c("alive", "living", "0", "false", "censored", "none", "no") ~ 0,
    TRUE ~ NA_real_
  )
}

find_first_existing_col <- function(df, candidates){
  hit <- candidates[candidates %in% colnames(df)]
  if(length(hit) == 0) return(NA_character_)
  hit[1]
}

save_plot_both <- function(plot_obj, file_prefix, out_dir, width = 7, height = 6, dpi = 300){
  ggsave(file.path(out_dir, paste0(file_prefix, ".png")), plot_obj, width = width, height = height, dpi = dpi)
  ggsave(file.path(out_dir, paste0(file_prefix, ".pdf")), plot_obj, width = width, height = height)
}

# =========================
# 7. Build survival table from OS.csv
# =========================
os_time_col <- find_first_existing_col(os_raw, c(
  "case_overall_survival_mo", "overall_survival_mo", "os_mo", "OS_mo"
))

os_event_col <- find_first_existing_col(os_raw, c(
  "case_vital_status", "vital_status", "OS_status", "os_status"
))

pfs_time_col <- find_first_existing_col(os_raw, c(
  "case_progression_free_survival_mo",
  "case_pfs_mo",
  "progression_free_survival_mo",
  "pfs_mo",
  "PFS_mo"
))

pfs_event_col <- find_first_existing_col(os_raw, c(
  "case_progression_free_status",
  "case_pfs_event",
  "progression_free_status",
  "pfs_event",
  "PFS_event"
))

cat("\nDetected survival columns:\n")
cat("OS time col:  ", os_time_col, "\n")
cat("OS event col: ", os_event_col, "\n")
cat("PFS time col: ", pfs_time_col, "\n")
cat("PFS event col:", pfs_event_col, "\n")

if(is.na(os_time_col) || is.na(os_event_col)){
  stop("OS columns not found in OS.csv")
}

surv_use <- os_raw %>%
  dplyr::select(
    case_barcode,
    OS_time_raw   = all_of(os_time_col),
    OS_event_raw  = all_of(os_event_col),
    everything()
  ) %>%
  mutate(
    OS.time  = to_num(OS_time_raw),
    OS.event = make_binary_event(OS_event_raw)
  )

if(!is.na(pfs_time_col) && !is.na(pfs_event_col)){
  surv_use <- surv_use %>%
    mutate(
      PFS.time  = to_num(.data[[pfs_time_col]]),
      PFS.event = make_binary_event(.data[[pfs_event_col]])
    )
} else {
  surv_use <- surv_use %>%
    mutate(
      PFS.time = NA_real_,
      PFS.event = NA_real_
    )
  cat("\nPFS columns not found. PFS analyses will be skipped.\n")
}

surv_use <- surv_use %>%
  dplyr::select(case_barcode, OS.time, OS.event, PFS.time, PFS.event) %>%
  distinct()

write.csv(surv_use,
          file = file.path(out_dir, "survival_table_cleaned.csv"),
          row.names = FALSE)

# =========================
# 8. Clinical table with stage / IDH / treatment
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
    
    sex_use = case_when(
      tolower(case_sex) %in% c("male", "m") ~ "Male",
      tolower(case_sex) %in% c("female", "f") ~ "Female",
      TRUE ~ NA_character_
    ),
    
    age_use = to_num(case_age_diagnosis_years),
    grade_use = as.character(grade)
  )

clin_expr <- clin_use %>%
  inner_join(expr_map, by = "sample_barcode") %>%
  filter(IDH_group %in% c("IDHwt", "IDHmut"),
         stage %in% c("TP", "R1", "R2", "R3", "R4"))

clin_expr$NTRK2_TPM <- expr_mat[NTRK2_gene, clin_expr$expr_colname]
clin_expr$NTRK2_log2TPM <- log2(clin_expr$NTRK2_TPM + 1)

# =========================
# 9. TP dataset for prognosis
# =========================
tp_dat <- clin_expr %>%
  filter(stage == "TP") %>%
  left_join(surv_use, by = "case_barcode") %>%
  group_by(case_barcode) %>%
  slice(1) %>%
  ungroup()

tp_dat <- tp_dat %>%
  mutate(
    NTRK2_group_median = ifelse(
      NTRK2_log2TPM >= median(NTRK2_log2TPM, na.rm = TRUE),
      "High", "Low"
    )
  )

write.csv(tp_dat,
          file = file.path(out_dir, "TP_NTRK2_survival_input.csv"),
          row.names = FALSE)

# =========================
# 10. Build paired TP-R1 treated recurrence dataset
# =========================
pairs_use <- pairs_raw %>%
  filter(!is.na(case_barcode), case_barcode != "") %>%
  filter(sample_type_a == "TP" & sample_type_b == "R1")

pairs_meta <- pairs_use %>%
  transmute(
    case_barcode = case_barcode,
    primary_sample_barcode   = paste(case_barcode, sample_type_a, sep = "-"),
    recurrent_sample_barcode = paste(case_barcode, sample_type_b, sep = "-")
  )

primary_map <- clin_expr %>%
  dplyr::select(
    case_barcode,
    primary_sample_barcode = sample_barcode,
    primary_expr_colname   = expr_colname,
    primary_IDH_group      = IDH_group,
    primary_idh_status     = idh_status,
    primary_age            = age_use,
    primary_sex            = sex_use,
    primary_grade          = grade_use
  )

recurrent_map <- clin_expr %>%
  dplyr::select(
    case_barcode,
    recurrent_sample_barcode = sample_barcode,
    recurrent_expr_colname   = expr_colname,
    recurrent_IDH_group      = IDH_group,
    recurrent_treated        = any_treatment_evidence
  )

pair_r1 <- pairs_meta %>%
  left_join(primary_map, by = c("case_barcode", "primary_sample_barcode")) %>%
  left_join(recurrent_map, by = c("case_barcode", "recurrent_sample_barcode")) %>%
  filter(!is.na(primary_expr_colname), !is.na(recurrent_expr_colname)) %>%
  filter(recurrent_treated == TRUE)

pair_r1$NTRK2_primary_TPM   <- expr_mat[NTRK2_gene, pair_r1$primary_expr_colname]
pair_r1$NTRK2_recurrent_TPM <- expr_mat[NTRK2_gene, pair_r1$recurrent_expr_colname]

pair_r1 <- pair_r1 %>%
  mutate(
    NTRK2_primary_log2TPM   = log2(NTRK2_primary_TPM + 1),
    NTRK2_recurrent_log2TPM = log2(NTRK2_recurrent_TPM + 1),
    delta_log2TPM           = NTRK2_recurrent_log2TPM - NTRK2_primary_log2TPM,
    delta_group_direction   = ifelse(delta_log2TPM > 0, "Up", "Stable_or_Down"),
    delta_group_median      = ifelse(
      delta_log2TPM >= median(delta_log2TPM, na.rm = TRUE),
      "HighDelta", "LowDelta"
    ),
    IDH_group = case_when(
      !is.na(primary_IDH_group) ~ primary_IDH_group,
      !is.na(recurrent_IDH_group) ~ recurrent_IDH_group,
      TRUE ~ NA_character_
    ),
    age_use = primary_age,
    sex_use = primary_sex,
    grade_use = primary_grade
  ) %>%
  left_join(surv_use, by = "case_barcode") %>%
  filter(IDH_group %in% c("IDHwt", "IDHmut"))

write.csv(pair_r1,
          file = file.path(out_dir, "Treated_first_recurrence_delta_NTRK2_survival_input.csv"),
          row.names = FALSE)

# =========================
# 11. Cox result formatter
# =========================
extract_cox_table <- function(fit, analysis_name, endpoint, subgroup){
  s <- summary(fit)
  if(is.null(s$coefficients) || nrow(as.data.frame(s$coefficients)) == 0) return(NULL)
  
  coef_df <- as.data.frame(s$coefficients)
  ci_df   <- as.data.frame(s$conf.int)
  
  out <- data.frame(
    analysis = analysis_name,
    endpoint = endpoint,
    subgroup = subgroup,
    variable = rownames(coef_df),
    coef = coef_df[, "coef"],
    HR = ci_df[, "exp(coef)"],
    lower95 = ci_df[, "lower .95"],
    upper95 = ci_df[, "upper .95"],
    z = coef_df[, "z"],
    p = coef_df[, "Pr(>|z|)"],
    row.names = NULL
  )
  out
}

# =========================
# 12. Survival analysis function
# =========================
run_survival_analysis <- function(dat, time_col, event_col, 
                                  analysis_name, subgroup_name,
                                  group_var = NULL, cont_var = NULL,
                                  covariates = NULL, out_dir = "."){
  
  use_dat <- dat
  
  use_dat <- use_dat %>%
    filter(!is.na(.data[[time_col]]),
           !is.na(.data[[event_col]]))
  
  if(!is.null(group_var)){
    use_dat <- use_dat %>% filter(!is.na(.data[[group_var]]))
  }
  if(!is.null(cont_var)){
    use_dat <- use_dat %>% filter(!is.na(.data[[cont_var]]))
  }
  
  if(nrow(use_dat) < 10){
    cat("Too few samples for", analysis_name, subgroup_name, time_col, "\n")
    return(NULL)
  }
  
  if(sum(use_dat[[event_col]] == 1, na.rm = TRUE) < 3){
    cat("Too few events for", analysis_name, subgroup_name, time_col, "\n")
    return(NULL)
  }
  
  results <- list()
  
  endpoint_name <- ifelse(grepl("^OS", time_col), "OS", "PFS")
  
  # 1. KM for grouped variable
  if(!is.null(group_var)){
    formula_km <- as.formula(paste0("Surv(", time_col, ", ", event_col, ") ~ ", group_var))
    fit_km <- survfit(formula_km, data = use_dat)
    
    p <- ggsurvplot(
      fit_km,
      data = use_dat,
      pval = TRUE,
      risk.table = TRUE,
      conf.int = FALSE,
      palette = c("#1f77b4", "#d62728", "#2ca02c", "#9467bd"),
      title = paste0(analysis_name, " | ", endpoint_name, " | ", subgroup_name, " | ", group_var),
      ggtheme = theme_bw(base_size = 12)
    )
    
    prefix <- paste0(analysis_name, "_", subgroup_name, "_", endpoint_name, "_KM_", group_var)
    save_plot_both(p$plot, paste0(prefix, "_plot"), out_dir, width = 7, height = 6)
    save_plot_both(p$table, paste0(prefix, "_risktable"), out_dir, width = 7, height = 3)
    
    cox_uni_group <- coxph(formula_km, data = use_dat)
    uni_group_res <- extract_cox_table(cox_uni_group, analysis_name, endpoint_name, subgroup_name)
    if(!is.null(uni_group_res)){
      uni_group_res$model = "univariable_group"
      uni_group_res$group_var = group_var
      results$uni_group <- uni_group_res
    }
  }
  
  # 2. Univariable continuous cox
  if(!is.null(cont_var)){
    formula_cont <- as.formula(paste0("Surv(", time_col, ", ", event_col, ") ~ ", cont_var))
    cox_uni_cont <- coxph(formula_cont, data = use_dat)
    uni_cont_res <- extract_cox_table(cox_uni_cont, analysis_name, endpoint_name, subgroup_name)
    if(!is.null(uni_cont_res)){
      uni_cont_res$model = "univariable_continuous"
      uni_cont_res$group_var = cont_var
      results$uni_cont <- uni_cont_res
    }
  }
  
  # 3. Multivariable cox
  if(!is.null(cont_var) && !is.null(covariates)){
    covars_use <- covariates[covariates %in% colnames(use_dat)]
    covars_use <- covars_use[sapply(covars_use, function(v) sum(!is.na(use_dat[[v]])) > 0)]
    
    if(length(covars_use) > 0){
      model_vars <- c(cont_var, covars_use)
      model_dat <- use_dat %>%
        dplyr::select(all_of(c(time_col, event_col, model_vars))) %>%
        filter(if_all(everything(), ~ !is.na(.)))
      
      if(nrow(model_dat) >= 10 && sum(model_dat[[event_col]] == 1) >= 3){
        formula_multi <- as.formula(
          paste0("Surv(", time_col, ", ", event_col, ") ~ ", paste(model_vars, collapse = " + "))
        )
        cox_multi <- coxph(formula_multi, data = model_dat)
        multi_res <- extract_cox_table(cox_multi, analysis_name, endpoint_name, subgroup_name)
        if(!is.null(multi_res)){
          multi_res$model = "multivariable"
          multi_res$group_var = cont_var
          results$multi <- multi_res
        }
      }
    }
  }
  
  if(length(results) == 0) return(NULL)
  bind_rows(results)
}

# =========================
# 13. Run all prognosis analyses
# =========================
all_results <- list()
k <- 1

# ---------- TP NTRK2 prognosis ----------
tp_subgroups <- list(
  Overall = tp_dat,
  IDHwt = tp_dat %>% filter(IDH_group == "IDHwt"),
  IDHmut = tp_dat %>% filter(IDH_group == "IDHmut")
)

for(nm in names(tp_subgroups)){
  dat_sub <- tp_subgroups[[nm]]
  
  # OS
  res_os <- run_survival_analysis(
    dat = dat_sub,
    time_col = "OS.time",
    event_col = "OS.event",
    analysis_name = "TP_NTRK2",
    subgroup_name = nm,
    group_var = "NTRK2_group_median",
    cont_var = "NTRK2_log2TPM",
    covariates = c("age_use", "sex_use", "grade_use"),
    out_dir = out_dir
  )
  if(!is.null(res_os)){
    all_results[[k]] <- res_os
    k <- k + 1
  }
  
  # PFS
  if(sum(!is.na(dat_sub$PFS.time)) > 0 && sum(!is.na(dat_sub$PFS.event)) > 0){
    res_pfs <- run_survival_analysis(
      dat = dat_sub,
      time_col = "PFS.time",
      event_col = "PFS.event",
      analysis_name = "TP_NTRK2",
      subgroup_name = nm,
      group_var = "NTRK2_group_median",
      cont_var = "NTRK2_log2TPM",
      covariates = c("age_use", "sex_use", "grade_use"),
      out_dir = out_dir
    )
    if(!is.null(res_pfs)){
      all_results[[k]] <- res_pfs
      k <- k + 1
    }
  }
}

# ---------- Treated first recurrence delta prognosis ----------
delta_subgroups <- list(
  Overall = pair_r1,
  IDHwt = pair_r1 %>% filter(IDH_group == "IDHwt"),
  IDHmut = pair_r1 %>% filter(IDH_group == "IDHmut")
)

for(nm in names(delta_subgroups)){
  dat_sub <- delta_subgroups[[nm]]
  
  # OS
  res_os <- run_survival_analysis(
    dat = dat_sub,
    time_col = "OS.time",
    event_col = "OS.event",
    analysis_name = "Treated_R1_delta_NTRK2",
    subgroup_name = nm,
    group_var = "delta_group_direction",
    cont_var = "delta_log2TPM",
    covariates = c("age_use", "sex_use", "grade_use"),
    out_dir = out_dir
  )
  if(!is.null(res_os)){
    all_results[[k]] <- res_os
    k <- k + 1
  }
  
  # PFS
  if(sum(!is.na(dat_sub$PFS.time)) > 0 && sum(!is.na(dat_sub$PFS.event)) > 0){
    res_pfs <- run_survival_analysis(
      dat = dat_sub,
      time_col = "PFS.time",
      event_col = "PFS.event",
      analysis_name = "Treated_R1_delta_NTRK2",
      subgroup_name = nm,
      group_var = "delta_group_direction",
      cont_var = "delta_log2TPM",
      covariates = c("age_use", "sex_use", "grade_use"),
      out_dir = out_dir
    )
    if(!is.null(res_pfs)){
      all_results[[k]] <- res_pfs
      k <- k + 1
    }
  }
}

# =========================
# 14. Save combined results
# =========================
if(length(all_results) > 0){
  result_df <- bind_rows(all_results)
  write.csv(result_df,
            file = file.path(out_dir, "NTRK2_OS_PFS_Cox_results_combined.csv"),
            row.names = FALSE)
  
  # significant results
  sig_df <- result_df %>%
    filter(!is.na(p), p < 0.05) %>%
    arrange(p)
  
  write.csv(sig_df,
            file = file.path(out_dir, "NTRK2_OS_PFS_Cox_results_significant.csv"),
            row.names = FALSE)
}

cat("\nAll done.\n")
cat("Results saved to:\n", out_dir, "\n")
