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
out_dir  <- file.path(base_dir, "outputs", "FOXP2_OS_prognosis_final_safe")
if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

tpm_file  <- file.path(res_dir, "gene_tpm_matrix_all_samples.tsv")
clin_file <- file.path(res_dir, "clinic_infor.csv")
pair_file <- file.path(res_dir, "tumor_pairs.tsv")
os_file   <- file.path(res_dir, "OS.csv")

# =========================
# 2. Helper functions
# =========================
to_num <- function(x){
  suppressWarnings(as.numeric(as.character(x)))
}

is_true_flag <- function(x){
  as.character(x) %in% c("1", "true", "TRUE", "T")
}

is_nonempty_text <- function(x){
  x2 <- trimws(as.character(x))
  !is.na(x2) & x2 != "" & !(tolower(x2) %in% c("na", "nan", "none", "0", "false"))
}

convert_expr_to_sample_barcode <- function(x){
  sapply(strsplit(x, "\\."), function(v){
    if(length(v) >= 4){
      paste(v[1:4], collapse = "-")
    } else {
      NA_character_
    }
  })
}

save_plot_both <- function(plot_obj, file_prefix, out_dir, width = 7, height = 6, dpi = 300){
  if(is.null(plot_obj)) return(NULL)
  try(
    ggsave(file.path(out_dir, paste0(file_prefix, ".png")), plot_obj,
           width = width, height = height, dpi = dpi),
    silent = TRUE
  )
  try(
    ggsave(file.path(out_dir, paste0(file_prefix, ".pdf")), plot_obj,
           width = width, height = height),
    silent = TRUE
  )
}

extract_cox_table <- function(fit, analysis_name, subgroup, endpoint = "OS"){
  s <- tryCatch(summary(fit), error = function(e) NULL)
  if(is.null(s)) return(NULL)
  if(is.null(s$coefficients)) return(NULL)
  
  coef_df <- as.data.frame(s$coefficients)
  if(nrow(coef_df) == 0) return(NULL)
  
  ci_df <- as.data.frame(s$conf.int)
  
  out <- data.frame(
    analysis = analysis_name,
    subgroup = subgroup,
    endpoint = endpoint,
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

run_survival_analysis <- function(dat,
                                  time_col,
                                  event_col,
                                  analysis_name,
                                  subgroup_name,
                                  group_var = NULL,
                                  cont_var = NULL,
                                  covariates = NULL,
                                  out_dir = "."){
  
  use_dat <- dat %>%
    filter(!is.na(.data[[time_col]]), !is.na(.data[[event_col]]))
  
  if(!is.null(group_var)){
    use_dat <- use_dat %>% filter(!is.na(.data[[group_var]]))
  }
  if(!is.null(cont_var)){
    use_dat <- use_dat %>% filter(!is.na(.data[[cont_var]]))
  }
  
  cat("\n=============================\n")
  cat("Analysis:", analysis_name, "| Subgroup:", subgroup_name, "\n")
  cat("N =", nrow(use_dat), "\n")
  cat("Events =", sum(use_dat[[event_col]] == 1, na.rm = TRUE), "\n")
  
  if(!is.null(group_var)){
    cat("Group counts:\n")
    print(table(use_dat[[group_var]], useNA = "ifany"))
  }
  
  if(nrow(use_dat) < 10){
    cat("Too few samples. Skip.\n")
    return(NULL)
  }
  
  if(sum(use_dat[[event_col]] == 1, na.rm = TRUE) < 3){
    cat("Too few events. Skip.\n")
    return(NULL)
  }
  
  out_list <- list()
  
  # =====================
  # 1) KM + grouped Cox
  # =====================
  if(!is.null(group_var)){
    grp_vals <- unique(use_dat[[group_var]][!is.na(use_dat[[group_var]])])
    grp_n <- length(grp_vals)
    
    if(grp_n >= 2){
      use_dat[[group_var]] <- as.factor(use_dat[[group_var]])
      formula_km <- as.formula(paste0("Surv(", time_col, ", ", event_col, ") ~ ", group_var))
      
      fit_km <- tryCatch(
        survfit(formula_km, data = use_dat),
        error = function(e){
          cat("survfit failed:", conditionMessage(e), "\n")
          return(NULL)
        }
      )
      
      if(!is.null(fit_km)){
        p <- tryCatch(
          ggsurvplot(
            fit_km,
            data = use_dat,
            pval = TRUE,
            risk.table = TRUE,
            conf.int = FALSE,
            palette = c("#1f77b4", "#d62728", "#2ca02c", "#9467bd"),
            title = paste0(analysis_name, " | ", subgroup_name, " | ", group_var),
            ggtheme = theme_bw(base_size = 12)
          ),
          error = function(e){
            cat("ggsurvplot failed:", conditionMessage(e), "\n")
            return(NULL)
          }
        )
        
        if(!is.null(p)){
          prefix <- paste0(analysis_name, "_", subgroup_name, "_KM_", group_var)
          if(!is.null(p$plot)){
            save_plot_both(p$plot, paste0(prefix, "_plot"), out_dir, width = 7, height = 6)
          }
          if(!is.null(p$table)){
            save_plot_both(p$table, paste0(prefix, "_risktable"), out_dir, width = 7, height = 3)
          }
        }
        
        fit_uni_group <- tryCatch(
          coxph(formula_km, data = use_dat),
          error = function(e){
            cat("Grouped coxph failed:", conditionMessage(e), "\n")
            return(NULL)
          }
        )
        
        if(!is.null(fit_uni_group)){
          res_uni_group <- extract_cox_table(fit_uni_group, analysis_name, subgroup_name, endpoint = "OS")
          if(!is.null(res_uni_group)){
            res_uni_group$model <- "univariable_group"
            res_uni_group$tested_var <- group_var
            out_list[["uni_group"]] <- res_uni_group
          }
        }
      }
    } else {
      cat("Only one group level in", group_var, "- skip KM/grouped Cox.\n")
    }
  }
  
  # =====================
  # 2) Continuous Cox
  # =====================
  if(!is.null(cont_var)){
    cont_vals <- unique(use_dat[[cont_var]][!is.na(use_dat[[cont_var]])])
    if(length(cont_vals) >= 2){
      formula_cont <- as.formula(paste0("Surv(", time_col, ", ", event_col, ") ~ ", cont_var))
      
      fit_uni_cont <- tryCatch(
        coxph(formula_cont, data = use_dat),
        error = function(e){
          cat("Continuous coxph failed:", conditionMessage(e), "\n")
          return(NULL)
        }
      )
      
      if(!is.null(fit_uni_cont)){
        res_uni_cont <- extract_cox_table(fit_uni_cont, analysis_name, subgroup_name, endpoint = "OS")
        if(!is.null(res_uni_cont)){
          res_uni_cont$model <- "univariable_continuous"
          res_uni_cont$tested_var <- cont_var
          out_list[["uni_cont"]] <- res_uni_cont
        }
      }
    } else {
      cat("Continuous variable has <2 unique values. Skip continuous Cox.\n")
    }
  }
  
  # =====================
  # 3) Multivariable Cox
  # =====================
  if(!is.null(cont_var) && !is.null(covariates)){
    covars_use <- covariates[covariates %in% colnames(use_dat)]
    
    if(length(covars_use) > 0){
      model_vars <- c(cont_var, covars_use)
      
      model_dat <- use_dat %>%
        dplyr::select(all_of(c(time_col, event_col, model_vars))) %>%
        filter(if_all(everything(), ~ !is.na(.)))
      
      valid_vars <- c()
      for(v in model_vars){
        u <- unique(model_dat[[v]])
        u <- u[!is.na(u)]
        if(length(u) >= 2){
          valid_vars <- c(valid_vars, v)
        }
      }
      
      if(cont_var %in% valid_vars){
        model_dat2 <- model_dat %>%
          dplyr::select(all_of(c(time_col, event_col, valid_vars)))
        
        if(nrow(model_dat2) >= 10 && sum(model_dat2[[event_col]] == 1, na.rm = TRUE) >= 3){
          formula_multi <- as.formula(
            paste0("Surv(", time_col, ", ", event_col, ") ~ ", paste(valid_vars, collapse = " + "))
          )
          
          fit_multi <- tryCatch(
            coxph(formula_multi, data = model_dat2),
            error = function(e){
              cat("Multivariable coxph failed:", conditionMessage(e), "\n")
              return(NULL)
            }
          )
          
          if(!is.null(fit_multi)){
            res_multi <- extract_cox_table(fit_multi, analysis_name, subgroup_name, endpoint = "OS")
            if(!is.null(res_multi)){
              res_multi$model <- "multivariable"
              res_multi$tested_var <- cont_var
              out_list[["multi"]] <- res_multi
            }
          }
        } else {
          cat("Too few complete cases/events for multivariable Cox.\n")
        }
      } else {
        cat("Continuous variable dropped from multivariable model due to insufficient variation.\n")
      }
    }
  }
  
  if(length(out_list) == 0){
    cat("No valid results generated for this subgroup.\n")
    return(NULL)
  }
  
  bind_rows(out_list)
}

# =========================
# 3. Read data
# =========================
cat("Reading data...\n")
tpm_raw   <- fread(tpm_file, data.table = FALSE)
clin_raw  <- fread(clin_file, data.table = FALSE)
pairs_raw <- fread(pair_file, data.table = FALSE)
os_raw    <- fread(os_file, data.table = FALSE)

cat("TPM dim:  ", dim(tpm_raw), "\n")
cat("Clin dim: ", dim(clin_raw), "\n")
cat("Pair dim: ", dim(pairs_raw), "\n")
cat("OS dim:   ", dim(os_raw), "\n")

# =========================
# 4. Expression matrix
# =========================
gene_col <- colnames(tpm_raw)[1]

expr_df <- tpm_raw
rownames(expr_df) <- expr_df[[gene_col]]
expr_df[[gene_col]] <- NULL

expr_mat <- as.matrix(expr_df)
mode(expr_mat) <- "numeric"

foxp2_candidates <- c("FOXP2", "Foxp2", "foxp2")
foxp2_gene <- foxp2_candidates[foxp2_candidates %in% rownames(expr_mat)][1]

if(length(foxp2_gene) == 0 || is.na(foxp2_gene)){
  stop("Cannot find FOXP2 in expression matrix.")
}

cat("FOXP2 found as:", foxp2_gene, "\n")

expr_map <- data.frame(
  expr_colname = colnames(expr_mat),
  sample_barcode = convert_expr_to_sample_barcode(colnames(expr_mat)),
  stringsAsFactors = FALSE
)

# =========================
# 5. Build OS + demographic table from OS.csv
# =========================
required_os_cols <- c(
  "case_barcode",
  "case_sex",
  "case_age_diagnosis_years",
  "case_vital_status",
  "case_overall_survival_mo"
)

miss_os_cols <- setdiff(required_os_cols, colnames(os_raw))
if(length(miss_os_cols) > 0){
  stop(paste("Missing columns in OS.csv:", paste(miss_os_cols, collapse = ", ")))
}

surv_use <- os_raw %>%
  dplyr::select(
    case_barcode,
    case_sex,
    case_age_diagnosis_years,
    case_vital_status,
    case_overall_survival_mo
  ) %>%
  distinct() %>%
  mutate(
    sex_use = case_when(
      tolower(as.character(case_sex)) %in% c("male", "m") ~ "Male",
      tolower(as.character(case_sex)) %in% c("female", "f") ~ "Female",
      TRUE ~ NA_character_
    ),
    age_use = to_num(case_age_diagnosis_years),
    OS.time = to_num(case_overall_survival_mo),
    OS.event = case_when(
      tolower(as.character(case_vital_status)) %in% c("dead", "deceased") ~ 1,
      tolower(as.character(case_vital_status)) %in% c("alive", "living") ~ 0,
      TRUE ~ NA_real_
    )
  ) %>%
  dplyr::select(case_barcode, sex_use, age_use, OS.time, OS.event) %>%
  distinct()

write.csv(surv_use,
          file = file.path(out_dir, "survival_table_cleaned.csv"),
          row.names = FALSE)

cat("\nOS table summary:\n")
print(summary(surv_use$OS.time))
print(table(surv_use$OS.event, useNA = "ifany"))

# =========================
# 6. Clinical table with stage / IDH / treatment
# =========================
required_clin_cols <- c(
  "case_barcode", "sample_barcode", "grade", "idh_status",
  "treatment_tmz", "treatment_concurrent_tmz", "treatment_radiotherapy",
  "treatment_radiation_dose_gy", "treatment_radiation_fractions",
  "treatment_radiation_other", "treatment_chemotherapy_other",
  "treatment_chemotherapy_other_cycles", "comments"
)

miss_clin_cols <- setdiff(required_clin_cols, colnames(clin_raw))
if(length(miss_clin_cols) > 0){
  stop(paste("Missing columns in clinic_infor.csv:", paste(miss_clin_cols, collapse = ", ")))
}

clin_use <- clin_raw %>%
  filter(!is.na(sample_barcode), sample_barcode != "") %>%
  mutate(
    IDH_group = case_when(
      idh_status == "IDHmut" ~ "IDHmut",
      idh_status == "IDHwt" ~ "IDHwt",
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
    
    radiation_dose_flag = ifelse(
      !is.na(to_num(treatment_radiation_dose_gy)) &
        to_num(treatment_radiation_dose_gy) > 0,
      TRUE, FALSE
    ),
    
    radiation_fraction_flag = ifelse(
      !is.na(to_num(treatment_radiation_fractions)) &
        to_num(treatment_radiation_fractions) > 0,
      TRUE, FALSE
    ),
    
    radiation_other_flag = is_nonempty_text(treatment_radiation_other),
    chemo_other_flag = is_nonempty_text(treatment_chemotherapy_other),
    
    chemo_cycles_flag = ifelse(
      !is.na(to_num(treatment_chemotherapy_other_cycles)) &
        to_num(treatment_chemotherapy_other_cycles) > 0,
      TRUE, FALSE
    ),
    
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
    
    grade_use = as.character(grade)
  )

# =========================
# 7. Merge clinical + expression + OS
# =========================
clin_expr <- clin_use %>%
  inner_join(expr_map, by = "sample_barcode") %>%
  left_join(surv_use, by = "case_barcode") %>%
  filter(IDH_group %in% c("IDHwt", "IDHmut"),
         stage %in% c("TP", "R1", "R2", "R3", "R4"))

clin_expr$FOXP2_TPM <- expr_mat[foxp2_gene, clin_expr$expr_colname]
clin_expr$FOXP2_log2TPM <- log2(clin_expr$FOXP2_TPM + 1)

write.csv(clin_expr,
          file = file.path(out_dir, "clin_expr_merged_all_stages.csv"),
          row.names = FALSE)

cat("\nMerged clinical-expression-OS rows:", nrow(clin_expr), "\n")
cat("Stage counts:\n")
print(table(clin_expr$stage, useNA = "ifany"))
cat("IDH counts:\n")
print(table(clin_expr$IDH_group, useNA = "ifany"))

# =========================
# 8. TP prognosis dataset
# =========================
tp_dat <- clin_expr %>%
  filter(stage == "TP") %>%
  filter(!is.na(OS.time), !is.na(OS.event)) %>%
  group_by(case_barcode) %>%
  slice(1) %>%
  ungroup()

tp_dat <- tp_dat %>%
  mutate(
    FOXP2_group_median = ifelse(
      FOXP2_log2TPM >= median(FOXP2_log2TPM, na.rm = TRUE),
      "High", "Low"
    )
  )

tp_dat$FOXP2_group_median <- factor(tp_dat$FOXP2_group_median, levels = c("Low", "High"))

write.csv(tp_dat,
          file = file.path(out_dir, "TP_FOXP2_survival_input.csv"),
          row.names = FALSE)

cat("\nTP dataset size:", nrow(tp_dat), "\n")
cat("TP OS events:\n")
print(table(tp_dat$OS.event, useNA = "ifany"))
cat("TP FOXP2 groups:\n")
print(table(tp_dat$FOXP2_group_median, useNA = "ifany"))
cat("TP IDH groups:\n")
print(table(tp_dat$IDH_group, useNA = "ifany"))

# =========================
# 9. Build paired TP-R1 treated recurrence dataset
# =========================
required_pair_cols <- c("case_barcode", "sample_type_a", "sample_type_b")
miss_pair_cols <- setdiff(required_pair_cols, colnames(pairs_raw))
if(length(miss_pair_cols) > 0){
  stop(paste("Missing columns in tumor_pairs.tsv:", paste(miss_pair_cols, collapse = ", ")))
}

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

pair_r1$FOXP2_primary_TPM   <- expr_mat[foxp2_gene, pair_r1$primary_expr_colname]
pair_r1$FOXP2_recurrent_TPM <- expr_mat[foxp2_gene, pair_r1$recurrent_expr_colname]

pair_r1 <- pair_r1 %>%
  mutate(
    FOXP2_primary_log2TPM   = log2(FOXP2_primary_TPM + 1),
    FOXP2_recurrent_log2TPM = log2(FOXP2_recurrent_TPM + 1),
    delta_log2TPM           = FOXP2_recurrent_log2TPM - FOXP2_primary_log2TPM,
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
  filter(IDH_group %in% c("IDHwt", "IDHmut")) %>%
  filter(!is.na(OS.time), !is.na(OS.event))

pair_r1$delta_group_direction <- factor(pair_r1$delta_group_direction,
                                        levels = c("Stable_or_Down", "Up"))

write.csv(pair_r1,
          file = file.path(out_dir, "Treated_first_recurrence_delta_FOXP2_survival_input.csv"),
          row.names = FALSE)

cat("\nTreated TP-R1 paired dataset size:", nrow(pair_r1), "\n")
cat("Paired OS events:\n")
print(table(pair_r1$OS.event, useNA = "ifany"))
cat("Delta direction groups:\n")
print(table(pair_r1$delta_group_direction, useNA = "ifany"))
cat("Paired IDH groups:\n")
print(table(pair_r1$IDH_group, useNA = "ifany"))

# =========================
# 10. Run all analyses
# =========================
all_results <- list()
k <- 1

# ---- TP FOXP2 ----
tp_subgroups <- list(
  Overall = tp_dat,
  IDHwt = tp_dat %>% filter(IDH_group == "IDHwt"),
  IDHmut = tp_dat %>% filter(IDH_group == "IDHmut")
)

for(nm in names(tp_subgroups)){
  dat_sub <- tp_subgroups[[nm]]
  
  res <- run_survival_analysis(
    dat = dat_sub,
    time_col = "OS.time",
    event_col = "OS.event",
    analysis_name = "TP_FOXP2",
    subgroup_name = nm,
    group_var = "FOXP2_group_median",
    cont_var = "FOXP2_log2TPM",
    covariates = c("age_use", "sex_use", "grade_use"),
    out_dir = out_dir
  )
  
  if(!is.null(res)){
    all_results[[k]] <- res
    k <- k + 1
  }
}

# ---- Treated first recurrence delta FOXP2 ----
delta_subgroups <- list(
  Overall = pair_r1,
  IDHwt = pair_r1 %>% filter(IDH_group == "IDHwt"),
  IDHmut = pair_r1 %>% filter(IDH_group == "IDHmut")
)

for(nm in names(delta_subgroups)){
  dat_sub <- delta_subgroups[[nm]]
  
  res <- run_survival_analysis(
    dat = dat_sub,
    time_col = "OS.time",
    event_col = "OS.event",
    analysis_name = "Treated_R1_delta_FOXP2",
    subgroup_name = nm,
    group_var = "delta_group_direction",
    cont_var = "delta_log2TPM",
    covariates = c("age_use", "sex_use", "grade_use"),
    out_dir = out_dir
  )
  
  if(!is.null(res)){
    all_results[[k]] <- res
    k <- k + 1
  }
}

# =========================
# 11. Save final results
# =========================
if(length(all_results) > 0){
  result_df <- bind_rows(all_results)
  
  write.csv(result_df,
            file = file.path(out_dir, "FOXP2_OS_Cox_results_combined.csv"),
            row.names = FALSE)
  
  sig_df <- result_df %>%
    filter(!is.na(p), p < 0.05) %>%
    arrange(p)
  
  write.csv(sig_df,
            file = file.path(out_dir, "FOXP2_OS_Cox_results_significant.csv"),
            row.names = FALSE)
  
  cat("\nCox results saved.\n")
} else {
  cat("\nNo valid survival results generated.\n")
}

cat("\nAll done.\n")
cat("Output directory:\n", out_dir, "\n")
