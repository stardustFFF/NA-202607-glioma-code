rm(list = ls())
options(stringsAsFactors = FALSE)

# =========================================================
# 0. Packages
# =========================================================
pkg_needed <- c(
  "data.table", "dplyr", "tidyr", "ggplot2",
  "GSVA", "pheatmap", "tibble", "stringr", "purrr",
  "survival", "survminer"
)

pkg_install <- pkg_needed[!sapply(pkg_needed, requireNamespace, quietly = TRUE)]
if(length(pkg_install) > 0){
  install.packages(pkg_install)
}

library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(GSVA)
library(pheatmap)
library(tibble)
library(stringr)
library(purrr)
library(survival)
library(survminer)

# =========================================================
# 1. Paths
# =========================================================
base_dir <- "R:/GLASS"
res_dir  <- file.path(base_dir, "resource")
out_dir  <- file.path(base_dir, "outputs", "Senescence_pathway_ssGSEA_survival_full")

if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

fig_dir <- file.path(out_dir, "figures")
tab_dir <- file.path(out_dir, "tables")
if(!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)
if(!dir.exists(tab_dir)) dir.create(tab_dir, recursive = TRUE)

tpm_file     <- file.path(res_dir, "gene_tpm_matrix_all_samples.tsv")
clin_file    <- file.path(res_dir, "clinic_infor.csv")
pair_file    <- file.path(res_dir, "tumor_pairs.tsv")
os_file      <- file.path(res_dir, "OS.csv")
geneset_file <- file.path(res_dir, "geneset.csv")

# =========================================================
# 2. Settings
# =========================================================
sel_sets <- c(
  "REACTOME_CELLULAR_SENESCENCE",
  "REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE",
  "REACTOME_ONCOGENE_INDUCED_SENESCENCE",
  "FRIDMAN_SENESCENCE_UP",
  "SAUL_SEN_MAYO"
)

# =========================================================
# 3. Helper functions
# =========================================================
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
  dplyr::case_when(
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

save_plot_both <- function(plot_obj, file_prefix, out_dir, width = 7, height = 5, dpi = 300){
  ggsave(file.path(out_dir, paste0(file_prefix, ".png")), plot_obj, width = width, height = height, dpi = dpi)
  ggsave(file.path(out_dir, paste0(file_prefix, ".pdf")), plot_obj, width = width, height = height)
}

pretty_p <- function(p){
  if(is.na(p)) return("NA")
  if(p < 1e-4) return("<1e-4")
  sprintf("%.3g", p)
}

safe_wilcox_paired <- function(x, y){
  dat <- data.frame(x = x, y = y) %>% filter(!is.na(x), !is.na(y))
  if(nrow(dat) < 3) return(NA_real_)
  tryCatch(wilcox.test(dat$y, dat$x, paired = TRUE)$p.value, error = function(e) NA_real_)
}

safe_wilcox_one_sample <- function(x, mu = 0){
  x <- x[!is.na(x)]
  if(length(x) < 3) return(NA_real_)
  tryCatch(wilcox.test(x, mu = mu)$p.value, error = function(e) NA_real_)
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

run_survival_analysis <- function(dat, time_col, event_col,
                                  analysis_name, subgroup_name,
                                  group_var = NULL, cont_var = NULL,
                                  covariates = NULL, fig_dir = "."){
  
  use_dat <- dat %>%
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
  
  # 1. grouped KM + grouped Cox
  if(!is.null(group_var)){
    if(length(unique(use_dat[[group_var]])) >= 2){
      formula_km <- as.formula(paste0("Surv(", time_col, ", ", event_col, ") ~ ", group_var))
      fit_km <- survfit(formula = formula_km, data = use_dat)
      fit_km$call$formula <- formula_km
      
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
      save_plot_both(p$plot, paste0(prefix, "_plot"), fig_dir, width = 7, height = 6)
      save_plot_both(p$table, paste0(prefix, "_risktable"), fig_dir, width = 7, height = 3)
      
      cox_uni_group <- tryCatch(coxph(formula_km, data = use_dat), error = function(e) NULL)
      if(!is.null(cox_uni_group)){
        uni_group_res <- extract_cox_table(cox_uni_group, analysis_name, endpoint_name, subgroup_name)
        if(!is.null(uni_group_res)){
          uni_group_res$model = "univariable_group"
          uni_group_res$test_var = group_var
          results$uni_group <- uni_group_res
        }
      }
    }
  }
  
  # 2. continuous Cox
  if(!is.null(cont_var)){
    formula_cont <- as.formula(paste0("Surv(", time_col, ", ", event_col, ") ~ ", cont_var))
    cox_uni_cont <- tryCatch(coxph(formula_cont, data = use_dat), error = function(e) NULL)
    if(!is.null(cox_uni_cont)){
      uni_cont_res <- extract_cox_table(cox_uni_cont, analysis_name, endpoint_name, subgroup_name)
      if(!is.null(uni_cont_res)){
        uni_cont_res$model = "univariable_continuous"
        uni_cont_res$test_var = cont_var
        results$uni_cont <- uni_cont_res
      }
    }
  }
  
  # 3. multivariable Cox
  if(!is.null(cont_var) && !is.null(covariates)){
    covars_use <- covariates[covariates %in% colnames(use_dat)]
    covars_use <- covars_use[sapply(covars_use, function(v) sum(!is.na(use_dat[[v]])) > 0)]
    
    if(length(covars_use) > 0){
      model_vars <- c(cont_var, covars_use)
      model_dat <- use_dat %>%
        dplyr::select(all_of(c(time_col, event_col, model_vars))) %>%
        filter(if_all(everything(), ~ !is.na(.)))
      
      if(nrow(model_dat) >= 10 && sum(model_dat[[event_col]] == 1, na.rm = TRUE) >= 3){
        formula_multi <- as.formula(
          paste0("Surv(", time_col, ", ", event_col, ") ~ ", paste(model_vars, collapse = " + "))
        )
        cox_multi <- tryCatch(coxph(formula_multi, data = model_dat), error = function(e) NULL)
        if(!is.null(cox_multi)){
          multi_res <- extract_cox_table(cox_multi, analysis_name, endpoint_name, subgroup_name)
          if(!is.null(multi_res)){
            multi_res$model = "multivariable"
            multi_res$test_var = cont_var
            results$multi <- multi_res
          }
        }
      }
    }
  }
  
  if(length(results) == 0) return(NULL)
  bind_rows(results)
}

# geneset file parser:
# 支持两种格式：
# 1) 每列一个 geneset，列名是 geneset 名
# 2) 长表：至少有 geneset / gene 两列
parse_geneset_file <- function(gs_raw, expr_genes, selected_sets = NULL){
  cn <- colnames(gs_raw)
  cn_low <- tolower(cn)
  
  # long format
  if(all(c("geneset", "gene") %in% cn_low)){
    geneset_col <- cn[match("geneset", cn_low)]
    gene_col    <- cn[match("gene", cn_low)]
    
    out <- gs_raw %>%
      dplyr::select(
        geneset = all_of(geneset_col),
        gene = all_of(gene_col)
      ) %>%
      mutate(
        geneset = trimws(as.character(geneset)),
        gene = trimws(as.character(gene))
      ) %>%
      filter(!is.na(geneset), geneset != "", !is.na(gene), gene != "") %>%
      group_by(geneset) %>%
      summarise(gene = list(unique(gene)), .groups = "drop")
    
    gs_list <- setNames(out$gene, out$geneset)
    
  } else {
    # wide format
    gs_list <- lapply(gs_raw, function(x){
      unique(na.omit(trimws(as.character(x[x != ""]))))
    })
    gs_list <- gs_list[sapply(gs_list, length) > 0]
  }
  
  if(!is.null(selected_sets)){
    gs_list <- gs_list[intersect(selected_sets, names(gs_list))]
  }
  
  gs_list <- lapply(gs_list, function(gs) intersect(gs, expr_genes))
  gs_list <- gs_list[sapply(gs_list, length) >= 5]
  
  gs_list
}

# =========================================================
# 4. Read data
# =========================================================
cat("Reading data...\n")
tpm_raw   <- fread(tpm_file, data.table = FALSE)
clin_raw  <- fread(clin_file, data.table = FALSE)
pairs_raw <- fread(pair_file, data.table = FALSE)
os_raw    <- fread(os_file, data.table = FALSE)
gs_raw    <- fread(geneset_file, data.table = FALSE)

cat("TPM dim: ", paste(dim(tpm_raw), collapse = " x "), "\n")
cat("Clin dim:", paste(dim(clin_raw), collapse = " x "), "\n")
cat("Pair dim:", paste(dim(pairs_raw), collapse = " x "), "\n")
cat("OS dim:  ", paste(dim(os_raw), collapse = " x "), "\n")
cat("GeneSet dim:", paste(dim(gs_raw), collapse = " x "), "\n")

# =========================================================
# 5. Build expression matrix
# =========================================================
gene_col <- colnames(tpm_raw)[1]

expr_df <- tpm_raw
rownames(expr_df) <- expr_df[[gene_col]]
expr_df[[gene_col]] <- NULL
expr_mat <- as.matrix(expr_df)
mode(expr_mat) <- "numeric"
expr_mat <- expr_mat[!duplicated(rownames(expr_mat)), , drop = FALSE]

cat("Expression matrix:", nrow(expr_mat), "genes x", ncol(expr_mat), "samples
")

expr_map <- data.frame(
  expr_colname = colnames(expr_mat),
  sample_barcode = convert_expr_to_sample_barcode(colnames(expr_mat)),
  stringsAsFactors = FALSE
)

# =========================================================
# 6. Survival table
# =========================================================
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
    OS_time_raw  = all_of(os_time_col),
    OS_event_raw = all_of(os_event_col),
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
          file = file.path(tab_dir, "survival_table_cleaned.csv"),
          row.names = FALSE)

# =========================================================
# 7. Clinical annotation
# =========================================================
if(!"idh_status" %in% colnames(clin_raw)){
  stop("Column 'idh_status' not found in clinic_infor.csv")
}

# 若缺列，自动补
need_clin_cols <- c(
  "sample_barcode", "case_barcode", "idh_status",
  "treatment_tmz", "treatment_concurrent_tmz", "treatment_radiotherapy",
  "treatment_radiation_dose_gy", "treatment_radiation_fractions",
  "treatment_radiation_other", "treatment_chemotherapy_other",
  "treatment_chemotherapy_other_cycles", "comments",
  "case_sex", "case_age_diagnosis_years", "grade"
)

for(cc in need_clin_cols){
  if(!(cc %in% colnames(clin_raw))){
    clin_raw[[cc]] <- NA
  }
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

write.csv(clin_expr,
          file = file.path(tab_dir, "clinical_expression_annotated_samples.csv"),
          row.names = FALSE)

# =========================================================
# 8. Parse selected gene sets
# =========================================================
gene_sets_use <- parse_geneset_file(
  gs_raw = gs_raw,
  expr_genes = rownames(expr_mat),
  selected_sets = sel_sets
)

missing_sets <- setdiff(sel_sets, names(gene_sets_use))
if(length(missing_sets) > 0){
  warning("Missing or too small selected gene sets after matching expression matrix: ",
          paste(missing_sets, collapse = ", "))
}

if(length(gene_sets_use) == 0){
  stop("No selected senescence gene sets found after parsing geneset.csv")
}

cat("\nMatched gene set sizes:\n")
print(sapply(gene_sets_use, length))

geneset_used_df <- bind_rows(lapply(names(gene_sets_use), function(nm){
  tibble(geneset = nm, gene = gene_sets_use[[nm]])
}))
write.csv(geneset_used_df,
          file = file.path(tab_dir, "senescence_genesets_used.csv"),
          row.names = FALSE)

# =========================================================
# 9. ssGSEA scoring
#    当前按你本地 GSVA 版本使用 ssgseaParam(exprData, geneSets)
# =========================================================
cat("\nRunning ssGSEA...\n")
cat("GSVA version:", as.character(packageVersion("GSVA")), "\n")

ssgsea_par <- ssgseaParam(
  exprData = expr_mat,
  geneSets = gene_sets_use
)

score_mat <- gsva(ssgsea_par)

write.csv(
  as.data.frame(score_mat) %>% rownames_to_column("geneset"),
  file = file.path(tab_dir, "senescence_ssgsea_score_matrix.csv"),
  row.names = FALSE
)

score_df <- as.data.frame(t(score_mat)) %>%
  rownames_to_column("expr_colname")

sample_score_annot <- expr_map %>%
  inner_join(score_df, by = "expr_colname") %>%
  inner_join(
    clin_expr %>%
      dplyr::select(case_barcode, sample_barcode, expr_colname, IDH_group, stage,
                    any_treatment_evidence, age_use, sex_use, grade_use),
    by = c("expr_colname", "sample_barcode")
  )

write.csv(sample_score_annot,
          file = file.path(tab_dir, "sample_level_senescence_scores_annotated.csv"),
          row.names = FALSE)

# =========================================================
# 10. Sample-level boxplots: TP vs R1
# =========================================================
plot_sample_level <- sample_score_annot %>%
  filter(stage %in% c("TP", "R1"))

for(gs in names(gene_sets_use)){
  p <- ggplot(plot_sample_level,
              aes(x = stage, y = .data[[gs]], fill = stage)) +
    geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.85) +
    geom_jitter(width = 0.12, size = 1.2, alpha = 0.55) +
    scale_fill_manual(values = c("TP" = "#1f77b4", "R1" = "#d62728")) +
    theme_bw(base_size = 12) +
    labs(
      title = paste0(gs, ": sample-level TP vs R1"),
      x = "",
      y = "ssGSEA score"
    )
  save_plot_both(p, paste0("Boxplot_", gs, "_sampleLevel_TP_vs_R1"), fig_dir, 6, 5)
}

# =========================================================
# 11. Build paired TP-R1 dataset
# =========================================================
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
  mutate(
    IDH_group = case_when(
      !is.na(primary_IDH_group) ~ primary_IDH_group,
      !is.na(recurrent_IDH_group) ~ recurrent_IDH_group,
      TRUE ~ NA_character_
    ),
    age_use = primary_age,
    sex_use = primary_sex,
    grade_use = primary_grade
  ) %>%
  filter(IDH_group %in% c("IDHwt", "IDHmut")) %>%
  left_join(surv_use, by = "case_barcode")

cat("\nNumber of paired TP-R1 cases:", nrow(pair_r1), "\n")
cat("Treated recurrent cases:", sum(pair_r1$recurrent_treated == TRUE, na.rm = TRUE), "\n")

# add pathway scores
for(gs in names(gene_sets_use)){
  pair_r1[[paste0(gs, "_TP")]] <- score_mat[gs, pair_r1$primary_expr_colname]
  pair_r1[[paste0(gs, "_R1")]] <- score_mat[gs, pair_r1$recurrent_expr_colname]
  pair_r1[[paste0(gs, "_delta")]] <- pair_r1[[paste0(gs, "_R1")]] - pair_r1[[paste0(gs, "_TP")]]
}

write.csv(pair_r1,
          file = file.path(tab_dir, "paired_TP_R1_senescence_scores.csv"),
          row.names = FALSE)

pair_r1_treated <- pair_r1 %>%
  filter(recurrent_treated == TRUE)

write.csv(pair_r1_treated,
          file = file.path(tab_dir, "paired_TP_R1_treated_senescence_scores.csv"),
          row.names = FALSE)

# =========================================================
# 12. Paired tests: overall
# =========================================================
paired_results_overall <- map_dfr(names(gene_sets_use), function(gs){
  tp_col <- paste0(gs, "_TP")
  r1_col <- paste0(gs, "_R1")
  d_col  <- paste0(gs, "_delta")
  
  tibble(
    geneset = gs,
    n_pair = sum(!is.na(pair_r1[[tp_col]]) & !is.na(pair_r1[[r1_col]])),
    median_TP = median(pair_r1[[tp_col]], na.rm = TRUE),
    median_R1 = median(pair_r1[[r1_col]], na.rm = TRUE),
    median_delta = median(pair_r1[[d_col]], na.rm = TRUE),
    mean_delta = mean(pair_r1[[d_col]], na.rm = TRUE),
    paired_p = safe_wilcox_paired(pair_r1[[tp_col]], pair_r1[[r1_col]]),
    delta_vs_0_p = safe_wilcox_one_sample(pair_r1[[d_col]], mu = 0)
  )
}) %>%
  mutate(
    paired_FDR = p.adjust(paired_p, method = "BH"),
    delta_FDR  = p.adjust(delta_vs_0_p, method = "BH")
  ) %>%
  arrange(paired_p)

write.csv(paired_results_overall,
          file = file.path(tab_dir, "paired_TP_R1_wilcox_results_overall.csv"),
          row.names = FALSE)

# =========================================================
# 13. Paired tests: treated only
# =========================================================
paired_results_treated <- map_dfr(names(gene_sets_use), function(gs){
  tp_col <- paste0(gs, "_TP")
  r1_col <- paste0(gs, "_R1")
  d_col  <- paste0(gs, "_delta")
  
  tibble(
    geneset = gs,
    n_pair = sum(!is.na(pair_r1_treated[[tp_col]]) & !is.na(pair_r1_treated[[r1_col]])),
    median_TP = median(pair_r1_treated[[tp_col]], na.rm = TRUE),
    median_R1 = median(pair_r1_treated[[r1_col]], na.rm = TRUE),
    median_delta = median(pair_r1_treated[[d_col]], na.rm = TRUE),
    mean_delta = mean(pair_r1_treated[[d_col]], na.rm = TRUE),
    paired_p = safe_wilcox_paired(pair_r1_treated[[tp_col]], pair_r1_treated[[r1_col]]),
    delta_vs_0_p = safe_wilcox_one_sample(pair_r1_treated[[d_col]], mu = 0)
  )
}) %>%
  mutate(
    paired_FDR = p.adjust(paired_p, method = "BH"),
    delta_FDR  = p.adjust(delta_vs_0_p, method = "BH")
  ) %>%
  arrange(paired_p)

write.csv(paired_results_treated,
          file = file.path(tab_dir, "paired_TP_R1_wilcox_results_treated_only.csv"),
          row.names = FALSE)

# =========================================================
# 14. Paired tests by IDH
# =========================================================
paired_results_by_IDH <- map_dfr(c("IDHwt", "IDHmut"), function(idh_now){
  dat_sub <- pair_r1 %>% filter(IDH_group == idh_now)
  
  map_dfr(names(gene_sets_use), function(gs){
    tp_col <- paste0(gs, "_TP")
    r1_col <- paste0(gs, "_R1")
    d_col  <- paste0(gs, "_delta")
    
    tibble(
      IDH_group = idh_now,
      geneset = gs,
      n_pair = sum(!is.na(dat_sub[[tp_col]]) & !is.na(dat_sub[[r1_col]])),
      median_TP = median(dat_sub[[tp_col]], na.rm = TRUE),
      median_R1 = median(dat_sub[[r1_col]], na.rm = TRUE),
      median_delta = median(dat_sub[[d_col]], na.rm = TRUE),
      mean_delta = mean(dat_sub[[d_col]], na.rm = TRUE),
      paired_p = safe_wilcox_paired(dat_sub[[tp_col]], dat_sub[[r1_col]]),
      delta_vs_0_p = safe_wilcox_one_sample(dat_sub[[d_col]], mu = 0)
    )
  })
}) %>%
  group_by(IDH_group) %>%
  mutate(
    paired_FDR = p.adjust(paired_p, method = "BH"),
    delta_FDR  = p.adjust(delta_vs_0_p, method = "BH")
  ) %>%
  ungroup()

write.csv(paired_results_by_IDH,
          file = file.path(tab_dir, "paired_TP_R1_wilcox_results_by_IDH.csv"),
          row.names = FALSE)

# =========================================================
# 15. Delta long table
# =========================================================
delta_long <- bind_rows(lapply(names(gene_sets_use), function(gs){
  tibble(
    case_barcode = pair_r1$case_barcode,
    IDH_group = pair_r1$IDH_group,
    recurrent_treated = pair_r1$recurrent_treated,
    geneset = gs,
    score_TP = pair_r1[[paste0(gs, "_TP")]],
    score_R1 = pair_r1[[paste0(gs, "_R1")]],
    delta_score = pair_r1[[paste0(gs, "_delta")]]
  )
}))

write.csv(delta_long,
          file = file.path(tab_dir, "paired_delta_scores_long.csv"),
          row.names = FALSE)

# =========================================================
# 16. Paired line plots
# =========================================================
for(gs in names(gene_sets_use)){
  dat_plot <- pair_r1 %>%
    dplyr::select(case_barcode,
                  TP = all_of(paste0(gs, "_TP")),
                  R1 = all_of(paste0(gs, "_R1"))) %>%
    pivot_longer(cols = c("TP", "R1"), names_to = "stage", values_to = "score") %>%
    filter(!is.na(score))
  
  pval_now <- safe_wilcox_paired(pair_r1[[paste0(gs, "_TP")]], pair_r1[[paste0(gs, "_R1")]])
  
  p <- ggplot(dat_plot, aes(x = stage, y = score, group = case_barcode)) +
    geom_line(alpha = 0.35, color = "grey50") +
    geom_point(aes(color = stage), size = 2) +
    stat_summary(aes(group = 1), fun = median, geom = "line", color = "black", linewidth = 1.1) +
    scale_color_manual(values = c("TP" = "#1f77b4", "R1" = "#d62728")) +
    theme_bw(base_size = 12) +
    labs(
      title = paste0(gs, ": paired TP vs R1"),
      subtitle = paste0("paired Wilcoxon p = ", pretty_p(pval_now)),
      x = "",
      y = "ssGSEA score"
    )
  
  save_plot_both(p, paste0("PairedLine_", gs, "_TP_vs_R1"), fig_dir, 6, 5)
}

# =========================================================
# 17. Paired line plots by IDH
# =========================================================
for(gs in names(gene_sets_use)){
  for(idh_now in c("IDHwt", "IDHmut")){
    dat_sub <- pair_r1 %>% filter(IDH_group == idh_now)
    if(nrow(dat_sub) < 3) next
    
    dat_plot <- dat_sub %>%
      dplyr::select(case_barcode,
                    TP = all_of(paste0(gs, "_TP")),
                    R1 = all_of(paste0(gs, "_R1"))) %>%
      pivot_longer(cols = c("TP", "R1"), names_to = "stage", values_to = "score") %>%
      filter(!is.na(score))
    
    pval_now <- safe_wilcox_paired(dat_sub[[paste0(gs, "_TP")]], dat_sub[[paste0(gs, "_R1")]])
    
    p <- ggplot(dat_plot, aes(x = stage, y = score, group = case_barcode)) +
      geom_line(alpha = 0.35, color = "grey50") +
      geom_point(aes(color = stage), size = 2) +
      stat_summary(aes(group = 1), fun = median, geom = "line", color = "black", linewidth = 1.1) +
      scale_color_manual(values = c("TP" = "#1f77b4", "R1" = "#d62728")) +
      theme_bw(base_size = 12) +
      labs(
        title = paste0(gs, ": paired TP vs R1 (", idh_now, ")"),
        subtitle = paste0("paired Wilcoxon p = ", pretty_p(pval_now)),
        x = "",
        y = "ssGSEA score"
      )
    
    save_plot_both(p, paste0("PairedLine_", gs, "_", idh_now, "_TP_vs_R1"), fig_dir, 6, 5)
  }
}

# =========================================================
# 18. Treated-only paired plots
# =========================================================
for(gs in names(gene_sets_use)){
  if(nrow(pair_r1_treated) < 3) next
  
  dat_plot <- pair_r1_treated %>%
    dplyr::select(case_barcode,
                  TP = all_of(paste0(gs, "_TP")),
                  R1 = all_of(paste0(gs, "_R1"))) %>%
    pivot_longer(cols = c("TP", "R1"), names_to = "stage", values_to = "score") %>%
    filter(!is.na(score))
  
  pval_now <- safe_wilcox_paired(pair_r1_treated[[paste0(gs, "_TP")]], pair_r1_treated[[paste0(gs, "_R1")]])
  
  p <- ggplot(dat_plot, aes(x = stage, y = score, group = case_barcode)) +
    geom_line(alpha = 0.35, color = "grey50") +
    geom_point(aes(color = stage), size = 2) +
    stat_summary(aes(group = 1), fun = median, geom = "line", color = "black", linewidth = 1.1) +
    scale_color_manual(values = c("TP" = "#1f77b4", "R1" = "#d62728")) +
    theme_bw(base_size = 12) +
    labs(
      title = paste0(gs, ": paired TP vs treated R1"),
      subtitle = paste0("paired Wilcoxon p = ", pretty_p(pval_now)),
      x = "",
      y = "ssGSEA score"
    )
  
  save_plot_both(p, paste0("PairedLine_", gs, "_treatedR1_TP_vs_R1"), fig_dir, 6, 5)
}

# =========================================================
# 19. Delta score boxplots
# =========================================================
for(gs in names(gene_sets_use)){
  dat_gs <- delta_long %>% filter(geneset == gs)
  
  p <- ggplot(dat_gs, aes(x = geneset, y = delta_score)) +
    geom_boxplot(width = 0.35, fill = "#ff7f0e", alpha = 0.8, outlier.shape = NA) +
    geom_jitter(width = 0.10, size = 1.6, alpha = 0.7) +
    geom_hline(yintercept = 0, linetype = 2, color = "grey40") +
    theme_bw(base_size = 12) +
    labs(
      title = paste0(gs, ": delta score (R1 - TP)"),
      x = "",
      y = "delta ssGSEA score"
    ) +
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank())
  
  save_plot_both(p, paste0("DeltaBox_", gs), fig_dir, 5, 5)
}

# =========================================================
# 20. Heatmap summary
# =========================================================
heat_df <- paired_results_overall %>%
  dplyr::select(geneset, median_TP, median_R1, median_delta) %>%
  as.data.frame()

rownames(heat_df) <- heat_df$geneset
heat_df$geneset <- NULL

pdf(file.path(fig_dir, "Heatmap_median_TP_R1_delta.pdf"), width = 7, height = 5)
pheatmap(
  as.matrix(heat_df),
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  scale = "none",
  color = colorRampPalette(c("#2166ac", "white", "#b2182b"))(100),
  main = "Senescence pathway scores: TP vs R1"
)
dev.off()

png(file.path(fig_dir, "Heatmap_median_TP_R1_delta.png"), width = 1800, height = 1200, res = 220)
pheatmap(
  as.matrix(heat_df),
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  scale = "none",
  color = colorRampPalette(c("#2166ac", "white", "#b2182b"))(100),
  main = "Senescence pathway scores: TP vs R1"
)
dev.off()

# =========================================================
# 21. Summary table
# =========================================================
summary_table <- paired_results_overall %>%
  rename(
    overall_n_pair = n_pair,
    overall_median_TP = median_TP,
    overall_median_R1 = median_R1,
    overall_median_delta = median_delta,
    overall_mean_delta = mean_delta,
    overall_paired_p = paired_p,
    overall_paired_FDR = paired_FDR,
    overall_delta_vs_0_p = delta_vs_0_p,
    overall_delta_FDR = delta_FDR
  ) %>%
  left_join(
    paired_results_treated %>%
      dplyr::select(geneset, n_pair, median_delta, paired_p, paired_FDR) %>%
      rename(
        treated_n_pair = n_pair,
        treated_median_delta = median_delta,
        treated_paired_p = paired_p,
        treated_paired_FDR = paired_FDR
      ),
    by = "geneset"
  )

write.csv(summary_table,
          file = file.path(tab_dir, "Senescence_summary_table_for_report.csv"),
          row.names = FALSE)

# =========================================================
# 22. Build TP survival input
# =========================================================
tp_surv <- sample_score_annot %>%
  filter(stage == "TP") %>%
  left_join(surv_use, by = "case_barcode") %>%
  group_by(case_barcode) %>%
  slice(1) %>%
  ungroup()

write.csv(tp_surv,
          file = file.path(tab_dir, "TP_senescence_survival_input.csv"),
          row.names = FALSE)

# =========================================================
# 23. Add grouped variables for survival
# =========================================================
for(gs in names(gene_sets_use)){
  tp_surv[[paste0(gs, "_group_median")]] <- ifelse(
    tp_surv[[gs]] >= median(tp_surv[[gs]], na.rm = TRUE),
    "High", "Low"
  )
  
  pair_r1[[paste0(gs, "_delta_direction")]] <- ifelse(
    pair_r1[[paste0(gs, "_delta")]] > 0,
    "Up", "Stable_or_Down"
  )
  
  pair_r1[[paste0(gs, "_delta_group_median")]] <- ifelse(
    pair_r1[[paste0(gs, "_delta")]] >= median(pair_r1[[paste0(gs, "_delta")]], na.rm = TRUE),
    "HighDelta", "LowDelta"
  )
}

pair_r1_treated <- pair_r1 %>% filter(recurrent_treated == TRUE)

write.csv(pair_r1,
          file = file.path(tab_dir, "paired_TP_R1_senescence_scores_with_survival_groups.csv"),
          row.names = FALSE)

write.csv(pair_r1_treated,
          file = file.path(tab_dir, "paired_TP_R1_treated_senescence_scores_with_survival_groups.csv"),
          row.names = FALSE)

# =========================================================
# 24. Survival analyses
# =========================================================
all_surv_results <- list()
k <- 1

# ---------- 24A. TP pathway score -> OS/PFS ----------
tp_subgroups <- list(
  Overall = tp_surv,
  IDHwt = tp_surv %>% filter(IDH_group == "IDHwt"),
  IDHmut = tp_surv %>% filter(IDH_group == "IDHmut")
)

for(gs in names(gene_sets_use)){
  group_var_now <- paste0(gs, "_group_median")
  cont_var_now  <- gs
  
  for(nm in names(tp_subgroups)){
    dat_sub <- tp_subgroups[[nm]]
    
    # OS
    res_os <- run_survival_analysis(
      dat = dat_sub,
      time_col = "OS.time",
      event_col = "OS.event",
      analysis_name = paste0("TP_", gs),
      subgroup_name = nm,
      group_var = group_var_now,
      cont_var = cont_var_now,
      covariates = c("age_use", "sex_use", "grade_use"),
      fig_dir = fig_dir
    )
    if(!is.null(res_os)){
      all_surv_results[[k]] <- res_os
      k <- k + 1
    }
    
    # PFS
    if(sum(!is.na(dat_sub$PFS.time)) > 0 && sum(!is.na(dat_sub$PFS.event)) > 0){
      res_pfs <- run_survival_analysis(
        dat = dat_sub,
        time_col = "PFS.time",
        event_col = "PFS.event",
        analysis_name = paste0("TP_", gs),
        subgroup_name = nm,
        group_var = group_var_now,
        cont_var = cont_var_now,
        covariates = c("age_use", "sex_use", "grade_use"),
        fig_dir = fig_dir
      )
      if(!is.null(res_pfs)){
        all_surv_results[[k]] <- res_pfs
        k <- k + 1
      }
    }
  }
}

# ---------- 24B. Delta pathway score -> OS/PFS ----------
delta_subgroups <- list(
  Overall = pair_r1,
  IDHwt = pair_r1 %>% filter(IDH_group == "IDHwt"),
  IDHmut = pair_r1 %>% filter(IDH_group == "IDHmut")
)

for(gs in names(gene_sets_use)){
  group_var_now <- paste0(gs, "_delta_direction")
  cont_var_now  <- paste0(gs, "_delta")
  
  for(nm in names(delta_subgroups)){
    dat_sub <- delta_subgroups[[nm]]
    
    # OS
    res_os <- run_survival_analysis(
      dat = dat_sub,
      time_col = "OS.time",
      event_col = "OS.event",
      analysis_name = paste0("Delta_", gs),
      subgroup_name = nm,
      group_var = group_var_now,
      cont_var = cont_var_now,
      covariates = c("age_use", "sex_use", "grade_use"),
      fig_dir = fig_dir
    )
    if(!is.null(res_os)){
      all_surv_results[[k]] <- res_os
      k <- k + 1
    }
    
    # PFS
    if(sum(!is.na(dat_sub$PFS.time)) > 0 && sum(!is.na(dat_sub$PFS.event)) > 0){
      res_pfs <- run_survival_analysis(
        dat = dat_sub,
        time_col = "PFS.time",
        event_col = "PFS.event",
        analysis_name = paste0("Delta_", gs),
        subgroup_name = nm,
        group_var = group_var_now,
        cont_var = cont_var_now,
        covariates = c("age_use", "sex_use", "grade_use"),
        fig_dir = fig_dir
      )
      if(!is.null(res_pfs)){
        all_surv_results[[k]] <- res_pfs
        k <- k + 1
      }
    }
  }
}

# ---------- 24C. Treated R1 delta -> OS/PFS ----------
treated_subgroups <- list(
  Overall = pair_r1_treated,
  IDHwt = pair_r1_treated %>% filter(IDH_group == "IDHwt"),
  IDHmut = pair_r1_treated %>% filter(IDH_group == "IDHmut")
)

for(gs in names(gene_sets_use)){
  group_var_now <- paste0(gs, "_delta_direction")
  cont_var_now  <- paste0(gs, "_delta")
  
  for(nm in names(treated_subgroups)){
    dat_sub <- treated_subgroups[[nm]]
    
    # OS
    res_os <- run_survival_analysis(
      dat = dat_sub,
      time_col = "OS.time",
      event_col = "OS.event",
      analysis_name = paste0("TreatedDelta_", gs),
      subgroup_name = nm,
      group_var = group_var_now,
      cont_var = cont_var_now,
      covariates = c("age_use", "sex_use", "grade_use"),
      fig_dir = fig_dir
    )
    if(!is.null(res_os)){
      all_surv_results[[k]] <- res_os
      k <- k + 1
    }
    
    # PFS
    if(sum(!is.na(dat_sub$PFS.time)) > 0 && sum(!is.na(dat_sub$PFS.event)) > 0){
      res_pfs <- run_survival_analysis(
        dat = dat_sub,
        time_col = "PFS.time",
        event_col = "PFS.event",
        analysis_name = paste0("TreatedDelta_", gs),
        subgroup_name = nm,
        group_var = group_var_now,
        cont_var = cont_var_now,
        covariates = c("age_use", "sex_use", "grade_use"),
        fig_dir = fig_dir
      )
      if(!is.null(res_pfs)){
        all_surv_results[[k]] <- res_pfs
        k <- k + 1
      }
    }
  }
}

# =========================================================
# 25. Save survival results
# =========================================================
if(length(all_surv_results) > 0){
  surv_result_df <- bind_rows(all_surv_results)
  
  write.csv(surv_result_df,
            file = file.path(tab_dir, "Senescence_OS_PFS_Cox_results_combined.csv"),
            row.names = FALSE)
  
  sig_surv_df <- surv_result_df %>%
    filter(!is.na(p), p < 0.05) %>%
    arrange(p)
  
  write.csv(sig_surv_df,
            file = file.path(tab_dir, "Senescence_OS_PFS_Cox_results_significant.csv"),
            row.names = FALSE)
}

# =========================================================
# 26. Console summary
# =========================================================
cat("\n==================== ALL DONE ====================\n")
cat("Output directory:\n", out_dir, "\n
")

cat("Key tables:\n")
cat("- survival_table_cleaned.csv
")
cat("- clinical_expression_annotated_samples.csv
")
cat("- senescence_genesets_used.csv
")
cat("- senescence_ssgsea_score_matrix.csv
")
cat("- sample_level_senescence_scores_annotated.csv
")
cat("- paired_TP_R1_senescence_scores.csv
")
cat("- paired_TP_R1_treated_senescence_scores.csv
")
cat("- paired_TP_R1_wilcox_results_overall.csv
")
cat("- paired_TP_R1_wilcox_results_treated_only.csv
")
cat("- paired_TP_R1_wilcox_results_by_IDH.csv
")
cat("- paired_delta_scores_long.csv
")
cat("- Senescence_summary_table_for_report.csv
")
cat("- TP_senescence_survival_input.csv
")
cat("- paired_TP_R1_senescence_scores_with_survival_groups.csv
")
cat("- paired_TP_R1_treated_senescence_scores_with_survival_groups.csv
")
cat("- Senescence_OS_PFS_Cox_results_combined.csv
")
cat("- Senescence_OS_PFS_Cox_results_significant.csv

")

cat("Key figures:\n")
cat("- Boxplot_*_sampleLevel_TP_vs_R1
")
cat("- PairedLine_*_TP_vs_R1
")
cat("- PairedLine_*_IDHwt_TP_vs_R1
")
cat("- PairedLine_*_IDHmut_TP_vs_R1
")
cat("- PairedLine_*_treatedR1_TP_vs_R1
")
cat("- DeltaBox_*\n")
cat("- Heatmap_median_TP_R1_delta
")
cat("- TP_*_KM_*.plot / risktable
")
cat("- Delta_*_KM_*.plot / risktable
")
cat("- TreatedDelta_*_KM_*.plot / risktable
")
cat("==================================================\n")


#########################
##   PFS
###############
##############################
## PFS survival analysis
##############################

# 结果容器
pfs_results <- list()
k <- 1

# ---------------------------
# 1. TP pathway score -> PFS
# ---------------------------
tp_subgroups <- list(
  Overall = tp_surv,
  IDHwt   = tp_surv %>% dplyr::filter(IDH_group == "IDHwt"),
  IDHmut  = tp_surv %>% dplyr::filter(IDH_group == "IDHmut")
)

for(gs in names(gene_sets_use)){
  group_var_now <- paste0(gs, "_group_median")
  cont_var_now  <- gs
  
  for(nm in names(tp_subgroups)){
    dat_sub <- tp_subgroups[[nm]]
    
    if(sum(!is.na(dat_sub$PFS.time)) > 0 && sum(!is.na(dat_sub$PFS.event)) > 0){
      res_pfs <- run_survival_analysis(
        dat = dat_sub,
        time_col = "PFS.time",
        event_col = "PFS.event",
        analysis_name = paste0("TP_", gs),
        subgroup_name = nm,
        group_var = group_var_now,
        cont_var = cont_var_now,
        covariates = c("age_use", "sex_use", "grade_use"),
        fig_dir = fig_dir
      )
      
      if(!is.null(res_pfs)){
        pfs_results[[k]] <- res_pfs
        k <- k + 1
      }
    }
  }
}

# ---------------------------
# 2. Delta (R1 - TP) -> PFS
# ---------------------------
delta_subgroups <- list(
  Overall = pair_r1,
  IDHwt   = pair_r1 %>% dplyr::filter(IDH_group == "IDHwt"),
  IDHmut  = pair_r1 %>% dplyr::filter(IDH_group == "IDHmut")
)

for(gs in names(gene_sets_use)){
  group_var_now <- paste0(gs, "_delta_direction")
  cont_var_now  <- paste0(gs, "_delta")
  
  for(nm in names(delta_subgroups)){
    dat_sub <- delta_subgroups[[nm]]
    
    if(sum(!is.na(dat_sub$PFS.time)) > 0 && sum(!is.na(dat_sub$PFS.event)) > 0){
      res_pfs <- run_survival_analysis(
        dat = dat_sub,
        time_col = "PFS.time",
        event_col = "PFS.event",
        analysis_name = paste0("Delta_", gs),
        subgroup_name = nm,
        group_var = group_var_now,
        cont_var = cont_var_now,
        covariates = c("age_use", "sex_use", "grade_use"),
        fig_dir = fig_dir
      )
      
      if(!is.null(res_pfs)){
        pfs_results[[k]] <- res_pfs
        k <- k + 1
      }
    }
  }
}

# ------------------------------------
# 3. Treated recurrence delta -> PFS
# ------------------------------------
pair_r1_treated <- pair_r1 %>% dplyr::filter(recurrent_treated == TRUE)

treated_subgroups <- list(
  Overall = pair_r1_treated,
  IDHwt   = pair_r1_treated %>% dplyr::filter(IDH_group == "IDHwt"),
  IDHmut  = pair_r1_treated %>% dplyr::filter(IDH_group == "IDHmut")
)

for(gs in names(gene_sets_use)){
  group_var_now <- paste0(gs, "_delta_direction")
  cont_var_now  <- paste0(gs, "_delta")
  
  for(nm in names(treated_subgroups)){
    dat_sub <- treated_subgroups[[nm]]
    
    if(sum(!is.na(dat_sub$PFS.time)) > 0 && sum(!is.na(dat_sub$PFS.event)) > 0){
      res_pfs <- run_survival_analysis(
        dat = dat_sub,
        time_col = "PFS.time",
        event_col = "PFS.event",
        analysis_name = paste0("TreatedDelta_", gs),
        subgroup_name = nm,
        group_var = group_var_now,
        cont_var = cont_var_now,
        covariates = c("age_use", "sex_use", "grade_use"),
        fig_dir = fig_dir
      )
      
      if(!is.null(res_pfs)){
        pfs_results[[k]] <- res_pfs
        k <- k + 1
      }
    }
  }
}

# ---------------------------
# 4. Save PFS results
# ---------------------------
if(length(pfs_results) > 0){
  pfs_result_df <- dplyr::bind_rows(pfs_results)
  
  write.csv(
    pfs_result_df,
    file = file.path(tab_dir, "Senescence_PFS_Cox_results_combined.csv"),
    row.names = FALSE
  )
  
  write.csv(
    pfs_result_df %>%
      dplyr::filter(!is.na(p), p < 0.05) %>%
      dplyr::arrange(p),
    file = file.path(tab_dir, "Senescence_PFS_Cox_results_significant.csv"),
    row.names = FALSE
  )
  
  cat("PFS analysis done.\n")
  cat("Saved:\n")
  cat(file.path(tab_dir, "Senescence_PFS_Cox_results_combined.csv"), "\n")
  cat(file.path(tab_dir, "Senescence_PFS_Cox_results_significant.csv"), "\n")
} else {
  cat("No valid PFS survival results generated.\n")
}



















