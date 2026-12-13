rm(list = ls())
options(stringsAsFactors = FALSE)

# =========================
# 0. Packages
# =========================
pkg_needed <- c("dplyr", "ggplot2", "readr", "survival", "survminer", "patchwork")
pkg_install <- pkg_needed[!sapply(pkg_needed, requireNamespace, quietly = TRUE)]
if(length(pkg_install) > 0){
  install.packages(pkg_install)
}

library(dplyr)
library(ggplot2)
library(readr)
library(survival)
library(survminer)
library(patchwork)

# =========================
# 1. Paths
# =========================
base_dir <- "R:/GLASS"
in_dir   <- file.path(base_dir, "outputs", "NTRK2_OS_prognosis_final_safe")
out_dir  <- file.path(in_dir, "forest_and_KMplots")
if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

cox_file   <- file.path(in_dir, "NTRK2_OS_Cox_results_combined.csv")
tp_file    <- file.path(in_dir, "TP_NTRK2_survival_input.csv")
delta_file <- file.path(in_dir, "Treated_first_recurrence_delta_NTRK2_survival_input.csv")

# =========================
# 2. Helper functions
# =========================
save_plot_both <- function(plot_obj, file_prefix, out_dir, width = 8, height = 6, dpi = 300){
  if(is.null(plot_obj)) return(NULL)
  ggsave(file.path(out_dir, paste0(file_prefix, ".png")), plot_obj,
         width = width, height = height, dpi = dpi)
  ggsave(file.path(out_dir, paste0(file_prefix, ".pdf")), plot_obj,
         width = width, height = height)
}

prep_forest_df <- function(df, analysis_filter = NULL, model_filter = NULL, var_pattern = NULL){
  x <- df
  
  if(!is.null(analysis_filter)){
    x <- x %>% filter(analysis %in% analysis_filter)
  }
  if(!is.null(model_filter)){
    x <- x %>% filter(model %in% model_filter)
  }
  if(!is.null(var_pattern)){
    x <- x %>% filter(grepl(var_pattern, variable))
  }
  
  x %>%
    filter(!is.na(HR), !is.na(lower95), !is.na(upper95), !is.na(p)) %>%
    mutate(
      subgroup = factor(subgroup, levels = c("Overall", "IDHwt", "IDHmut")),
      label = paste0(
        subgroup, " | ",
        model, " | ",
        variable,
        "\nHR=", sprintf("%.2f", HR),
        " (", sprintf("%.2f", lower95), "-", sprintf("%.2f", upper95), ")",
        ", p=", sprintf("%.3g", p)
      )
    )
}

make_forest_plot <- function(df, title_text){
  if(nrow(df) == 0) return(NULL)
  
  df <- df %>%
    arrange(subgroup) %>%
    mutate(
      label = factor(label, levels = rev(unique(label))),
      sig = ifelse(p < 0.05, "p<0.05", "NS")
    )
  
  p <- ggplot(df, aes(x = HR, y = label, xmin = lower95, xmax = upper95, color = subgroup)) +
    geom_vline(xintercept = 1, linetype = 2, color = "grey40") +
    geom_errorbarh(height = 0.2, size = 0.8) +
    geom_point(aes(shape = sig), size = 3) +
    scale_x_log10() +
    theme_bw(base_size = 12) +
    labs(
      title = title_text,
      x = "Hazard Ratio (log scale)",
      y = NULL,
      color = "Subgroup",
      shape = "Significance"
    ) +
    theme(
      plot.title = element_text(face = "bold"),
      axis.text.y = element_text(size = 9)
    )
  
  p
}

make_km_plot <- function(dat, time_col, event_col, group_col, title_text, legend_title = NULL){
  dat2 <- dat %>%
    filter(!is.na(.data[[time_col]]), !is.na(.data[[event_col]]), !is.na(.data[[group_col]]))
  
  if(nrow(dat2) < 5) return(NULL)
  if(length(unique(dat2[[group_col]])) < 2) return(NULL)
  
  fit <- tryCatch(
    survfit(as.formula(paste0("Surv(", time_col, ", ", event_col, ") ~ ", group_col)), data = dat2),
    error = function(e) NULL
  )
  if(is.null(fit)) return(NULL)
  
  p <- tryCatch(
    ggsurvplot(
      fit,
      data = dat2,
      pval = TRUE,
      risk.table = TRUE,
      conf.int = FALSE,
      censor = TRUE,
      palette = c("#1f77b4", "#d62728"),
      ggtheme = theme_bw(base_size = 12),
      title = title_text,
      legend.title = legend_title
    ),
    error = function(e) NULL
  )
  
  p
}

# =========================
# 3. Read data
# =========================
if(!file.exists(cox_file)) stop("Cannot find: ", cox_file)
if(!file.exists(tp_file)) stop("Cannot find: ", tp_file)
if(!file.exists(delta_file)) stop("Cannot find: ", delta_file)

cox_res  <- read_csv(cox_file, show_col_types = FALSE)
tp_dat   <- read_csv(tp_file, show_col_types = FALSE)
delta_dat <- read_csv(delta_file, show_col_types = FALSE)

# force factor levels
if("NTRK2_group_median" %in% colnames(tp_dat)){
  tp_dat$NTRK2_group_median <- factor(tp_dat$NTRK2_group_median, levels = c("Low", "High"))
}
if("delta_group_direction" %in% colnames(delta_dat)){
  delta_dat$delta_group_direction <- factor(delta_dat$delta_group_direction, levels = c("Stable_or_Down", "Up"))
}
if("IDH_group" %in% colnames(tp_dat)){
  tp_dat$IDH_group <- factor(tp_dat$IDH_group, levels = c("IDHwt", "IDHmut"))
}
if("IDH_group" %in% colnames(delta_dat)){
  delta_dat$IDH_group <- factor(delta_dat$IDH_group, levels = c("IDHwt", "IDHmut"))
}

# =========================
# 4. Forest plots
# =========================

# 4.1 TP continuous
forest_tp_cont <- prep_forest_df(
  cox_res,
  analysis_filter = "TP_NTRK2",
  model_filter = c("univariable_continuous", "multivariable"),
  var_pattern = "NTRK2_log2TPM"
)
p1 <- make_forest_plot(forest_tp_cont, "TP NTRK2 and OS: Continuous Cox")
save_plot_both(p1, "Forest_TP_NTRK2_continuous", out_dir, width = 10, height = 6)

# 4.2 TP grouped
forest_tp_group <- prep_forest_df(
  cox_res,
  analysis_filter = "TP_NTRK2",
  model_filter = "univariable_group",
  var_pattern = "NTRK2_group_median"
)
p2 <- make_forest_plot(forest_tp_group, "TP NTRK2 and OS: Grouped Cox")
save_plot_both(p2, "Forest_TP_NTRK2_grouped", out_dir, width = 10, height = 6)

# 4.3 Delta continuous
forest_delta_cont <- prep_forest_df(
  cox_res,
  analysis_filter = "Treated_R1_delta_NTRK2",
  model_filter = c("univariable_continuous", "multivariable"),
  var_pattern = "delta_log2TPM"
)
p3 <- make_forest_plot(forest_delta_cont, "Treated TP→R1 ΔNTRK2 and OS: Continuous Cox")
save_plot_both(p3, "Forest_Delta_NTRK2_continuous", out_dir, width = 10, height = 6)

# 4.4 Delta grouped
forest_delta_group <- prep_forest_df(
  cox_res,
  analysis_filter = "Treated_R1_delta_NTRK2",
  model_filter = "univariable_group",
  var_pattern = "delta_group_direction"
)
p4 <- make_forest_plot(forest_delta_group, "Treated TP→R1 ΔNTRK2 and OS: Grouped Cox")
save_plot_both(p4, "Forest_Delta_NTRK2_grouped", out_dir, width = 10, height = 6)

# 4.5 Combined forest
forest_all <- bind_rows(
  forest_tp_cont,
  forest_tp_group,
  forest_delta_cont,
  forest_delta_group
) %>%
  mutate(
    analysis2 = case_when(
      analysis == "TP_NTRK2" ~ "TP_NTRK2",
      analysis == "Treated_R1_delta_NTRK2" ~ "Treated_R1_delta_NTRK2",
      TRUE ~ analysis
    ),
    label2 = paste0(
      analysis2, " | ",
      subgroup, " | ",
      variable,
      "\nHR=", sprintf("%.2f", HR),
      " (", sprintf("%.2f", lower95), "-", sprintf("%.2f", upper95), ")",
      ", p=", sprintf("%.3g", p)
    )
  )

if(nrow(forest_all) > 0){
  forest_all <- forest_all %>%
    mutate(
      label2 = factor(label2, levels = rev(unique(label2))),
      sig = ifelse(p < 0.05, "p<0.05", "NS")
    )
  
  p_all <- ggplot(forest_all, aes(x = HR, y = label2, xmin = lower95, xmax = upper95, color = subgroup)) +
    geom_vline(xintercept = 1, linetype = 2, color = "grey40") +
    geom_errorbarh(height = 0.2, size = 0.8) +
    geom_point(aes(shape = sig), size = 3) +
    scale_x_log10() +
    facet_wrap(~analysis2, scales = "free_y", ncol = 1) +
    theme_bw(base_size = 12) +
    labs(
      title = "NTRK2 / ΔNTRK2 and OS: Combined Forest Plot",
      x = "Hazard Ratio (log scale)",
      y = NULL
    ) +
    theme(
      plot.title = element_text(face = "bold"),
      axis.text.y = element_text(size = 8)
    )
  
  save_plot_both(p_all, "Forest_Combined_All", out_dir, width = 12, height = 10)
}

# =========================
# 5. KM plots
# =========================

# ---- TP NTRK2 KM ----
km_tp_overall <- make_km_plot(
  tp_dat, "OS.time", "OS.event", "NTRK2_group_median",
  "TP NTRK2 and OS: Overall",
  "NTRK2 group"
)

km_tp_idhwt <- make_km_plot(
  tp_dat %>% filter(IDH_group == "IDHwt"),
  "OS.time", "OS.event", "NTRK2_group_median",
  "TP NTRK2 and OS: IDHwt",
  "NTRK2 group"
)

km_tp_idhmut <- make_km_plot(
  tp_dat %>% filter(IDH_group == "IDHmut"),
  "OS.time", "OS.event", "NTRK2_group_median",
  "TP NTRK2 and OS: IDHmut",
  "NTRK2 group"
)

# save KM individually
if(!is.null(km_tp_overall)){
  save_plot_both(km_tp_overall$plot, "KM_TP_NTRK2_Overall_plot", out_dir, width = 7, height = 6)
  save_plot_both(km_tp_overall$table, "KM_TP_NTRK2_Overall_risktable", out_dir, width = 7, height = 3)
}
if(!is.null(km_tp_idhwt)){
  save_plot_both(km_tp_idhwt$plot, "KM_TP_NTRK2_IDHwt_plot", out_dir, width = 7, height = 6)
  save_plot_both(km_tp_idhwt$table, "KM_TP_NTRK2_IDHwt_risktable", out_dir, width = 7, height = 3)
}
if(!is.null(km_tp_idhmut)){
  save_plot_both(km_tp_idhmut$plot, "KM_TP_NTRK2_IDHmut_plot", out_dir, width = 7, height = 6)
  save_plot_both(km_tp_idhmut$table, "KM_TP_NTRK2_IDHmut_risktable", out_dir, width = 7, height = 3)
}

# combined TP KM panel
tp_panel_plots <- list()
if(!is.null(km_tp_overall)) tp_panel_plots <- c(tp_panel_plots, list(km_tp_overall$plot))
if(!is.null(km_tp_idhwt))   tp_panel_plots <- c(tp_panel_plots, list(km_tp_idhwt$plot))
if(!is.null(km_tp_idhmut))  tp_panel_plots <- c(tp_panel_plots, list(km_tp_idhmut$plot))

if(length(tp_panel_plots) > 0){
  p_tp_panel <- wrap_plots(tp_panel_plots, ncol = 2) +
    plot_annotation(title = "TP NTRK2 and OS: Kaplan-Meier Plots")
  save_plot_both(p_tp_panel, "KM_TP_NTRK2_combined_panel", out_dir, width = 12, height = 8)
}

# ---- Delta KM ----
km_delta_overall <- make_km_plot(
  delta_dat, "OS.time", "OS.event", "delta_group_direction",
  "Treated TP→R1 ΔNTRK2 and OS: Overall",
  "ΔNTRK2 direction"
)

km_delta_idhwt <- make_km_plot(
  delta_dat %>% filter(IDH_group == "IDHwt"),
  "OS.time", "OS.event", "delta_group_direction",
  "Treated TP→R1 ΔNTRK2 and OS: IDHwt",
  "ΔNTRK2 direction"
)

km_delta_idhmut <- make_km_plot(
  delta_dat %>% filter(IDH_group == "IDHmut"),
  "OS.time", "OS.event", "delta_group_direction",
  "Treated TP→R1 ΔNTRK2 and OS: IDHmut",
  "ΔNTRK2 direction"
)

# save KM individually
if(!is.null(km_delta_overall)){
  save_plot_both(km_delta_overall$plot, "KM_Delta_NTRK2_Overall_plot", out_dir, width = 7, height = 6)
  save_plot_both(km_delta_overall$table, "KM_Delta_NTRK2_Overall_risktable", out_dir, width = 7, height = 3)
}
if(!is.null(km_delta_idhwt)){
  save_plot_both(km_delta_idhwt$plot, "KM_Delta_NTRK2_IDHwt_plot", out_dir, width = 7, height = 6)
  save_plot_both(km_delta_idhwt$table, "KM_Delta_NTRK2_IDHwt_risktable", out_dir, width = 7, height = 3)
}
if(!is.null(km_delta_idhmut)){
  save_plot_both(km_delta_idhmut$plot, "KM_Delta_NTRK2_IDHmut_plot", out_dir, width = 7, height = 6)
  save_plot_both(km_delta_idhmut$table, "KM_Delta_NTRK2_IDHmut_risktable", out_dir, width = 7, height = 3)
}

# combined Delta KM panel
delta_panel_plots <- list()
if(!is.null(km_delta_overall)) delta_panel_plots <- c(delta_panel_plots, list(km_delta_overall$plot))
if(!is.null(km_delta_idhwt))   delta_panel_plots <- c(delta_panel_plots, list(km_delta_idhwt$plot))
if(!is.null(km_delta_idhmut))  delta_panel_plots <- c(delta_panel_plots, list(km_delta_idhmut$plot))

if(length(delta_panel_plots) > 0){
  p_delta_panel <- wrap_plots(delta_panel_plots, ncol = 2) +
    plot_annotation(title = "Treated TP→R1 ΔNTRK2 and OS: Kaplan-Meier Plots")
  save_plot_both(p_delta_panel, "KM_Delta_NTRK2_combined_panel", out_dir, width = 12, height = 8)
}

# =========================
# 6. Save plot-ready summary tables
# =========================
write.csv(forest_tp_cont,   file.path(out_dir, "forest_input_TP_continuous.csv"), row.names = FALSE)
write.csv(forest_tp_group,  file.path(out_dir, "forest_input_TP_grouped.csv"), row.names = FALSE)
write.csv(forest_delta_cont,file.path(out_dir, "forest_input_Delta_continuous.csv"), row.names = FALSE)
write.csv(forest_delta_group,file.path(out_dir, "forest_input_Delta_grouped.csv"), row.names = FALSE)

cat("\nAll forest plots and KM plots saved to:\n", out_dir, "\n")
