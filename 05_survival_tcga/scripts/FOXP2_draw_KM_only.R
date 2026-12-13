rm(list = ls())
options(stringsAsFactors = FALSE)

# =========================
# 0. Packages
# =========================
pkg_needed <- c("readr", "dplyr", "survival", "survminer", "ggplot2")
pkg_install <- pkg_needed[!sapply(pkg_needed, requireNamespace, quietly = TRUE)]
if(length(pkg_install) > 0){
  install.packages(pkg_install)
}

library(readr)
library(dplyr)
library(survival)
library(survminer)
library(ggplot2)

# =========================
# 1. Paths
# =========================
base_dir <- "R:/GLASS"
in_dir   <- file.path(base_dir, "outputs", "FOXP2_OS_prognosis_final_safe")
out_dir  <- file.path(in_dir, "KMplots_only")
if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

tp_file    <- file.path(in_dir, "TP_FOXP2_survival_input.csv")
delta_file <- file.path(in_dir, "Treated_first_recurrence_delta_FOXP2_survival_input.csv")

# =========================
# 2. Helper
# =========================
save_ggsurv <- function(g, prefix, out_dir, width_plot = 7, height_plot = 6, width_table = 7, height_table = 3){
  if(is.null(g)) return(NULL)
  
  if(!is.null(g$plot)){
    ggsave(file.path(out_dir, paste0(prefix, "_plot.png")),
           g$plot, width = width_plot, height = height_plot, dpi = 300)
    ggsave(file.path(out_dir, paste0(prefix, "_plot.pdf")),
           g$plot, width = width_plot, height = height_plot)
  }
  
  if(!is.null(g$table)){
    ggsave(file.path(out_dir, paste0(prefix, "_risktable.png")),
           g$table, width = width_table, height = height_table, dpi = 300)
    ggsave(file.path(out_dir, paste0(prefix, "_risktable.pdf")),
           g$table, width = width_table, height = height_table)
  }
}

draw_km <- function(dat, time_col, event_col, group_col, title_txt, legend_title){
  dat2 <- dat %>%
    filter(!is.na(.data[[time_col]]),
           !is.na(.data[[event_col]]),
           !is.na(.data[[group_col]]))
  
  cat("\n====================\n")
  cat("Title:", title_txt, "\n")
  cat("N =", nrow(dat2), "\n")
  cat("Events =", sum(dat2[[event_col]] == 1, na.rm = TRUE), "\n")
  print(table(dat2[[group_col]], useNA = "ifany"))
  
  if(nrow(dat2) < 5){
    cat("Too few samples, skip.\n")
    return(NULL)
  }
  
  if(length(unique(dat2[[group_col]])) < 2){
    cat("Only one group level, skip.\n")
    return(NULL)
  }
  
  fit <- tryCatch(
    survfit(as.formula(paste0("Surv(", time_col, ", ", event_col, ") ~ ", group_col)), data = dat2),
    error = function(e){
      cat("survfit error:", conditionMessage(e), "\n")
      return(NULL)
    }
  )
  
  if(is.null(fit)) return(NULL)
  
  g <- tryCatch(
    ggsurvplot(
      fit,
      data = dat2,
      pval = TRUE,
      risk.table = TRUE,
      conf.int = FALSE,
      censor = TRUE,
      surv.median.line = "hv",
      palette = c("#1f77b4", "#d62728"),
      ggtheme = theme_bw(base_size = 12),
      title = title_txt,
      legend.title = legend_title
    ),
    error = function(e){
      cat("ggsurvplot error:", conditionMessage(e), "\n")
      return(NULL)
    }
  )
  
  return(g)
}

# =========================
# 3. Read data
# =========================
if(!file.exists(tp_file)) stop("Missing file: ", tp_file)
if(!file.exists(delta_file)) stop("Missing file: ", delta_file)

tp_dat <- read_csv(tp_file, show_col_types = FALSE)
delta_dat <- read_csv(delta_file, show_col_types = FALSE)

# force factors
if("FOXP2_group_median" %in% colnames(tp_dat)){
  tp_dat$FOXP2_group_median <- factor(tp_dat$FOXP2_group_median, levels = c("Low", "High"))
}
if("delta_group_direction" %in% colnames(delta_dat)){
  delta_dat$delta_group_direction <- factor(delta_dat$delta_group_direction, levels = c("Stable_or_Down", "Up"))
}

# =========================
# 4. TP KM
# =========================
g1 <- draw_km(tp_dat, "OS.time", "OS.event", "FOXP2_group_median",
              "TP FOXP2 and OS: Overall", "FOXP2 group")
save_ggsurv(g1, "KM_TP_FOXP2_Overall", out_dir)

g2 <- draw_km(tp_dat %>% filter(IDH_group == "IDHwt"),
              "OS.time", "OS.event", "FOXP2_group_median",
              "TP FOXP2 and OS: IDHwt", "FOXP2 group")
save_ggsurv(g2, "KM_TP_FOXP2_IDHwt", out_dir)

g3 <- draw_km(tp_dat %>% filter(IDH_group == "IDHmut"),
              "OS.time", "OS.event", "FOXP2_group_median",
              "TP FOXP2 and OS: IDHmut", "FOXP2 group")
save_ggsurv(g3, "KM_TP_FOXP2_IDHmut", out_dir)

# =========================
# 5. Delta KM
# =========================
g4 <- draw_km(delta_dat, "OS.time", "OS.event", "delta_group_direction",
              "Treated TP→R1 ΔFOXP2 and OS: Overall", "ΔFOXP2 direction")
save_ggsurv(g4, "KM_Delta_FOXP2_Overall", out_dir)

g5 <- draw_km(delta_dat %>% filter(IDH_group == "IDHwt"),
              "OS.time", "OS.event", "delta_group_direction",
              "Treated TP→R1 ΔFOXP2 and OS: IDHwt", "ΔFOXP2 direction")
save_ggsurv(g5, "KM_Delta_FOXP2_IDHwt", out_dir)

g6 <- draw_km(delta_dat %>% filter(IDH_group == "IDHmut"),
              "OS.time", "OS.event", "delta_group_direction",
              "Treated TP→R1 ΔFOXP2 and OS: IDHmut", "ΔFOXP2 direction")
save_ggsurv(g6, "KM_Delta_FOXP2_IDHmut", out_dir)

cat("\nDone. KM plots saved in:\n", out_dir, "\n")
