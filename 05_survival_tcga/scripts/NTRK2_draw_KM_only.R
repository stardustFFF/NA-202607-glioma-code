rm(list = ls())
options(stringsAsFactors = FALSE)

library(readr)
library(dplyr)
library(survival)
library(survminer)
library(ggplot2)

base_dir <- "R:/GLASS"
in_dir   <- file.path(base_dir, "outputs", "NTRK2_OS_prognosis_final_safe")
out_dir  <- file.path(in_dir, "KMplots_only")
if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

tp_file    <- file.path(in_dir, "TP_NTRK2_survival_input.csv")
delta_file <- file.path(in_dir, "Treated_first_recurrence_delta_NTRK2_survival_input.csv")

tp_dat <- read_csv(tp_file, show_col_types = FALSE)
delta_dat <- read_csv(delta_file, show_col_types = FALSE)

tp_dat$NTRK2_group_median <- factor(tp_dat$NTRK2_group_median, levels = c("Low", "High"))
delta_dat$delta_group_direction <- factor(delta_dat$delta_group_direction, levels = c("Stable_or_Down", "Up"))

save_ggsurv <- function(g, prefix, out_dir, width_plot = 7, height_plot = 6, width_table = 7, height_table = 3){
  if(is.null(g)) return(NULL)
  
  if(!is.null(g$plot)){
    ggsave(file.path(out_dir, paste0(prefix, "_plot.png")),
           plot = g$plot, width = width_plot, height = height_plot, dpi = 300)
    ggsave(file.path(out_dir, paste0(prefix, "_plot.pdf")),
           plot = g$plot, width = width_plot, height = height_plot)
  }
  
  if(!is.null(g$table)){
    ggsave(file.path(out_dir, paste0(prefix, "_risktable.png")),
           plot = g$table, width = width_table, height = height_table, dpi = 300)
    ggsave(file.path(out_dir, paste0(prefix, "_risktable.pdf")),
           plot = g$table, width = width_table, height = height_table)
  }
}

draw_km <- function(dat, time_col, event_col, group_col, title_txt, legend_title){
  dat2 <- dat %>%
    filter(!is.na(.data[[time_col]]),
           !is.na(.data[[event_col]]),
           !is.na(.data[[group_col]])) %>%
    dplyr::select(all_of(c(time_col, event_col, group_col))) %>%
    dplyr::rename(
      time  = all_of(time_col),
      event = all_of(event_col),
      group = all_of(group_col)
    )
  
  cat("\n====================\n")
  cat("Title:", title_txt, "\n")
  cat("N =", nrow(dat2), "\n")
  cat("Events =", sum(dat2$event == 1, na.rm = TRUE), "\n")
  print(table(dat2$group, useNA = "ifany"))
  
  if(nrow(dat2) < 5) return(NULL)
  if(length(unique(dat2$group)) < 2) return(NULL)
  
  dat2$group <- factor(dat2$group)
  
  fit <- survfit(Surv(time, event) ~ group, data = dat2)
  
  g <- ggsurvplot(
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
  )
  
  return(g)
}

g1 <- draw_km(tp_dat, "OS.time", "OS.event", "NTRK2_group_median",
              "TP NTRK2 and OS: Overall", "NTRK2 group")
save_ggsurv(g1, "KM_TP_NTRK2_Overall", out_dir)

g2 <- draw_km(tp_dat %>% filter(IDH_group == "IDHwt"),
              "OS.time", "OS.event", "NTRK2_group_median",
              "TP NTRK2 and OS: IDHwt", "NTRK2 group")
save_ggsurv(g2, "KM_TP_NTRK2_IDHwt", out_dir)

g3 <- draw_km(tp_dat %>% filter(IDH_group == "IDHmut"),
              "OS.time", "OS.event", "NTRK2_group_median",
              "TP NTRK2 and OS: IDHmut", "NTRK2 group")
save_ggsurv(g3, "KM_TP_NTRK2_IDHmut", out_dir)

g4 <- draw_km(delta_dat, "OS.time", "OS.event", "delta_group_direction",
              "Treated TP→R1 ΔNTRK2 and OS: Overall", "ΔNTRK2 direction")
save_ggsurv(g4, "KM_Delta_NTRK2_Overall", out_dir)

g5 <- draw_km(delta_dat %>% filter(IDH_group == "IDHwt"),
              "OS.time", "OS.event", "delta_group_direction",
              "Treated TP→R1 ΔNTRK2 and OS: IDHwt", "ΔNTRK2 direction")
save_ggsurv(g5, "KM_Delta_NTRK2_IDHwt", out_dir)

g6 <- draw_km(delta_dat %>% filter(IDH_group == "IDHmut"),
              "OS.time", "OS.event", "delta_group_direction",
              "Treated TP→R1 ΔNTRK2 and OS: IDHmut", "ΔNTRK2 direction")
save_ggsurv(g6, "KM_Delta_NTRK2_IDHmut", out_dir)

cat("\nDone.\n")
