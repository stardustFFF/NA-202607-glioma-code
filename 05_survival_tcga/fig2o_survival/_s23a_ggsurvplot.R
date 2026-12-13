## ============================================================
## Reuse of `_fig_cias_km_ggsurvplot.R` (the CIAS_KM_dualaxis_WT figure code),
## applied to the CURRENT SenMayo analysis (IDHwt GBM, median split).
## The reference used ggsurvplot() whose ribbon follows the KM steps,
## which is why its CI corners are clean -- my previous hand-drawn polygon()
## interpolated linearly and produced the "missing corner" artefacts.
## ============================================================
suppressMessages({library(survival); library(survminer); library(ggplot2)})
OUT <- "D:/wisp-sci/foxp2-ntrk2-glioma-senescence/02_Manuscript_Planning/figs_CIAS"
## ---- font: register Arial for the grid/cairo device ----
if (.Platform$OS.type == "windows") try(windowsFonts(Arial = windowsFont("Arial")), silent=TRUE)
FAM <- if ("Arial" %in% names(windowsFonts())) "Arial" else "sans"
cat("font:", FAM, "\n")
cat("survminer", as.character(packageVersion("survminer")), "| ggplot2", as.character(packageVersion("ggplot2")), "\n")

## ---- data: same analysis set as S23 (IDHwt, WHO2021) ----
L <- readRDS(file.path(OUT,"_s23_idhwt.rds")); d <- L$d
dk <- data.frame(os=d$os, st=d$st, score=d$sen,
                 grp=factor(ifelse(d$g2=="High","SenMayo high","SenMayo low"),
                            levels=c("SenMayo low","SenMayo high")))
cut_sen <- median(dk$score)
cat(sprintf("IDHwt n=%d  events=%d  cut(within-IDHwt median)=%.4f\n", nrow(dk), sum(dk$st==1), cut_sen))

fit <- survfit(Surv(os,st) ~ grp, data=dk)
sd_ <- survdiff(Surv(os,st) ~ grp, data=dk); pkm <- 1-pchisq(sd_$chisq,1)
cx  <- coxph(Surv(os,st) ~ grp, data=dk)
hr  <- exp(coef(cx)); hrci <- summary(cx)$conf.int[3:4]
cat(sprintf("log-rank P=%.6g   HR(high vs low)=%.3f (%.3f-%.3f)\n", pkm, hr, hrci[1], hrci[2]))

## ---- KM figure: identical style to CIAS_KM_dualaxis_WT ----
g <- ggsurvplot(fit, data=dk,
  conf.int=TRUE, conf.int.alpha=0.20, conf.int.style="ribbon",
  risk.table=TRUE, risk.table.height=0.28,
  palette=c("#1a56a0","#c0392b"),
  legend=c(0.02,0.30), legend.title="SenMayo score",
  legend.labs=c("SenMayo low","SenMayo high"),
  xlab="Time (months)", ylab="Survival probability",
  xlim=c(0,210), break.time.by=50,
  pval=FALSE,
  risk.table.fontsize=3.6, font.tickslab=c(10), font.x=c(11), font.y=c(11),
  ggtheme=theme_classic(base_size=10.5, base_family=FAM))
g$plot <- g$plot +
  annotate("text", x=208, y=0.99, hjust=1, vjust=1,
           label=sprintf("log-rank P = %.4g", pkm), size=3.6, family=FAM) +
  annotate("text", x=208, y=0.90, hjust=1, vjust=1,
           label=sprintf("HR = %.2f (95%% CI %.2f\u2013%.2f)", hr, hrci[1], hrci[2]),
           size=3.2, family=FAM) +
  annotate("text", x=208, y=0.815, hjust=1, vjust=1,
           label="median split, high vs low", size=2.9, family=FAM, colour="#999999", fontface="italic")
g$plot <- g$plot + theme(text=element_text(family=FAM, colour="#222222"))

## NB 1: the default pdf() device cannot resolve "Arial"; cairo devices can.
## NB 2: print.ggsurvplot() defaults to newpage = TRUE, which on a just-opened
##       device emits an empty leading page.  newpage = FALSE fixes that.
if (capabilities("cairo")) {
  cairo_pdf(file.path(OUT,"S23a_IDHwt_SenMayo_KM.pdf"), width=5.8, height=6.4, family=FAM)
} else {
  pdf(file.path(OUT,"S23a_IDHwt_SenMayo_KM.pdf"), width=5.8, height=6.4, family="Helvetica")
}
print(g, newpage=FALSE); dev.off()
if (capabilities("cairo")) {
  png(file.path(OUT,"S23a_IDHwt_SenMayo_KM.png"), width=5.8, height=6.4,
      units="in", res=300, type="cairo", family=FAM)
} else {
  png(file.path(OUT,"S23a_IDHwt_SenMayo_KM.png"), width=5.8, height=6.4, units="in", res=300)
}
print(g, newpage=FALSE); dev.off()
cat("saved S23a (ggsurvplot) \u2014 DONE\n")
