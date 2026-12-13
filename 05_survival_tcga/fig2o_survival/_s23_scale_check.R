
suppressMessages(library(survival))
OUT <- "D:/wisp-sci/foxp2-ntrk2-glioma-senescence/02_Manuscript_Planning/figs_CIAS"
say <- function(...) cat(paste0(..., collapse=""), "\n")
L <- readRDS(file.path(OUT,"_s23_idhwt.rds")); d <- L$d
A <- d[complete.cases(d[,c("age","MGMT")]),]
say("adjusted n = ", nrow(A), "   events = ", sum(A$st==1))
say(sprintf("  age: mean=%.1f sd=%.1f range=%.0f-%.0f", mean(A$age), sd(A$age), min(A$age), max(A$age)))
say("  MGMT: ", paste(names(table(A$MGMT)), table(A$MGMT), sep="=", collapse="  "))
say(sprintf("  sen: mean=%.4f sd=%.4f", mean(A$sen), sd(A$sen)))

m <- coxph(Surv(os,st) ~ sen + age + MGMT, data=A)
s <- summary(m)
say(""); say("=== adjusted 模型完整系数表 ===")
tab <- data.frame(
  var   = rownames(s$conf.int),
  HR    = round(s$conf.int[,1], 4),
  lo    = round(s$conf.int[,3], 4),
  hi    = round(s$conf.int[,4], 4),
  P     = signif(s$coefficients[,5], 4),
  unit  = c("per 1 unit SenMayo z (=1 SD of full cohort)",
            "per 1 year",
            "Methylated vs Unmethylated"),
  row.names = NULL)
print(tab, row.names=FALSE)

say(""); say("=== 三条 SenMayo 行的口径对照 ===")
F <- read.csv(file.path(OUT,"S23_IDHwt_forest.csv"))
u <- c("per 1 SD (full-cohort z)",
       "high vs low (median split)",
       "per 1 quartile increase",
       "per 1 SD (full-cohort z), + age + MGMT")
for (i in 1:nrow(F)) say(sprintf("  %-30s HR=%.2f (%.2f-%.2f)  P=%.4g   [%s]",
    F$lab[i], F$hr[i], F$lo[i], F$hi[i], F$p[i], u[i]))

say(""); say("=== 若改为在 IDHwt 内重新 z 标准化，会是多少？ ===")
A2 <- A; A2$sen_w <- as.numeric(scale(A2$sen))
s2 <- summary(coxph(Surv(os,st) ~ sen_w + age + MGMT, data=A2))
say(sprintf("  per 1 SD *within IDHwt*  HR=%.3f (%.3f-%.3f) P=%.4g",
    s2$conf.int[1,1], s2$conf.int[1,3], s2$conf.int[1,4], s2$coefficients[1,5]))
say(sprintf("  per 1 SD full-cohort z    HR=%.3f (%.3f-%.3f) P=%.4g   <- 当前口径",
    s$conf.int["sen",1], s$conf.int["sen",3], s$conf.int["sen",4], s$coefficients["sen",5]))
say(sprintf("  两者比值 = %.3f  (因为 sd(IDHwt)=%.3f < 1)", s$conf.int["sen",1]/s2$conf.int[1,1], sd(A$sen)))
