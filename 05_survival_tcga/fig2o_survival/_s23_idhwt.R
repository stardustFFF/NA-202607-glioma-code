## ============================================================
## IDHwt GBM — SenMayo main figure (S23, revised)
##   * KM with 95% CI shaded bands + risk table, x-axis aligned
##   * TERTILE ANALYSIS REMOVED (per instruction)
##   * S23a : KM (median split, 95% CI) + number at risk
##   * S23b : (A) forest 5 models   (B) quartile dose-response
## ============================================================
suppressMessages({library(survival)})
OUT <- "D:/wisp-sci/foxp2-ntrk2-glioma-senescence/02_Manuscript_Planning/figs_CIAS"
say <- function(...) cat(paste0(..., collapse=""), "\n")
D <- readRDS(file.path(OUT,"_who2021_frame.rds"))
cl <- readRDS("D:/bioinfo数据分析/Aging cell/GliomaCINSene/Glioma_CIN_Senescence_Analysis/data/processed/clinical_with_CSscores.rds")
idx <- match(D$sample, cl$sample_id); D$MGMT <- as.character(cl$MGMT_status[idx]); D$grade_chr <- as.character(cl$grade[idx])
d <- D[!is.na(D$who2021) & D$who2021=="IDHwt" & !is.na(D$sen) & !is.na(D$os) & D$os>0 & !is.na(D$st), ]
d$g2 <- factor(ifelse(d$sen > median(d$sen), "High","Low"), levels=c("Low","High"))
b4 <- quantile(d$sen, c(0,.25,.5,.75,1)); d$g4 <- cut(d$sen, b4, include.lowest=TRUE, labels=c("Q1","Q2","Q3","Q4"))
d$gC <- factor(ifelse(d$c70 > median(d$c70), "High","Low"), levels=c("Low","High"))
say("IDHwt n=", nrow(d), " events=", sum(d$st==1))

st <- function(p) if (p<0.01) "**" else if (p<0.05) "*" else "ns"
grab <- function(f, data=d, term=1){ s <- summary(coxph(f, data=data))
  data.frame(hr=s$conf.int[term,1], lo=s$conf.int[term,3], hi=s$conf.int[term,4], p=s$coefficients[term,5]) }
## NOTE (WHO 2021): IDH-wildtype diffuse astrocytic glioma IS glioblastoma (grade 4)
## by definition, so legacy TCGA grade is NOT a legitimate covariate inside IDHwt.
## Adjusted model therefore uses age + MGMT only -- this also matches the convention
## already used in the project's CIAS analysis
## (`_cias_3way_hr_analysis.R`: "adj ... age+MGMT, n=285 (WHO2021: IDH-wt = GBM gr.4; no grade covariate)").
A <- d[complete.cases(d[,c("age","MGMT")]),]
m <- list(cont = grab(Surv(os,st) ~ sen),
          med  = grab(Surv(os,st) ~ g2),
          qtr  = grab(Surv(os,st) ~ as.numeric(g4)),
          adj  = grab(Surv(os,st) ~ sen + age + MGMT, data=A))
F <- data.frame(lab=c("Continuous, per SD","Median split, high vs low",
                      "Quartile trend, per quartile","Adjusted, age + MGMT"),
                hr=sapply(m,`[[`,"hr"), lo=sapply(m,`[[`,"lo"), hi=sapply(m,`[[`,"hi"),
                p=sapply(m,`[[`,"p"), axis=rep("Sen",4), row.names=NULL)
print(F, row.names=FALSE)

m4 <- summary(coxph(Surv(os,st) ~ g4, data=d))
T4 <- data.frame(g=levels(d$g4), n=as.integer(table(d$g4)), ev=as.integer(tapply(d$st,d$g4,sum)),
  med=sapply(levels(d$g4), function(l) summary(survfit(Surv(os,st)~1, data=d[d$g4==l,], conf.int=FALSE))$table[["median"]]),
  lo=c(NA, sapply(levels(d$g4)[-1], function(l) summary(survfit(Surv(os,st)~1, data=d[d$g4==l,]))$table[["0.95LCL"]])),
  hi=c(NA, sapply(levels(d$g4)[-1], function(l) summary(survfit(Surv(os,st)~1, data=d[d$g4==l,]))$table[["0.95UCL"]])),
  HR=c(1, exp(coef(coxph(Surv(os,st)~g4, data=d)))),
  lo2=c(1, exp(confint(coxph(Surv(os,st)~g4, data=d)))[1:3,1]),
  hi2=c(1, exp(confint(coxph(Surv(os,st)~g4, data=d)))[1:3,2]),
  P=c(NA, m4$coefficients[1:3,5]))
lr2 <- 1-pchisq(survdiff(Surv(os,st) ~ g2, data=d)$chisq,1)
say(""); print(T4, row.names=FALSE)
say("median-split log-rank P = ", signif(lr2,4), "  adj n=", nrow(A))
saveRDS(list(d=d, F=F, T4=T4, lr2=lr2, adj_n=nrow(A), m=m), file.path(OUT,"_s23_idhwt.rds"))
write.csv(F,  file.path(OUT,"S23_IDHwt_forest.csv"), row.names=FALSE)
write.csv(T4, file.path(OUT,"S23_IDHwt_quartiles.csv"), row.names=FALSE)
say("stats saved. DONE")
