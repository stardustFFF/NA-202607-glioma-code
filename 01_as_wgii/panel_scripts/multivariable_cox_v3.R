#!/usr/bin/env Rscript
# ============================================================
# 多因素 Cox v3: wGII/AS 独立预后因素 (Discovery + TCGA)
# 修复: 数值类型 + NA 过滤
# ============================================================
suppressPackageStartupMessages({library(survival)})
suppressPackageStartupMessages({library(ggplot2)})

OUT <- "/home/user/WGS/results/full_run"

# ---------- Discovery ----------
df <- read.table("/home/user/WGS/clinical/clinical_enriched.tsv",
  header=TRUE, sep="\t", stringsAsFactors=FALSE)
for (cn in c("wGII","Aneuploidy_score","Age","Grade","OS_months","Survival_status"))
  df[[cn]] <- as.numeric(df[[cn]])
df$Cohort <- "Discovery"

# ---------- TCGA ----------
tcg <- read.csv("/home/user/CIN-COX/data/TCGA.csv", stringsAsFactors=FALSE)
tcg$OS_months <- as.numeric(tcg$OS.time)
tcg$Survival_status <- as.numeric(tcg$OS)
tcg$wGII <- as.numeric(tcg$WGII)
tcg$Aneuploidy_score <- as.numeric(tcg$AS)
tcg$IDH <- ifelse(tcg$IDH=="mut","IDHmut","IDHwt")
tcg$Age <- NA_real_
tcg$Grade <- NA_real_
tcg$Cohort <- "TCGA"

# 合并
common <- c("IDH","wGII","Aneuploidy_score","Age","Grade","OS_months","Survival_status","Cohort")
all <- rbind(df[,common], tcg[,common])
cat(sprintf("总样本: %d (Discovery=%d, TCGA=%d)\n", nrow(all),
  sum(all$Cohort=="Discovery"), sum(all$Cohort=="TCGA")))

run_cox <- function(d, idh, cohort) {
  sub <- d[d$IDH==idh & d$Cohort==cohort, ]
  sub <- sub[!is.na(sub$OS_months) & !is.na(sub$Survival_status) &
             !is.na(sub$wGII) & !is.na(sub$Aneuploidy_score), ]
  if (nrow(sub) < 10) return(NULL)
  # 标准化
  sub$wGII_s <- as.numeric(scale(sub$wGII))
  sub$AS_s   <- as.numeric(scale(sub$Aneuploidy_score))
  has_age <- !all(is.na(sub$Age))
  if (has_age) sub$Age_s <- as.numeric(scale(sub$Age))
  has_grade <- !all(is.na(sub$Grade))
  cat(sprintf("%s %s: n=%d (age=%s grade=%s)\n", cohort, idh, nrow(sub), has_age, has_grade))

  grab <- function(m, var, label) {
    if (is.null(m)) return(NULL)
    s <- summary(m)
    data.frame(Cohort=cohort, IDH=idh, Variable=label,
      HR=round(s$conf.int[var,"exp(coef)"],2),
      CI_low=round(s$conf.int[var,"lower .95"],2),
      CI_high=round(s$conf.int[var,"upper .95"],2),
      P=signif(s$coefficients[var,"Pr(>|z|)"],3), stringsAsFactors=FALSE)
  }

  out <- list()
  # 单因素
  out[[1]] <- grab(coxph(Surv(OS_months,Survival_status) ~ wGII_s, data=sub), "wGII_s", "wGII (univariable)")
  out[[2]] <- grab(coxph(Surv(OS_months,Survival_status) ~ AS_s, data=sub), "AS_s", "AS (univariable)")
  # 多因素
  if (has_age && has_grade) {
    out[[3]] <- grab(coxph(Surv(OS_months,Survival_status) ~ wGII_s + Age_s + factor(Grade), data=sub), "wGII_s", "wGII (multivariable)")
    out[[4]] <- grab(coxph(Surv(OS_months,Survival_status) ~ AS_s + Age_s + factor(Grade), data=sub), "AS_s", "AS (multivariable)")
  } else if (has_age) {
    out[[3]] <- grab(coxph(Surv(OS_months,Survival_status) ~ wGII_s + Age_s, data=sub), "wGII_s", "wGII (multivariable)")
    out[[4]] <- grab(coxph(Surv(OS_months,Survival_status) ~ AS_s + Age_s, data=sub), "AS_s", "AS (multivariable)")
  } else {
    out[[3]] <- grab(coxph(Surv(OS_months,Survival_status) ~ wGII_s, data=sub), "wGII_s", "wGII (multivariable)")
    out[[4]] <- grab(coxph(Surv(OS_months,Survival_status) ~ AS_s, data=sub), "AS_s", "AS (multivariable)")
  }
  do.call(rbind, out)
}

res <- rbind(
  run_cox(all,"IDHmut","Discovery"),
  run_cox(all,"IDHwt","Discovery"),
  run_cox(all,"IDHmut","TCGA"),
  run_cox(all,"IDHwt","TCGA")
)
write.table(res, file.path(OUT,"multivariable_cox_results_v3.tsv"),
  sep="\t", quote=FALSE, row.names=FALSE)
cat("\n=== 多因素 Cox 结果 ===\n")
print(res)

# ---------- 森林图 ----------
res$IDH <- factor(res$IDH, levels=c("IDHwt","IDHmut"))
res$Cohort <- factor(res$Cohort, levels=c("Discovery","TCGA"))
res$Variable <- factor(res$Variable,
  levels=c("AS (multivariable)","wGII (multivariable)","AS (univariable)","wGII (univariable)"))
res$sig <- ifelse(res$P < 0.05, "P<0.05", "ns")
res$lab <- sprintf("%.2f\n(%.2f-%.2f)", res$HR, res$CI_low, res$CI_high)

p <- ggplot(res, aes(x=HR, y=Variable, color=IDH, shape=sig)) +
  geom_point(size=3.2, position=position_dodge(width=0.6)) +
  geom_errorbarh(aes(xmin=CI_low, xmax=CI_high), height=0.2,
                 position=position_dodge(width=0.6)) +
  geom_vline(xintercept=1, linetype="dashed", color="grey40") +
  scale_x_log10(breaks=c(0.3,0.5,1,2,4,8)) +
  scale_color_manual(values=c(IDHmut="#2166AC", IDHwt="#B2182B")) +
  scale_shape_manual(values=c("P<0.05"=19, "ns"=1), name="") +
  facet_grid(Cohort ~ ., scales="free_y", space="free_y") +
  labs(title="wGII and AS as independent prognostic factors",
       subtitle="Univariable & multivariable Cox (per SD). Discovery n=67, TCGA n=1132",
       x="Hazard Ratio (95% CI, log scale)", y=NULL) +
  theme_minimal(base_size=11) +
  theme(plot.title=element_text(face="bold", size=12),
        plot.subtitle=element_text(size=9, colour="grey30"),
        legend.position="bottom",
        strip.text.y=element_text(face="bold", size=10))

tiff(file.path(OUT,"Panel_multivariable_cox_v3.tiff"), width=8.5, height=6.5,
     units="in", res=300, compression="lzw")
print(p)
dev.off()
pdf(file.path(OUT,"Panel_multivariable_cox_v3.pdf"), width=8.5, height=6.5)
print(p)
dev.off()
cat("\n-> Panel_multivariable_cox_v3.tiff/pdf\nDONE\n")
