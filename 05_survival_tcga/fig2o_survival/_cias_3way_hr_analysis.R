suppressMessages({library(survival); library(GSVA)})
data_dir <- "D:/bioinfo数据分析/Aging cell/GliomaCINSene/Glioma_CIN_Senescence_Analysis/data/processed"
outdir   <- "D:/wisp-sci/foxp2-ntrk2-glioma-senescence/02_Manuscript_Planning/figs_CIAS"
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
set.seed(1)

cache <- file.path(outdir, "CIAS_scores_full.rds")
if (file.exists(cache)) {
  full <- readRDS(cache)
  cat("loaded full score cache:", nrow(full), "samples\n")
} else {
  expr <- readRDS(file.path(data_dir, "expression_matrix.rds"))
  gs   <- readRDS(file.path(data_dir, "gene_sets.rds"))
  clin <- readRDS(file.path(data_dir, "clinical_with_CSscores.rds"))
  idx <- match(colnames(expr), clin$sample_id); clin_m <- clin[idx, ]
  sets <- list(CIN70=unique(gs$CIN70), SenMayo=unique(gs$SenMayo))
  es <- gsva(ssgseaParam(expr, sets, alpha=0.25, normalize=TRUE, verbose=FALSE), verbose=FALSE)
  full <- data.frame(sample=colnames(expr),
                     os=as.numeric(clin_m$OS_months), st=as.numeric(clin_m$OS_status),
                     idh=as.character(clin_m$IDH_status),
                     age=suppressWarnings(as.numeric(clin_m$age)),
                     mgmt=as.character(clin_m$MGMT_status),
                     c70=as.numeric(es["CIN70",]), sen=as.numeric(es["SenMayo",]),
                     stringsAsFactors=FALSE)
  z <- function(x) as.numeric(scale(x))
  full$c70<-z(full$c70); full$sen<-z(full$sen); full$dual<-full$c70+full$sen
  full <- full[complete.cases(full[,c("os","st","c70","sen","dual")]) & full$os>0,]
  saveRDS(full, cache)
  cat("recomputed scores; full n =", nrow(full), "\n")
}

# split points = medians of the COMBINED cohort (established CIAS convention)
cuts <- sapply(c("c70","sen","dual"), function(k) median(full[[k]]))
cat("combined-cohort medians: c70=", sprintf("%.4f", cuts["c70"]),
    " sen=", sprintf("%.4f", cuts["sen"]), " dual=", sprintf("%.4f", cuts["dual"]), "\n")

WT <- full[!is.na(full$idh) & full$idh=="WT",]
cat("WT n =", nrow(WT), " events =", sum(WT$st==1), "\n")

# ---------- analysis ----------
scores <- c(c70="CIN70 signature", sen="SenMayo signature", dual="CIAS (z-CIN70 + z-SenMayo)")
one <- function(k, d, adj=FALSE){
  if(adj) d <- d[complete.cases(d[,c("os","st",k,"age","mgmt")]), ]
  else    d <- d[complete.cases(d[,c("os","st",k,"age")]), ]
  if(!adj) cx <- coxph(as.formula(paste0("Surv(os,st)~",k)), data=d)
  else     cx <- coxph(as.formula(paste0("Surv(os,st)~",k,"+age+mgmt")), data=d)
  s <- summary(cx); ci <- s$conf.int
  data.frame(hr=exp(coef(cx))[1], lo=ci[1,3], hi=ci[1,4], p=s$coefficients[1,5],
             n=nrow(d), ev=sum(d$st==1))
}
rows <- lapply(names(scores), function(k){
  dk <- WT; dk$grp <- ifelse(dk[[k]]>cuts[k],"High","Low")
  lr <- survdiff(Surv(os,st)~grp, data=dk); p_lr <- 1-pchisq(lr$chisq,1)
  u_full <- one(k, WT, adj=FALSE)                 # n=339 (age always present)
  cc285  <- WT[complete.cases(WT[,c("age","mgmt")]), ]
  u_cc   <- one(k, cc285, adj=FALSE)              # n=285, unadjusted (same patients as adj)
  a_cc   <- one(k, cc285, adj=TRUE)               # age+MGMT, n=285 (WHO2021: IDH-wt = GBM gr.4; no grade covariate)
  data.frame(score=k, name=unname(scores[k]),
             logrank_full=p_lr, high=sum(dk$grp=="High"), low=sum(dk$grp=="Low"),
             n_full=u_full$n,
             hr_uni_full=u_full$hr, lo_uni_full=u_full$lo, hi_uni_full=u_full$hi, p_uni_full=u_full$p,
             n_cc=u_cc$n,
             hr_uni_cc=u_cc$hr, lo_uni_cc=u_cc$lo, hi_uni_cc=u_cc$hi, p_uni_cc=u_cc$p,
             hr_adj= a_cc$hr, lo_adj= a_cc$lo, hi_adj= a_cc$hi, p_adj= a_cc$p)
})
R <- do.call(rbind, rows)
R$logrank_full <- signif(R$logrank_full,4)
R[,grep("^(p_|logrank)",names(R))] <- signif(R[,grep("^(p_|logrank)",names(R))],4)
R[,grep("^(hr_|lo_|hi_)",names(R))] <- round(R[,grep("^(hr_|lo_|hi_)",names(R))],3)
print(R, row.names=FALSE)
write.csv(R, file.path(outdir,"CIAS_3way_HR_table_WT.csv"), row.names=FALSE)
cat("\nCSV -> ", file.path(outdir,"CIAS_3way_HR_table_WT.csv"), "\n")

# keep objects for the forest step in same process
saveRDS(list(R=R, WT=WT, cuts=cuts), file.path(outdir,"_cias_hr_forest_input.rds"))
cat("done\n")
