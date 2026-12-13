## ============================================================
## S23 revised — IDHwt GBM, SenMayo
##   S23a : KM median split with 95% CI band + number-at-risk (x-axis aligned)
##   S23b : (A) forest 5 models   (B) quartile dose-response
## TERTILES REMOVED
## ============================================================
suppressMessages({library(survival)})
OUT <- "D:/wisp-sci/foxp2-ntrk2-glioma-senescence/02_Manuscript_Planning/figs_CIAS"
say <- function(...) cat(paste0(..., collapse=""), "\n")
L <- readRDS(file.path(OUT,"_s23_idhwt.rds")); d <- L$d; F <- L$F; T4 <- L$T4
if (.Platform$OS.type=="windows") try(windowsFonts(Arial = windowsFont("Arial")), silent=TRUE)
FONT_SYS <- "Arial"; FONT_R <- if ("Arial" %in% names(windowsFonts())) "Arial" else "sans"
dev_open <- function(f,w,h){ if (capabilities("cairo")) cairo_pdf(f,width=w,height=h,family=FONT_SYS)
  else pdf(f,width=w,height=h,family="Helvetica") }
png_open <- function(f,w,h){ if (capabilities("cairo")) png(f,width=w,height=h,units="in",res=300,family=FONT_SYS,type="cairo")
  else png(f,width=w,height=h,units="in",res=300,family=FONT_R,type="windows") }
st  <- function(p) if (p<0.01) "**" else if (p<0.05) "*" else "ns"
PAL <- list(ink="#1F2C38", soft="#77838F", grid="#E6EBEF", hi="#A81E3C", lo="#7FB2E5")
C2  <- c(Low=PAL$lo, High=PAL$hi)
QCOL<- c("#7FB2E5","#8FC0A9","#F0A63A","#A81E3C")

XM <- ceiling(max(d$os, na.rm=TRUE)/25)*25
TT <- seq(0, XM, by=50)
say("x max = ", max(d$os, na.rm=TRUE), " -> XM = ", XM, " ; ticks = ", paste(TT, collapse=","))

## ---- KM with 95% CI shaded band, plus aligned risk table ----
band <- function(sf, k, col, alpha=0.16){
  ends <- cumsum(sf$strata); starts <- c(1, head(ends,-1)+1)
  i <- starts[k]:ends[k]
  polygon(c(sf$time[i], rev(sf$time[i])), c(sf$upper[i], rev(sf$lower[i])),
          col=adjustcolor(col, alpha.f=alpha), border=NA) }

kmfig <- function(){
  close.screen(all.screens=TRUE)
  split.screen(rbind(c(0.0,1.0,0.285,1.0), c(0.0,1.0,0.0,0.275)))
  sf2 <- survfit(Surv(os,st) ~ g2, data=d, conf.type="log-log")
  ## ===== upper: KM =====
  screen(1); par(mar=c(0.9,5.6,3.9,1.4), family=FONT_R)
  plot(NA, xlim=c(0,XM), ylim=c(0,1), axes=FALSE, xlab="", ylab="Overall survival probability",
       cex.lab=0.98)
  band(sf2, 1, PAL$lo); band(sf2, 2, PAL$hi)
  ends <- cumsum(sf2$strata); starts <- c(1, head(ends,-1)+1)
  for (k in 1:2){ i <- starts[k]:ends[k]
    lines(sf2$time[i], sf2$surv[i], col=c(PAL$lo,PAL$hi)[k], lwd=2.9)
    points(sf2$time[i][sf2$n.censor[i]>0], sf2$surv[i][sf2$n.censor[i]>0],
           pch=3, cex=0.42, col=c(PAL$lo,PAL$hi)[k]) }
  axis(2, las=1, cex.axis=0.86, col.axis=PAL$soft, tcl=-0.22)
  mtext("A   GBM, IDH-wildtype  \u2014  SenMayo median split", side=3, line=1.75, adj=-0.05, cex=1.00, font=2, col=PAL$ink)
  mtext("shaded areas = 95% CI (log-log)", side=3, line=0.85, adj=-0.05, cex=0.72, col=PAL$soft, font=3)
  legend("bottomleft", bty="n", cex=0.76, seg.len=1.25, lwd=2.9, col=c(PAL$hi,PAL$lo),
         bg="white", box.col=NA, inset=c(0.012,0.012),
         legend=c(sprintf("High   n = %d,  %d events", sum(d$g2=="High"), sum(d$st[d$g2=="High"])),
                  sprintf("Low    n = %d,  %d events", sum(d$g2=="Low"),  sum(d$st[d$g2=="Low"]))))
  i <- which(F$lab == "Median split, high vs low")
  text(XM*0.985, 0.975, sprintf("HR = %.2f  (%.2f\u2013%.2f)", F$hr[i], F$lo[i], F$hi[i]),
       adj=1, cex=0.86, font=2, col=PAL$hi)
  text(XM*0.985, 0.905, sprintf("log-rank P = %.4f", L$lr2), adj=1, cex=0.86, col=PAL$ink)
  text(XM*0.985, 0.835, sprintf("median split of SenMayo   (cut-off %.3f)", median(d$sen)),
       adj=1, cex=0.72, col=PAL$soft, font=3)
  ## ===== lower: number at risk (same left/right margins => x aligned) =====
  screen(2); par(mar=c(3.7,5.6,0.2,1.4), family=FONT_R)
  plot.new(); plot.window(xlim=c(0,XM), ylim=c(0,3))
  text(0, 2.86, "Number at risk", adj=0, cex=0.80, font=2, col=PAL$ink)
  for (g in c("High","Low")){ yy <- if (g=="High") 2.02 else 1.20
    mtext(g, side=2, at=yy, las=1, line=0.7, cex=0.80, font=2, col=C2[g])
    at <- sapply(TT, function(t) sum(d$os >= t & d$g2==g))
    for (q in seq_along(TT)) text(TT[q], yy, at[q], adj=0.5, cex=0.80, col=C2[g]) }
  axis(1, at=TT, labels=TT, cex.axis=0.84, tcl=-0.22, padj=0.5, col.axis=PAL$soft)
  mtext("Months since diagnosis", side=1, line=2.35, cex=0.90, col=PAL$ink)
  close.screen(all.screens=TRUE)
}
## S23a is produced by _s23a_ggsurvplot.R (ggplot reference style) -- never overwrite it here.
## (S23a .png likewise handled by _s23a_ggsurvplot.R)
say("(S23a skipped - see _s23a_ggsurvplot.R)")

## ===================== S23b : forest + quartile dose-response =====================
f2 <- function(){
  close.screen(all.screens=TRUE)
  split.screen(rbind(c(0.000,0.620,0.000,1.000), c(0.670,1.000,0.000,1.000)))
  ## ---- A forest ----
  screen(1); par(mar=c(5.2,9.6,3.9,1.0), family=FONT_R)
  N <- nrow(F); ys <- rev(seq_len(N))
  Lx <- log(0.70); Hx <- log(13)
  plot(NA, xlim=c(Lx,Hx), ylim=c(0.35, N+1.55), axes=FALSE, ann=FALSE)
  abline(v=0, lty=2, col="#B9C2CB")
  axis(1, at=log(c(0.7,1,1.5,2,3)), labels=c(0.7,1,1.5,2,3),
       cex.axis=0.85, tcl=-0.22, padj=0.5, col.axis=PAL$soft)
  mtext("Hazard ratio (95% CI)", side=1, line=2.5, cex=0.88, col=PAL$ink)
  mtext("A   SenMayo and survival in IDH-wildtype GBM", side=3, line=1.85, adj=-0.30, cex=0.98, font=2, col=PAL$ink)
  mtext(sprintf("n = %d,  %d events      adjusted n = %d", nrow(d), sum(d$st==1), L$adj_n),
        side=3, line=0.90, adj=-0.30, cex=0.74, col=PAL$soft)
  for (i in seq_len(N)){
    y <- ys[i]; cc <- PAL$hi; sig <- F$p[i] < 0.05
    segments(log(F$lo[i]), y, log(F$hi[i]), y, col=cc, lwd=2.6)
    points(log(F$hr[i]), y, pch=18, cex=1.65, col=cc)
    mtext(F$lab[i], side=2, at=y, las=1, line=0.7, cex=0.79, adj=1, col=if (sig) cc else PAL$soft)
    text(log(1.95), y, sprintf("%.2f (%.2f\u2013%.2f)", F$hr[i], F$lo[i], F$hi[i]),
         adj=0, cex=0.74, col=if (sig) cc else PAL$soft)
    text(Hx, y, sprintf("P = %.4g  %s", F$p[i], st(F$p[i])), adj=1, cex=0.74,
         col=if (sig) cc else PAL$soft) }
  mtext("* P<0.05      ** P<0.01      ns = not significant", side=1, line=3.65, cex=0.69, col=PAL$soft, adj=0)

  ## ---- B quartile dose-response ----
  screen(2); par(mar=c(5.4,4.6,3.9,4.6), family=FONT_R)
  plot(NA, xlim=c(0.30,15.6), ylim=c(0.30,3.4), log="y", axes=FALSE, ann=FALSE)
  abline(h=1, lty=3, col="#C9D1D9")
  axis(2, at=c(0.7,1,1.5,2,3), labels=c(0.7,1,1.5,2,3), las=1,
       cex.axis=0.84, tcl=-0.22, col.axis=PAL$soft)
  mtext("Hazard ratio (95% CI)", side=2, line=3.0, cex=0.88, col=PAL$ink)
  mtext("B   Quartile dose\u2013response", side=3, line=1.85, adj=-0.10, cex=0.98, font=2, col=PAL$ink)
  LBLX <- 15.5
  for (j in 1:4){ xj <- 0.95 + (j-1)*2.05
    segments(xj, T4$lo2[j], xj, T4$hi2[j], col=QCOL[j], lwd=2.8)
    points(xj, T4$HR[j], pch=18, cex=1.8, col=QCOL[j])
    text(xj, 2.55, T4$g[j], cex=0.72, font=2, col=QCOL[j])
    text(xj, 0.375, T4$n[j], cex=0.64, col=PAL$soft)
    text(xj, 0.285, sprintf("%.1f", T4$med[j]), cex=0.68, col=QCOL[j], font=2)
    if (j>1) text(xj, if (j %% 2 == 0) 3.15 else 2.88, sprintf("%.3g", T4$P[j]), cex=0.64, col=PAL$soft) }
  text(LBLX, 2.55,  "group",     adj=1, cex=0.66, col=PAL$soft)
  text(LBLX, 3.00,  "P vs Q1",   adj=1, cex=0.66, col=PAL$soft)
  text(LBLX, 0.375, "n",         adj=1, cex=0.66, col=PAL$soft)
  text(LBLX, 0.285, "median OS", adj=1, cex=0.66, col=PAL$soft)
  mtext(sprintf("quartile trend   HR = %.2f (%.2f\u2013%.2f),   P = %.4f",
        F$hr[3], F$lo[3], F$hi[3], F$p[3]), side=1, line=3.1, cex=0.72, col=PAL$hi, font=2)
  mtext("median OS (months) shown in the row above", side=1, line=4.2, cex=0.68, col=PAL$soft)
  close.screen(all.screens=TRUE)
}
dev_open(file.path(OUT,"S23b_IDHwt_SenMayo_forest.pdf"), 12.6, 5.8); f2(); dev.off()
png_open(file.path(OUT,"S23b_IDHwt_SenMayo_forest.png"), 12.6, 5.8); f2(); dev.off()
say("saved S23b"); say("DONE")
