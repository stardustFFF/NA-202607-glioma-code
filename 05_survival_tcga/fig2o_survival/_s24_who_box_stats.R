
suppressMessages(library(survival))
OUT <- "D:/wisp-sci/foxp2-ntrk2-glioma-senescence/02_Manuscript_Planning/figs_CIAS"
D <- readRDS(file.path(OUT,"_who2021_frame.rds"))
say <- function(...) cat(paste0(..., collapse=""), "\n")
say("total rows: ", nrow(D))
say("who2021 NA: ", sum(is.na(D$who2021)))
say("sen NA    : ", sum(is.na(D$sen)))
ok <- !is.na(D$who2021) & !is.na(D$sen)
X <- D[ok, ]
say("analysis set (who2021 + sen): ", nrow(X))
say(""); say("=== n per WHO2021 type ==="); print(table(X$who2021))
say(""); say("=== SenMayo summary per type ===")
for (g in c("IDHwt","IDHmut-non-codel","IDHmut-codel")) {
  v <- X$sen[X$who2021==g]
  say(sprintf("  %-18s n=%3d  median=%7.4f  IQR=%.4f..%.4f  mean=%7.4f  range=%.3f..%.3f",
      g, length(v), median(v), quantile(v,.25), quantile(v,.75), mean(v), min(v), max(v))) }
say(""); say("=== Kruskal-Wallis ===")
k <- kruskal.test(sen ~ factor(who2021), data=X); print(k)
say(""); say("=== pairwise Wilcoxon (BH) ===")
p <- pairwise.wilcox.test(X$sen, factor(X$who2021), p.adjust.method="BH", exact=FALSE)
print(p)
say(""); say("=== pairwise Spearman rho vs ordinal tumour aggressiveness (optional) ===")
say("effect sizes (median difference):")
mm <- tapply(X$sen, X$who2021, median)
say(sprintf("  IDHwt - Astro    = %+.4f", mm["IDHwt"]-mm["IDHmut-non-codel"]))
say(sprintf("  IDHwt - Oligo    = %+.4f", mm["IDHwt"]-mm["IDHmut-codel"]))
say(sprintf("  Astro - Oligo    = %+.4f", mm["IDHmut-non-codel"]-mm["IDHmut-codel"]))
saveRDS(X, file.path(OUT,"_s24_who_box.rds"))
say(""); say("DONE")
