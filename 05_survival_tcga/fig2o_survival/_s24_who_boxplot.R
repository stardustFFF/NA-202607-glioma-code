## ============================================================
## S24 | SenMayo score across WHO 2021 glioma types
##   boxplot + jittered cells, pairwise significance brackets
## palette: same subtype colours as S22
##   GBM IDHwt #A81E3C | Astrocytoma IDHmut #3E7CB1 | Oligodendroglioma #2E8B72
## ============================================================
suppressMessages({library(ggplot2); library(ggsignif); library(dplyr)})
OUT <- "D:/wisp-sci/foxp2-ntrk2-glioma-senescence/02_Manuscript_Planning/figs_CIAS"
if (.Platform$OS.type=="windows") try(windowsFonts(Arial = windowsFont("Arial")), silent=TRUE)
FAM <- if ("Arial" %in% names(windowsFonts())) "Arial" else "sans"

X <- readRDS(file.path(OUT,"_s24_who_box.rds"))
LV <- c("IDHwt","IDHmut-non-codel","IDHmut-codel")
LB <- c("GBM\nIDH-wildtype",
        "Astrocytoma\nIDH-mutant",
        "Oligodendroglioma\nIDH-mut, 1p/19q-codel")
COL_BY_TYPE <- c("IDHwt"="#A81E3C", "IDHmut-non-codel"="#3E7CB1", "IDHmut-codel"="#2E8B72")

d <- X %>% filter(who2021 %in% LV) %>%
  mutate(grp = factor(who2021, levels=LV, labels=LB))
## colour scale must be keyed by the DISPLAY labels actually present in `grp`
COL <- setNames(COL_BY_TYPE[LV], LB)
n_by <- as.integer(table(factor(X$who2021, levels=LV)))
med  <- tapply(X$sen, factor(X$who2021, levels=LV), median)

## ---- pairwise P (BH) for the brackets ----
pw <- pairwise.wilcox.test(X$sen, factor(X$who2021, levels=LV),
                           p.adjust.method="BH", exact=FALSE)$p.value
fmtp <- function(p) if (p < 2.2e-16) "P < 2.2e-16" else sprintf("P = %.3g", p)
brk <- list(
  list(x=c(1,2), y=3.95, lab=fmtp(pw["IDHmut-non-codel","IDHwt"])),
  list(x=c(2,3), y=3.45, lab=fmtp(pw["IDHmut-codel","IDHmut-non-codel"])),
  list(x=c(1,3), y=4.45, lab=fmtp(pw["IDHmut-codel","IDHwt"])))

kw <- kruskal.test(sen ~ factor(who2021, levels=LV), data=X)

set.seed(1)
p <- ggplot(d, aes(x=grp, y=sen, fill=grp, colour=grp)) +
  ## jittered cells behind the boxes
  geom_jitter(width=0.22, height=0, size=0.55, alpha=0.30, stroke=0) +
  ## boxplot
  geom_boxplot(width=0.52, outlier.shape=NA, alpha=0.75,
               colour="grey20", linewidth=0.55, median.linewidth=2.2) +
  ## median value printed above each box
  stat_summary(fun=median, geom="text", aes(label=sprintf("%.2f", after_stat(y))),
               vjust=-0.55, size=2.9, family=FAM, colour="grey20") +
  ## zero reference
  geom_hline(yintercept=0, linetype=3, colour="grey70", linewidth=0.4) +
  scale_fill_manual(values=COL, guide="none") +
  scale_colour_manual(values=COL, guide="none") +
  scale_y_continuous(limits=c(-2.9, 5.35), breaks=seq(-2,4,1)) +
  labs(x=NULL, y="SenMayo score", tag="A") +
  annotate("text", x=1:3, y=-2.62, label=sprintf("n = %d", n_by),
           size=2.9, family=FAM, colour="grey35") +
  annotate("text", x=1.5, y=5.20, label=sprintf("Kruskal\u2013Wallis %s", fmtp(kw$p.value)),
           size=3.1, family=FAM, colour="grey15") +
  theme_classic(base_size=11, base_family=FAM) +
  theme(
    axis.text.x  = element_text(size=10, colour="grey15", lineheight=1.15),
    axis.text.y  = element_text(size=9.5, colour="grey30"),
    axis.title.y = element_text(size=11.5, colour="grey10", margin=margin(r=6)),
    axis.line    = element_line(colour="grey25", linewidth=0.5),
    axis.ticks   = element_line(colour="grey25", linewidth=0.5),
    plot.tag     = element_text(size=13, face="bold", family=FAM, colour="grey10"),
    plot.margin  = margin(8, 12, 6, 8))

for (b in brk)
  p <- p + geom_signif(xmin=b$x[1], xmax=b$x[2], y_position=b$y, annotations=b$lab,
                       tip_length=0.012, textsize=2.85, vjust=0.42,
                       colour="grey30", size=0.4, family=FAM)

ggsave(file.path(OUT,"S24_SenMayo_WHO2021_boxplot.pdf"), p,
       width=5.3, height=4.9, device=cairo_pdf)
ggsave(file.path(OUT,"S24_SenMayo_WHO2021_boxplot.png"), p,
       width=5.3, height=4.9, dpi=300, bg="white")
cat("saved S24\n")
cat(sprintf("KW P = %.4g\n", kw$p.value))
print(pw)
