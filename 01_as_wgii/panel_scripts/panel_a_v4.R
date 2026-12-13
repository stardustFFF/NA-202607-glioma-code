#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ggplot2); library(grid); library(gridExtra)})

pairs <- data.frame(
  Subtype = rep(c("AST-IDHmut","GBM-IDHwt","ODG-IDHmut"), each=2),
  Group = rep(c("High CIN","Low CIN"), 3),
  Case = c("RP069","RP079","RF418TH2","RF450TH2","RP066","RP091"),
  OS = c(15,43,21,60,3,52),
  Event = c(1,0,1,0,1,0),
  wGII = c(0.493,0.073,0.964,0.151,0.767,0.123),
  AS = c(35,2,23,6,39,2),
  Age = c(53,49,22,26,45,46),
  stringsAsFactors=FALSE)
pairs$Group <- factor(pairs$Group, levels=c("Low CIN","High CIN"))
pairs$Subtype <- factor(pairs$Subtype, levels=c("AST-IDHmut","GBM-IDHwt","ODG-IDHmut"))
col <- c("High CIN"="#D73027","Low CIN"="#2166AC")

mkbar <- function(y, ylab, title, lim=NULL) {
  p <- ggplot(pairs, aes(Subtype, y, fill=Group)) +
    geom_col(position=position_dodge(0.7), width=0.6) +
    scale_fill_manual(values=col, name="CIN group",
      labels=c("Low CIN","High CIN")) +
    labs(title=title, x=NULL, y=ylab) +
    theme_minimal(base_size=9) +
    theme(plot.title=element_text(face="bold",size=9.5,hjust=0.5),
          axis.text.x=element_text(size=7.5),
          axis.title.y=element_text(size=8.5),
          plot.margin=margin(4,6,4,6),
          legend.position="none")
  if(!is.null(lim)) p <- p + ylim(0, lim)
  p
}

p1 <- mkbar(pairs$wGII,"wGII","wGII",1.15)
p2 <- mkbar(pairs$AS,"Aneuploidy Score","AS",42)
p3 <- mkbar(pairs$OS,"OS (months)","Overall Survival",68) +
  geom_text(aes(label=Case), position=position_dodge(0.7),
            vjust=-0.5, size=2.6, fontface="bold") +
  geom_text(aes(label=ifelse(Event==1,"\u2020 died","alive")),
            position=position_dodge(0.7), vjust=1.6, size=2.2, colour="grey25")

# 独立图例 (绘制在右侧)
lg_df <- data.frame(x=c(1,2), y=c(1,1), g=factor(c("Low CIN","High CIN"), levels=c("Low CIN","High CIN")))
lg <- ggplot(lg_df, aes(x, y, fill=g)) +
  geom_point(size=5, shape=22) +
  scale_fill_manual(values=col, name="CIN group") +
  theme_void() +
  theme(legend.position="bottom",
        legend.title=element_text(size=8,face="bold"),
        legend.text=element_text(size=8))

mut_tab <- data.frame(
  Subtype = c("AST-IDHmut","GBM-IDHwt","ODG-IDHmut"),
  High = c("RP069 | TP53;ATRX;AHNAK2 | WGD(+) | 53y",
           "RF418TH2 | TP53;PDGFRA;AHNAK2 | WGD(+) | 22y",
           "RP066 | CIC | WGD(+) | 45y"),
  Low  = c("RP079 | TP53;ATRX;AHNAK2 | WGD(-) | 49y",
           "RF450TH2 | TP53;ATRX;AHNAK2 | WGD(-) | 26y",
           "RP091 | CIC;FUBP1;PIK3CA | WGD(-) | 46y"),
  stringsAsFactors=FALSE)
colnames(mut_tab) <- c("Subtype","High-CIN case | mutations | WGD | age","Low-CIN case | mutations | WGD | age")
tg <- tableGrob(mut_tab, rows=NULL,
                theme=ttheme_minimal(base_size=7.5,
                  core=list(fg_params=list(hjust=0,x=0.03)),
                  colhead=list(fg_params=list(fontface="bold",hjust=0,x=0.03))))

g1 <- ggplotGrob(p1); g2 <- ggplotGrob(p2); g3 <- ggplotGrob(p3); gl <- ggplotGrob(lg)
lay <- rbind(c(1,2,3), c(4,4,4))
body <- arrangeGrob(g1,g2,g3,tg, layout_matrix=lay, heights=c(2.3,1))
fig <- arrangeGrob(body, gl, nrow=2, heights=c(9.5,0.5))

out <- "/home/user/WGS/results"
tiff(file.path(out,"panel_a_v4.tiff"), width=7.07, height=2.4, units="in",
     res=300, compression="lzw")
grid.draw(fig)
dev.off()
png(file.path(out,"panel_a_v4.png"), width=7.07, height=2.4, units="in", res=300)
grid.draw(fig)
dev.off()
cat("Panel a v4 saved\n")
