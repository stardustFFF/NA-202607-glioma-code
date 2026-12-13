########   细胞比例可视化-    --
library(ggplot2)
library(stringr)
library(Seurat)
library(dplyr)
library(ggplot2)
library(copykat)
library(tibble)
library(scales)
library(pheatmap)

named_colors_1 <- c(
  "0" = "#a6cee3", "1" = "#1f78b4", "2" = "#b2df8a",
  "3" = "#e31a1c", "4" = "#fb9a99", "5" = "#33a02c",
  "6" = "#fdbf6f", "7" = "#ff7f00", "8" = "#cab2d6", "9" = "#6a3d9a" )

All251_harmony0.6 <- readRDS("resource/All251_harmony0.6.rds")

##----按样本进行统计--
cellnum <- table(All251_harmony0.6$group,All251_harmony0.6$seurat_clusters)
cell.prop<-as.data.frame(prop.table(cellnum))
colnames(cell.prop)<-c("group","Cluster","Proportion")
cell.prop$group <- factor(cell.prop$group, levels = c("U251","A251", "A251T","A251Tr","A251R","A251Rr"))



p.bar <- ggplot(cell.prop,aes(group,Proportion,fill=Cluster))+
  geom_bar(stat="identity",position="fill")+
  scale_fill_manual(values=named_colors_1)+#自定义fill的颜色
  ggtitle("cell portation")+
  theme_bw()+
  theme(axis.ticks.length=unit(0.5,'cm'))+
  guides(fill=guide_legend(title=NULL))
p.bar

ggsave(p.bar,file="outputs/res0.6/cell_proportion_sample.pdf",width=12,height=6,dpi = 300)
#-----按time统计
cellnum <- table(All251_harmony0.6$time,All251_harmony0.6$seurat_clusters)
cell.prop<-as.data.frame(prop.table(cellnum))
colnames(cell.prop)<-c("time","Cluster","Proportion")
cell.prop$time <- factor(cell.prop$time, levels = c("WT","CIN","Treat","Relapse"))

p.bar <- ggplot(cell.prop,aes(time,Proportion,fill=Cluster))+
  geom_bar(stat="identity",position="fill")+
  scale_fill_manual(values=named_colors_1)+#自定义fill的颜色
  ggtitle("cell portation")+
  theme_bw()+
  theme(axis.ticks.length=unit(0.5,'cm'))+
  guides(fill=guide_legend(title=NULL))
p.bar

####----------折线图--
p.line <- ggplot(cell.prop, aes(time, Proportion, color = Cluster, group = Cluster )) +
  geom_line(position = "identity",linewidth = 1) +
  geom_point() +
  scale_color_manual(values = named_colors_1) + # 自定义 color 的颜色
  ggtitle("cell proportion") +
  theme_bw() +
  theme(axis.ticks.length = unit(0.5, 'cm')) +
  guides(color = guide_legend(title = NULL))
p.line

ggsave(p.bar|p.line,file="outputs/res0.4/cell_proportion_1.pdf",width=12,height=6,dpi = 300)


#    并没有直接画甜甜圈图的R包，所以在饼图源代码的基础上改改     ---
doughnut <- function (x, labels = names(x), edges = 200, outer.radius = 0.8,
                      inner.radius=0.6, clockwise = FALSE,
                      init.angle = if (clockwise) 90 else 0, density = NULL,
                      angle = 45, col = NULL, border = FALSE, lty = NULL,
                      main = NULL, ...)
{
  if (!is.numeric(x) || any(is.na(x) | x < 0))
    stop("'x' values must be positive.")
  if (is.null(labels))
    labels <- as.character(seq_along(x))
  else labels <- as.graphicsAnnot(labels)
  x <- c(0, cumsum(x)/sum(x))
  dx <- diff(x)
  nx <- length(dx)
  plot.new()
  pin <- par("pin")
  xlim <- ylim <- c(-1, 1)
  if (pin[1L] > pin[2L])
    xlim <- (pin[1L]/pin[2L]) * xlim
  else ylim <- (pin[2L]/pin[1L]) * ylim
  plot.window(xlim, ylim, "", asp = 1)
  if (is.null(col))
    col <- if (is.null(density))
      palette()
  else par("fg")
  col <- rep(col, length.out = nx)
  border <- rep(border, length.out = nx)
  lty <- rep(lty, length.out = nx)
  angle <- rep(angle, length.out = nx)
  density <- rep(density, length.out = nx)
  twopi <- if (clockwise)
    -2 * pi
  else 2 * pi
  t2xy <- function(t, radius) {
    t2p <- twopi * t + init.angle * pi/180
    list(x = radius * cos(t2p),
         y = radius * sin(t2p))
  }
  for (i in 1L:nx) {
    n <- max(2, floor(edges * dx[i]))
    P <- t2xy(seq.int(x[i], x[i + 1], length.out = n),
              outer.radius)
    polygon(c(P$x, 0), c(P$y, 0), density = density[i],
            angle = angle[i], border = border[i],
            col = col[i], lty = lty[i])
    Pout <- t2xy(mean(x[i + 0:1]), outer.radius)
    lab <- as.character(labels[i])
    if (!is.na(lab) && nzchar(lab)) {
      lines(c(1, 1.05) * Pout$x, c(1, 1.05) * Pout$y)
      text(1.1 * Pout$x, 1.1 * Pout$y, labels[i],
           xpd = TRUE, adj = ifelse(Pout$x < 0, 1, 0),
           ...)
    }      
    Pin <- t2xy(seq.int(0, 1, length.out = n*nx),
                inner.radius)
    polygon(Pin$x, Pin$y, density = density[i],
            angle = angle[i], border = border[i],
            col = "white", lty = lty[i])
  }
  
  title(main = main, ...)
  invisible(NULL)
}

# 绘图
df <- table(All251_harmony0.6$seurat_clusters) %>% as.data.frame()
labs <- paste0(df$Var1," (", round(df$Freq/sum(df$Freq)*100,2), "%)")

p.circle <- doughnut(
  df$Freq,
  labels=labs, 
  init.angle=90,     # 设置初始角度
  col = named_colors , # 设置颜色 
  border="white",    # 边框颜色 
  inner.radius= 0.4,# 内环大小
  cex = 0.5)           # 字体大小
## Warning in rep(lty, length.out = nx): 'x' is NULL so the result will be NULL
## Warning in rep(density, length.out = nx): 'x' is NULL so the result will be NULL







