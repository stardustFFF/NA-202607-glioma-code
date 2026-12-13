

rm(list = ls());
gc()




if(!require(multtest))BiocManager::install("multtest")
library(ggplot2)
if(!require(Seurat))install.packages("Seurat",lib = "~/rpackage/Seurat/")
if(!require(dplyr))install.packages("dplyr")
if(!require(patchwork))install.packages("patchwork")
if(!require(R.utils))install.packages("R.utils")
library(export)

#' 一键完成test 数据读取 + 基础质控 + 标准化 + PCA
#'
#' @param dir           10X filtered_feature_bc_matrix 所在文件夹路径
#' @param nfeature.low  下限，默认 200
#' @param nfeature.high 上限，默认 2500
#' @param per.mt    线粒体比例上限，默认 5
#' @param npcs          PCA 维数，默认 50
#' @param verbose       是否打印进度，默认 TRUE
#' @return              一个已完成 PCA 的 Seurat 对象，@images 元素保存质控图
#' # 查看保存的图
# ~@images$QC_vln
# ~@images$QC_scatter
# ~@images$QC_varfeat


####创建可供harmony合并的seurat对象--------

createHarmonySeurat <- function(dir,
                                project="project",
                                nfeature.low  = -Inf,
                                nfeature.high = Inf,
                                pattern = "^MT-",
                                per.mt    = Inf,
                                npcs          = 50,
                                verbose       = TRUE) {
  if(!require(multtest))BiocManager::install("multtest")
  if(!require(Seurat))install.packages("Seurat")
  if(!require(dplyr))install.packages("dplyr")
  if(!require(patchwork))install.packages("patchwork")
  if(!require(R.utils))install.packages("R.utils")
  
  if(verbose) message("[1] Reading 10X data ...")
  test.data <- Read10X(data.dir = dir)
  
  if(verbose) message("[2] Creating Seurat object ...")
  test <- CreateSeuratObject(counts =test.data, project = project)
  
  if(verbose) message("[3] %MT calculation ...")
  
  test[["percent.mt"]] <- PercentageFeatureSet(test, pattern = pattern)
  test<- test[, !is.na(test$percent.mt)]
  
  if(verbose) message("[4] QC plots ...")
  vp1 <- VlnPlot(test, features = "nFeature_RNA")
  vp2 <- VlnPlot(test, features = "nCount_RNA")
  vp3 <- VlnPlot(test, features = "percent.mt")
  vp <- (vp1 | vp2 | vp3)
  library(export)
 ggsave( vp,file=(paste0("outputs/QCplot/",project,"QCplot.tiff")),
         width = 2281 ,height = 1968 ,units =  "px",dpi = 300)
  
  if(verbose) message("[5] Cell filtering ...")
  test <- subset(test,
                 subset = nFeature_RNA > nfeature.low &
                   nFeature_RNA < nfeature.high &
                   percent.mt < per.mt)
  
  if(verbose) message("[6] Log-normalize ...")
  test <- NormalizeData(test, normalization.method = "LogNormalize", scale.factor = 10000)
  
  if(verbose) message("[7] Find variable features ...")
  test <- FindVariableFeatures(test, selection.method = "vst", nfeatures = 2000)
  vfp <- VariableFeaturePlot(test)
  top10 <- head(VariableFeatures(test), 10)
  vfp.l <- LabelPoints(plot = vfp, points = top10, repel = TRUE)
  
  if(verbose) message("[8] ScaleData (all genes) + PCA ...")
  test <- ScaleData(test, features = rownames(test))
  test <- RunPCA(test, npcs = npcs, verbose = verbose)
  #  
  #  # 把质控图打包到对象里，方便回头查看
  # test@images[["QC_vln"]]      <- vp
  # test@images[["QC_scatter"]]  <- qp
  # test@images[["QC_varfeat"]]  <- vfp.l
  
  if(verbose) message("[9] Done! Final dims: ", ncol(test), " cells × ", nrow(test), " genes.")
  return(test)
}


####数据读入----------- -------------


U251 <- createHarmonySeurat(dir ="rawdata/2.Summary/u251_WT/filtered_feature_bc_matrix/",
                            project="U251",
                            npcs      = 50,
                            verbose       = TRUE)
A251 <- createHarmonySeurat(dir ="rawdata/2.Summary/A251/filtered_feature_bc_matrix/",
                            project="A251",
                            npcs      = 50,
                            verbose       = TRUE)
A251T <- createHarmonySeurat(dir ="rawdata/2.Summary/A251_T/filtered_feature_bc_matrix/",
                             project="A251T",
                             npcs      = 50,
                             verbose       = TRUE)

A251R <- createHarmonySeurat(dir ="rawdata/2.Summary/A251_R/filtered_feature_bc_matrix/",
                             project="A251R",
                             npcs      = 50,
                             verbose       = TRUE)
A251Tr <- createHarmonySeurat(dir ="rawdata/2.Summary/A251_Tr/filtered_feature_bc_matrix/",
                              project="A251Tr",
                              npcs      = 50,
                              verbose       = TRUE)
A251Rr <- createHarmonySeurat(dir ="rawdata/2.Summary/A251_Rr/filtered_feature_bc_matrix/",
                              project="A251Rr",
                              npcs      = 50,
                              verbose       = TRUE)
# 1. 把对象名做成向量
obj.names <- c("U251","A251","A251T","A251R","A251Tr","A251Rr")

# 2. 批量保存（文件名与对象名一致）
lapply(obj.names, function(nm) {
  obj <- get(nm)  # 从环境中取出对象
  saveRDS(obj, file = paste0("resource/",nm, ".rds"))
  message(nm, " saved.")
})




###########分别检查分群检查并保存数据————————####
# A251 <- A251 %>% FindNeighbors(dims = 1:20) %>% 
#       FindClusters( resolution = 0.5) %>% identity()
# 
# A251 <- RunUMAP(A251, dims = 1:30)
# umap1<-DimPlot(A251,reduction = "umap",group.by ="orig.ident",pt.size=1.2,label = TRUE)#group.by是选择是否依据测序样本进行分类
# umap2<-DimPlot(A251,reduction = "umap",pt.size=1.2,label = TRUE)
# plot(umap2)

run_clustering_umap_pipeline <- function(seurat_obj, 
                                         resolution = 0.5,
                                         neighbors_dims = 1:20,
                                         umap_dims = 1:30,
                                         pt.size = 1.2) {
  # 检查输入是否为Seurat对象
  if (!inherits(seurat_obj, "Seurat")) {
    stop("Error: Input must be a Seurat object")
  }
  
  # 执行聚类和UMAP分析
  seurat_obj <- seurat_obj %>%
    FindNeighbors(dims = neighbors_dims) %>%
    FindClusters(resolution = resolution) %>%
    RunUMAP(dims = umap_dims) %>%
    identity()
  object_name <- seurat_obj@project.name
  # 生成UMAP图（按样本）
  umap_by_sample <- DimPlot(seurat_obj,
                            reduction = "umap",
                            group.by = "orig.ident",
                            pt.size = pt.size,
                            label = TRUE) +
    ggplot2::ggtitle("UMAP colored by sample")
  # 生成UMAP图（按cluster）
  umap_by_cluster <- DimPlot(seurat_obj,
                             reduction = "umap",
                             pt.size = pt.size,
                             label = TRUE) +
    ggplot2::ggtitle("UMAP colored by cluster")
plot(umap_by_sample + umap_by_cluster)
  library(export)
  graph2tif(file=(paste0("outputs/UMAP/",object_name,"UMAP.tif")))
  # 返回结果列表
  return(list(
    seurat_obj = seurat_obj,
    umap_by_sample = umap_by_sample,
    umap_by_cluster = umap_by_cluster
  ))
}

# U251T <-  readRDS("~/smzy_cell_scRNA/resource/U251.rds")
# A251 <-  readRDS("~/smzy_cell_scRNA/resource/A251.rds")
# A251T <-  readRDS("~/smzy_cell_scRNA/resource/A251T.rds")
# A251R <-  readRDS("~/smzy_cell_scRNA/resource/A251R.rds")
# A251Tr <- readRDS("~/smzy_cell_scRNA/resource/A251Tr.rds")
# A251Rr <- readRDS("~/smzy_cell_scRNA/resource/A251Rr.rds")
result_U251 <- run_clustering_umap_pipeline(U251, resolution = 0.5)
result_A251 <- run_clustering_umap_pipeline(A251, resolution = 0.5)
result_A251T <- run_clustering_umap_pipeline(A251T, resolution = 0.5)
result_A251R <- run_clustering_umap_pipeline(A251R, resolution = 0.5)
result_A251Tr <- run_clustering_umap_pipeline(A251Tr, resolution = 0.5)
result_A251Rr <- run_clustering_umap_pipeline(A251Rr, resolution = 0.5)

####Result_SeuratObj为做完UMAP cluster，可以进行单独的下游分析
####SeuratObj为RunPCA之后为harmony准备的
# 
# # 1. 把对象名做成向量
# result.names <- c("result_U251","result_A251","result_A251T",
#                "result_A251R","result_A251Tr","result_A251Rr")
# 
# # 2. 批量保存（文件名与对象名一致）
# lapply(result.names, function(nm) {
#   result <- get(nm)  # 从环境中取出对象
#   message(nm, " saving.")
#   saveRDS(result, file = paste0("resource/",nm, ".rds"))
#   message(nm, " saved.")
# })



####合并数据用于harmony去批次——————####
rm(list = ls());
gc()

# U251 <-  readRDS("~/smzy_cell_scRNA/resource/U251.rds")
# A251 <-  readRDS("~/smzy_cell_scRNA/resource/A251.rds")
# A251T <-  readRDS("~/smzy_cell_scRNA/resource/A251T.rds")
# A251R <-  readRDS("~/smzy_cell_scRNA/resource/A251R.rds")
# A251Tr <- readRDS("~/smzy_cell_scRNA/resource/A251Tr.rds")
# A251Rr <- readRDS("~/smzy_cell_scRNA/resource/A251Rr.rds")


# 1. 把 6 个对象装进 list，并统一加前缀防止 barcode 冲突
obj.list <- list(U251  = U251,
                 A251  = A251,
                 A251T = A251T,
                 A251R = A251R,
                 A251Tr= A251Tr,
                 A251Rr= A251Rr)

obj.list <- lapply(names(obj.list), function(nm) {
  x <- obj.list[[nm]]
  x <- RenameCells(x, add.cell.id = nm)   # 前缀 = 样本名
  x$orig.ident <- nm                      # 批次列
  x
})



# 2. 一行合并
All251 <- merge(obj.list[[1]], y = obj.list[-1])   # 支持 y 是 list

saveRDS(All251,'resource/All251_merge.rds')


rm(list = ls());gc()

All251 <- readRDS("~/smzy_cell_scRNA/resource/All251_merge.rds")

###开始准备harmony
if(!require(harmony))devtools::install_github("immunogenomics/harmony")
All251@meta.data$group <- All251@meta.data$orig.ident


All251 <-  All251%>%
  Seurat::NormalizeData() %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>% 
  ScaleData()
All251 <- RunPCA(All251, npcs = 50, verbose = FALSE)

# DimHeatmap(All251, dims = 1:15, cells = 500, balanced = TRUE)

#print(All251[["pca"]], dims = 1:5, nfeatures = 5)
#VizDimLoadings(All251, dims = 1:2, reduction = "pca",)

#DimPlot(All251, reduction = "pca")

#按照我们上述的group变量进行Harmony操作
All251_harmony <- All251 %>% RunHarmony("group", plot_convergence = TRUE)



library(stringr)

replace_cell_names <- function(time_string) {
  str_replace_all(time_string, c(
    "A251Tr" = "Relapse",
    "A251Rr" = "Relapse",
    "A251T"  = "Treat",
    "A251R"  = "Treat",
    "U251"   = "WT",
    "A251"   = "CIN"
  ))
}
All251_harmony@meta.data$time <- All251_harmony@meta.data$group %>% replace_cell_names()
saveRDS(All251_harmony,'resource/All251_harmony.rds')  

####### 以Harmony的结果进行后续的降维与分群
##########cluster Tree找最佳分辨率       --------
rm(list=ls())
gc()

All251_harmony <- readRDS("resource/All251_harmony.rds")
ElbowPlot(All251_harmony)
All251_harmony <-FindNeighbors(All251_harmony,reduction = "harmony", dims = 1:20)

All251_harmony<- FindClusters(All251_harmony,resolution = c(seq(0,2.0,.2))) #探究0~2.0，间隔为0.2

#可视化
if(!require(clustree))install.packages("clustree")
p <- clustree(All251_harmony@meta.data, prefix = "RNA_snn_res.")
plot(p)
ggsave(filename = "outputs/Allharmony_clustertree.pdf",plot = p,width = 12,height = 8,dpi = 300)
#saveRDS(All251_harmony,'resource/All251_harmony_ClusterTree.rds') 

###    分群resolution=0.6--------------
rm(list = ls())
All251_harmony <- readRDS("~/smzy_cell_scRNA/resource/All251_harmony.rds")
All251_harmony0.6 <-  All251_harmony %>% 
                    FindNeighbors(reduction = "harmony", dims = 1:20) %>% 
                    FindClusters(resolution = 0.6) %>% 
                     identity() 

# UMAP及分群
All251_harmony0.6 <- RunUMAP(All251_harmony0.6,reduction = "harmony", dims = 1:15, n_threads = 8) 

# # TSNE
# All251_harmony0.6 <-  RunTSNE(All251_harmony0.6,reduction = "harmony", dims = 1:15)

#saveRDS(All251_harmony0.6,'resource/All251_harmony0.6.rds') 
All251_harmony0.6 <- readRDS("~/smzy_cell_scRNA/resource/All251_harmony0.6.rds")

#     差异可视化    ---
rm(list = ls())
gc()

# All251_harmony0.6 <- readRDS("resource/All251_harmony0.6.rds")
# 
# unique(All251_harmony0.6@meta.data$seurat_clusters)
# All2510.6Marker <- FindAllMarkers(All251_harmony0.6)
#write.csv(All2510.6Marker ,file = "outputs/res0.6/All2510.6Marker.csv",row.names = T)

All2510.6Marker <- read.csv("outputs/res0.6/All2510.6Marker.csv")
if(!require(dplyr))install.packages("dplyr")
library(openxlsx)
Top3 <- All2510.6Marker %>% group_by(cluster) %>% top_n(n = 3, wt = avg_log2FC)
A <- unique(Top3$gene)
Top50 <- All2510.6Marker %>% group_by(cluster) %>% top_n(n = 50, wt = avg_log2FC)
write.csv(Top50 ,file = "outputs/res0.6/TOP50-0.6Marker.csv",row.names = T)

# 气泡图
p1 <- DotPlot(All251_harmony0.6,features=A,dot.scale = 5,)#dot.scale设定点的大小阈值
plot(p1)
ggsave(p1,file="outputs/res0.6/dotplot.jpg",width=30,height=10)

# 特征图

p2 <- FeaturePlot(All251_harmony0.6,features="OAS2",
                  pt.size=0.1,label=T,max.cutoff = 1,
                  split.by = "seurat_clusters"
)
p2

ggsave(p2,file="output/featureplot.png",width=12,height=24)

vp<- VlnPlot(All251_harmony0.6, features = c("nCount_RNA" ,"nFeature_RNA","percent.mt"),split.by = "seurat_clusters",cols = named_colors_1)
ggsave(vp,file="outputs/res0.6/Allharmony0.6质控.pdf",width=12,height=5)



# 小提琴图
F2 <-  VlnPlot(All251_harmony0.6,features="FOXP2",cols = named_colors_1) # pt.size=0的时候，即为不带点的小提琴图
I1 <-  VlnPlot(All251_harmony0.6,features="IFIT1",cols = named_colors_1) # pt.size=0的时候，即为不带点的小提琴图
M2 <-  VlnPlot(All251_harmony0.6,features="MX2",cols = named_colors_1) # pt.size=0的时候，即为不带点的小提琴图
F2|I1|M2

ggsave(p3,file="outputs/res0.6/FOXP2_vlnplot.pdf",height=4,width=6)

ggsave(p3|p2|p4,file="outputs/res0.6/FOXP2_diff.pdf",height=5,width=12)

p4 <- VlnPlot(All251_harmony0.6,features=c("CDKN2A","CDKN2B","CDKN1B","CDKN1A","CDC20","MAD2L1"),
              ncol=3,cols = named_colors)
p4
ggsave(p4,file="outputs/res0.6/vlnplot7_point.png",width=12,height=12)

# 细胞图谱
new.cluster.ids <- c("Tumor", "Monocyte", "Monocyte", "B cell", "T cell", "Monocyte", "NK", "DC")
names(new.cluster.ids) <- levels(yu_filt)
pbmc_filt <- RenameIdents(pbmc_filt, new.cluster.ids)

p4 <- DimPlot(pbmc_filt)
ggsave(p4,file="output/umap_annot.png",width=7,height=5.5)


########   细胞比例可视化-    -
library(ggplot2)
library(stringr)
# 
# replace_cell_names <- function(time_string) {
#   str_replace_all(time_string, c(
#     "A251Tr" = "Relapse",
#     "A251Rr" = "Relapse",
#     "A251T"  = "Treat",
#     "A251R"  = "Treat",
#     "U251"   = "WT",
#     "A251"   = "CIN"
#   ))
# }
# All251_harmony0.6@meta.data$time <- All251_harmony0.6@meta.data$group %>% replace_cell_names()
# saveRDS(All251_harmony0.6,'resource/All251_harmony0.6.rds')  
##----按样本进行统计--
cellnum <- table(All251_harmony0.6$group,All251_harmony0.6$seurat_clusters)
cell.prop<-as.data.frame(prop.table(cellnum))
colnames(cell.prop)<-c("group","Cluster","Proportion")
cell.prop$group <- factor(cell.prop$group, levels = c("U251","A251", "A251T","A251Tr","A251R","A251Rr"))


# cols1 <- c('#8DAA9D', '#B8A8A0', '#A0B4C0', '#C4B5D0', '#D0C4A5', '#B8C4A9', '#D0B0A5', 
#           'red',
#           '#C8B5C0', '#A5C0B8')
# 
# cols2<-c('#D68686', '#D6B086', '#D6D686', '#B0D686', '#86D686', '#86D6B0',  '#86D6D6', 
#          '#86B0D6', 
#          '#8686D6', '#B086D6', '#D686D6', '#D686B0')
# 
# cols3<-c('#D67B7B', '#7B9BD6','#A67BD6', '#7BD6A0', '#D6B07B', '#D686D6','#7BB8D6',
#          '#D67B9E', 
#          '#B5B5B5','#B0D686')  

p.bar <- ggplot(cell.prop,aes(group,Proportion,fill=Cluster))+
  geom_bar(stat="identity",position="fill")+
  scale_fill_manual(values=named_colors)+#自定义fill的颜色
  ggtitle("cell portation")+
  theme_bw()+
  theme(axis.ticks.length=unit(0.5,'cm'))+
  guides(fill=guide_legend(title=NULL))
p.bar

#-----按time统计
cellnum <- table(All251_harmony0.6$time,All251_harmony0.6$seurat_clusters)
cell.prop<-as.data.frame(prop.table(cellnum))
colnames(cell.prop)<-c("time","Cluster","Proportion")
cell.prop$time <- factor(cell.prop$time, levels = c("WT","CIN","Treat","Relapse"))

p.bar <- ggplot(cell.prop,aes(time,Proportion,fill=Cluster))+
  geom_bar(stat="identity",position="fill")+
  scale_fill_manual(values=named_colors)+#自定义fill的颜色
  ggtitle("cell portation")+
  theme_bw()+
  theme(axis.ticks.length=unit(0.5,'cm'))+
  guides(fill=guide_legend(title=NULL))
p.bar

####----------折线图--
p.line <- ggplot(cell.prop, aes(time, Proportion, color = Cluster, group = Cluster )) +
  geom_line(position = "identity",linewidth = 1) +
  geom_point() +
  scale_color_manual(values = named_colors) + # 自定义 color 的颜色
  ggtitle("cell proportion") +
  theme_bw() +
  theme(axis.ticks.length = unit(0.5, 'cm')) +
  guides(color = guide_legend(title = NULL))
p.line

ggsave(p.bar|p.line,file="outputs/res0.6/cell_proportion_1.pdf",width=12,height=6,dpi = 300)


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






###    分群resolution=0.4--------------
rm(list = ls())
All251_harmony <- readRDS("~/smzy_cell_scRNA/resource/All251_harmony.rds")
All251_harmony0.4 <-  All251_harmony %>% 
  FindNeighbors(reduction = "harmony", dims = 1:20) %>% 
  FindClusters(resolution = 0.4) %>% 
  identity() 

# UMAP及分群
All251_harmony0.4 <- RunUMAP(All251_harmony0.4,reduction = "harmony", dims = 1:15, n_threads = 8) 

# # TSNE
# All251_harmony0.4 <-  RunTSNE(All251_harmony0.4,reduction = "harmony", dims = 1:15)

#saveRDS(All251_harmony0.4,'resource/All251_harmony0.4.rds') 
#All251_harmony0.4 <- readRDS("~/smzy_cell_scRNA/resource/All251_harmony0.4.rds")
#   分群可视化-创建图片对象     --
All251_harmony0.4@meta.data$group <- factor(
  All251_harmony0.4@meta.data$group, 
  levels = c("U251", "A251", "A251T", "A251R", "A251Tr", "A251Rr")
)
levels(All251_harmony0.4@meta.data$group)
All251_harmony0.4@meta.data$time <- factor(
  All251_harmony0.4@meta.data$time, 
  levels = c("WT","CIN","Treat","Relapse")
)

# named_colors <- c("0" = "#1f77b4", "1" = "#ff7f0e", "2" = "#2ca02c",
#                   "3" = "#d62728", "4" = "#9467bd", "5" = "#8c564b",
#                   "6" = "#e377c2", "7" = "#B09C85", "8" = "#bcbd22", "9" = "#17becf")

named_colors_1 <- c("0" = "#a6cee3", "1" = "#1f78b4", "2" = "#b2df8a",
                  "3" = "#e31a1c", "4" = "#fb9a99", "5" ="#33a02c" ,
                  "6" = "#fdbf6f", "7" = "#ff7f00", "8" = "#cab2d6", "9" = "#6a3d9a")

p1 <- DimPlot(All251_harmony0.4, reduction = "umap", group.by = "seurat_clusters",
              split.by = "group",order = c(0:9),
              cols = named_colors_1,  # 使用命名向量
              ,pt.size=0.5,label = F,repel = TRUE,raster=F)+
  theme(axis.line = element_blank(),
         axis.ticks = element_blank(),axis.text = element_blank()
)
p1

ggsave(p1,file="outputs/res0.4/All251_harmony0.4_UMAP_Sample_Cluster.pdf",width=12,height=5,dpi = 300)
ggsave(p1,file="outputs/res0.4/All251_harmony0.4_UMAP_Sample_Cluster.tif",width=12,height=5,dpi = 300)

p2 <- DimPlot(All251_harmony0.4, reduction = "umap", group.by = "seurat_clusters",
              split.by = "time",order = c(0:9),
              cols = named_colors_1,  # 使用命名向量
              pt.size=0.5,label = F,label.size = 7 ,repel = TRUE,raster=F)+
              theme(axis.line = element_blank(),
  axis.ticks = element_blank(),axis.text = element_blank()
)
p2

ggsave(p2,file="outputs/res0.4/All251_harmony0.4_UMAP_Time_Cluster.pdf",width=12,height=5,dpi = 300)
ggsave(p2,file="outputs/res0.4/All251_harmony0.4_UMAP_Time_Cluster.tif",width=12,height=5,dpi = 300)


# c(,"#93AA00",,"#FF6B6B","#E64B35","#00A087","#00A087", "#91D1C2","#F39B7F","#8491B4","#91D1C2","#DC0000" ,"#7E6148","#B09C85","#2d7788" )


sample_cols <- c("#E64B35","#DB72FB","#F39B7F","#ff7f0e","#4DBBD5","royalblue")

p3 <- DimPlot(All251_harmony0.4, reduction = "umap", group.by = "group", pt.size=0.5,
              cols=sample_cols,
              label = F)+theme(
  axis.line = element_blank(),
  axis.ticks = element_blank(),axis.text = element_blank()
)


p4 <- DimPlot(All251_harmony0.4, reduction = "umap", group.by = "seurat_clusters",
              cols = named_colors_1,pt.size=0.5, 
              label = T,label.size = 7 ,
                repel = TRUE)+theme(
  axis.line = element_blank(),
  axis.ticks = element_blank(),axis.text = element_blank()
)

p3|p4

ggsave(p3+p4,file="outputs/res0.4/All251_harmony0.4_UMAP_merge_1.pdf",width=15,height=8)
ggsave(p3+p4,file="outputs/res0.4/All251_harmony0.4_UMAP_merge_1.tif",width=15,height=8)


#     差异可视化    ---
rm(list = ls())
gc()

# All251_harmony0.4 <- readRDS("resource/All251_harmony0.4.rds")
# 
# unique(All251_harmony0.4@meta.data$seurat_clusters)
# All2510.4Marker <- FindAllMarkers(All251_harmony0.4)
# write.csv(All2510.4Marker ,file = "outputs/res0.4/All2510.4Marker.csv",row.names = F)

All2510.4Marker <- read.csv("outputs/res0.4/All2510.4Marker.csv")
if(!require(dplyr))install.packages("dplyr")
library(openxlsx)
Top3 <- All2510.4Marker %>% group_by(cluster) %>% top_n(n = 3, wt = avg_log2FC)
A <- unique(Top3$gene)
Top50 <- All2510.4Marker %>% group_by(cluster) %>% top_n(n = 50, wt = avg_log2FC)
write.csv(Top50 ,file = "outputs/res0.4/TOP50-0.4Marker.csv",row.names = F)

# 气泡图
p1 <- DotPlot(All251_harmony0.4,features=A,dot.scale = 5,)#dot.scale设定点的大小阈值
plot(p1)
ggsave(p1,file="outputs/res0.4/dotplot.jpg",width=30,height=10)

# 特征图

p2 <- FeaturePlot(All251_harmony0.4,features="OAS2",
                  pt.size=0.1,label=T,max.cutoff = 1,
                  split.by = "seurat_clusters"
    )
p2

ggsave(p2,file="output/featureplot.png",width=12,height=24)

vp<- VlnPlot(All251_harmony0.4, features = c("nCount_RNA" ,"nFeature_RNA","percent.mt"),split.by = "seurat_clusters",cols = named_colors_1)
ggsave(vp,file="outputs/res0.4/Allharmony0.4质控.pdf",width=12,height=5)



# 小提琴图
F2 <-  VlnPlot(All251_harmony0.4,features="FOXP2",cols = named_colors_1) # pt.size=0的时候，即为不带点的小提琴图
I1 <-  VlnPlot(All251_harmony0.4,features="IFIT1",cols = named_colors_1) # pt.size=0的时候，即为不带点的小提琴图
M2 <-  VlnPlot(All251_harmony0.4,features="MX2",cols = named_colors_1) # pt.size=0的时候，即为不带点的小提琴图
F2|I1|M2

ggsave(F2,file="outputs/res0.4/FOXP2_vlnplot.pdf",height=4,width=6)

ggsave(F2|I1|M2,file="outputs/res0.4/FOXP2_diff.pdf",height=5,width=12)

p4 <- VlnPlot(All251_harmony0.4,features=c("CDKN2A","CDKN2B","CDKN1B","CDKN1A","CDC20","MAD2L1"),
                              ncol=3,cols = named_colors_1)
p4
ggsave(p4,file="outputs/res0.4/vlnplot7_point.png",width=12,height=12)

########   细胞比例可视化-    --
library(ggplot2)
library(stringr)
# 
# replace_cell_names <- function(time_string) {
#   str_replace_all(time_string, c(
#     "A251Tr" = "Relapse",
#     "A251Rr" = "Relapse",
#     "A251T"  = "Treat",
#     "A251R"  = "Treat",
#     "U251"   = "WT",
#     "A251"   = "CIN"
#   ))
# }
# All251_harmony0.4@meta.data$time <- All251_harmony0.4@meta.data$group %>% replace_cell_names()
# saveRDS(All251_harmony0.4,'resource/All251_harmony0.4.rds')  
##----按样本进行统计--
cellnum <- table(All251_harmony0.4$group,All251_harmony0.4$seurat_clusters)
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

#-----按time统计
cellnum <- table(All251_harmony0.4$time,All251_harmony0.4$seurat_clusters)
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
df <- table(All251_harmony0.4$seurat_clusters) %>% as.data.frame()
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







