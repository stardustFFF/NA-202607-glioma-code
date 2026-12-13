###重新更改mito percent,去除一些低质量细胞

rm(list=ls())
gc()
#### 1.数据准备与格式转换
.libPaths()
library(export)
library(ggplot2)
library(monocle3)
library(Seurat)
library(dplyr)
library(patchwork)
if(!require(harmony))devtools::install_github("immunogenomics/harmony")



named_colors_1 <- c("0" = "#a6cee3", "1" = "#1f78b4", "2" = "#b2df8a",
                    "3" = "#e31a1c", "4" = "#fb9a99", "5" ="#33a02c" ,
                    "6" = "#fdbf6f", "7" = "#ff7f00", "8" = "#cab2d6", "9" = "#6a3d9a") 

All251merge <- readRDS("resource/All251_merge.rds")

vp <- VlnPlot(All251merge, features = c("nCount_RNA" ,"nFeature_RNA","percent.mt"))
ggsave( vp,file="outputs/QCplot/All_QCplot.tiff",
        width = 3000 ,height = 1968 ,units =  "px",dpi = 300)
ggsave( vp,file="outputs/QCplot/All_QCplot.pdf",
        width = 3000 ,height = 1968 ,units =  "px",dpi = 300)

All251_Filter<- subset(All251merge,
                       subset = nFeature_RNA > 1250 &
                         nFeature_RNA < 10000 &
                         percent.mt < 20)
vp <- VlnPlot(All251_Filter,features = c("nCount_RNA" ,"nFeature_RNA","percent.mt"))
ggsave( vp,file="outputs/filter/QCplot/Filter_QCplot.tiff",
        width = 3000 ,height = 1968 ,units =  "px",dpi = 300)
ggsave( vp,file="outputs/filter/QCplot/Filter_QCplot.pdf",
        width = 3000 ,height = 1968 ,units =  "px",dpi = 300)

# # Seurat 内置的 cell cycle gene
# cc.genes <- Seurat::cc.genes
# 
# # 如果是人类数据，直接用
# All251_Filter  <- CellCycleScoring(
#   All251_Filter ,
#   s.features   = cc.genes$s.genes,
#   g2m.features = cc.genes$g2m.genes,
#   set.ident    = FALSE
# )

All251_Filter <-  All251_Filter%>%
  Seurat::NormalizeData() %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>% 
  ScaleData(,vars.to.regress = c("S.Score", "G2M.Score"))

All251_Filter <- RunPCA(All251_Filter, npcs = 50, verbose = FALSE)
DimPlot(All251_Filter, group.by = "Phase")
ElbowPlot(All251_Filter)

DimHeatmap(All251_Filter, dims = 1:15, cells = 500, balanced = TRUE)
VizDimLoadings(All251_Filter, dims = 1:2, reduction = "pca",)
DimPlot(All251_Filter, reduction = "pca")
All251_Filter@meta.data$group <- All251_Filter@meta.data$orig.ident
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
All251_Filter@meta.data$time <- All251_Filter@meta.data$group %>% replace_cell_names()


All251_Filter_harmony <- All251_Filter %>% RunHarmony("group", plot_convergence = TRUE)

DimPlot(All251_Filter_harmony, reduction = "harmony")
#saveRDS(All251_Filter_harmony,'resource/All251_Filter_harmony.rds')  

All251_Filter_harmonyTree<-FindNeighbors(All251_Filter_harmony,reduction = "harmony", dims = 1:20)

All251_Filter_harmonyTree<- FindClusters(All251_Filter_harmonyTree,resolution = c(seq(0,1.0,.2))) #探究0~2.0，间隔为0.2
if(!require(clustree))install.packages("clustree")
p <- clustree(All251_Filter_harmonyTree@meta.data, prefix = "RNA_snn_res.")
plot(p)
ggsave(filename = "outputs/filter/All251_Filter_harmony_clustertree.pdf",plot = p,width = 12,height = 8,dpi = 300)

####可视化不同 resolution 的聚类效果

DimPlot(All251_Filter_harmony, group.by = "RNA_snn_res.0.4", label = TRUE)
DimPlot(All251_Filter_harmony, group.by = "RNA_snn_res.0.6", label = TRUE)
DimPlot(All251_Filter_harmony, group.by = "RNA_snn_res.0.8", label = TRUE)
DimPlot(All251_Filter_harmony, group.by = "RNA_snn_res.1.0", label = TRUE)


All251_Filter_harmony.4 <-  All251_Filter_harmony %>% 
  FindNeighbors(reduction = "harmony", dims = 1:20) %>% 
  FindClusters(resolution = 0.4) %>% 
  identity() 
All251_Filter_harmony.4 <- RunUMAP(All251_Filter_harmony.4,reduction = "harmony", dims = 1:20, n_threads = 8,) 

All251_Filter_harmony.4@meta.data$group <- factor(
  All251_Filter_harmony.4@meta.data$group, 
  levels = c("U251", "A251", "A251T", "A251R", "A251Tr", "A251Rr")
)
levels(All251_Filter_harmony.4@meta.data$group)
All251_Filter_harmony.4@meta.data$time <- factor(
  All251_Filter_harmony.4@meta.data$time, 
  levels = c("WT","CIN","Treat","Relapse")
)


# # 给 U251 打 cell cycle score（必做）
# # Seurat 自带基因集（人类可直接用）：
# # Seurat 内置的 cell cycle gene
# cc.genes <- Seurat::cc.genes
# 
# # 如果是人类数据，直接用
# All251_Filter_harmony.4  <- CellCycleScoring(
#   All251_Filter_harmony.4 ,
#   s.features   = cc.genes$s.genes,
#   g2m.features = cc.genes$g2m.genes,
#   set.ident    = FALSE
# )
# 按 Phase 着色（最直观）
DimPlot(All251_Filter_harmony.4 , group.by = "Phase",reduction = "umap",)
FeaturePlot(All251_Filter_harmony.4 , reduction = "umap",features = c("S.Score", "G2M.Score"))


p1 <- DimPlot(All251_Filter_harmony.4 ,reduction = "umap", group.by = "seurat_clusters",
              split.by = "group",order = c(0:9),
              cols = named_colors_1,  # 使用命名向量
              ,pt.size=0.5,label = F,repel = TRUE,raster=F)+
  theme(axis.line = element_blank(),
        axis.ticks = element_blank(),axis.text = element_blank()
  )
p1

ggsave(p1,file="outputs/filter/All251_Filter_harmony0.4_UMAP_Sample_Cluster.pdf",width=12,height=5,dpi = 300)
ggsave(p1,file="outputs/filter/All251_Filter_harmony0.4_UMAP_Sample_Cluster.tif",width=12,height=5,dpi = 300)

p2 <- DimPlot(All251_Filter_harmony.4, reduction = "umap", group.by = "seurat_clusters",
              split.by = "time",order = c(0:9),
              cols = named_colors_1,  # 使用命名向量
              pt.size=0.5,label = F,label.size = 7 ,repel = TRUE,raster=F)+
  theme(axis.line = element_blank(),
        axis.ticks = element_blank(),axis.text = element_blank()
  )
p2

ggsave(p2,file="outputs/filter/All251_Filter_harmony0.4_UMAP_Sample_Cluster.pdf",width=12,height=5,dpi = 300)
ggsave(p2,file="outputs/filter/All251_Filter_harmony0.4_UMAP_Sample_Cluster.tif",width=12,height=5,dpi = 300)


sample_cols <- c("#E64B35","#DB72FB","#F39B7F","#ff7f0e","#4DBBD5","royalblue")

p3 <- DimPlot(All251_Filter_harmony.4, reduction = "umap", group.by = "group", pt.size=0.5,
              cols=sample_cols,
              label = F)+theme(
                axis.line = element_blank(),
                axis.ticks = element_blank(),axis.text = element_blank()
              )

p3

p4 <- DimPlot(All251_Filter_harmony.4, reduction = "umap", group.by = "seurat_clusters",
              cols = named_colors_1,pt.size=0.5, 
              label = T,label.size = 7 ,
              repel = TRUE)+theme(
                axis.line = element_blank(),
                axis.ticks = element_blank(),axis.text = element_blank()
              )
p4

ggsave(p3+p4,file="outputs/filter/All251_Filter_harmony.4_UMAP_merge_1.pdf",width=15,height=8)
ggsave(p3+p4,file="outputs/filter/All251_Filter_harmony.4_UMAP_merge_1.tif",width=15,height=8)


All251_Filter0.4Marker <- FindAllMarkers(All251_Filter_harmony.4)
write.csv(All251_Filter0.4Marker ,file = "outputs/filter/All251_Filter0.4Marker.csv",row.names = T)

if(!require(dplyr))install.packages("dplyr")
library(openxlsx)
Top50 <- All251_Filter0.4Marker %>% group_by(cluster) %>% top_n(n = 50, wt = avg_log2FC)
A <- unique(Top5$gene)


# 气泡图
p1 <- DotPlot(All251_Filter_harmony.4,features=A,dot.scale = 5,)#dot.scale设定点的大小阈值
plot(p1)
ggsave(p1,file="outputs/dotplot.jpg",width=30,height=10)

# 特征图

p2 <- FeaturePlot(All251_Filter_harmony.4,features=c("OAS2","FOXP2","CDKN1A","CDKN1B"),
                  pt.size=0.1,label=T,max.cutoff = 1,
                  split.by = "seurat_clusters"
)
p2















