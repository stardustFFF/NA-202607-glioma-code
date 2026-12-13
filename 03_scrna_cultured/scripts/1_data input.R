library(Seurat)
library(ggplot2)
library(patchwork)
library(Matrix)
library(tidyverse)
library(scales)
library(cowplot)
library(RCurl)
library(SingleCellExperiment)
library(readxl)
library(openxlsx)

rm(list = ls())
gc()
A251<-Read10X("rawdata/2.Summary/A251/raw_feature_bc_matrix/")
A251_R<-Read10X("rawdata/2.Summary/A251_R/raw_feature_bc_matrix/")
A251_Rr<-Read10X("rawdata/2.Summary/A251_Rr/raw_feature_bc_matrix/")
A251_T<-Read10X("rawdata/2.Summary/A251_T/raw_feature_bc_matrix/")
A251_Tr<-Read10X("rawdata/2.Summary/A251_Tr/raw_feature_bc_matrix/")
u251_WT<-Read10X("rawdata/2.Summary/u251_WT/raw_feature_bc_matrix/")





dim(A251)
####数据导入--------
A251<-CreateSeuratObject(counts=A251,project = "A251",min.cells = 3,min.features = 200)
A251_R<-CreateSeuratObject(counts=A251_R,project = "A251_R",min.cells = 3,min.features = 200)
A251_Rr<-CreateSeuratObject(counts=A251_Rr,project = "A251_Rr",min.cells = 3,min.features = 200)
A251_T<-CreateSeuratObject(counts=A251_T,project = "A251_T",min.cells = 3,min.features = 200)
A251_Tr<-CreateSeuratObject(counts=A251_Tr,project = "A251_Tr",min.cells = 3,min.features = 200)
u251_WT<-CreateSeuratObject(counts=u251_WT,project = "u251_WT",min.cells = 3,min.features = 200)
A251@assays$RNA@counts[c("FOXP2","CDC20","CCNE1"),1:10]


###计算线粒体基因表达情况
yu[["percent.mito"]] <-PercentageFeatureSet(yu, pattern = "^MT-")#("^MT-")只限于人哦
head(yu)
###绘制细胞基因数及线粒体表达情况小提琴图
p1<-VlnPlot(yu, features = c("nFeature_RNA", "nCount_RNA", "percent.mito"), ncol = 3,group.by = "orig.ident")
print(p1)

ggsave(file="output/ngene_numi_pmito_vlnplot.png",dpi=300,height=9,width=16)

###细胞过滤
yu_filt <- subset(yu,subset = nFeature_RNA>500 & nCount_RNA>-Inf & nCount_RNA<Inf & percent.mito<5)
yu_filt

###绘制过滤后细胞基因数及线粒体表达情况小提琴图
p<-VlnPlot(yu_filt, features = c("nFeature_RNA", "nCount_RNA", "percent.mito"), ncol = 3,group.by = "orig.ident")
plot(p)
ggsave(file="output/filter_ngene_numi_pmito_vlnplot.png",dpi=300,height=6,width=8)
###数据标准化----------
yu_filt <- NormalizeData(yu_filt,normalization.method = "LogNormalize", scale.factor = 10000)
yu_filt <- FindVariableFeatures(object = yu_filt,selection.method = "vst",nfeatures = 2000)
top10 <- head(VariableFeatures(yu_filt), 10)
plot1 <- VariableFeaturePlot(yu_filt)
plot2 <- LabelPoints(plot = plot1, points = top10,repel = TRUE)
p <- plot1 + plot2
plot(p)
ggsave(file="output/VariableFeature.png",dpi=300,width=12,height=6)
all.genes <- rownames(yu_filt)
yu_filt <- ScaleData(object = yu_filt,features =all.genes) #对每个细胞的基因表达矩阵进行Z-score标准化，即将每个基因在该细胞中的表达值减去均值，再除以标准差。
# object：指定要进行标准化和归一化处理的Seurat对象。
# features：指定要使用哪些基因进行标准化和归一化处理。如果不指定，则默认使用所有基因。

###sctransform方法，如使用该算法，默认数据集为SCT###
#pbmc_filt <- SCTransform(pbmc_filt,return.only.var.genes = FALSE)
#yu_flit <- SCTransform(yu,return.only.var.genes = FALSE)
yu_filt
yu_filt <- RunPCA(object = yu_filt)
print(yu_filt[["pca"]], dims = 1:5, nfeatures = 5)
VizDimLoadings(yu_filt, dims = 1:2, reduction = "pca")
yu_filt <- JackStraw(yu_filt, num.replicate = 50)
yu_filt <- ScoreJackStraw(yu_filt, dims = 1:20)
pj<-JackStrawPlot(yu_filt, dims = 1:20)
plot(pj)
ggsave(file="output/JackStraw.png",dpi=300,height=6,width=8)
pe<- ElbowPlot(yu_filt,ndims = 30)#根据逐渐趋于平缓的极限值确定PCA降维的阈值
plot(pe)
ggsave(file="output/ElbowPlot.png",dpi=300,height=6,width=8)

##细胞聚类--------
yu_filt <- FindNeighbors(yu_filt, reduction = "pca",dims = 1:30)
#这里我们设置了dims = 1:50 即选取前50个主成分来分类细胞。分类的结果如下,可以看到，细胞被分为6个类别。
yu_filt <- FindClusters(yu_filt, resolution = 0.5)

###细胞降维
#umap作图
yu_filt <- RunUMAP(yu_filt, dims = 1:30)
umap1<-DimPlot(yu_filt,reduction = "umap",group.by ="orig.ident",pt.size=1.2,label = TRUE)#group.by是选择是否依据测序样本进行分类
umap2<-DimPlot(yu_filt,reduction = "umap",pt.size=1.2,label = TRUE)
plot(umap2)
p<-umap1 + umap2
plot(p)
ggsave(file="output/umap.png",dpi=300,width=14,height=6)
#tSNE作图
yu_filt <- RunTSNE(yu_filt, dims = 1:30)
tsne1<-DimPlot(yu_filt,reduction = "tsne",group.by ="orig.ident",pt.size=1.2,label = TRUE)
tsne2<-DimPlot(yu_filt,reduction = "tsne",pt.size=1.2,label = TRUE)
plot(tsne2)
p<-tsne1 + tsne2
plot(p)
ggsave(file="output/tsne.png",dpi=300,width=14,height=6)

save(yu_filt, file = "resource/Filter_Basicinfo.rData")

yu_filt.markers <- FindAllMarkers(yu_filt, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)

if(!require(dplyr))install.packages("dplyr")
yu_filt.markers %>% group_by(cluster) %>% top_n(n = 2, wt = avg_log2FC)

VlnPlot(yu_filt, features = c("CDKN1B", "CDKN1A"), slot = "counts", log = TRUE)
FeaturePlot(yu_filt, features = c("CDKN1B", "CDKN1A","FOXP2","CXCL14","CHI3L1"),reduction = "tsne",)


rm(list=ls())

# 导入rData
load("resource/Filter_Basicinfo.rData")

##### 细胞鉴定-------
#marker列表##
marker <- c("PTPRZ1","OLIG2","PDGFRA","DLL3","AQP4","CLU",#tumor
            "MOG", # Normal
            "KRT5", # LC-meta
            "CD45","CD3E","P2RY12","CD163","CXCL1","FCGR3B","FCN1", # immune
            "CDKN1A","CDKN2A","CXCL14","MKI67",#proliferation
            "KIF1A","KIF2C"
            #"IGFBPL1","HYDIN",#T-cilium
            # "CCL7","PI3","CXCL6","CCL18","F13A1","CCL13","MMP7","PLA2G2A","CCL20","C5orf46","IL2RA",#Senmayo
            # "CAPN6","PDX1","FGF3","FGF19","MMP13","FEV","MYBL2",#CIN70
         
)

# 基础版 ###
# 气泡图
p1 <- DotPlot(yu_filt,features=marker,dot.scale = 10)#dot.scale设定点的大小阈值
plot(p1)
ggsave(p1,file="output/dotplot.jpg",width=30,height=10)

# 特征图
p2 <- FeaturePlot(yu_filt,features=marker,ncol=4,pt.size=0.05,label=T)
plot(p2)
ggsave(p2,file="output/featureplot.png",width=12,height=24)

# 小提琴图
p3 <- VlnPlot(yu_filt,features=marker,pt.size=0,ncol=4) # pt.size=0的时候，即为不带点的小提琴图
plot(p3)
ggsave(p3,file="output/vlnplot.png",width=12,height=12)
p3 <- VlnPlot(yu_filt,features=marker,ncol=4)
ggsave(p3,file="output/vlnplot_point.png",width=12,height=12)

# 细胞图谱
new.cluster.ids <- c("Tumor", "Monocyte", "Monocyte", "B cell", "T cell", "Monocyte", "NK", "DC")
names(new.cluster.ids) <- levels(yu_filt)
pbmc_filt <- RenameIdents(pbmc_filt, new.cluster.ids)

p4 <- DimPlot(pbmc_filt)
ggsave(p4,file="output/umap_annot.png",width=7,height=5.5)

# 进阶版 ###
# 经过筛选后的marker列表
marker <- c("SOX2","SOX6",
              "PTPRC","CD3D","CD3E", # T细胞
            "CD68","CD14", # 单核巨噬细胞
            "CD79A","MS4A1", # B细胞
            "NKG7","GNLY", # NK细胞
            "FCER1A", "CST3",# 树突细胞
            "CDKN1A","MKI67","CDKN2A","CXCL14","A2M","LMNA"
            )	
# 自设色盘
plan <- c("#f94144","#f25c27","#f89f12","#f9c74f","#90be6d","#43aa8b", "#577590","#277da1",
          "#967aa1","#F2698D","#F3B9CF","#F34b30","#988323","#346123","#987466","#000326","#231478")
                   # 气泡图
p1 <- DotPlot(yu_filt,features=marker,dot.scale = 10,cols = c("blue","red"),col.min = 0)
p1
ggsave(p1,file="output/CINmarker//dotplot_pro.png",width=13,height=3.5)

# 特征图
p2 <- FeaturePlot(yu_filt,features=marker,ncol=4,pt.size=0.05,cols = c("blue","red"))
plot(p2)
ggsave(p2,file="output/featureplot_pro.png",width=12,height=8)

# 小提琴图
p3 <- VlnPlot(yu_filt,features=marker,pt.size=0,stack=T,flip=T,fill.by = "ident",adjust=0.8,cols=plan)+NoLegend()
p3
ggsave(p3,file="output/vlnplot_pro.png",width=4,height=7)

# 细胞图谱
p4 <- DimPlot(yu_filt,pt.size=1,cols=plan)
plot(p4)
ggsave(p4,file="output/umap_annot_pro.png",width=7,height=5.5)

p5 <- DimPlot(yu_filt,pt.size=1,split.by="orig.ident",cols=plan)
ggsave(p5,file="output/umap_annot_pro_split.png",width=14,height=3)





########## AddModuleScore#####
load("resource/Filter_Basicinfo.rData")
#gene_list <- list(c("CCL7", "PI3","CXCL6","CCL18","F13A1","CCL13","MMP7","PLA2G2A","CCL20","C5orf46",
#                    "MAS1","PNMA6F","HPSE2","TMEM132D","PNMA5","SSTR1","NEFM","SOHLH1", "NEUROD6","HTR3B"))
                    

SenMayo<- read.xlsx("~/2018 Cancer Cell/resource/SenMayo.xlsx") #可以使用自己的基因集分类鉴定,这里根据SenMayo对每个分组进行打分
gene_list <- SenMayo[1]
yu_Sene<- AddModuleScore(yu_filt,features=gene_list,name ="Sene_Score")
data <- as.data.frame(yu_Sene@meta.data)
p <- ggplot(data,aes(seurat_clusters,Sene_Score1))+
  stat_boxplot(geom = 'errorbar',width=0.2,aes(color=seurat_clusters))+ # 添加箱子的bar为最大、小值
  geom_boxplot(aes(color=seurat_clusters))+
  geom_jitter(aes(color=seurat_clusters),width=0.2,size=0.7)+  #加上抖点
  theme_classic()
plot(p)
ggsave(p,file="output/CINmarker/AddModuleScore_boxplot-SenMayo.png",width=8,height=3)


##根据moduleScore分群后findmarker#####
###前序讲解计算原理
#test <- data.frame(group=c(1,1,1,2,2), age=c(10,20,30,10,10), high=c(10,5,30,20,20))
#test
#mat <- aggregate(test, by=list(test[["group"]]), FUN="mean") 
#mat
# 以aggregate模拟AverageExpression
#group.by <- "seurat_clusters" 
#mat <- as.data.frame(t(as.matrix(GetAssayData(pbmc_filt, assay = "RNA", slot = "data"))))
#mat[1:5,1:5]
#mat <- expm1(x = mat) 
#mat <- aggregate(mat, by=list(pbmc_filt@meta.data[[group.by]]), FUN="mean") 
#rownames(mat) <- mat$Group.1 
#mat <- t(mat[,-1]) 
#head(mat)

load("resource/Filter_Basicinfo.rData")
# 平均表达量AverageExpression函数
Average_exp <- AverageExpression(yu_filt, group.by = "seurat_clusters")
genedata <- as.matrix(Average_exp$RNA)
genedata <- genedata[rowSums(genedata)>0,]
head(genedata)
yu_CIN<-yu_filt


# FindMarkers

AverageExpression(yu_filt, features = c('CDKN1A',"FOXP2","MKI67"))#查看CCNE1的平均表达
#FindMarkers( object=yu_CIN, features = 'CCNE1',ident.1 = 0, ident.2 = c(1,5))#比较分群0和其他滴1，5组之间的CCNE表达变化
FindMarkers(object=yu_CIN, features = c('CCNE1',"CDC20"),ident.1 = 15,ident.2 = c(1,17))
FindMarkers( object=yu_CIN, features = 'FOXP2',ident.1 = 15,ident.2 = 2)


cluster0diff <- FindMarkers(yu_CIN,ident.1 = 5)#直接寻找cluster0和其他组之间的差异基因，并且列表
head(cluster0diff)
write.xlsx(cluster0diff,file = "output/cin-diff.xlsx")


# findallmarkers
t1 <- FindMarkers(yu_CIN,ident.1 = 0)
t2 <- FindAllMarkers(yu_CIN)
head(t1,3)
head(t2,3)
write.xlsx(t2,"output/ALL_cluster.xlsx")
t3 <-FindAllMarkers(yu_CIN,only.pos = T) 
clutser0_top10 <- t3$gene[1:10]
DotPlot(yu_CIN,features = clutser0_top10)

#new.cluster.ids <- c("T cell", "T cell", "Monocyte", "B cell", "T cell", "Monocyte", "NK", "DC")
#names(new.cluster.ids) <- levels(pbmc_filt)
#pbmc_filt <- RenameIdents(pbmc_filt, new.cluster.ids)
#unique(Idents(pbmc_filt))

#依据细胞注释进行分类差异
#t4 <-FindAllMarkers(pbmc_filt,only.pos = T)
#head(t4)
#t4 %>% group_by(cluster) %>% top_n(10, avg_log2FC) -> top10 
#write.table(top10,"all_clusters_top10_markers.txt",sep="\t",quote=F,row.names=F)
#write.table(t4,file="all_clusters_markers.txt",sep="\t",quote=F,row.names=F)
#write.table(t4,file="all_clusters_markers.csv",sep=",",quote=F,row.names=F)

DoHeatmap(object = subset(yu_CIN, downsample = 300), features=as.vector(t3$gene))
ggsave("output/all_cluster_markers_heatmap.png")

#t4 %>% group_by(cluster) %>% top_n(5, avg_log2FC) -> top5
DotPlot(yu_CIN,features =unique(t3$gene[1:20]))+theme(axis.text.x=element_text(angle= 45,hjust = 1))
Idents(yu_CIN) <- "seurat_clusters"

#样本_细胞类型间的差异分析

table(yu_CIN@meta.data$orig.ident)

yu_CIN$celltype <- yu_CIN$seurat_clusters
yu_CIN$celltype <- recode(yu_CIN$celltype,
                             "0" = "CIN high",
                             "1" = "unkonw1",
                             "2" = "unkonw2",
                             "3" = "unkonw3",
                             "4" = "unkonw4",
                             "5" = "unkonw5")
table(yu_CIN$seurat_clusters)
table(yu_CIN$celltype)
Idents(yu_CIN) <- yu_CIN$celltype
head(yu_CIN)
t4 <- FindAllMarkers(yu_CIN)
head(t4)
t4 %>% group_by(cluster) %>% top_n(10, avg_log2FC) -> top10
top10
DoHeatmap(object = subset(yu_CIN, downsample = 300), features=as.vector(t4$gene))


















