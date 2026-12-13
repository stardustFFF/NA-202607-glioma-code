if(!require(multtest))BiocManager::install("multtest")
if(!require(Seurat))install.packages("Seurat")
if(!require(dplyr))install.packages("dplyr")
if(!require(patchwork))install.packages("patchwork")
if(!require(R.utils))install.packages("R.utils")
rm(list = ls());gc()#删除所有环境变量整理内存空间

All251.data <- Read10X(data.dir = "rawdata/2.Summary/A251vsA251_TvsA251_Rvsu251_WTvsA251_TrvsA251_Rr/count/filtered_feature_bc_matrix/")

All251 <- CreateSeuratObject(counts = All251.data, project = "All251")

ncol(All251)
ncol(All251.data)

All251[["percent.mt"]] <- PercentageFeatureSet(All251, pattern = "^MT-") 

head(All251@meta.data,5)

VlnPlot(All251,features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)


plot1 <- FeatureScatter(All251, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(All251, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
if(!require(patchwork))install.packages("patchwork")
CombinePlots(plots = list(plot1, plot2)) 

#筛选细胞，去掉低质量的细胞
All251 <- subset(All251, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)   
ncol(as.data.frame(All251[["RNA"]]@counts))

##将表达数据标准化
All251 <- NormalizeData(All251, normalization.method = "LogNormalize", scale.factor = 10000)
All251[["RNA"]]@data

#寻找高变基因
All251 <- FindVariableFeatures(All251, selection.method = "vst", nfeatures = 2000)
top10 <- head(VariableFeatures(All251), 10)
plot1 <- VariableFeaturePlot(All251)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot2

#scale全部基因
All251 <- ScaleData(All251, features = rownames(All251))
#pbmc <- ScaleData(pbmc) ##默认用高变基因来scale
All251 <- RunPCA(All251, features = VariableFeatures(object = All251))

print(All251[["pca"]], dims = 1:5, nfeatures = 5)
VizDimLoadings(All251, dims = 1:2, reduction = "pca")

DimPlot(All251, reduction = "pca")

DimHeatmap(All251, dims = 1:15, cells = 500, balanced = TRUE)

All251 <- JackStraw(All251, num.replicate = 100)
All251 <- ScoreJackStraw(All251, dims = 1:20)
JackStrawPlot(All251, dims = 1:20)

ElbowPlot(All251) 

All251 <- FindNeighbors(All251, dims = 1:20)
All251 <- FindClusters(All251, resolution = 0.5)

All251 <- RunUMAP(All251, dims = 1:20)
DimPlot(All251, reduction = "umap")

All251 <- RunTSNE(All251, dims = 1:20)
DimPlot(All251, reduction = "tsne")



All251.markers <- FindAllMarkers(All251, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)


if(!require(dplyr))install.packages("dplyr")
All251.markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
VlnPlot(All251, features = c("FOXP2"), slot = "counts", log = TRUE)

FeaturePlot(All251, features = c("FOXP2", "NTRK2","CXCL14","CHI3L1"),reduction = "tsne",split.by = "seurat_clusters")

top10 <- All251.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
DoHeatmap(All251, features = top10$gene) + NoLegend()















