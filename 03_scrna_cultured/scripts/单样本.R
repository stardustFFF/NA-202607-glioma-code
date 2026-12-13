if(!require(multtest))BiocManager::install("multtest")
if(!require(Seurat))install.packages("Seurat")
if(!require(dplyr))install.packages("dplyr")
if(!require(patchwork))install.packages("patchwork")
if(!require(R.utils))install.packages("R.utils")


rm(list = ls());gc()#删除所有环境变量整理内存空间

####创建可供harmony合并的seurat对象

createHarmonySeurat <- function(dir, nfeature.low  = 200, nfeature.high = 2500,per.mt = 5,npcs = 50, verbose= TRUE) {
  if(!require(multtest))BiocManager::install("multtest")
  if(!require(Seurat))install.packages("Seurat")
  if(!require(dplyr))install.packages("dplyr")
  if(!require(patchwork))install.packages("patchwork")
  if(!require(R.utils))install.packages("R.utils")
  
  if(verbose) message("[1] Reading 10X data ...")
  test.data <- Read10X(data.dir = dir)
  
  if(verbose) message("[2] Creating Seurat object ...")
  test <- CreateSeuratObject(counts =test.data, project = "test")
  
  if(verbose) message("[3] %MT calculation ...")
  test[["percent.mt"]] <- PercentageFeatureSet(test, pattern = "^MT-")
  test<- test[, !is.na(test$percent.mt)]
  
  if(verbose) message("[4] QC plots ...")
  vp <- VlnPlot(test,
                features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                ncol = 3)
  p1 <- FeatureScatter(test, feature1 = "nCount_RNA", feature2 = "percent.mt")
  p2 <- FeatureScatter(test, feature1 = "nCount_RNA", feature2 = "nFeature_RNA",)
  if (!requireNamespace("patchwork", quietly = TRUE)) install.packages("patchwork")
  qp <- patchwork::wrap_plots(p1, p2, ncol = 2)
  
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

A251.data <- Read10X(data.dir = "rawdata/2.Summary/A251/filtered_feature_bc_matrix/")

A251 <- CreateSeuratObject(counts = A251.data, project = "A251",min.cells = 3,min.features = 200)


ncol(A251Rr)
ncol(A251Rr.data)

A251Rr_1[["percent.mt"]] <- PercentageFeatureSet(A251Rr_1, pattern = "^MT-") 

head(A251Rr@meta.data,5)

VlnPlot(A251Rr,features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)


plot1 <- FeatureScatter(A251Rr, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(A251Rr, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
if(!require(patchwork))install.packages("patchwork")
CombinePlots(plots = list(plot1, plot2)) 

#筛选细胞，去掉低质量的细胞
A251Rr_1 <- subset(A251Rr_1, subset = nFeature_RNA > 200 & percent.mt < 5)   
ncol(as.data.frame(A251Rr[["RNA"]]@counts))

##将表达数据标准化
A251Rr <- NormalizeData(A251Rr, normalization.method = "LogNormalize", scale.factor = 10000)
A251Rr[["RNA"]]@data

#寻找高变基因
A251Rr <- FindVariableFeatures(A251Rr, selection.method = "vst", nfeatures = 2000)
top10 <- head(VariableFeatures(A251Rr), 10)
plot1 <- VariableFeaturePlot(A251Rr)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot2

#scale全部基因
A251Rr <- ScaleData(A251Rr, features = rownames(A251Rr))
#pbmc <- ScaleData(pbmc) ##默认用高变基因来scale
A251Rr <- RunPCA(A251Rr, features = VariableFeatures(object = A251Rr))


print(A251Rr[["pca"]], dims = 1:5, nfeatures = 5)
VizDimLoadings(A251Rr, dims = 1:2, reduction = "pca")

DimPlot(A251Rr, reduction = "pca")

DimHeatmap(A251Rr, dims = 1:15, cells = 500, balanced = TRUE)












