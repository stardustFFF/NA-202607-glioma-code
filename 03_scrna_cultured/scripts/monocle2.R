#   monocle2    ------
rm(list=ls())
gc()

.libPaths()
library(export)
library(ggplot2)
library(Seurat)
library(monocle)
library(dplyr)
library(patchwork)


#### 1.数据准备与格式转换    ----------

sce.obj <- readRDS("resource/All251_harmony0.6.rds")

data <- as(as.matrix(sce.obj@assays$RNA@counts), 'sparseMatrix')

pd <- new('AnnotatedDataFrame',
          data = sce.obj@meta.data)
fData <- data.frame(gene_short_name = row.names(data), 
                    row.names = row.names(data))
fd <- new('AnnotatedDataFrame', data = fData)
mycds <- newCellDataSet(data,
                        phenoData = pd,
                        featureData = fd,
                        expressionFamily = negbinomial.size())
class(mycds)
## [1] "CellDataSet"
## attr(,"package")
## [1] "monocle"
#果然，完美运行


#再换回去 cds => seurat.obj
as.data.frame(mycds@phenoData@data)[1:4,1:4]
##                  orig.ident nCount_RNA nFeature_RNA percent.mt
## AAACATACAACCAC-1     pbmc3k       2419          779  3.0177759
## AAACATTGAGCTAC-1     pbmc3k       4903         1352  3.7935958
## AAACATTGATCAGC-1     pbmc3k       3147         1129  0.8897363
## AAACCGTGCTTCCG-1     pbmc3k       2639          960  1.7430845
names(mycds@phenoData@data)
## [1] "orig.ident"      "nCount_RNA"      "nFeature_RNA"    "percent.mt"     
## [5] "RNA_snn_res.0.5" "seurat_clusters" "celltype"        "Size_Factor"
class(mycds@assayData$exprs)
## [1] "dgCMatrix"
## attr(,"package")
## [1] "Matrix"

m2seurat <- CreateSeuratObject(counts = mycds@assayData$exprs,
                               meta.data = mycds@phenoData@data)
class(m2seurat)#没问题
## [1] "Seurat"
## attr(,"package")
## [1] "SeuratObject"

#####  monocle降维分群等分析   ------

# 1.预处理
mycds <- estimateSizeFactors(mycds)
mycds <- estimateDispersions(mycds)

# #质控(可选) 去除死细胞、空液滴、碎细胞液滴、双液滴，提高计算准确度、降低运算时间
mycds <- detectGenes(mycds, min_expr = 0.1)
head(fData(mycds))
mycds_expressed_genes <- row.names(subset(fData(mycds),
                                          num_cells_expressed >= 10))
mycds_expressed_genes[1:5]
mycds <- mycds[mycds_expressed_genes,]
length(row.names(sce.obj))
length(mycds_expressed_genes)

# 2.降维，分群，鉴定
# 
# future::plan("multisession", workers = 10)
# 
# seu.marker <- FindAllMarkers(sce.obj)
# top10gene <- seu.marker %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC) 



##   拟时序分析    ---------

#   1、非监督式拟时序

##### 正式开始拟时序
#1、按照cluster基因做拟时序
mycds <- newCellDataSet(data,
                        phenoData = pd,
                        featureData = fd,
                        expressionFamily = negbinomial.size())
mycds <- estimateSizeFactors(mycds)
mycds <- estimateDispersions(mycds, cores=10, relative_expr = TRUE)
mycds <- detectGenes(mycds, min_expr = 0.1)#看看哪些基因表达了
fData(mycds)$use_for_ordering <-
  fData(mycds)$num_cells_expressed > 0.05 * ncol(mycds)

expr.genes <- fData(mycds)$gene_short_name[fData(mycds)$use_for_ordering]
mycds <- setOrderingFilter(mycds, ordering_genes =expr.genes )
mycds <- reduceDimension(mycds, max_components = 2, method = 'DDRTree')
#mycds <- orderCells(mycds)

plot_ordering_genes(mycds)

mycds <- reduceDimension(mycds,
                         max_components = 2,
                         norm_method = 'log',
                         num_dim = 3,
                         reduction_method = 'tSNE',
                         verbose = T)

mycds <- clusterCells(mycds,
                      rho_threshold = 2,
                      delta_threshold = 4,
                      skip_rho_sigma = T,
                      verbose = F)

plot_cell_clusters(mycds, color_by = 'as.factor(Cluster)')

clustering_DEG_genes <-
  differentialGeneTest(mycds[mycds_expressed_genes,],
                       fullModelFormulaStr = '~Cluster',
                       cores = 10)

mycds_ordering_genes <-row.names(clustering_DEG_genes)[order(clustering_DEG_genes$qval)][1:1000]

#dpFreature选前1000，大概5%的样子

mycds <- setOrderingFilter(mycds,
                           ordering_genes = mycds_ordering_genes)

mycds <- reduceDimension(mycds, method = 'DDRTree')

suppressWarnings(mycds <-orderCells(mycds))

plot_cell_trajectory(mycds, color_by = "Pseudotime")




