# 方案一：Monocle 3 拟时序分析（推荐）  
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


named_colors_1 <- c("0" = "#a6cee3", "1" = "#1f78b4", "2" = "#b2df8a",
                    "3" = "#e31a1c", "4" = "#fb9a99", "5" ="#33a02c" ,
                    "6" = "#fdbf6f", "7" = "#ff7f00", "8" = "#cab2d6", "9" = "#6a3d9a") 

group_colors <- c(
  "WT"      = "#3C5488",
  "CIN"     = "#E64B35",
  "Treat"   = "#00A087",
  "Relapse" = "#F39B7F"
)

# 从Seurat对象提取数据
sobj <- readRDS("resource/All251_harmony0.6.rds")


## 1：降维，默认是"Aligned"方式，monocle降维     -----------------
cds <- new_cell_data_set(as(as.matrix(sobj@assays$RNA@counts), 'sparseMatrix'),#表达值得稀疏矩阵
                                cell_metadata = as.data.frame(sobj@meta.data),#metadata
                                gene_metadata = data.frame(gene_short_name = row.names(sobj),#基因对照信息 
                                row.names = row.names(sobj)))

#save_monocle_objects(cds = cds,directory_path = "resource/All251_harmony0.6toCDS")

# 上述保存转格式后得cds文件，下面进行monocle3分析
cds <- preprocess_cds(cds, num_dim = 100)#抽平、预处理，这一步默认调用最大线程
names(colData(cds))           #查看数据包含内容，选择下面去什么参数进行批次效应
cds <- align_cds(cds, alignment_group = "group")      #去除批次效应，看起来要比Seurat中方便的多

cds <- reduce_dimension(cds,cores=8)#Aligned 降维，调用多线程
# ##可以改UMAP，但是想要UMAP可重复性，需要set 'umap.fast_sgd = FALSE' and 'cores = 1'
cds <- reduce_dimension(cds,reduction_method = 'UMAP' , cores=1, umap.fast_sgd = FALSE)

## 聚类分群
cds <- cluster_cells(cds,reduction_method = 'UMAP')#不能手动调用多线程，但是其实这步运算起来很快
## 拟时序
cds <- learn_graph(cds)   #这一步就有点慢了，即使我们的数据很小，这步主要是通过降维数据执行reversed graph embedding(RGE)算法

get_earliest_principal_node <- function(cds, my_select="WT"){ 
  cell_ids <- which(colData(cds)[, "time"] == my_select) 
  closest_vertex <-  cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex 
  closest_vertex <- as.matrix(closest_vertex[colnames(cds), ]) 
  root_pr_nodes <-  igraph::V(principal_graph(cds)[["UMAP"]])$name[as.numeric(names  (which.max(table(closest_vertex[cell_ids,]))))]   
  root_pr_nodes}

cds <- order_cells(cds, root_pr_nodes=get_earliest_principal_node(cds))

myselect <- function(cds,select.classify,my_select){  cell_ids <- which(colData(cds)[,select.classify] == my_select) 
closest_vertex <-  cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
root_pr_nodes <-  igraph::V(principal_graph(cds)[["UMAP"]])$name[as.numeric(names
                                    (which.max(table(closest_vertex[cell_ids,]))))]  
                            root_pr_nodes}

cds <- order_cells(cds, root_pr_nodes=myselect(cds,select.classify = 'time',                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                      
                                                         my_select = "WT"))

plot_cells(cds)

plot_cells(cds, reduction_method="UMAP", 
           color_cells_by="time",  
           cell_size = 0.5, 
           group_label_size = 3,
           label_cell_groups=T,
           label_leaves=TRUE,    #展示分支 
           label_branch_points=TRUE) +scale_color_manual(values = group_colors) #展示分支节点

p1 <- plot_cells(cds,color_cells_by = "pseudotime", 
           label_cell_groups=FALSE,
           label_leaves=FALSE, 
           label_branch_points=FALSE,
           graph_label_size=1.5)|plot_cells(cds, 
            color_cells_by = "seurat_clusters", 
           label_cell_groups=FALSE,                                                                                                                                                                        
           label_leaves=FALSE,
           label_branch_points=FALSE,                                                                                                                                                                
           graph_label_size=1.5)+scale_color_manual(values = named_colors_1)
 
p1
graph2pdf(p1,, file="outputs/res0.6/monocle3/pseudotime_cluster.pdf", font = "Arial",   
          height = 6,width=13, bg = "transparent")

p2 <- plot_genes_in_pseudotime(cds[1:5,],
                         color_cells_by="group",
                         min_expr=0.5)

# ## 3D版的拟时序
# cds_3d <- reduce_dimension(cds, max_components = 3)
# cds_3d <- cluster_cells(cds_3d)
# cds_3d <- learn_graph(cds_3d)
# cds <- order_cells(cds, 
#                    root_pr_nodes=myselect(cds,select.classify = 'time',
#                   my_select = "WT") 
#                    )
# cds_3d_plot_obj <- plot_cells_3d(cds_3d, color_cells_by="time")
# cds_3d_plot_obj


#3.可视化与生物学解读 
#r
#复制
cds <- load_monocle_objects(directory_path = "resource/All251_CDS0.6")

# 可视化1：伪时间着色
p1 <- plot_cells(cds,
                 color_cells_by = "pseudotime",
                 show_trajectory_graph = TRUE,
                 trajectory_graph_color = "black") +
  scale_color_gradientn(colors = c("blue", "yellow", "red")) +
  ggtitle("Pseudotime: Cluster 2→6→7") +
  theme_bw()

# 可视化2：簇间演化关系
p2 <- plot_cells(cds, 
                 color_cells_by = "seurat_clusters",
                 label_cell_groups = TRUE) +
  ggtitle("Cell Clusters on Trajectory")

# 可视化3：关键基因动态表达


genes_to_plot <- "FOXP2"
plot_genes_in_pseudotime(cds[genes_to_plot],
                               color_cells_by = "pseudotime")

graph2tif(file="outputs/res0.6/monocle3/F2_pseudotime.tiff",width = 4,height =2)
graph2pdf(file="outputs/res0.6/monocle3/F2_pseudotime.pdf",width = 4,height =2)

genes_to_plot <- c( "NTRK2", "COL3A1", "S100B", "LAMA4", "MDK","PCSK5")
plot_genes_in_pseudotime(cds[genes_to_plot],nrow = 2,ncol = 3,
                               color_cells_by = "pseudotime")

graph2tif(file="outputs/res0.6/monocle3/candidated_pseudotime.tiff",width = 12,height =5)
graph2pdf(file="outputs/res0.6/monocle3/candidate _pseudotime.pdf",width = 12,height =5)
OAS <- c("OAS1","OAS2","OAS3")
plot_genes_in_pseudotime(cds[OAS],
                         color_cells_by = "pseudotime",ncol = 4)
graph2tif(file="outputs/res0.6/monocle3/OAS_pseudotime.tiff",width = 11,height =4)
graph2pdf(file="outputs/res0.6/monocle3/OAS_pseudotime.pdf",width = 11,height =4)
          
          
#save_monocle_objects(cds = cds,directory_path = "resource/All251_CDS0.6")
##      返回seurat可视化    20260112    
#
pseudotime(cds)
head(pseudotime(cds))

colData(cds)$pseudotime <- pseudotime(cds)


sobj$pseudotime <- colData(cds)$pseudotime[colnames(sobj)]

sobj$pseudotime[is.infinite(sobj$pseudotime)] <- NA
FeaturePlot(
  sobj,
  features = "pseudotime",
  reduction = "umap",
  cols = c("#f0f0f0", "#d73027")
)

#####    排图逻辑？？？     ---
A <- DimPlot(
  sobj,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  cols = named_colors_1)
A
ggsave(A,path = "outputs/res0.6/monocle3/cluster-groupUMAP.pdf",dpi=300,width = 6,height =7 )

B1 <- plot_cells(cds,color_cells_by = "pseudotime",
                 reduction_method = "UMAP",
                 label_cell_groups = T,
                 label_groups_by_cluster = T,
                 labels_per_group = 1,
                 label_leaves = T,
                 label_branch_points = F,
                 graph_label_size = 3,
                 cell_stroke = 0.1,
                 cell_size = 0.5,
                 alpha =1,rasterize=F,
                 trajectory_graph_segment_size = 0.8,trajectory_graph_color = "white"
)
B1
B <- plot_cells(
  cds,
  color_cells_by = "seurat_clusters",
  label_cell_groups = F,
  label_leaves = F,
  label_branch_points = F,
  graph_label_size = 4,
  cell_size = 0.5,
  trajectory_graph_segment_size = 1,trajectory_graph_color = "white"
)+scale_color_manual(values = named_colors_1)

B1|B
graph2pdf(file = "outputs/res0.6/monocle3/psedutime+cluster.pdf",width = 10,height =7 )
graph2tif(file = "outputs/res0.6/monocle3/psedutime+cluster.tiff",width = 10,height =7 )


C <- FeaturePlot(
  sobj,
  features = "pseudotime",
  reduction = "umap",
  cols = viridis::plasma(100),
  pt.size = 0.4
)
C
graph2pdf(file = "outputs/res0.6/monocle3/seurat-pseudotime.pdf",width = 5,height = 4 )
graph2tif(file = "outputs/res0.6/monocle3/seurat-pseudotime.tiff",width = 5,height = 4 )

##Panel D    
#cluster 在 pseudotime 上的分布（非常重要）

library(ggplot2)

df <- sobj@meta.data

D1 <- ggplot(df, aes(
  x = seurat_clusters,
  y = pseudotime,
  fill = seurat_clusters
)) +
  geom_boxplot(outlier.size = 0.3) +
  scale_fill_manual(values = named_colors_1) +
  theme_classic()
D1
graph2pdf(file = "outputs/res0.6/monocle3/boxplot-pseudotime.pdf",width = 5,height = 4 )
graph2tif(file = "outputs/res0.6/monocle3/boxplot-pseudotime.tiff",width = 5,height = 4 )

library(ggridges)

D2 <- ggplot(df, aes(
  x = pseudotime,
  y = seurat_clusters,
  fill = seurat_clusters,
)) +
  geom_density_ridges(scale = 2) +
  scale_fill_manual(values = named_colors_1) +
  theme_classic()
D2
graph2pdf(file = "outputs/res0.6/monocle3/ridges-pseudotime.pdf",width = 5,height = 4 )
graph2tif(file = "outputs/res0.6/monocle3/ridges-pseudotime.tiff",width = 5,height = 4 )


D3 <- ggplot(df, aes(
  x = pseudotime,
  y = time,
  fill = time,
)) +
  geom_density_ridges(scale = 2) +
  scale_fill_manual(values = group_colors) +
  theme_classic()
D3
graph2pdf(file = "outputs/res0.6/monocle3/ridges-pseudotime.pdf",width = 5,height = 4 )
graph2tif(file = "outputs/res0.6/monocle3/ridges-pseudotime.tiff",width = 5,height = 4 )




##2：使用seurat的降维信息作图分析   -----------

seurat2cds <- new_cell_data_set(as(as.matrix(sobj@assays$RNA@counts), 'sparseMatrix'),#表达值得稀疏矩阵
                         cell_metadata = as.data.frame(sobj@meta.data),#metadata
                         gene_metadata = data.frame(gene_short_name = row.names(sobj),#基因对照信息 
                                                    row.names = row.names(sobj)))

#save_monocle_objects(cds = seurat2cds,directory_path = "resource/All251_harmony0.6toCDS")

# 上述保存转格式后得cds文件，下面进行monocle3分析
seurat2cds <- preprocess_cds(seurat2cds , num_dim = 100)#抽平、预处理，这一步默认调用最大线程
names(colData(seurat2cds ))           #查看数据包含内容，选择下面去什么参数进行批次效应
seurat2cds <- align_cds(seurat2cds , alignment_group = "group")      #去除批次效应，看起来要比Seurat中方便的多

# ===== 关键步骤：写入 Seurat 的 UMAP 
umap_seurat <- Embeddings(sobj, reduction = "umap")
umap_seurat <- umap_seurat[colnames(seurat2cds ), ]  # 顺序对齐（非常重要）
reducedDims(seurat2cds )$UMAP <- umap_seurat

seurat2cds  <- cluster_cells(seurat2cds , reduction_method = 'UMAP')
seurat2cds  <- learn_graph(seurat2cds )

get_earliest_principal_node <- function(seurat2cds , my_select="WT"){
  cell_ids <- which(colData(seurat2cds )[, "time"] == my_select)
  closest_vertex <-  seurat2cds @principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(closest_vertex[colnames(seurat2cds ), ])
  root_pr_nodes <-  igraph::V(principal_graph(seurat2cds )[["UMAP"]])$name[as.numeric(names  (which.max(table(closest_vertex[cell_ids,]))))]
  root_pr_nodes}

seurat2cds  <- order_cells(seurat2cds , root_pr_nodes=get_earliest_principal_node(seurat2cds ))

myselect <- function(seurat2cds ,select.classify,my_select){  cell_ids <- which(colData(seurat2cds )[,select.classify] == my_select) 
closest_vertex <-  seurat2cds @principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
closest_vertex <- as.matrix(closest_vertex[colnames(seurat2cds ), ])
root_pr_nodes <-  igraph::V(principal_graph(seurat2cds )[["UMAP"]])$name[as.numeric(names
                                                                            (which.max(table(closest_vertex[cell_ids,]))))]  
root_pr_nodes}

seurat2cds  <- order_cells(seurat2cds , root_pr_nodes=myselect(seurat2cds ,select.classify = 'time',                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                      
                                               my_select = "WT"))

plot_cells(seurat2cds )

plot_cells(seurat2cds , reduction_method="UMAP", 
           color_cells_by="time",  
           cell_size = 0.5, 
           group_label_size = 3,
           label_cell_groups=T,
           label_leaves=TRUE,    #展示分支 
           label_branch_points=TRUE)  #展示分支节点

p1 <- plot_cells(seurat2cds ,color_cells_by = "pseudotime", 
                 label_cell_groups=FALSE,
                 label_leaves=FALSE, 
                 label_branch_points=FALSE,
                 graph_label_size=1.5)|plot_cells(seurat2cds , 
                                                  color_cells_by = "seurat_clusters", 
                                                  label_cell_groups=FALSE,                                                                                                                                                                        
                                                  label_leaves=FALSE,
                                                  label_branch_points=FALSE,                                                                                                                                                                
                                                  graph_label_size=1.5)+scale_color_manual(values = named_colors_1)

p1
graph2pdf(p1,, file="outputs/res0.6/monocle3/pseudotime_cluster.pdf", font = "Arial",   
          height = 6,width=13, bg = "transparent")

p2 <- plot_genes_in_pseudotime(seurat2cds [1:5,],
                               color_cells_by="group",
                               min_expr=0.5)

save_monocle_objects(cds = seurat2cds,directory_path = "resource/CDS+SeuratUMAP")

##      返回seurat可视化    20260112    
#
pseudotime(seurat2cds )
head(pseudotime(seurat2cds ))

colData(seurat2cds )$pseudotime <- pseudotime(seurat2cds )


sobj$pseudotime <- colData(seurat2cds )$pseudotime[colnames(sobj)]

sobj$pseudotime[is.infinite(sobj$pseudotime)] <- NA
FeaturePlot(
  sobj,
  features = "pseudotime",
  reduction = "umap",
  cols = c("#f0f0f0", "#d73027")
)

#####    排图逻辑？？？     ---
A <- DimPlot(
  sobj,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  cols = named_colors_1
)

B <- plot_cells(
  seurat2cds ,
  color_cells_by = "seurat_clusters",
  label_cell_groups = FALSE,
  label_leaves = TRUE,
  label_branch_points = TRUE
)+scale_color_manual(values = named_colors_1)


c <- FeaturePlot(
  sobj,
  features = "pseudotime",
  reduction = "umap",
  cols = c("#f0f0f0", "#d73027")
)


##Panel D    
#cluster 在 pseudotime 上的分布（非常重要）

library(ggplot2)

df <- sobj@meta.data

D1 <- ggplot(df, aes(
  x = seurat_clusters,
  y = pseudotime,
  fill = seurat_clusters
)) +
  geom_boxplot(outlier.size = 0.3) +
  scale_fill_manual(values = named_colors_1) +
  theme_classic()
D1


library(ggridges)

D2 <- ggplot(df, aes(
  x = pseudotime,
  y = seurat_clusters,
  fill = seurat_clusters,
)) +
  geom_density_ridges(scale = 2) +
  scale_fill_manual(values = named_colors_1) +
  theme_classic()
D2
#Panel E：marker gene 沿 pseudotime 变化

FeaturePlot(sobj, features = c("FOXP2", "ISG15"))


