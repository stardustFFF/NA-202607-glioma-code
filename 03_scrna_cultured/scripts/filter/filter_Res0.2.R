###重新更改mito percent,去除一些低质量细胞
#  filter_Res0.2.R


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
                       subset = nFeature_RNA > 1000 &
                         nFeature_RNA < 10000 &
                         percent.mt < 20)
vp <- VlnPlot(All251_Filter,features = c("nCount_RNA" ,"nFeature_RNA","percent.mt"))
ggsave( vp,file="outputs/filter/QCplot/Filter_QCplot.tiff",
        width = 3000 ,height = 1968 ,units =  "px",dpi = 300)
ggsave( vp,file="outputs/filter/QCplot/Filter_QCplot.pdf",
        width = 3000 ,height = 1968 ,units =  "px",dpi = 300)

# Seurat 内置的 cell cycle gene
cc.genes <- Seurat::cc.genes

# 如果是人类数据，直接用
All251_Filter  <- CellCycleScoring(
  All251_Filter ,
  s.features   = cc.genes$s.genes,
  g2m.features = cc.genes$g2m.genes,
  set.ident    = FALSE
)

All251_Filter <-  All251_Filter%>%
  Seurat::NormalizeData() %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>% 
  ScaleData(,vars.to.regress = c("S.Score", "G2M.Score"))

All251_Filter <- RunPCA(All251_Filter, npcs = 50, verbose = FALSE)
DimPlot(All251_Filter, group.by = "Phase")
ElbowPlot(All251_Filter)

DimHeatmap(All251_Filter, dims = 1:20, cells = 500, balanced = TRUE)
VizDimLoadings(All251_Filter, dims = 1:20, reduction = "pca",)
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


All251_Filter_harmony.2 <-  All251_Filter_harmony %>% 
  FindNeighbors(reduction = "harmony", dims = 1:20) %>% 
  FindClusters(resolution = 0.2) %>% 
  identity() 
All251_Filter_harmony.2 <- RunUMAP(All251_Filter_harmony.2,reduction = "harmony", dims = 1:20, n_threads = 8,) 

All251_Filter_harmony.2@meta.data$group <- factor(
  All251_Filter_harmony.2@meta.data$group, 
  levels = c("U251", "A251", "A251T", "A251R", "A251Tr", "A251Rr")
)
levels(All251_Filter_harmony.2@meta.data$group)
All251_Filter_harmony.2@meta.data$time <- factor(
  All251_Filter_harmony.2@meta.data$time, 
  levels = c("WT","CIN","Treat","Relapse")
)

# # 按 Phase 着色（最直观）
# DimPlot(All251_Filter_harmony.2 , group.by = "Phase",reduction = "umap",)
# FeaturePlot(All251_Filter_harmony.2 , reduction = "umap",features = c("S.Score", "G2M.Score"))


p1 <- DimPlot(All251_Filter_harmony.2 ,reduction = "umap", group.by = "seurat_clusters",
              split.by = "group", order = c(0:9),
               cols = named_colors_1,  # 使用命名向量
              ,pt.size=0.5,label = F,repel = TRUE,raster=F)+
  theme(axis.line = element_blank(),
        axis.ticks = element_blank(),axis.text = element_blank()
  )
p1

ggsave(p1,file="outputs/filter/All251_Filter_harmony0.2_UMAP_Sample_Cluster.pdf",width=12,height=5,dpi = 300)
ggsave(p1,file="outputs/filter/All251_Filter_harmony0.2_UMAP_Sample_Cluster.tif",width=12,height=5,dpi = 300)

p2 <- DimPlot(All251_Filter_harmony.2, reduction = "umap", group.by = "seurat_clusters",
              split.by = "time",order = c(0:9),
              cols = named_colors_1,  # 使用命名向量
              pt.size=0.5,label = F,label.size = 7 ,repel = TRUE,raster=F)+
  theme(axis.line = element_blank(),
        axis.ticks = element_blank(),axis.text = element_blank()
  )
p2

ggsave(p2,file="outputs/filter/All251_Filter_harmony0.2_UMAP_time_Cluster.pdf",width=12,height=5,dpi = 300)
ggsave(p2,file="outputs/filter/All251_Filter_harmony0.2_UMAP_time_Cluster.tif",width=12,height=5,dpi = 300)


sample_cols <- c("#E64B35","#DB72FB","#F39B7F","#ff7f0e","#4DBBD5","royalblue")

p3 <- DimPlot(All251_Filter_harmony.2, reduction = "umap", group.by = "group", pt.size=0.5,
              cols=sample_cols,
              label = F)+theme(
                axis.line = element_blank(),
                axis.ticks = element_blank(),axis.text = element_blank()
              )

p3

p4 <- DimPlot(All251_Filter_harmony.2, reduction = "umap", group.by = "seurat_clusters",
              cols = named_colors_1,pt.size=0.5, 
              label = T,label.size = 7 ,
              repel = TRUE)+theme(
                axis.line = element_blank(),
                axis.ticks = element_blank(),axis.text = element_blank()
              )
p4

ggsave(p3+p4,file="outputs/filter/All251_Filter_harmony.2_UMAP_merge_1.pdf",width=15,height=8)
ggsave(p3+p4,file="outputs/filter/All251_Filter_harmony.2_UMAP_merge_1.tif",width=15,height=8)

saveRDS(All251_Filter_harmony.2,'resource/All251_Filter_harmony0p2.rds')  


All251_Filter0.2Marker <- FindAllMarkers(All251_Filter_harmony.2)
write.csv(All251_Filter0.2Marker ,file = "outputs/filter/All251_Filter0.2Marker.csv",row.names = T)


############################################################
## 细胞比例分析：按照 time 和 group 统计 cluster 比例
## 追加在 A <- unique(Top5$gene) 后面
############################################################

library(dplyr)
library(ggplot2)
library(scales)
library(tidyr)

############################################################
## 1. 新建输出目录
############################################################

dir.create("outputs/filter/proportion", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/filter/proportion/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/filter/proportion/plots", recursive = TRUE, showWarnings = FALSE)

############################################################
## 2. 确认 metadata 信息
############################################################

## 使用当前对象
obj_prop <- All251_Filter_harmony.2

## 确认 cluster 列
if ("seurat_clusters" %in% colnames(obj_prop@meta.data)) {
  cluster_col <- "seurat_clusters"
} else if ("RNA_snn_res.0.2" %in% colnames(obj_prop@meta.data)) {
  cluster_col <- "RNA_snn_res.0.2"
} else {
  stop("没有找到 seurat_clusters 或 RNA_snn_res.0.2，请检查 metadata。")
}

## 设定 cluster 为 factor，保证顺序正确
obj_prop@meta.data[[cluster_col]] <- factor(
  obj_prop@meta.data[[cluster_col]],
  levels = sort(unique(as.numeric(as.character(obj_prop@meta.data[[cluster_col]]))))
)

## 设定 group 顺序
obj_prop@meta.data$group <- factor(
  obj_prop@meta.data$group,
  levels = c("U251", "A251", "A251T", "A251R", "A251Tr", "A251Rr")
)

## 设定 time 顺序
obj_prop@meta.data$time <- factor(
  obj_prop@meta.data$time,
  levels = c("WT", "CIN", "Treat", "Relapse")
)

## 提取 metadata
meta_prop <- obj_prop@meta.data %>%
  tibble::rownames_to_column("cell") %>%
  dplyr::select(
    cell,
    cluster = all_of(cluster_col),
    group,
    time
  )

## 检查
print(table(meta_prop$cluster))
print(table(meta_prop$group))
print(table(meta_prop$time))

############################################################
## 3. 设置颜色
############################################################

## cluster 颜色沿用你前面定义的 named_colors_1
cluster_levels <- levels(meta_prop$cluster)

## 如果 cluster 数量超过 named_colors_1，则自动补充颜色
if (length(cluster_levels) > length(named_colors_1)) {
  extra_cols <- colorRampPalette(RColorBrewer::brewer.pal(12, "Paired"))(
    length(cluster_levels)
  )
  cluster_cols <- setNames(extra_cols, cluster_levels)
} else {
  cluster_cols <- named_colors_1[cluster_levels]
}

## group 颜色
group_cols <- c(
  "U251"   = "#E64B35",
  "A251"   = "#DB72FB",
  "A251T"  = "#F39B7F",
  "A251R"  = "#ff7f0e",
  "A251Tr" = "#4DBBD5",
  "A251Rr" = "royalblue"
)

## time 颜色
time_colors <- c(
  "WT" = "#3C5488",
  "CIN"      = "#E64B35",
  "Treat"    = "#00A087",
  "Relapse"  = "#F39B7F"
)


############################################################
## 4. 按 time 统计每个 cluster 的细胞数量和比例
############################################################

cluster_count_by_time <- meta_prop %>%
  group_by(time, cluster) %>%
  summarise(n = n(), .groups = "drop") %>%
  tidyr::complete(
    time,
    cluster,
    fill = list(n = 0)
  )

cluster_prop_by_time <- cluster_count_by_time %>%
  group_by(time) %>%
  mutate(
    total_cells = sum(n),
    prop = n / total_cells,
    percent = prop * 100
  ) %>%
  ungroup()

write.csv(
  cluster_count_by_time,
  file = "outputs/filter/proportion/tables/cluster_count_by_time.csv",
  row.names = FALSE
)

write.csv(
  cluster_prop_by_time,
  file = "outputs/filter/proportion/tables/cluster_proportion_by_time.csv",
  row.names = FALSE
)

############################################################
## 5. 按 group 统计每个 cluster 的细胞数量和比例
############################################################

cluster_count_by_group <- meta_prop %>%
  group_by(group, cluster) %>%
  summarise(n = n(), .groups = "drop") %>%
  tidyr::complete(
    group,
    cluster,
    fill = list(n = 0)
  )

cluster_prop_by_group <- cluster_count_by_group %>%
  group_by(group) %>%
  mutate(
    total_cells = sum(n),
    prop = n / total_cells,
    percent = prop * 100
  ) %>%
  ungroup()

write.csv(
  cluster_count_by_group,
  file = "outputs/filter/proportion/tables/cluster_count_by_group.csv",
  row.names = FALSE
)

write.csv(
  cluster_prop_by_group,
  file = "outputs/filter/proportion/tables/cluster_proportion_by_group.csv",
  row.names = FALSE
)

############################################################
## 6. 反向统计：每个 cluster 内 time 的组成比例
############################################################

time_count_by_cluster <- meta_prop %>%
  group_by(cluster, time) %>%
  summarise(n = n(), .groups = "drop") %>%
  tidyr::complete(
    cluster,
    time,
    fill = list(n = 0)
  )

time_prop_by_cluster <- time_count_by_cluster %>%
  group_by(cluster) %>%
  mutate(
    total_cells = sum(n),
    prop = n / total_cells,
    percent = prop * 100
  ) %>%
  ungroup()

write.csv(
  time_count_by_cluster,
  file = "outputs/filter/proportion/tables/time_count_by_cluster.csv",
  row.names = FALSE
)

write.csv(
  time_prop_by_cluster,
  file = "outputs/filter/proportion/tables/time_proportion_by_cluster.csv",
  row.names = FALSE
)

############################################################
## 7. 反向统计：每个 cluster 内 group 的组成比例
############################################################

group_count_by_cluster <- meta_prop %>%
  group_by(cluster, group) %>%
  summarise(n = n(), .groups = "drop") %>%
  tidyr::complete(
    cluster,
    group,
    fill = list(n = 0)
  )

group_prop_by_cluster <- group_count_by_cluster %>%
  group_by(cluster) %>%
  mutate(
    total_cells = sum(n),
    prop = n / total_cells,
    percent = prop * 100
  ) %>%
  ungroup()

write.csv(
  group_count_by_cluster,
  file = "outputs/filter/proportion/tables/group_count_by_cluster.csv",
  row.names = FALSE
)

write.csv(
  group_prop_by_cluster,
  file = "outputs/filter/proportion/tables/group_proportion_by_cluster.csv",
  row.names = FALSE
)

############################################################
## 8. 作图：不同 time 中 cluster 的比例
############################################################

p_cluster_prop_time <- ggplot(
  cluster_prop_by_time,
  aes(x = time, y = prop, fill = cluster)
) +
  geom_bar(
    stat = "identity",
    width = 0.75,
    color = "black",
    linewidth = 0.2
  ) +
  scale_fill_manual(values = cluster_cols, drop = FALSE) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  theme_classic(base_size = 14) +
  labs(
    x = "Time",
    y = "Cell proportion",
    fill = "Cluster",
    title = "Cluster proportion across time points"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

p_cluster_prop_time

ggsave(
  filename = "outputs/filter/proportion/plots/Cluster_proportion_by_time.pdf",
  plot = p_cluster_prop_time,
  width = 6,
  height = 5
)

ggsave(
  filename = "outputs/filter/proportion/plots/Cluster_proportion_by_time.tif",
  plot = p_cluster_prop_time,
  width = 6,
  height = 5,
  dpi = 300
)

############################################################
## 9. 作图：不同 time 中 cluster 的细胞数量
############################################################

p_cluster_count_time <- ggplot(
  cluster_count_by_time,
  aes(x = time, y = n, fill = cluster)
) +
  geom_bar(
    stat = "identity",
    width = 0.75,
    color = "black",
    linewidth = 0.2
  ) +
  scale_fill_manual(values = cluster_cols, drop = FALSE) +
  theme_classic(base_size = 14) +
  labs(
    x = "Time",
    y = "Cell number",
    fill = "Cluster",
    title = "Cluster cell numbers across time points"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

p_cluster_count_time

ggsave(
  filename = "outputs/filter/proportion/plots/Cluster_number_by_time.pdf",
  plot = p_cluster_count_time,
  width = 6,
  height = 5
)

ggsave(
  filename = "outputs/filter/proportion/plots/Cluster_number_by_time.tif",
  plot = p_cluster_count_time,
  width = 6,
  height = 5,
  dpi = 300
)

############################################################
## 10. 作图：不同 group 中 cluster 的比例
############################################################

p_cluster_prop_group <- ggplot(
  cluster_prop_by_group,
  aes(x = group, y = prop, fill = cluster)
) +
  geom_bar(
    stat = "identity",
    width = 0.75,
    color = "black",
    linewidth = 0.2
  ) +
  scale_fill_manual(values = cluster_cols, drop = FALSE) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  theme_classic(base_size = 14) +
  labs(
    x = "Group",
    y = "Cell proportion",
    fill = "Cluster",
    title = "Cluster proportion across groups"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

p_cluster_prop_group

ggsave(
  filename = "outputs/filter/proportion/plots/Cluster_proportion_by_group.pdf",
  plot = p_cluster_prop_group,
  width = 7,
  height = 5
)

ggsave(
  filename = "outputs/filter/proportion/plots/Cluster_proportion_by_group.tif",
  plot = p_cluster_prop_group,
  width = 7,
  height = 5,
  dpi = 300
)

############################################################
## 11. 作图：不同 group 中 cluster 的细胞数量
############################################################

p_cluster_count_group <- ggplot(
  cluster_count_by_group,
  aes(x = group, y = n, fill = cluster)
) +
  geom_bar(
    stat = "identity",
    width = 0.75,
    color = "black",
    linewidth = 0.2
  ) +
  scale_fill_manual(values = cluster_cols, drop = FALSE) +
  theme_classic(base_size = 14) +
  labs(
    x = "Group",
    y = "Cell number",
    fill = "Cluster",
    title = "Cluster cell numbers across groups"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

p_cluster_count_group

ggsave(
  filename = "outputs/filter/proportion/plots/Cluster_number_by_group.pdf",
  plot = p_cluster_count_group,
  width = 7,
  height = 5
)

ggsave(
  filename = "outputs/filter/proportion/plots/Cluster_number_by_group.tif",
  plot = p_cluster_count_group,
  width = 7,
  height = 5,
  dpi = 300
)

############################################################
## 12. 作图：每个 cluster 内 time 的组成比例
############################################################

p_time_prop_cluster <- ggplot(
  time_prop_by_cluster,
  aes(x = cluster, y = prop, fill = time)
) +
  geom_bar(
    stat = "identity",
    width = 0.75,
    color = "black",
    linewidth = 0.2
  ) +
  scale_fill_manual(values = time_cols, drop = FALSE) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  theme_classic(base_size = 14) +
  labs(
    x = "Cluster",
    y = "Cell proportion",
    fill = "Time",
    title = "Time composition in each cluster"
  )

p_time_prop_cluster

ggsave(
  filename = "outputs/filter/proportion/plots/Time_composition_in_each_cluster.pdf",
  plot = p_time_prop_cluster,
  width = 7,
  height = 5
)

ggsave(
  filename = "outputs/filter/proportion/plots/Time_composition_in_each_cluster.tif",
  plot = p_time_prop_cluster,
  width = 7,
  height = 5,
  dpi = 300
)

############################################################
## 13. 作图：每个 cluster 内 group 的组成比例
############################################################

p_group_prop_cluster <- ggplot(
  group_prop_by_cluster,
  aes(x = cluster, y = prop, fill = group)
) +
  geom_bar(
    stat = "identity",
    width = 0.75,
    color = "black",
    linewidth = 0.2
  ) +
  scale_fill_manual(values = group_cols, drop = FALSE) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  theme_classic(base_size = 14) +
  labs(
    x = "Cluster",
    y = "Cell proportion",
    fill = "Group",
    title = "Group composition in each cluster"
  )

p_group_prop_cluster

ggsave(
  filename = "outputs/filter/proportion/plots/Group_composition_in_each_cluster.pdf",
  plot = p_group_prop_cluster,
  width = 8,
  height = 5
)

ggsave(
  filename = "outputs/filter/proportion/plots/Group_composition_in_each_cluster.tif",
  plot = p_group_prop_cluster,
  width = 8,
  height = 5,
  dpi = 300
)

############################################################
## 14. 输出宽格式比例表，方便查看和作图
############################################################

cluster_prop_by_time_wide <- cluster_prop_by_time %>%
  dplyr::select(time, cluster, percent) %>%
  tidyr::pivot_wider(
    names_from = cluster,
    values_from = percent,
    values_fill = 0
  )

write.csv(
  cluster_prop_by_time_wide,
  file = "outputs/filter/proportion/tables/cluster_proportion_by_time_wide_percent.csv",
  row.names = FALSE
)

cluster_prop_by_group_wide <- cluster_prop_by_group %>%
  dplyr::select(group, cluster, percent) %>%
  tidyr::pivot_wider(
    names_from = cluster,
    values_from = percent,
    values_fill = 0
  )

write.csv(
  cluster_prop_by_group_wide,
  file = "outputs/filter/proportion/tables/cluster_proportion_by_group_wide_percent.csv",
  row.names = FALSE
)

############################################################
## 15. 保存对象
############################################################

saveRDS(
  obj_prop,
  file = "resource/All251_Filter_harmony0p2_with_proportion_meta.rds"
)

cat("\nCell proportion analysis finished.\n")
cat("Results saved to outputs/filter/proportion/\n")














