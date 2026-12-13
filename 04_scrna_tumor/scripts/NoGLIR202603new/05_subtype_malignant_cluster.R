library(Seurat)
library(dplyr)
library(ggplot2)
library(scales)
library(patchwork)
library(clusterProfiler)
library(org.Mm.eg.db)
library(enrichplot)
library(ReactomePA)
library(reshape2)
library(pheatmap)



#####  颜色  ###############

named_colors_1 <-  c(
  # Wildtype组 - 蓝色系
  "GL_1" = "#1F77B4",      # 蓝色
  "GL_2" = "#AEC7E8",      # 浅蓝色
  "GL_3" = "#2CA02C",      # 绿色
  "GL_4" = "#98DF8A",      # 浅绿色
  # CIN组 - 橙色系
  "AZ_1" = "#FF7F0E",      # 橙色
  "AZ_2" = "#FFBB78",      # 浅橙色
  "AZ_3" = "#D62728",      # 红色
  # Treat组 - 紫色系
  "AZIR_1" = "#9467BD",    # 紫色
  "AZIR_2" = "#C5B0D5",    # 浅紫色
  "AZIR_3" = "#8C564B",    # 棕色
  "AZIR_4" = "#C49C94",    # 浅棕色
  # Relapse组 - 粉色系
  "AZIRre_1" = "#E377C2",  # 粉色
  "AZIRre_2" = "#F7B6D2",  # 浅粉色
  "AZIRre_3" = "#7F7F7F" # 灰色
)
group_colors <- c(
  "Wildtype" = "#3C5488",
  "CIN"      = "#E64B35",
  "Treat"    = "#00A087",
  "Relapse"  = "#F39B7F"
)

named_colors_27 <- c(
  "0"  = "#E41A1C",  # 红色
  "1"  = "#377EB8",  # 蓝色
  "2"  = "#4DAF4A",  # 绿色
  "3"  = "#984EA3",  # 紫色
  "4"  = "#FF7F00",  # 橙色
  "5"  = "#FFFF33",  # 黄色
  "6"  = "#A65628",  # 棕色
  "7"  = "#F781BF",  # 粉色
  "8"  = "#66C2A5",  # 青绿色
  "9"  = "#FC8D62",  # 浅橙色
  "10" = "#8DA0CB",  # 浅蓝色
  "11" = "#E78AC3",  # 浅粉色
  "12" = "#A6D854",  # 黄绿色
  "13" = "#FFD92F",  # 金黄色
  "14" = "#E5C494",  # 米色
  "15" = "#8DD3C7",  # 薄荷绿
  "16" = "#BEBADA",  # 淡紫色
  "17" = "#FB8072",  # 珊瑚红
  "18" = "#80B1D3",  # 天蓝色
  "19" = "#FDB462",  # 杏色
  "20" = "#B3DE69",  # 草绿色
  "21" = "#FCCDE5",  # 樱花粉
  "22" = "#BC80BD",  # 兰花紫
  "23" = "#CCEBC5",  # 淡绿色
  "24" = "#FFED6F",  # 柠檬黄
  "25" = "#1B9E77",  # 深青色
  "26" = "#D95F02"   # 深橙色
)
cluster_colors <- c(
  "0"  = "#F46D6B",  # Malignant_Cells_0
  "1"  = "#FEE08B",  # Microglia_Macrophages_1
  "2"  = "#FDC97A",  # Microglia_Macrophages_2
  "3"  = "#E34A42",  # Malignant_Cells_3
  "4"  = "#7BC87C",  # Endothelial_Cells_4
  "5"  = "#1F78B4",  # NKT_cells_5
  "6"  = "#FDBF6F",  # Microglia_Macrophages_6
  "7"  = "#D73027",  # Malignant_Cells_7
  "8"  = "#FFD92F",  # Ribo_high_state_8
  "9"  = "#F4A259",  # Microglia_Macrophages_9
  "10" = "#A6CEE3",  # T_cells_10
  "11" = "#984EA3",  # NK_cells_11
  "12" = "#CAB2D6",  # Dendritic_cells_12
  "13" = "#E08214",  # Microglia_Macrophages_13
  "14" = "#33A02C",  # Endothelial_Cells_14
  "15" = "#B2DF8A",  # Pericytes_15
  "16" = "#8DA0CB",  # Radial_Glia_Cells_16
  "17" = "#FB9A99",  # B_cells_17
  "18" = "#6A3D9A",  # proliferative_NKT_cells_18
  "19" = "#F4A6C1",  # Neutrophils_19
  "20" = "#FDAE61",  # Malignant_Cells_20
  "21" = "#E66101",  # Astrocytes_21
  "22" = "#B71C1C",  # Malignant_Cells_22
  "23" = "#1B7837",  # Endothelial_Cells_23
  "24" = "#8E1515",  # Malignant_Cells_24
  "25" = "#B35806"   # Microglia_Macrophages_25
)
celltype_colors <- c(
  "Malignant_Cells"         = "#D73027",  # 红
  "Microglia_Macrophages"   = "#FDBF6F",  # 浅橙
  "Endothelial_Cells"       = "#33A02C",  # 绿
  "Pericytes"               = "#B2DF8A",  # 浅绿
  "NKT_cells"               = "#1F78B4",  # 蓝
  "proliferative_NKT_cells" = "#6A3D9A",  # 紫
  "T_cells"                 = "#A6CEE3",  # 浅蓝
  "NK_cells"                = "#984EA3",  # 紫红
  "B_cells"                 = "#FB9A99",  # 粉
  "Neutrophils"             = "pink",  # 粉红
  "Dendritic_cells"         = "#CAB2D6",  # 淡紫
  "Astrocytes"              = "#FF7F00",  # 橙
  "Radial_Glia_Cells"       = "#8DA0CB",  # 蓝紫
  "Ribo_high_state"         = "#FFD92F"   # 黄
)



# 1. 读取数据并提取目标细胞   ===============================
seurat_obj <- readRDS("outputs/NoGLIR/rds/seurat_harmony_NoGLIR_annotated_manual_new.rds")

cat("原始数据信息：
")
cat("总细胞数:", ncol(seurat_obj), "
")
cat("细胞类型分布：
")
print(table(seurat_obj$cell_type))
cat("
")
seurat_obj$group <- factor(
  seurat_obj$group ,
  levels = c(
    "Wildtype",
    "CIN",
    "Treat",
    "Relapse"
  )
)
seurat_obj$sample <- factor(
  seurat_obj$sample ,
  levels = c(
  "GL_1","GL_2","GL_3","GL_4",
  "AZ_1","AZ_2","AZ_3" ,
  "AZIR_1","AZIR_2","AZIR_3","AZIR_4",
  "AZIRre_1" ,"AZIRre_2","AZIRre_3"
)
)
# 提取glioma相关和unknown细胞

glioma_cells <- subset(seurat_obj, subset = cell_type %in% "Malignant_Cells")

cat("提取的细胞信息：
")
cat("Glioma相关细胞数:", ncol(glioma_cells), "
")
cat("细胞类型分布：\n")
  print(table(glioma_cells$seurat_clusters))
cat("
")

# 创建输出目录
out_dir <- "outputs/NoGLIR/Glioma_Subtyping/NewAnno"
marker_dir <- "outputs/NoGLIR/Glioma_Subtyping/NewAnno/markers"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

dir.create(marker_dir, recursive = TRUE, showWarnings = FALSE)
# 2. 重新进行降维和聚类    ============================================================
cat("========================================
")
cat("重新进行降维和聚类分析\n")
cat("========================================\n\n")

# 标准化和寻找高变基因
glioma_cells <- NormalizeData(glioma_cells)
glioma_cells <- FindVariableFeatures(glioma_cells, selection.method = "vst", 
                                     nfeatures = 2000)

# PCA降维
glioma_cells <- ScaleData(glioma_cells)
glioma_cells <- RunPCA(glioma_cells, npcs = 50, verbose = FALSE)

# 查看PCA结果
pdf(file.path(out_dir, "01_PCA_elbow.pdf"), width = 8, height = 6)
ElbowPlot(glioma_cells, ndims = 50)
dev.off()

# UMAP降维（使用前50个PC）
glioma_cells <- RunUMAP(glioma_cells, dims = 1:50, verbose = FALSE)

# 聚类分析（尝试多个分辨率）
#    尝试多个分辨率--------
# 
# resolutions <- seq(0, 1, 0.2)
# cat("  尝试多个分辨率:", paste(resolutions, collapse = ", "), "
# ")
# glioma_cells_res <- glioma_cells
# for (res in resolutions) {
#   glioma_cells_res <- FindNeighbors(glioma_cells_res, dims = 1:50, verbose = TRUE)
#   glioma_cells_res <- FindClusters(glioma_cells_res, resolution = res, verbose = TRUE)
#   glioma_cells_res@meta.data[[paste0("res_", res)]] <- glioma_cells_res$seurat_clusters
# }
# # 可视化clustertree
# if(!require(clustree)) install.packages("clustree")
# library(clustree)
# 
# p_tree <- clustree(glioma_cells_res@meta.data, prefix = "RNA_snn_res.")
# p_tree
# ggsave(filename = "outputs/NoGLIR/Glioma_Subtyping/NoGLIR_clustertree.pdf",
#        plot = p_tree,
#        width = 12,
#        height = 8,
#        dpi = 300)
# cat("Clustertree已保存: outputs/NoGLIR/Glioma_Subtyping/NoGLIR_clustertree.pdf
# ")
# # 可视化不同分辨率的聚类结果
# p_list <- list()
# for (res in resolutions) {
#   Idents(glioma_cells_res) <- paste0("res_", res)
#   p_list[[as.character(res)]] <- DimPlot(glioma_cells_res, reduction = "umap", 
#                                          label = TRUE, label.size = 5) +
#     ggtitle(paste0("Resolution = ", res)) +
#     theme(legend.position = "none")
# }
# 
# pdf(file.path(out_dir, "02_Clustering_resolutions.pdf"), width = 16, height = 12)
# wrap_plots(p_list, ncol = 3)
# dev.off()

#    选择最佳分辨率（这里选择0.2） -----------
best_res <- 0.2
glioma_cells <- FindNeighbors(glioma_cells, dims = 1:50, verbose = TRUE)
glioma_cells <- FindClusters(glioma_cells, resolution = best_res, verbose = TRUE)
glioma_cells$glioma_subcluster <-  glioma_cells$seurat_clusters

Idents(glioma_cells) <- "glioma_subcluster"


cat("使用分辨率:", best_res, "
")

print(colnames(glioma_cells@meta.data))
# 3. 可视化亚群分布 ============================================
cat("========================================
")
cat("可视化亚群分布
")
cat("========================================

")

# 生成配色

cluster_colors <- cluster_colors 

# UMAP图
p1 <- DimPlot(glioma_cells, reduction = "umap", group.by = "glioma_subcluster",
              label = TRUE, label.size = 6, cols = cluster_colors) +
  ggtitle("Glioma Subclusters") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16))

p2 <- DimPlot(glioma_cells, reduction = "umap", group.by = "cell_type",
              label = TRUE, label.size = 5) +
  ggtitle("Original Cell Type") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16))

pdf(file.path(out_dir, "03_Glioma_subclusters_UMAP.pdf"), width = 16, height = 7)
p1 | p2
dev.off()

png(file.path(out_dir, "03_Glioma_subclusters_UMAP.png"), 
    width = 16, height = 7, units = "in", res = 300)
print(p1 | p2)
dev.off()

# 各亚群在原始细胞分群型中的分布
p3 <- ggplot(glioma_cells@meta.data,
             aes(x = glioma_subcluster, fill = RNA_snn_res.0.6)) +
  geom_bar(position = "fill") +
  scale_fill_brewer(palette = "Set2") +
  labs(title = "Cell Type Composition in Each Subcluster",
       x = "Subcluster", y = "Proportion") +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))
p3
ggsave(file.path(out_dir, "04_Subcluster_composition.pdf"),
       plot = p3, width = 10, height = 6)
#    各亚群在各样本中的比例分布   ===========================================================
sample_order <- c(
  "GL_1","GL_2","GL_3","GL_4",
  "AZ_1","AZ_2","AZ_3" ,
  "AZIR_1","AZIR_2","AZIR_3","AZIR_4",
  "AZIRre_1" ,"AZIRre_2","AZIRre_3"
)
meta_filtered <- glioma_cells@meta.data %>%
  filter(sample %in% sample_order) %>%
  mutate(sample = factor(sample, levels = sample_order))

p4 <- ggplot(meta_filtered, 
             aes(x = glioma_subcluster, fill = sample)) +
  geom_bar(position = "fill") +
  scale_fill_manual(values = named_colors_1) +
  labs(title = "Sample Composition in Each Subcluster",
       x = "Subcluster", y = "Proportion") +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.text = element_text(size = 8),
        legend.key.size = unit(0.4, "cm"))

#    各亚群在样本分组中的比例分布   =========================================================
# 确认group列的分组名称是否与实际一致
cat("当前group分组：\n")
print(table(glioma_cells@meta.data$group))

# 设置分组顺序
group_order <- c("Wildtype", "CIN", "Treat", "Relapse")
group_colors <- c("Wildtype" = "#3C5488",
                  "CIN" = "#E64B35",
                  "Treat" = "#00A087",
                  "Relapse" = "#F39B7F")

# 过滤掉不在预设分组中的数据（如有NA或其他值）
meta_filtered <- glioma_cells@meta.data %>%
  filter(group %in% group_order) %>%
  mutate(group = factor(group, levels = group_order))

p5 <- ggplot(meta_filtered, 
             aes(x = glioma_subcluster, fill = group)) +
  geom_bar(position = "fill") +
  scale_fill_manual(values = group_colors) +
  labs(title = "Group Composition in Each Subcluster",
       x = "Subcluster", y = "Proportion",
       fill = "Group") +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        axis.text.x = element_text(angle = 45, hjust = 1))

#    反向视角：各样本/分组中每个亚群的比例   ========================================================

# 各样本中亚群比例
p6 <- ggplot(glioma_cells@meta.data,
             aes(x = sample, fill = glioma_subcluster)) +
  geom_bar(position = "fill") +
  scale_fill_manual(values = cluster_colors) +
  labs(title = "Subcluster Composition in Each Sample",
       x = "Sample", y = "Proportion",
       fill = "Subcluster") +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.text = element_text(size = 8),
        legend.key.size = unit(0.4, "cm"))

# 各分组中亚群比例
p7 <- ggplot(meta_filtered,
             aes(x = group, fill = glioma_subcluster)) +
  geom_bar(position = "fill") +
  scale_fill_manual(values =cluster_colors ) +
  labs(title = "Subcluster Composition in Each Group",
       x = "Group", y = "Proportion",
       fill = "Subcluster") +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))

#    保存所有图 =========================================================

ggsave(file.path(out_dir, "04_Subcluster_by_sample.pdf"),     plot = p4, width = 12, height = 6)
ggsave(file.path(out_dir, "04_Subcluster_by_group.pdf"),      plot = p5, width = 10, height = 6)
ggsave(file.path(out_dir, "04_Sample_by_subcluster.pdf"),     plot = p6, width = 10, height = 6)
ggsave(file.path(out_dir, "04_Group_by_subcluster.pdf"),      plot = p7, width = 8,  height = 6)

# 合并成一张图保存
library(patchwork)
combined <- (p5 | p4) / ( p7| p6) / (p3 + plot_spacer())

ggsave(file.path(out_dir, "04_All_composition_combined.pdf"),
       plot = combined, width = 18, height = 18)

png(file.path(out_dir, "04_All_composition_combined.png"),
    width = 18, height = 18, units = "in", res = 300)
print(combined)
dev.off()

cat("组成分布图已保存\n")
# 4. 寻找各亚群的marker基因(onlyPostive)  ============================================================
cat("========================================
")
cat("寻找各亚群的marker基因
")
cat("========================================
\n")

Idents(glioma_cells) <- "glioma_subcluster"

# 寻找所有亚群的marker

library(future)
plan("multisession", workers = 12)

all_markers <- FindAllMarkers(glioma_cells, 
                              only.pos = TRUE,
                              min.pct = 0.25,
                              logfc.threshold = 0.5,
                              verbose = TRUE)

# 保存所有marker
write.csv(all_markers, 
          file.path(marker_dir, "05_All_subcluster_markers.csv"),
          row.names = FALSE)

# 提取每个亚群的top marker
top_markers <- all_markers %>%
  group_by(cluster) %>%
  top_n(n = 20, wt = avg_log2FC) %>%
  arrange(cluster, desc(avg_log2FC))

write.csv(top_markers, 
          file.path(marker_dir, "06_Top20_markers_per_subcluster.csv"),
          row.names = FALSE)

cat("Marker基因分析完成\n")
cat("总共发现", nrow(all_markers), "个差异表达基因
\n")

# 5. 可视化top marker基因  ============================================================
cat("========================================
")
cat("可视化marker基因表达
")
cat("========================================

")

# 提取每个亚群的top5 marker
top5_markers <- all_markers %>%
  group_by(cluster) %>%
  top_n(n = 5, wt = avg_log2FC) %>%
  pull(gene) %>%
  unique()

# Heatmap
pdf(file.path(marker_dir, "07_Top5_markers_heatmap.pdf"), width = 12, height = 10)
DoHeatmap(glioma_cells, 
          features = top5_markers, 
          size = 3,
          group.colors = cluster_colors) +
  scale_fill_gradientn(colors = c("blue", "white", "red")) +
  theme(axis.text.y = element_text(size = 8))
dev.off()

# Dot plot
pdf(file.path(marker_dir, "08_Top5_markers_dotplot.pdf"), width = 14, height = 30)
DotPlot(glioma_cells, features = top5_markers) +
  coord_flip() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
dev.off()

# Feature plots for top markers of each cluster
for (cluster_id in sort(unique(glioma_cells$glioma_subcluster))) {
  cluster_markers <- all_markers %>%
    filter(cluster == cluster_id) %>%
    top_n(n = 4, wt = avg_log2FC) %>%
    pull(gene)
  
  if (length(cluster_markers) > 0) {
    p <- FeaturePlot(glioma_cells, features = cluster_markers, 
                     ncol = 2, pt.size = 0.5)
    
    ggsave(file.path(marker_dir, paste0("09_Cluster_", cluster_id, "_top_markers.pdf")),
           plot = p, width = 12, height = 10)
  }
}

# 6. 已知胶质瘤marker基因表达  ============================================================
cat("========================================
")
cat("检查已知胶质瘤marker基因\n")
cat("========================================\n
")

# 定义已知的胶质瘤相关marker
# glioma_markers <- list(
#   # 胶质瘤干细胞标志
#   Stem_like = c("Sox2", "Olig2", "Nestin", "Cd133", "Prom1"),
#   
#   # 增殖相关
#   Proliferative = c("Mki67", "Top2a", "Pcna", "Ccnd1", "Ccne1"),
#   
#   # 星形胶质细胞样
#   Astrocytic = c("Gfap", "S100b", "Aldh1l1", "Aqp4", "Slc1a3"),
#   
#   # 少突胶质细胞样
#   Oligodendrocytic = c("Mbp", "Mog", "Plp1", "Cnp", "Mag"),
#   
#   # 间充质样
#   Mesenchymal = c("Cd44", "Vim", "Fn1", "Serpine1", "Tgfbi"),
#   
#   # 神经元样
#   Neuronal = c("Tubb3", "Map2", "Dcx", "Neurod1", "Rbfox3"),
#   
#   # 缺氧相关
#   Hypoxia = c("Hif1a", "Vegfa", "Ldha", "Slc2a1", "Bnip3"),
#   
#   # 免疫相关
#   Immune = c("Cd274", "Pdcd1lg2", "Cd47", "Lag3", "Havcr2")
# )
glioma_markers <- list(
  "NPC_like" = c(
    "Sox2", "Sox9", "Sox11",
    "Nes", "Vim",
    "Prom1",
    "Notch1", "Notch2",
    "Hes1", "Hes5",
    "Dcx", "Tubb3",
    "Neurod1", "Neurog2",
    "Ascl1", "Dll3"
  ),
  "AC_like" = c(
    "Gfap", "S100b",
    "Aqp4", "Aldh1l1",
    "Slc1a2", "Slc1a3",
    "Glul", "Gls",
    "Cd44", "Id3",
    "Nfia", "Nfib",
    "Sox9", "Fabp7",
    "Clu", "Apoe"
  ),
  "OPC_like" = c(
    "Pdgfra", "Cspg4",
    "Sox10", "Olig1", "Olig2",
    "Nkx2-2", "Nkx6-2",
    "Gpr17", "Cnp",
    "Mbp", "Mog", "Plp1",
    "Mag", "Mal",
    "Bcas1", "Enpp6",
    "Bmp4", "Fgf2"
  ),
  "MES_like" = c(
    "Vim", "Fn1", "Col1a1",
    "Cd44", "Itga5", "Itgav",
    "Twist1", "Snai1", "Zeb1",
    "Tgfb1", "Tgfbr1", "Tgfbr2",
    "Mmp2", "Mmp9", "Mmp14",
    "Timp1", "Timp2",
    "Acta2", "Tagln",
    "Pdgfrb", "Pdgfra",
    "Yap1", "Wwtr1",
    "Chil1"
  ),
  "Proliferating" = c(
    "Mki67", "Top2a", "Pcna",
    "Ccnb1", "Ccnb2", "Cdk1",
    "Cdkn2a","Cdkn1a","Cdkn1b",
    "Cenpf", "Cenpa", "Cks1b",
    "Birc5", "Aurkb",
    "Ube2c", "Ccna2",
    "Hmgb2", "Hmgn2"
  ),
  "Hypoxic" = c(
    "Hif1a", "Vegfa", "Vegfb",
    "Slc2a1", "Slc2a3",
    "Ldha", "Pgk1", "Eno1",
    "Bnip3", "Bnip3l",
    "Ndrg1", "Pdk1",
    "Ca9", "Lox"
  ),
  "Neuronal" = c("Tubb3", "Map2", "Dcx", "Neurod1", "Rbfox3"),
  "Immune" = c("Cd274", "Pdcd1lg2", "Cd47", "Lag3", "Havcr2")
)
# 检查哪些marker在数据中存在
available_markers <- list()
for (category in names(glioma_markers)) {
  available <- glioma_markers[[category]][glioma_markers[[category]] %in% rownames(glioma_cells)]
  if (length(available) > 0) {
    available_markers[[category]] <- available
    cat(category, ":", length(available), "/", length(glioma_markers[[category]]), "个基因可用
")
  }
}
cat("\n")

# 可视化已知marker
for (category in names(available_markers)) {
  markers <- available_markers[[category]]
  
  if (length(markers) > 0) {
    # Feature plot
    p1 <- FeaturePlot(glioma_cells, features = markers, 
                      ncol = ceiling(sqrt(length(markers))),
                      pt.size = 0.5)
    
    ggsave(file.path(marker_dir, paste0("10_Known_markers_", category, "_feature.pdf")),
           plot = p1, width = 12, height = 10)
    
    # Violin plot
    p2 <- VlnPlot(glioma_cells, features = markers, 
                  ncol = ceiling(sqrt(length(markers))),
                  pt.size = 0)
    
    ggsave(file.path(marker_dir, paste0("11_Known_markers_", category, "_violin.pdf")),
           plot = p2, width = 14, height = 10)
  }
}

# Dot plot for all available markers
#    稳定版：已知marker可视化（多种方式） ===========================================================
all_available_markers <- unlist(available_markers)

if (length(all_available_markers) > 0) {
  cat("可视化", length(all_available_markers), "个已知marker基因
\n")
  
  # ============================================================
  # 1. 按类别分别绘制DotPlot（推荐）
  # ============================================================
  cat("按类别绘制DotPlot...
")
  for (category in names(available_markers)) {
    markers <- available_markers[[category]]
    
    if (length(markers) > 0) {
      cat("  ", category, ":", length(markers), "个基因
")
      
      pdf(file.path(marker_dir, paste0("12_Known_markers_", category, "_dotplot.pdf")),
          width = 12, height = max(6, length(markers) * 0.5))
      
      tryCatch({
        p <- DotPlot(glioma_cells, features = markers) +
          coord_flip() +
          ggtitle(paste0(category, " Markers")) +
          theme_classic() +
          theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
                axis.text.y = element_text(size = 10),
                plot.title = element_text(hjust = 0.5, face = "bold", size = 14))
        print(p)
      }, error = function(e) {
        cat("    DotPlot失败，使用VlnPlot替代
")
        p <- VlnPlot(glioma_cells, features = markers, 
                     ncol = ceiling(sqrt(length(markers))),
                     pt.size = 0)
        print(p)
      })
      
      dev.off()
    }
  }
}

a <- unique(all_available_markers)

pdf(file.path(marker_dir, paste0("12_All_Known_markers_dotplot.pdf")),
    width = 12, height = max(30, length(markers) * 0.5))

  p <- DotPlot(glioma_cells, features = unique(all_available_markers)) +
    coord_flip() +
    ggtitle( "All available markers") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
          axis.text.y = element_text(size = 10),
          plot.title = element_text(hjust = 0.5, face = "bold", size = 14))
  print(p)
  dev.off()
  
#    整体Heatmap =========================================================
cat("
绘制整体Heatmap...
")
pdf(file.path(marker_dir, "12_All_known_markers_heatmap.pdf"),
    width = 14, height = max(10, length(all_available_markers) * 0.25))

# 如果基因太多，随机抽样或选择top基因
if (length(all_available_markers) > 150) {
  cat("  基因数量过多(", length(all_available_markers), ")，选择前100个\n")
  markers_to_plot <- all_available_markers[1:100]
} else {
  markers_to_plot <- all_available_markers
}

print(DoHeatmap(glioma_cells, features = markers_to_plot, size = 1) +
        scale_fill_gradientn(colors = c("blue", "white", "red")) +
        theme(axis.text.y = element_text(size = 7)))
dev.off()

#    使用ComplexHeatmap包（更专业，可控性更强）  =========================================================
if (requireNamespace("ComplexHeatmap", quietly = TRUE)) {
  library(ComplexHeatmap)
  library(circlize)
  
  # 准备数据
  expr_matrix <- GetAssayData(glioma_cells, layer = "scale.data")
  genes_to_plot <- intersect(all_available_markers, rownames(expr_matrix))
  plot_matrix <- expr_matrix[genes_to_plot, ]
  
  # 按cluster排序细胞
  cell_order <- order(glioma_cells$glioma_subcluster)
  plot_matrix <- plot_matrix[, cell_order]
  
  # 准备注释
  cluster_anno <- glioma_cells$glioma_subcluster[cell_order]
  
  # 颜色设置
  col_fun <- colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
  
  # 绘制
  pdf(file.path(marker_dir, "12_All_known_markers_ComplexHeatmap.pdf"),
      width = 16, height = max(12, length(genes_to_plot) * 0.3))
  
  ht <- Heatmap(plot_matrix,
                name = "Expression",
                col = col_fun,
                cluster_rows = FALSE,
                cluster_columns = FALSE,
                show_column_names = FALSE,
                row_names_gp = gpar(fontsize = 8, fontface = "bold"),
                column_split = cluster_anno,
                column_title_gp = gpar(fontsize = 10),
                top_annotation = HeatmapAnnotation(
                  Cluster = cluster_anno,
                  col = list(Cluster = cluster_colors),
                  show_legend = TRUE,
                  annotation_name_gp = gpar(fontsize = 10)
                ),
                heatmap_legend_param = list(
                  title_gp = gpar(fontsize = 12, fontface = "bold"),
                  labels_gp = gpar(fontsize = 10)
                ))
  
  draw(ht)
  dev.off()
  
  cat("ComplexHeatmap版本已保存\n")
}

cat("\n高清晰度热图已保存\n")

# 7. 功能富集分析（GO、KEGG和Reactome）====================================
cat("========================================
")
cat("进行功能富集分析
")
cat("========================================
\n")

# 安装必要的包
if (!require("clusterProfiler")) {
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
  BiocManager::install("clusterProfiler")
}
if (!require("org.Mm.eg.db")) {
  BiocManager::install("org.Mm.eg.db")
}
if (!require("enrichplot")) {
  BiocManager::install("enrichplot")
}

library(clusterProfiler)
library(org.Mm.eg.db)
library(enrichplot)

# 为每个亚群进行富集分析
enrichment_dir <- file.path(out_dir, "Enrichment_Analysis")
dir.create(enrichment_dir, recursive = TRUE, showWarnings = FALSE)
GO_dir <- file.path(out_dir, "Enrichment_Analysis/GO")
KEGG_dir <- file.path(out_dir, "Enrichment_Analysis/KEGG")
Reactome_dir <- file.path(out_dir, "Enrichment_Analysis/Reactome")
dir.create(GO_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(KEGG_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(Reactome_dir, recursive = TRUE, showWarnings = FALSE)


#    GO富集分析################
cat("
开始GO富集分析...\n")

# 初始化结果列表
go_bp_results <- list()
go_cc_results <- list()
go_mf_results <- list()

for (cluster_id in sort(unique(glioma_cells$glioma_subcluster))) {
  cat("  Cluster", cluster_id, "GO富集分析...
")
  # 获取该cluster的marker基因
  cluster_markers <- all_markers %>%
    filter(cluster == cluster_id, p_val_adj < 0.05, avg_log2FC > 0.5)
  
  if (nrow(cluster_markers) < 10) {
    cat("  Cluster", cluster_id, "marker基因太少，跳过
\n")
    next
  }
  
  genes <- cluster_markers$gene
  
  # 转换为Entrez ID
  gene_ids <- bitr(genes, 
                   fromType = "SYMBOL",
                   toType = "ENTREZID", 
                   OrgDb = org.Mm.eg.db)
  
  if (nrow(gene_ids) > 0) {
    
    # GO BP富集
    go_bp <- tryCatch({
      enrichGO(gene         = gene_ids$ENTREZID,
               OrgDb        = org.Mm.eg.db,
               ont          = "BP",
               pAdjustMethod = "BH",
               pvalueCutoff = 0.05,
               qvalueCutoff = 0.2,
               readable     = TRUE)
    }, error = function(e) {
      cat("    GO BP富集分析失败\n")
      return(NULL)
    })
    
    if (!is.null(go_bp) && nrow(go_bp@result) > 0) {
      go_bp_results[[cluster_id]] <- go_bp
      
      # 保存结果
      write.csv(go_bp@result, 
                file.path(GO_dir, paste0("08_Cluster_", cluster_id, "_GO_BP.csv")),
                row.names = FALSE)
      
      # 绘图
      pdf(file.path(GO_dir, paste0("08_Cluster_", cluster_id, "_GO_BP_barplot.pdf")),
          width = 10, height = 8)
      print(barplot(go_bp, showCategory = 20) + 
              ggtitle(paste0("Cluster ", cluster_id, " - GO Biological Process")))
      dev.off()
      
      pdf(file.path(GO_dir, paste0("08_Cluster_", cluster_id, "_GO_BP_dotplot.pdf")),
          width = 10, height = 8)
      print(dotplot(go_bp, showCategory = 20) + 
              ggtitle(paste0("Cluster ", cluster_id, " - GO Biological Process")))
      dev.off()
      
      cat("    GO BP: 发现", nrow(go_bp@result), "个显著富集的通路
")
    } else {
      cat("    GO BP: 未发现显著富集的通路
")
    }
    
    # GO CC富集
    go_cc <- tryCatch({
      enrichGO(gene         = gene_ids$ENTREZID,
               OrgDb        = org.Mm.eg.db,
               ont          = "CC",
               pAdjustMethod = "BH",
               pvalueCutoff = 0.05,
               qvalueCutoff = 0.2,
               readable     = TRUE)
    }, error = function(e) {
      cat("    GO CC富集分析失败\n")
      return(NULL)
    })
    
    if (!is.null(go_cc) && nrow(go_cc@result) > 0) {
      go_cc_results[[cluster_id]] <- go_cc
      
      # 保存结果
      write.csv(go_cc@result, 
                file.path(GO_dir, paste0("08_Cluster_", cluster_id, "_GO_CC.csv")),
                row.names = FALSE)
      
      # 绘图
      pdf(file.path(GO_dir, paste0("08_Cluster_", cluster_id, "_GO_CC_barplot.pdf")),
          width = 10, height = 8)
      print(barplot(go_cc, showCategory = 20) + 
              ggtitle(paste0("Cluster ", cluster_id, " - GO Cellular Component")))
      dev.off()
      
      pdf(file.path(GO_dir, paste0("08_Cluster_", cluster_id, "_GO_CC_dotplot.pdf")),
          width = 10, height = 8)
      print(dotplot(go_cc, showCategory = 20) + 
              ggtitle(paste0("Cluster ", cluster_id, " - GO Cellular Component")))
      dev.off()
      
      cat("    GO CC: 发现", nrow(go_cc@result), "个显著富集的通路
")
    } else {
      cat("    GO CC: 未发现显著富集的通路
")
    }
    
    # GO MF富集
    go_mf <- tryCatch({
      enrichGO(gene         = gene_ids$ENTREZID,
               OrgDb        = org.Mm.eg.db,
               ont          = "MF",
               pAdjustMethod = "BH",
               pvalueCutoff = 0.05,
               qvalueCutoff = 0.2,
               readable     = TRUE)
    }, error = function(e) {
      cat("    GO MF富集分析失败
")
      return(NULL)
    })
    
    if (!is.null(go_mf) && nrow(go_mf@result) > 0) {
      go_mf_results[[cluster_id]] <- go_mf
      
      # 保存结果
      write.csv(go_mf@result, 
                file.path(GO_dir, paste0("08_Cluster_", cluster_id, "_GO_MF.csv")),
                row.names = FALSE)
      
      # 绘图
      pdf(file.path(GO_dir, paste0("08_Cluster_", cluster_id, "_GO_MF_barplot.pdf")),
          width = 10, height = 8)
      print(barplot(go_mf, showCategory = 20) + 
              ggtitle(paste0("Cluster ", cluster_id, " - GO Molecular Function")))
      dev.off()
      
      pdf(file.path(GO_dir, paste0("08_Cluster_", cluster_id, "_GO_MF_dotplot.pdf")),
          width = 10, height = 8)
      print(dotplot(go_mf, showCategory = 20) + 
              ggtitle(paste0("Cluster ", cluster_id, " - GO Molecular Function")))
      dev.off()
      
      cat("    GO MF: 发现", nrow(go_mf@result), "个显著富集的通路
")
    } else {
      cat("    GO MF: 未发现显著富集的通路\n")
    }
  }
}

cat("
GO富集分析完成！
")


#    GO整体可视化====================================================
cat("
绘制GO整体结果图...
")

# GO BP整体图
if (length(go_bp_results) > 0) {
  
  top_go_bp_list <- list()
  
  for (cluster_id in names(go_bp_results)) {
    go_df <- as.data.frame(go_bp_results[[cluster_id]])
    if (nrow(go_df) > 0) {
      go_df$Cluster <- cluster_id
      top_go_bp_list[[cluster_id]] <- head(go_df, 5)
    }
  }
  
  if (length(top_go_bp_list) > 0) {
    all_top_go_bp <- do.call(rbind, top_go_bp_list)
    
    # 保存合并结果
    write.csv(all_top_go_bp,
              file.path(GO_dir, "08_All_clusters_top5_GO_BP.csv"),
              row.names = FALSE)
    
    # 绘制热图
    go_bp_matrix <- all_top_go_bp[, c("Description", "Cluster", "Count")]
    go_bp_wide <- reshape2::dcast(go_bp_matrix, Description ~ Cluster, 
                                  value.var = "Count", fill = 0)
    rownames(go_bp_wide) <- go_bp_wide$Description
    go_bp_wide$Description <- NULL
    
    pdf(file.path(GO_dir, "08_All_clusters_GO_BP_heatmap.pdf"),
        width = 12, height = max(8, nrow(go_bp_wide) * 0.3))
    
     pheatmap::pheatmap(as.matrix(go_bp_wide),
             cluster_rows = TRUE,
             cluster_cols = FALSE,
             color = colorRampPalette(c("white", "red"))(50),
             main = "GO Biological Process across Clusters",
             fontsize_row = 8,
             fontsize_col = 10)
    
    dev.off()
    
    # 绘制气泡图
    pdf(file.path(GO_dir, "08_All_clusters_GO_BP_bubble.pdf"),
        width = 14, height = max(8, length(unique(all_top_go_bp$Description)) * 0.3))
    
    p <- ggplot(all_top_go_bp, aes(x = Cluster, y = Description)) +
      geom_point(aes(size = Count, color = -log10(p.adjust))) +
      scale_color_gradient(low = "blue", high = "red", name = "-log10(FDR)") +
      scale_size_continuous(range = c(2, 10), name = "Gene Count") +
      theme_bw() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
            axis.text.y = element_text(size = 9),
            plot.title = element_text(hjust = 0.5, face = "bold", size = 14)) +
      labs(title = "Top GO Biological Process across Clusters",
           x = "Cluster", y = "GO Term")
    
    print(p)
    dev.off()
  }
}

# GO MF整体图
if (length(go_mf_results) > 0) {
  
  top_go_mf_list <- list()
  
  for (cluster_id in names(go_mf_results)) {
    go_df <- as.data.frame(go_mf_results[[cluster_id]])
    if (nrow(go_df) > 0) {
      go_df$Cluster <- cluster_id
      top_go_mf_list[[cluster_id]] <- head(go_df, 5)
    }
  }
  
  if (length(top_go_mf_list) > 0) {
    all_top_go_mf <- do.call(rbind, top_go_mf_list)
    
    # 保存合并结果
    write.csv(all_top_go_mf,
              file.path(GO_dir, "08_All_clusters_top5_GO_MF.csv"),
              row.names = FALSE)
    
    # 绘制热图
    go_mf_matrix <- all_top_go_mf[, c("Description", "Cluster", "Count")]
    go_mf_wide <- reshape2::dcast(go_mf_matrix, Description ~ Cluster, 
                                  value.var = "Count", fill = 0)
    rownames(go_mf_wide) <- go_mf_wide$Description
    go_mf_wide$Description <- NULL
    
    pdf(file.path(GO_dir, "08_All_clusters_GO_MF_heatmap.pdf"),
        width = 12, height = max(8, nrow(go_mf_wide) * 0.3))
    
     pheatmap::pheatmap(as.matrix(go_mf_wide),
             cluster_rows = TRUE,
             cluster_cols = FALSE,
             color = colorRampPalette(c("white", "red"))(50),
             main = "GO Molecular Function across Clusters",
             fontsize_row = 8,
             fontsize_col = 10)
    
    dev.off()
    
    # 绘制气泡图
    pdf(file.path(GO_dir, "08_All_clusters_GO_MF_bubble.pdf"),
        width = 14, height = max(8, length(unique(all_top_go_mf$Description)) * 0.3))
    
    p <- ggplot(all_top_go_mf, aes(x = Cluster, y = Description)) +
      geom_point(aes(size = Count, color = -log10(p.adjust))) +
      scale_color_gradient(low = "blue", high = "red", name = "-log10(FDR)") +
      scale_size_continuous(range = c(2, 10), name = "Gene Count") +
      theme_bw() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
            axis.text.y = element_text(size = 9),
            plot.title = element_text(hjust = 0.5, face = "bold", size = 14)) +
      labs(title = "Top GO Molecular Function across Clusters",
           x = "Cluster", y = "GO Term")
    
    print(p)
    dev.off()
  }
}

# GO CC整体图
if (length(go_cc_results) > 0) {
  
  top_go_cc_list <- list()
  
  for (cluster_id in names(go_cc_results)) {
    go_df <- as.data.frame(go_cc_results[[cluster_id]])
    if (nrow(go_df) > 0) {
      go_df$Cluster <- cluster_id
      top_go_cc_list[[cluster_id]] <- head(go_df, 5)
    }
  }
  
  if (length(top_go_cc_list) > 0) {
    all_top_go_cc <- do.call(rbind, top_go_cc_list)
    
    # 保存合并结果
    write.csv(all_top_go_cc,
              file.path(GO_dir, "08_All_clusters_top5_GO_CC.csv"),
              row.names = FALSE)
    
    # 绘制热图
    go_cc_matrix <- all_top_go_cc[, c("Description", "Cluster", "Count")]
    go_cc_wide <- reshape2::dcast(go_cc_matrix, Description ~ Cluster, 
                                  value.var = "Count", fill = 0)
    rownames(go_cc_wide) <- go_cc_wide$Description
    go_cc_wide$Description <- NULL
    
    pdf(file.path(GO_dir, "08_All_clusters_GO_CC_heatmap.pdf"),
        width = 12, height = max(8, nrow(go_cc_wide) * 0.3))
    
     pheatmap::pheatmap(as.matrix(go_cc_wide),
             cluster_rows = TRUE,
             cluster_cols = FALSE,
             color = colorRampPalette(c("white", "red"))(50),
             main = "GO Cellular Component across Clusters",
             fontsize_row = 8,
             fontsize_col = 10)
    
    dev.off()
    
    # 绘制气泡图
    pdf(file.path(GO_dir, "08_All_clusters_GO_CC_bubble.pdf"),
        width = 14, height = max(8, length(unique(all_top_go_cc$Description)) * 0.3))
    
    p <- ggplot(all_top_go_cc, aes(x = Cluster, y = Description)) +
      geom_point(aes(size = Count, color = -log10(p.adjust))) +
      scale_color_gradient(low = "blue", high = "red", name = "-log10(FDR)") +
      scale_size_continuous(range = c(2, 10), name = "Gene Count") +
      theme_bw() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
            axis.text.y = element_text(size = 9),
            plot.title = element_text(hjust = 0.5, face = "bold", size = 14)) +
      labs(title = "Top GO Cellular Component across Clusters",
           x = "Cluster", y = "GO Term")
    
    print(p)
    dev.off()
  }
}

cat("
GO整体可视化完成！
")

#    KEGG富集分析 ====================
kegg_results <-  list()
for (cluster_id in sort(unique(glioma_cells$glioma_subcluster))) {
  cat("  Cluster", cluster_id, "KEGG富集分析...
")
  # 获取该cluster的marker基因
  cluster_markers <- all_markers %>%
    filter(cluster == cluster_id, p_val_adj < 0.05, avg_log2FC > 0.5)
  
  if (nrow(cluster_markers) < 10) {
    cat("  Cluster", cluster_id, "marker基因太少，跳过
\n")
    next
  }
  
  genes <- cluster_markers$gene
  
  # 转换为Entrez ID
  gene_ids <- bitr(genes, 
                   fromType = "SYMBOL",
                   toType = "ENTREZID", 
                   OrgDb = org.Mm.eg.db)
  
  if (nrow(gene_ids) > 0) {
    kk <- tryCatch({
      enrichKEGG(gene         = gene_ids$ENTREZID,
                 organism     = "mmu",
                 pvalueCutoff = 0.05,
                 qvalueCutoff = 0.2)
    }, error = function(e) {
      cat("  KEGG富集分析失败
")
      return(NULL)
    })
    
    if (!is.null(kk) && nrow(kk@result) > 0) {
      kegg_results[[cluster_id]] <- kk
      # 保存KEGG结果
      write.csv(kk@result, 
                file.path(KEGG_dir, paste0("Cluster_", cluster_id, "_KEGG.csv")),
                row.names = FALSE)
      
      # 绘制KEGG图
      pdf(file.path(KEGG_dir, paste0("Cluster_", cluster_id, "_KEGG_barplot.pdf")),
          width = 10, height = 8)
      print(barplot(kk, showCategory = 20) + 
              ggtitle(paste0("Cluster ", cluster_id, " - KEGG")))
      dev.off()
      
      pdf(file.path(KEGG_dir, paste0("Cluster_", cluster_id, "_KEGG_dotplot.pdf")),
          width = 10, height = 8)
      print(dotplot(kk, showCategory = 20) + 
              ggtitle(paste0("Cluster ", cluster_id, " - KEGG")))
      dev.off()
      
      cat("  KEGG富集分析完成，发现", nrow(kk@result), "个显著富集的通路
")
    }
    cat("\n")
  }}
#    KEGG整体可视化 ============================================================
cat("\n绘制KEGG整体结果图...\n")

if (length(kegg_results) > 0) {
  
  top_kegg_list <- list()
  
  for (cluster_id in names(kegg_results)) {
    kegg_df <- as.data.frame(kegg_results[[cluster_id]])
    if (nrow(kegg_df) > 0) {
      kegg_df$Cluster <- cluster_id
      top_kegg_list[[cluster_id]] <- head(kegg_df, 5)
    }
  }
  
  if (length(top_kegg_list) > 0) {
    all_top_kegg <- do.call(rbind, top_kegg_list)
    
    # 保存合并结果
    write.csv(
      all_top_kegg,
      file.path(KEGG_dir, "08_All_clusters_top5_KEGG.csv"),
      row.names = FALSE
    )
    
    # 绘制热图
    kegg_matrix <- all_top_kegg[, c("Description", "Cluster", "Count")]
    kegg_wide <- reshape2::dcast(
      kegg_matrix,
      Description ~ Cluster,
      value.var = "Count",
      fill = 0
    )
    rownames(kegg_wide) <- kegg_wide$Description
    kegg_wide$Description <- NULL
    
    pdf(
      file.path(KEGG_dir, "08_All_clusters_KEGG_heatmap.pdf"),
      width = 12,
      height = max(8, nrow(kegg_wide) * 0.3)
    )
    
    p <- pheatmap::pheatmap(
      as.matrix(kegg_wide),
      cluster_rows = TRUE,
      cluster_cols = FALSE,
      color = colorRampPalette(c("white", "red"))(50),
      main = "KEGG Pathways across Clusters",
      fontsize_row = 8,
      fontsize_col = 10,
      silent = TRUE
    )
    grid::grid.newpage()
    grid::grid.draw(p$gtable)
    dev.off()
    
    # 绘制气泡图
    pdf(
      file.path(KEGG_dir, "08_All_clusters_KEGG_bubble.pdf"),
      width = 14,
      height = max(8, length(unique(all_top_kegg$Description)) * 0.3)
    )
    
    p <- ggplot(all_top_kegg, aes(x = Cluster, y = Description)) +
      geom_point(aes(size = Count, color = -log10(p.adjust + 1e-300))) +
      scale_color_gradient(low = "blue", high = "red", name = "-log10(FDR)") +
      scale_size_continuous(range = c(2, 10), name = "Gene Count") +
      theme_bw() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        axis.text.y = element_text(size = 9),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
      ) +
      labs(
        title = "Top KEGG Pathways across Clusters",
        x = "Cluster",
        y = "Pathway"
      )
    
    print(p)
    dev.off()
    
  } else {
    cat("没有可用于整体展示的KEGG结果。\n")
  }
  
} else {
  cat("kegg_results为空，跳过KEGG整体结果图绘制。\n")
}

#    Reactome富集分析 ====================
cat("\n开始Reactome富集分析...\n")

reactome_results <- list()

for (cluster_id in sort(unique(glioma_cells$glioma_subcluster))) {
  cat("  Cluster", cluster_id, "Reactome富集分析...\n")
  
  cluster_markers <- all_markers %>%
    filter(cluster == cluster_id, p_val_adj < 0.05, avg_log2FC > 0.5)
  
  if (nrow(cluster_markers) < 10) {
    cat("  Cluster", cluster_id, "marker基因太少，跳过

")
    next
  }
  
  genes <- cluster_markers$gene
  
  gene_ids <- bitr(
    genes,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Mm.eg.db
  )
  
  if (nrow(gene_ids) > 0) {
    react <- tryCatch({
      enrichPathway(
        gene = gene_ids$ENTREZID,
        organism = "mouse",
        pvalueCutoff = 0.05,
        pAdjustMethod = "BH",
        qvalueCutoff = 0.2,
        readable = TRUE
      )
    }, error = function(e) {
      cat("  Reactome富集分析失败:", e$message, "\n")
      return(NULL)
    })
    
    if (!is.null(react) && nrow(react@result) > 0) {
      reactome_results[[cluster_id]] <- react
      
      write.csv(
        react@result,
        file.path(Reactome_dir, paste0("Cluster_", cluster_id, "_Reactome.csv")),
        row.names = FALSE
      )
      
      pdf(file.path(Reactome_dir, paste0("Cluster_", cluster_id, "_Reactome_barplot.pdf")),
          width = 10, height = 8)
      print(barplot(react, showCategory = 20) +
              ggtitle(paste0("Cluster ", cluster_id, " - Reactome")))
      dev.off()
      
      pdf(file.path(Reactome_dir, paste0("Cluster_", cluster_id, "_Reactome_dotplot.pdf")),
          width = 10, height = 8)
      print(dotplot(react, showCategory = 20) +
              ggtitle(paste0("Cluster ", cluster_id, " - Reactome")))
      dev.off()
      
      cat("  Reactome富集分析完成，发现", nrow(react@result), "个显著富集通路
")
    } else {
      cat("  Reactome: 未发现显著富集通路
")
    }
    cat("\n")
  }
}
#    Reactome通路富集分析 (小鼠)============================================================
cat("
开始Reactome通路富集分析 (小鼠)...\n")

library(ReactomePA)
library(org.Mm.eg.db)  # 小鼠注释包

# 为每个cluster进行Reactome分析
reactome_results <- list()



for (cluster_id in sort(unique(glioma_cells$glioma_subcluster))) {
  cat("  Cluster", cluster_id, "Reactome分析...
")
  # 获取该cluster的marker基因
  cluster_markers <- all_markers %>%
    filter(cluster == cluster_id, p_val_adj < 0.05, avg_log2FC > 0.5)
  
  if (nrow(cluster_markers) < 10) {
    cat("  Cluster", cluster_id, "marker基因太少，跳过
\n")
    next
  }
  
  genes <- cluster_markers$gene
  
  # 转换为Entrez ID (小鼠)
  gene_entrez <- bitr(genes, 
                      fromType = "SYMBOL",
                      toType = "ENTREZID", 
                      OrgDb = org.Mm.eg.db)  # 改为小鼠
  
  if (nrow(gene_entrez) > 0) {
    tryCatch({
      reactome_enrich <- enrichPathway(gene = gene_entrez$ENTREZID,
                                       pvalueCutoff = 0.05,
                                       qvalueCutoff = 0.2,
                                       readable = TRUE,
                                       organism = "mouse")  # 改为mouse
      
      if (!is.null(reactome_enrich) && nrow(as.data.frame(reactome_enrich)) > 0) {
        reactome_results[[cluster_id]] <- reactome_enrich
        
        # 保存结果表格
        write.csv(as.data.frame(reactome_enrich),
                  file.path(Reactome_dir, paste0("09_Cluster_", cluster_id, "_Reactome.csv")),
                  row.names = FALSE)
        
        cat("    发现", nrow(as.data.frame(reactome_enrich)), "个显著通路
")
      } else {
        cat("    未发现显著富集的Reactome通路
")
      }
    }, error = function(e) {
      cat("    Reactome分析出错:", e$message, "\n")
    })
  }
}


#    Reactome可视化  ============================================================
cat("
绘制Reactome富集结果...
")

# 1. 每个cluster的条形图
for (cluster_id in names(reactome_results)) {
  reactome_res <- reactome_results[[cluster_id]]
  
  if (!is.null(reactome_res) && nrow(as.data.frame(reactome_res)) > 0) {
    
    # 条形图
    pdf(file.path(Reactome_dir, paste0("09_Cluster_", cluster_id, "_Reactome_barplot.pdf")),
        width = 10, height = 8)
    print(barplot(reactome_res, showCategory = 20) +
            ggtitle(paste0("Cluster ", cluster_id, " - Reactome Pathways")))
    dev.off()
    
    # 点图
    pdf(file.path(Reactome_dir, paste0("09_Cluster_", cluster_id, "_Reactome_dotplot.pdf")),
        width = 10, height = 8)
    print(dotplot(reactome_res, showCategory = 20) +
            ggtitle(paste0("Cluster ", cluster_id, " - Reactome Pathways")))
    dev.off()
  }
}

# 2. 合并所有cluster的top通路
if (length(reactome_results) > 0) {
  
  # 提取每个cluster的top5通路
  top_reactome_list <- list()
  
  for (cluster_id in names(reactome_results)) {
    reactome_df <- as.data.frame(reactome_results[[cluster_id]])
    if (nrow(reactome_df) > 0) {
      reactome_df$Cluster <- cluster_id
      top_reactome_list[[cluster_id]] <- head(reactome_df, 5)
    }
  }
  
  if (length(top_reactome_list) > 0) {
    all_top_reactome <- do.call(rbind, top_reactome_list)
    
    # 保存合并结果
    write.csv(all_top_reactome,
              file.path(Reactome_dir, "09_All_clusters_top5_Reactome.csv"),
              row.names = FALSE)
    
    # 绘制热图展示
    reactome_matrix <- all_top_reactome[, c("Description", "Cluster", "Count")]
    reactome_wide <- reshape2::dcast(reactome_matrix, Description ~ Cluster, 
                                     value.var = "Count", fill = 0)
    rownames(reactome_wide) <- reactome_wide$Description
    reactome_wide$Description <- NULL
    
    pdf(file.path(Reactome_dir, "09_All_clusters_Reactome_heatmap.pdf"),
        width = 12, height = max(8, nrow(reactome_wide) * 0.3))
    
     pheatmap::pheatmap(as.matrix(reactome_wide),
             cluster_rows = TRUE,
             cluster_cols = FALSE,
             color = colorRampPalette(c("white", "red"))(50),
             main = "Reactome Pathways across Clusters (Mouse)",
             fontsize_row = 8,
             fontsize_col = 10)
    
    dev.off()
    
    # 绘制气泡图
    pdf(file.path(Reactome_dir, "09_All_clusters_Reactome_bubble.pdf"),
        width = 14, height = max(8, length(unique(all_top_reactome$Description)) * 0.3))
    
    p <- ggplot(all_top_reactome, aes(x = Cluster, y = Description)) +
      geom_point(aes(size = Count, color = -log10(p.adjust))) +
      scale_color_gradient(low = "blue", high = "red", name = "-log10(FDR)") +
      scale_size_continuous(range = c(2, 10), name = "Gene Count") +
      theme_bw() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
            axis.text.y = element_text(size = 9),
            plot.title = element_text(hjust = 0.5, face = "bold", size = 14)) +
      labs(title = "Top Reactome Pathways across Clusters (Mouse)",
           x = "Cluster", y = "Pathway")
    
    print(p)
    dev.off()
  }
}

#    Reactome通路网络图 ============================================================
if (length(reactome_results) >= 2) {
  cat("
绘制Reactome通路网络...
")
  
  # 合并所有结果
  all_reactome_df <- data.frame()
  for (cluster_id in names(reactome_results)) {
    df <- as.data.frame(reactome_results[[cluster_id]])
    if (nrow(df) > 0) {
      df$Cluster <- cluster_id
      all_reactome_df <- rbind(all_reactome_df, df)
    }
  }
  
  if (nrow(all_reactome_df) > 0) {
    # 找出在多个cluster中出现的通路
    pathway_counts <- table(all_reactome_df$Description)
    shared_pathways <- names(pathway_counts[pathway_counts >= 2])
    
    if (length(shared_pathways) > 0) {
      shared_df <- all_reactome_df[all_reactome_df$Description %in% shared_pathways, ]
      
      # 创建网络数据
      library(igraph)
      
      # 构建边列表
      edges <- shared_df[, c("Cluster", "Description", "Count")]
      colnames(edges) <- c("from", "to", "weight")
      
      # 创建图对象
      g <- graph_from_data_frame(edges, directed = FALSE)
      
      # 设置节点属性
      V(g)$type <- ifelse(V(g)$name %in% unique(edges$from), "Cluster", "Pathway")
      V(g)$color <- ifelse(V(g)$type == "Cluster", "lightblue", "lightcoral")
      
      pdf(file.path(Reactome_dir, "09_Reactome_network.pdf"), width = 25, height = 23)
      
      set.seed(123)
      plot(g,
           vertex.size = 8,
           vertex.label.cex = 0.7,
           vertex.label.color = "black",
           edge.width = E(g)$weight / 2,
           layout = layout_with_fr(g),
           main = "Shared Reactome Pathways Network (Mouse)")
      
      legend("topright",
             legend = c("Cluster", "Pathway"),
             fill = c("lightblue", "lightcoral"),
             cex = 0.8)
      
      dev.off()
    }
  }
}
# 方法1: 使用ggraph绘制更清晰的网络图  
library(ggraph)
library(tidygraph)

# 转换为tidygraph对象
tg <- as_tbl_graph(g)



set.seed(100)
p <- ggraph(tg, layout = 'fr') +
  geom_edge_link(aes(width = weight), alpha = 0.5, color = "gray70") +
  geom_node_point(aes(color = type, size = ifelse(type == "Cluster", 8, 5))) +
  geom_node_text(
    aes(label = name),
    size = 4,
    repel = TRUE,
    max.overlaps = 15,
    box.padding = 0.5,
    point.padding = 0.3
  ) +
  scale_color_manual(
    values = c("Cluster" = "lightcoral", "Pathway" = "lightblue"),
    name = "Node Type"
  ) +
  scale_edge_width(range = c(0.2, 2), name = "Gene Count") +
  scale_size_identity() +
  theme_void() +
  labs(title = "Shared Reactome Pathways Network (Mouse)") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    legend.position = "right"
  )

print(p)
export::graph2pdf(file=paste0(Reactome_dir, "/09_Reactome_network_ggraph.pdf"), 
                  width = 30, height = 20)
#    分cluster 进行展示 ===========
wrap_label <- function(x, width = 15) {
  sapply(x, function(s) {
    paste(strwrap(s, width = width), collapse = "
")
  })
}

pdf(file.path(Reactome_dir, "09_Reactome_network_by_cluster.pdf"), 
    width = 29, height = ceiling(length(unique(shared_df$Cluster)) / 4) * 5.5)

par(mfrow = c(ceiling(length(unique(shared_df$Cluster)) / 4), 4),
    mar = c(2, 1, 3, 1))

for (cluster_id in sort(as.numeric(unique(shared_df$Cluster)))) {
  cluster_id_char <- as.character(cluster_id)
  cluster_df <- shared_df[shared_df$Cluster == cluster_id_char, ]
  
  if (nrow(cluster_df) > 0) {
    cluster_df <- head(cluster_df[order(-cluster_df$Count), ], 10)
    
    edges_cluster <- data.frame(
      from = cluster_df$Cluster,
      to = cluster_df$Description,
      weight = cluster_df$Count
    )
    
    g_cluster <- graph_from_data_frame(edges_cluster, directed = FALSE)
    V(g_cluster)$type <- ifelse(V(g_cluster)$name == cluster_id_char, "Cluster", "Pathway")
    V(g_cluster)$color <- ifelse(V(g_cluster)$type == "Cluster", "#E74C3C", "lightblue")
    V(g_cluster)$frame.color <- ifelse(V(g_cluster)$type == "Cluster", "#C0392B", "#3498DB")
    
    # 应用换行标签，cluster节点只显示编号
    V(g_cluster)$label <- ifelse(
      V(g_cluster)$type == "Cluster",
      cluster_id_char,
      wrap_label(V(g_cluster)$name, width = 12)  # width控制每行字符数
    )
    
    n_edges <- ecount(g_cluster)
    if (n_edges > 1) {
      E(g_cluster)$color <- colorRampPalette(c("gray80", "gray20"))(10)[
        cut(E(g_cluster)$weight, breaks = 10, labels = FALSE)
      ]
    } else {
      E(g_cluster)$color <- "gray50"
    }
    E(g_cluster)$width <- scales::rescale(E(g_cluster)$weight, to = c(1, 5))
    
    set.seed(123)
    plot(g_cluster,
         vertex.size = ifelse(V(g_cluster)$type == "Cluster", 30, 40),
         vertex.label.cex = 1.5,
         vertex.label.color = "black",
         vertex.label.dist = 0,
         vertex.label.font = 2,
         edge.curved = 0.4,
         layout = layout_as_star(g_cluster, center = 1) * 0.6,  # 缩小布局
         margin = c(0.2, 0.2, 0.2, 0.2),                        # 增加边距
         main = paste("Cluster", cluster_id, "- Top 10 Reactome Pathways"),
         sub = paste("Total genes:", sum(cluster_df$Count)))
    
    legend("topright",
           legend = c("Cluster", "Pathway", "Gene Count"),
           pch = c(21, 21, NA),
           pt.bg = c("#E74C3C", "#3498DB", NA),
           pt.cex = 2,
           col = c("#C0392B", "#2980B9", "gray50"),
           lty = c(NA, NA, 1),
           lwd = c(NA, NA, 2),
           bty = "n",
           cex = 0.9)
  }
}

dev.off()

cat("  生成分cluster网络图
")

cat("\n网络图生成完成！推荐查看:\n")
cat("  1. 09_Reactome_network_top20.pdf - 最清晰的静态图
")
cat("  2. 09_Reactome_network_interactive_stable.html - 稳定的交互式图
")
cat("  3. 09_Reactome_network_by_cluster.pdf - 分cluster详细图
")
# 9.   比较GO、KEGG和Reactome的结果 ----------
cat("
比较GO、KEGG和Reactome分析结果...
")

comparison_summary <- data.frame(
  Cluster = character(),
  GO_BP_count = integer(),
  GO_MF_count = integer(),
  GO_CC_count = integer(),
  KEGG_count = integer(),
  Reactome_count = integer(),
  stringsAsFactors = FALSE
)

for (cluster_id in sort(unique(glioma_cells$glioma_subcluster))) {
  go_bp_n <- if (!is.null(go_bp_results[[cluster_id]])) nrow(as.data.frame(go_bp_results[[cluster_id]])) else 0
  go_mf_n <- if (!is.null(go_mf_results[[cluster_id]])) nrow(as.data.frame(go_mf_results[[cluster_id]])) else 0
  go_cc_n <- if (!is.null(go_cc_results[[cluster_id]])) nrow(as.data.frame(go_cc_results[[cluster_id]])) else 0
  kegg_n <- if (!is.null(kegg_results[[cluster_id]])) nrow(as.data.frame(kegg_results[[cluster_id]])) else 0
  reactome_n <- if (!is.null(reactome_results[[cluster_id]])) nrow(as.data.frame(reactome_results[[cluster_id]])) else 0
  
  comparison_summary <- rbind(comparison_summary, data.frame(
    Cluster = cluster_id,
    GO_BP_count = go_bp_n,
    GO_MF_count = go_mf_n,
    GO_CC_count = go_cc_n,
    KEGG_count = kegg_n,
    Reactome_count = reactome_n
  ))
}

write.csv(comparison_summary,
          file.path(enrichment_dir, "10_Pathway_analysis_summary.csv"),
          row.names = FALSE)
# 设置Cluster为有序因子，确保按0-19顺序显示
all_clusters <- unique(comparison_summary$Cluster)
comparison_summary$Cluster <- factor(comparison_summary$Cluster, levels = all_clusters)

# 可视化比较
library(reshape2)
comparison_long <- melt(comparison_summary, id.vars = "Cluster")

pdf(file.path(enrichment_dir, "10_Pathway_analysis_comparison.pdf"), width = 12, height = 8)

ggplot(comparison_long, aes(x = Cluster, y = value, fill = variable)) +
  geom_bar(stat = "identity", position = "dodge") +
  scale_fill_brewer(palette = "Set2", name = "Database") +
  labs(title = "Enrichment Analysis Results Comparison (Mouse)",
       x = "Cluster", y = "Number of Significant Terms/Pathways") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        legend.position = "right")

dev.off()
# 额外生成一个堆叠柱状图
pdf(file.path(enrichment_dir, "10_Pathway_analysis_comparison_stacked.pdf"), width = 14, height = 8)

p_stacked <- ggplot(comparison_long, aes(x = Cluster, y = value, fill = variable)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_brewer(palette = "Set2", name = "Database") +
  labs(title = "Enrichment Analysis Results Comparison - Stacked (Mouse)",
       x = "Cluster", y = "Total Number of Significant Terms/Pathways") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        legend.position = "right",
        panel.grid.major.x = element_blank())

print(p_stacked)
dev.off()

# 生成热图展示
library(pheatmap)

comparison_matrix <- as.matrix(comparison_summary[, -1])
rownames(comparison_matrix) <- comparison_summary$Cluster

pdf(file.path(enrichment_dir, "10_Pathway_analysis_comparison_heatmap.pdf"), 
    width = 10, height = max(8, nrow(comparison_matrix) * 0.4))

 pheatmap::pheatmap(t(comparison_matrix),
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         color = colorRampPalette(c("white", "orange", "red"))(50),
         display_numbers = TRUE,
         number_color = "black",
         fontsize_number = 8,
         main = "Pathway Enrichment Count Heatmap",
         fontsize_row = 10,
         fontsize_col = 10,
         angle_col = "0")

dev.off()

cat("生成了3种比较图:\n")
cat("  1. 10_Pathway_analysis_comparison.pdf - 分组柱状图
")
cat("  2. 10_Pathway_analysis_comparison_stacked.pdf - 堆叠柱状图
")
cat("  3. 10_Pathway_analysis_comparison_heatmap.pdf - 热图
")






# 10. GSEA分析（GO / KEGG / Reactome） 全量DEG========================================
cat("\n开始GSEA分析...\n")

gsea_dir <- file.path(enrichment_dir, "GSEA_Analysis")
dir.create(gsea_dir, recursive = TRUE, showWarnings = FALSE)

gsea_go_bp_results <- list()
gsea_go_cc_results <- list()
gsea_go_mf_results <- list()
gsea_kegg_results  <- list()
gsea_react_results <- list()

# 如果你有全量marker结果

library(future)
library(presto)

plan(sequential)  # 先重置
options(future.globals.maxSize = 50 * 1024^3)
plan(multisession, workers = 12)

all_markers_full <- FindAllMarkers(
  glioma_cells,
  only.pos = FALSE,
  min.pct = 0,
  logfc.threshold = 0,
  test.use = "wilcox",
  verbose = TRUE
)

write.csv(all_markers_full, 
          file.path(marker_dir, "05_All_subcluster_DEG.csv"),
          row.names = FALSE)

gsea_input_table <- all_markers_full

make_geneList <- function(df) {
  if (!all(c("gene", "avg_log2FC") %in% colnames(df))) {
    stop("输入数据缺少必要列：gene 或 avg_log2FC")
  }
  
  df <- df %>%
    dplyr::filter(!is.na(gene), !is.na(avg_log2FC))
  
  if (nrow(df) == 0) return(NULL)
  
  df <- df %>%
    dplyr::group_by(gene) %>%
    dplyr::summarise(avg_log2FC = mean(avg_log2FC), .groups = "drop")
  
  gene_ids <- clusterProfiler::bitr(
    df$gene,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Mm.eg.db
  )
  
  if (is.null(gene_ids) || nrow(gene_ids) == 0) return(NULL)
  
  df2 <- df %>%
    dplyr::inner_join(gene_ids, by = c("gene" = "SYMBOL")) %>%
    dplyr::group_by(ENTREZID) %>%
    dplyr::summarise(score = mean(avg_log2FC), .groups = "drop")
  
  if (nrow(df2) == 0) return(NULL)
  
  geneList <- df2$score
  names(geneList) <- df2$ENTREZID
  geneList <- sort(geneList, decreasing = TRUE)
  geneList <- geneList[!is.na(geneList)]
  geneList <- geneList[!duplicated(names(geneList))]
  
  return(geneList)
}



for (cluster_id in sort(unique(glioma_cells$glioma_subcluster))) {
  cat("  Cluster", cluster_id, "GSEA分析...\n")
  
  cluster_df <- gsea_input_table %>%
    filter(cluster == cluster_id)
  
  if (nrow(cluster_df) < 20) {
    cat("    基因数太少，跳过

")
    next
  }
  
  geneList <- make_geneList(cluster_df)
  
  if (is.null(geneList) || length(geneList) < 20) {
    cat("    geneList构建失败或基因太少，跳过

")
    next
  }
  
  # GO BP GSEA
  gsea_bp <- tryCatch({
    gseGO(
      geneList = geneList,
      OrgDb = org.Mm.eg.db,
      ont = "BP",
      keyType = "ENTREZID",
      minGSSize = 10,
      maxGSSize = 500,
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH",
      verbose = FALSE
    )
  }, error = function(e) {
    cat("    GSEA GO BP失败:", e$message, "\n")
    return(NULL)
  })
  
  if (!is.null(gsea_bp) && nrow(gsea_bp@result) > 0) {
    gsea_go_bp_results[[cluster_id]] <- gsea_bp
    
    write.csv(
      gsea_bp@result,
      file.path(gsea_dir, paste0("Cluster_", cluster_id, "_GSEA_GO_BP.csv")),
      row.names = FALSE
    )
    
    pdf(file.path(gsea_dir, paste0("Cluster_", cluster_id, "_GSEA_GO_BP_dotplot.pdf")),
        width = 10, height = 8)
    print(dotplot(gsea_bp, showCategory = 20) +
            ggtitle(paste0("Cluster ", cluster_id, " - GSEA GO BP")))
    dev.off()
  }
  
  # GO CC GSEA
  gsea_cc <- tryCatch({
    gseGO(
      geneList = geneList,
      OrgDb = org.Mm.eg.db,
      ont = "CC",
      keyType = "ENTREZID",
      minGSSize = 10,
      maxGSSize = 500,
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH",
      verbose = FALSE
    )
  }, error = function(e) {
    cat("    GSEA GO CC失败:", e$message, "\n")
    return(NULL)
  })
  
  if (!is.null(gsea_cc) && nrow(gsea_cc@result) > 0) {
    gsea_go_cc_results[[cluster_id]] <- gsea_cc
    
    write.csv(
      gsea_cc@result,
      file.path(gsea_dir, paste0("Cluster_", cluster_id, "_GSEA_GO_CC.csv")),
      row.names = FALSE
    )
    
    pdf(file.path(gsea_dir, paste0("Cluster_", cluster_id, "_GSEA_GO_CC_dotplot.pdf")),
        width = 10, height = 8)
    print(dotplot(gsea_cc, showCategory = 20) +
            ggtitle(paste0("Cluster ", cluster_id, " - GSEA GO CC")))
    dev.off()
  }
  
  # GO MF GSEA
  gsea_mf <- tryCatch({
    gseGO(
      geneList = geneList,
      OrgDb = org.Mm.eg.db,
      ont = "MF",
      keyType = "ENTREZID",
      minGSSize = 10,
      maxGSSize = 500,
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH",
      verbose = FALSE
    )
  }, error = function(e) {
    cat("    GSEA GO MF失败:", e$message, "\n")
    return(NULL)
  })
  
  if (!is.null(gsea_mf) && nrow(gsea_mf@result) > 0) {
    gsea_go_mf_results[[cluster_id]] <- gsea_mf
    
    write.csv(
      gsea_mf@result,
      file.path(gsea_dir, paste0("Cluster_", cluster_id, "_GSEA_GO_MF.csv")),
      row.names = FALSE
    )
    
    pdf(file.path(gsea_dir, paste0("Cluster_", cluster_id, "_GSEA_GO_MF_dotplot.pdf")),
        width = 10, height = 8)
    print(dotplot(gsea_mf, showCategory = 20) +
            ggtitle(paste0("Cluster ", cluster_id, " - GSEA GO MF")))
    dev.off()
  }
  
  # KEGG GSEA
  gsea_kegg <- tryCatch({
    gseKEGG(
      geneList = geneList,
      organism = "mmu",
      minGSSize = 10,
      maxGSSize = 500,
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH",
      verbose = FALSE
    )
  }, error = function(e) {
    cat("    GSEA KEGG失败:", e$message, "\n")
    return(NULL)
  })
  
  if (!is.null(gsea_kegg) && nrow(gsea_kegg@result) > 0) {
    gsea_kegg_results[[cluster_id]] <- gsea_kegg
    
    write.csv(
      gsea_kegg@result,
      file.path(gsea_dir, paste0("Cluster_", cluster_id, "_GSEA_KEGG.csv")),
      row.names = FALSE
    )
    
    pdf(file.path(gsea_dir, paste0("Cluster_", cluster_id, "_GSEA_KEGG_dotplot.pdf")),
        width = 10, height = 8)
    print(dotplot(gsea_kegg, showCategory = 20) +
            ggtitle(paste0("Cluster ", cluster_id, " - GSEA KEGG")))
    dev.off()
  }
  
  # Reactome GSEA
  gsea_react <- tryCatch({
    gsePathway(
      geneList = geneList,
      organism = "mouse",
      minGSSize = 10,
      maxGSSize = 500,
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH",
      verbose = FALSE
    )
  }, error = function(e) {
    cat("    GSEA Reactome失败:", e$message, "\n")
    return(NULL)
  })
  
  if (!is.null(gsea_react) && nrow(gsea_react@result) > 0) {
    gsea_react_results[[cluster_id]] <- gsea_react
    
    write.csv(
      gsea_react@result,
      file.path(gsea_dir, paste0("Cluster_", cluster_id, "_GSEA_Reactome.csv")),
      row.names = FALSE
    )
    
    pdf(file.path(gsea_dir, paste0("Cluster_", cluster_id, "_GSEA_Reactome_dotplot.pdf")),
        width = 10, height = 8)
    print(dotplot(gsea_react, showCategory = 20) +
            ggtitle(paste0("Cluster ", cluster_id, " - GSEA Reactome")))
    dev.off()
  }
  
  cat("    GSEA分析完成

")
}

cat("\nGSEA分析完成！\n")

plan(sequential)

plot_enrichment_summary <- function(result_list, out_file_prefix, title_text, out_dir_use) {
  if (length(result_list) == 0) return(NULL)
  
  top_list <- list()
  
  for (cluster_id in names(result_list)) {
    df <- as.data.frame(result_list[[cluster_id]])
    if (nrow(df) > 0) {
      df$Cluster <- cluster_id
      top_list[[cluster_id]] <- head(df, 5)
    }
  }
  
  if (length(top_list) == 0) return(NULL)
  
  all_top <- do.call(rbind, top_list)
  
  write.csv(
    all_top,
    file.path(out_dir_use, paste0(out_file_prefix, "_top5.csv")),
    row.names = FALSE
  )
  
  # 热图
  mat_df <- all_top[, c("Description", "Cluster", "NES","setSize")]
  mat_wide <- reshape2::dcast(mat_df, Description ~ Cluster, value.var = "NES", fill = 0)
  rownames(mat_wide) <- mat_wide$Description
  mat_wide$Description <- NULL
  
  pdf(file.path(out_dir_use, paste0(out_file_prefix, "_heatmap.pdf")),
      width = 12, height = max(8, nrow(mat_wide) * 0.3))
   pheatmap::pheatmap(
    as.matrix(mat_wide),
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    color = colorRampPalette(c("#6BAED6", "white", "#FB6A4A"))(100),
    main =title_text,
    fontsize_row = 8,
    fontsize_col = 10
  )
  dev.off()
  
  # 气泡图
  pdf(file.path(out_dir_use, paste0(out_file_prefix, "_bubble.pdf")),
      width = 14, height = max(8, length(unique(all_top$Description)) * 0.3))
  
  p <- ggplot(all_top, aes(x = Cluster, y = Description)) +
    geom_point(aes(size = setSize, color = -log10(p.adjust))) +
    scale_color_gradient(low = "#6BAED6", high = "#FB6A4A", name = "-log10(FDR)") +
    scale_size_continuous(range = c(2, 10), name = "setSize") +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      axis.text.y = element_text(size = 9),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
    ) +
    labs(title = title_text, x = "Cluster", y = "Term")
  
  print(p)
  dev.off()
}

# GSEA整体图
plot_enrichment_summary(
  gsea_go_bp_results,
  "11_All_clusters_GSEA_GO_BP",
  "GSEA GO Biological Process across Clusters",
  gsea_dir
)

plot_enrichment_summary(
  gsea_go_cc_results,
  "11_All_clusters_GSEA_GO_CC",
  "GSEA GO Cellular Component across Clusters",
  gsea_dir
)

plot_enrichment_summary(
  gsea_go_mf_results,
  "11_All_clusters_GSEA_GO_MF",
  "GSEA GO Molecular Function across Clusters",
  gsea_dir
)

plot_enrichment_summary(
  gsea_kegg_results,
  "11_All_clusters_GSEA_KEGG",
  "GSEA KEGG Pathways across Clusters",
  gsea_dir
)

plot_enrichment_summary(
  gsea_react_results,
  "11_All_clusters_GSEA_Reactome",
  "GSEA Reactome Pathways across Clusters",
  gsea_dir
)




# 9. 保存结果,保存Seurat对象  =======================
saveRDS(glioma_cells, file.path(out_dir, "NewAnno_glioma_subclustered.rds"))

# 生成分析报告
summary_report <- data.frame(
  Subcluster = sort(unique(glioma_cells$glioma_subcluster)),
  N_cells = as.vector(table(glioma_cells$glioma_subcluster)),
  N_markers = sapply(sort(unique(glioma_cells$glioma_subcluster)), function(x) {
    sum(all_markers$cluster == x & all_markers$p_val_adj < 0.05)
  }),
  Top_marker = sapply(sort(unique(glioma_cells$glioma_subcluster)), function(x) {
    top_gene <- all_markers %>%
      filter(cluster == x) %>%
      top_n(1, wt = avg_log2FC) %>%
      pull(gene)
    if (length(top_gene) > 0) top_gene[1] else NA
  })
)

write.csv(summary_report, 
          file.path(out_dir, "00_Subcluster_summary.csv"),
          row.names = FALSE)

cat("分析完成！\n")
cat("结果保存在:", out_dir, "
\n")
cat("生成的文件包括：
")
cat("  - 00_Subcluster_summary.csv (亚群汇总)\n")
cat("  - 01-04: 聚类和可视化结果
")
cat("  - 05-06: Marker基因列表
")
cat("  - 07-12: Marker基因可视化
")
cat("  - Enrichment_Analysis/: 功能富集分析结果
")
cat("  - glioma_subclustered.rds: 分析后的Seurat对象
")
