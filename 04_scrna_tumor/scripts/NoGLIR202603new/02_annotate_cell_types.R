# ============================================================================
# 小鼠胶质瘤单细胞数据 - 细胞类型注释和Marker基因分析
# 基于Harmony整合后的数据 (NoGLIR数据集)
# 参考胶质瘤亚型：NPC-like, AC-like, OPC-like, MES-like
# ============================================================================

library(Seurat)
library(ggplot2)
library(dplyr)
library(patchwork)
library(RColorBrewer)
library(pheatmap)
library(scales)
library(viridis)

# 设置工作目录和输出目录  ==========
dir.create("outputs/NoGLIR/annotation", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/NoGLIR/markers", recursive = TRUE, showWarnings = FALSE)

cat("========================================\n")
cat("小鼠胶质瘤细胞类型注释分析流程\n")
cat("NoGLIR数据集\n")
cat("========================================\n\n")

# 步骤1：读取整合后的数据   ============
cat("步骤1: 读取Harmony整合数据...
")
seurat_obj <- readRDS("outputs/NoGLIR/rds/seurat_harmony_NoGLIR.rds")


seurat_obj$group <- factor(
  seurat_obj$group ,
  levels = c(
    "Wildtype",
    "CIN",
    "Treat",
    "Relapse"
  )
)


cat("数据概览:
")
cat("  细胞数:", ncol(seurat_obj), "\n")
cat("  基因数:", nrow(seurat_obj), "
")
cat("  Cluster数:", length(unique(seurat_obj$seurat_clusters)), "
")
cat("  样本数:", length(unique(seurat_obj$sample)), "
")
cat("  分组数:", length(unique(seurat_obj$group)), "
\n")

# 设置默认assay和ident
DefaultAssay(seurat_obj) <- "RNA"
Idents(seurat_obj) <- "seurat_clusters"

# 步骤2：寻找每个cluster的marker基因   =============
cat("步骤2: 寻找每个cluster的marker基因...
")
cat("这可能需要几分钟时间...
\n")

all_markers <- FindAllMarkers(
  seurat_obj,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.5,
  test.use = "wilcox",
  verbose = TRUE
)

write.csv(all_markers,
          "outputs/NoGLIR/markers/all_cluster_markers.csv",
          row.names = FALSE)
#all_markers <- read.csv("outputs/NoGLIR/markers/all_cluster_markers.csv")
cat("Marker基因分析完成!
")
cat("总共发现", nrow(all_markers), "个显著marker基因
\n")

# 步骤3：提取每个cluster的top marker基因   ===================
cat("步骤3: 提取top marker基因...
")

top10_markers <- all_markers %>%
  group_by(cluster) %>%
  top_n(n = 10, wt = avg_log2FC) %>%
  arrange(cluster, desc(avg_log2FC))

write.csv(top10_markers, 
          "outputs/NoGLIR/markers/top10_markers_per_cluster.csv", 
          row.names = FALSE)

top20_markers <- all_markers %>%
  group_by(cluster) %>%
  top_n(n = 20, wt = avg_log2FC) %>%
  arrange(cluster, desc(avg_log2FC))

write.csv(top20_markers, 
          "outputs/NoGLIR/markers/top20_markers_per_cluster.csv", 
          row.names = FALSE)

top5_markers <- all_markers %>%
  group_by(cluster) %>%
  top_n(n = 5, wt = avg_log2FC) %>%
  arrange(cluster, desc(avg_log2FC))

cat("\n每个Cluster的Top 5 Marker基因:
")
cat("========================================
")
for (clust in unique(top5_markers$cluster)) {
  cat("\nCluster", clust, ":\n")
  genes <- top5_markers %>% 
    filter(cluster == clust) %>% 
    dplyr::select(gene, avg_log2FC, pct.1, pct.2)
  print(genes, n = 5)
}
cat("
")

# 步骤4：可视化marker基因表达   ==========
cat("步骤4: 可视化marker基因表达...
")

cat("  生成热图...
")
p_heatmap <- DoHeatmap(
  seurat_obj,
  features = top5_markers$gene,
  group.by = "seurat_clusters",
  size = 3,
  angle = 0,
  hjust = 0.5,
  raster = FALSE
) +
  scale_fill_gradientn(colors = c("blue", "white", "red")) +
  ggtitle("Top 5 Marker Genes per Cluster") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16))

ggsave("outputs/NoGLIR/markers/top5_markers_heatmap.tiff",
       plot = p_heatmap, width = 18, height = 14, dpi = 300)

cat("  生成DotPlot...
")
p_dotplot <- DotPlot(
  seurat_obj,
  features = unique(top5_markers$gene),
  group.by = "seurat_clusters",
  dot.scale = 8
) +
  coord_flip() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        axis.text.y = element_text(size = 8)) +
  ggtitle("Top 5 Marker Genes Expression") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("outputs/NoGLIR/markers/top5_markers_dotplot.tiff",
       plot = p_dotplot, width = 14, height = 20, dpi = 300)

cat("  生成VlnPlot...
")
top3_markers <- all_markers %>%
  group_by(cluster) %>%
  top_n(n = 3, wt = avg_log2FC) %>%
  arrange(cluster, desc(avg_log2FC))

pdf("outputs/NoGLIR/markers/top3_markers_vlnplot.pdf", width = 15, height = 5)
for (clust in unique(top3_markers$cluster)) {
  genes <- top3_markers %>% filter(cluster == clust) %>% pull(gene)
  if (length(genes) > 0) {
    p <- VlnPlot(seurat_obj, 
                 features = genes[1:min(3, length(genes))],
                 ncol = 3, pt.size = 0) +
      plot_annotation(title = paste0("Cluster ", clust, " Top Markers"))
    print(p)
  }
}
dev.off()

cat("Marker基因可视化完成!
\n")

# 步骤5：定义小鼠胶质瘤亚型相关的marker基因   ===========
cat("步骤5: 定义胶质瘤亚型marker基因...
")

glioma_subtype_markers <- list(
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
    "Chil1","Chi3l1"
  ),
  "Proliferating" = c(
    "Mki67", "Top2a", "Pcna",
    "Ccnb1", "Ccnb2", "Cdk1",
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
  )
)

immune_stromal_markers <- list(
  "Microglia_Macrophages" = c(
    "Cx3cr1", "P2ry12", "Tmem119",
    "Hexb", "C1qa", "C1qb", "Aif1",
    "Cd68", "Cd163", "Mrc1",
    "Adgre1", "Fcgr1", "Csf1r"
  ),
  "M1_like" = c("Nos2", "Il1b", "Tnf", "Cd86", "Il6", "Cxcl10"),
  "M2_like" = c("Arg1", "Cd163", "Mrc1", "Il10", "Tgfb1", "Chil3"),
  "T_cells" = c("Cd3d", "Cd3e", "Cd3g", "Cd4", "Cd8a", "Cd8b1"),
  "NK_cells" = c("Ncr1", "Nkg7", "Klrb1c", "Klrd1", "Gzma", "Prf1"),
  "B_cells" = c("Cd79a", "Cd79b", "Ms4a1", "Cd19"),
  "Endothelial" = c("Pecam1", "Vwf", "Cdh5", "Tie1", "Kdr", "Flt1"),
  "Pericytes" = c("Pdgfrb", "Rgs5", "Cspg4", "Acta2", "Des", "Mcam"),
  "Fibroblasts" = c("Col1a1", "Col1a2", "Dcn", "Lum", "Pdgfra", "Vim"),
  "Neutrophils"= c("Ly6g","Csf3r","S100a8","S100a9"),
  "Mast_cells"= c("Kit", "Fcer1a", "Ms4a2", "Cpa3", "Tpsb2", "Tpsab1",
                  "Mcpt4", "Mcpt5", "Mcpt6", "Hdc", "Gata2", "Mitf", "Il1rl1"),
  "Dendritic_Cells"=c("Itgax",   # CD11c
                       "Flt3","Zbtb46","Ccr7")
)

all_cell_markers <- c(glioma_subtype_markers, immune_stromal_markers)

cat("\n检查marker基因在数据中的存在情况:
")
marker_presence <- data.frame(
  Cell_Type = character(),
  Total_Markers = integer(),
  Present_Markers = integer(),
  Percentage = numeric(),
  Present_Genes = character(),
  stringsAsFactors = FALSE
)

for (cell_type in names(all_cell_markers)) {
  markers <- all_cell_markers[[cell_type]]
  present <- markers[markers %in% rownames(seurat_obj)]
  marker_presence <- rbind(marker_presence, data.frame(
    Cell_Type = cell_type,
    Total_Markers = length(markers),
    Present_Markers = length(present),
    Percentage = round(length(present) / length(markers) * 100, 1),
    Present_Genes = paste(present, collapse = ", ")
  ))
}

write.csv(marker_presence, 
          "outputs/NoGLIR/annotation/marker_presence.csv", 
          row.names = FALSE)
print(marker_presence)
# 正确提取用于热图的marker基因
# 注意：不能直接用 marker_presence$Present_Genes
##   ###
heatmap_features <- unique(unlist(all_cell_markers))
heatmap_features <- heatmap_features[heatmap_features %in% rownames(seurat_obj)]

cat("可用于热图的marker基因数:", length(heatmap_features), "\n")

# 对这些基因做ScaleData，确保进入scale.data
DefaultAssay(seurat_obj) <- "RNA"
seurat_obj <- ScaleData(seurat_obj, features = heatmap_features, verbose = FALSE)

# 再过滤一次，确保真的在scale.data里
heatmap_features <- heatmap_features[
  heatmap_features %in% rownames(seurat_obj[["RNA"]]@scale.data)
]

cat("最终进入scale.data的marker基因数:", length(heatmap_features), "\n")

if (length(heatmap_features) > 0) {
  p_heatmap <- DoHeatmap(
    seurat_obj,
    features = heatmap_features,
    group.by = "seurat_clusters",
    size = 3,
    angle = 0,
    hjust = 0.5,
    raster = FALSE
  ) +
    scale_fill_gradientn(colors = c("blue", "white", "red")) +
    ggtitle("Known Marker Genes Heatmap") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16))
  
  # 保存 TIFF
  ggsave(
    "outputs/NoGLIR/annotation/known_markers_heatmap.tiff",
    plot = p_heatmap,
    width = 18,
    height = 14,
    dpi = 300
  )
  
  # 保存 PDF
  ggsave(
    "outputs/NoGLIR/annotation/known_markers_heatmap.pdf",
    plot = p_heatmap,
    width = 10,
    height =10
  )
} else {
  cat("没有基因可用于DoHeatmap绘图。\n")
}



cat("
")

# 步骤6：计算每个cluster的细胞类型评分    ===================
cat("步骤6: 计算细胞类型评分...\n")

present_markers <- unique(unlist(lapply(all_cell_markers, function(x) {
  x[x %in% rownames(seurat_obj)]
})))

cluster_avg_exp <- AverageExpression(
  seurat_obj,
  features = present_markers,
  group.by = "seurat_clusters",
  slot = "data"
)$RNA
colnames(cluster_avg_exp) <- sub("^g", "", colnames(cluster_avg_exp))

write.csv(cluster_avg_exp, 
          "outputs/NoGLIR/annotation/cluster_average_expression.csv")

cell_type_scores <- data.frame(Cluster = colnames(cluster_avg_exp))

for (cell_type in names(all_cell_markers)) {
  markers <- all_cell_markers[[cell_type]]
  present <- markers[markers %in% rownames(cluster_avg_exp)]
  if (length(present) > 0) {
    cell_type_scores[[cell_type]] <- colMeans(cluster_avg_exp[present, , drop = FALSE])
  } else {
    cell_type_scores[[cell_type]] <- 0
  }
}

write.csv(cell_type_scores, 
          "outputs/NoGLIR/annotation/cell_type_scores.csv",
          row.names = FALSE)

score_matrix <- as.matrix(cell_type_scores[, -1])
rownames(score_matrix) <- cell_type_scores$Cluster

pdf("outputs/NoGLIR/annotation/cell_type_scores_heatmap.pdf", width = 14, height = 10)
pheatmap(t(score_matrix),
         scale = "row",
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         color = colorRampPalette(c("blue", "white", "red"))(100),
         main = "Cell Type Scores per Cluster",
         fontsize = 10, fontsize_row = 9, fontsize_col = 10)
dev.off()

cat("细胞类型评分计算完成!
\n")

# 步骤7：可视化关键marker基因      ========================
cat("步骤7: 可视化关键marker基因...
")

glioma_key_markers <- c(
  "Sox2", "Nes", "Prom1",       # NPC-like
  "Gfap", "S100b", "Aqp4",      # AC-like
  "Pdgfra", "Olig2", "Sox10",   # OPC-like
  "Vim", "Fn1", "Cd44",         # MES-like
  "Mki67", "Top2a", "Pcna"      # Proliferating
)

glioma_key_present <- glioma_key_markers[glioma_key_markers %in% rownames(seurat_obj)]

if (length(glioma_key_present) > 0) {
  cat("  生成胶质瘤亚型marker FeaturePlot...
")
  p_glioma_feature <- FeaturePlot(
    seurat_obj, features = glioma_key_present,
    ncol = 4, pt.size = 0.1, raster = FALSE
  )
  ggsave("outputs/NoGLIR/annotation/glioma_subtype_markers_featureplot.tiff",
         plot = p_glioma_feature,
         width = 20,
         height = ceiling(length(glioma_key_present) / 4) * 4,
         dpi = 300)
}

immune_key_markers <- c(
  "Cx3cr1", "P2ry12", "Aif1",
  "Cd68", "Cd163",
  "Cd3d", "Cd8a", "Cd4",
  "Ncr1", "Nkg7",
  "Cd79a", "Ms4a1","Ly6g",
  "Csf3r","S100a8","S100a9",
  "Kit", "Cpa3", "Tpsb2", "Mcpt4","Itgax",   # CD11c
  "H2-Aa",
  "H2-Ab1",
  "Cd74",
  "Flt3",
  "Zbtb46",
  "Ccr7"
)
immune_key_present <- immune_key_markers[immune_key_markers %in% rownames(seurat_obj)]

if (length(immune_key_present) > 0) {
  cat("  生成免疫细胞marker FeaturePlot...
")
  p_immune_feature <- FeaturePlot(
    seurat_obj, features = immune_key_present,
    ncol = 4, pt.size = 0.1, raster = FALSE
  )
  ggsave("outputs/NoGLIR/annotation/immune_markers_featureplot.tiff",
         plot = p_immune_feature,
         width = 20,
         height = ceiling(length(immune_key_present) / 4) * 4,
         dpi = 300)
}

stromal_key_markers <- c("Pecam1", "Vwf", "Pdgfrb", "Rgs5", "Col1a1", "Dcn")
stromal_key_present <- stromal_key_markers[stromal_key_markers %in% rownames(seurat_obj)]

if (length(stromal_key_present) > 0) {
  cat("  生成基质细胞marker FeaturePlot...
")
  p_stromal_feature <- FeaturePlot(
    seurat_obj, features = stromal_key_present,
    ncol = 3, pt.size = 0.1, raster = FALSE
  )
  ggsave("outputs/NoGLIR/annotation/stromal_markers_featureplot.tiff",
         plot = p_stromal_feature,
         width = 15,
         height = ceiling(length(stromal_key_present) / 3) * 4,
         dpi = 300)
}

all_key_markers <- c(glioma_key_present, immune_key_present, stromal_key_present)

if (length(all_key_markers) > 0) {
  cat("  生成综合marker DotPlot...
")
  p_dotplot_all <- DotPlot(
    seurat_obj, features = all_key_markers,
    group.by = "seurat_clusters", dot.scale = 6
  ) +
    coord_flip() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
          axis.text.y = element_text(size = 9)) +
    ggtitle("Key Cell Type Markers Expression") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  
  ggsave("outputs/NoGLIR/annotation/all_key_markers_dotplot.tiff",
         plot = p_dotplot_all,
         width = 14,
         height = max(10, length(all_key_markers) * 0.3),
         dpi = 300)
}

clean_marker_list <- function(marker_list, seurat_obj) {
  # 2. 仅保留对象中存在的基因
  marker_list <- lapply(marker_list, function(x) x[x %in% rownames(seurat_obj)])
  
  # 3. 去掉跨组重复基因：保留第一次出现
  seen <- character(0)
  marker_list_unique <- list()
  
  for (nm in names(marker_list)) {
    genes <- marker_list[[nm]]
    genes <- genes[!genes %in% seen]
    marker_list_unique[[nm]] <- genes
    seen <- c(seen, genes)
  }
  
  # 4. 删除空组
  marker_list_unique <- marker_list_unique[sapply(marker_list_unique, length) > 0]
  
  return(marker_list_unique)
}
all_cell_markers_clean <- clean_marker_list(all_cell_markers, seurat_obj)

all_marker_vector <- unique(unlist(all_cell_markers, use.names = FALSE))

all_marker_vector <- unique(all_marker_vector)
all_marker_vector <- all_marker_vector[all_marker_vector %in% rownames(seurat_obj)]


if (length(all_marker_vector) > 0) {
  cat("  生成all marker DotPlot...
")
  p_dotplot_all <- DotPlot(
    seurat_obj, features = all_marker_vector,
    group.by = "seurat_clusters", dot.scale = 6
  ) +
    coord_flip() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
          axis.text.y = element_text(size = 9)) +
    ggtitle("Key Cell Type Markers Expression") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  
  ggsave("outputs/NoGLIR/annotation/all_cell_markers_dotplot.tiff",
         plot = p_dotplot_all,
         width = 14,
         height = max(10, length(all_marker_vector) * 0.15),
         dpi = 300,limitsize = FALSE)
}
cat("All cell marker基因可视化完成!

")

# 步骤8：基于评分和CopyKAT进行细胞类型注释      ===============
cat("步骤8: 进行细胞类型注释...
")

annotation_table <- data.frame(
  Cluster = levels(seurat_obj$seurat_clusters),
  N_Cells = as.numeric(table(seurat_obj$seurat_clusters)),
  Top_Marker_1 = NA, Top_Marker_2 = NA, Top_Marker_3 = NA,
  Aneuploid_Pct = NA,
  Top_CellType_1 = NA, Top_CellType_2 = NA,
  Score_1 = NA, Score_2 = NA,
  Cell_Type = NA, Confidence = NA, Notes = NA
)

for (i in 1:nrow(annotation_table)) {
  clust <- annotation_table$Cluster[i]
  
  top_genes <- top10_markers %>% filter(cluster == clust) %>% head(3) %>% pull(gene)
  if (length(top_genes) >= 1) annotation_table$Top_Marker_1[i] <- top_genes[1]
  if (length(top_genes) >= 2) annotation_table$Top_Marker_2[i] <- top_genes[2]
  if (length(top_genes) >= 3) annotation_table$Top_Marker_3[i] <- top_genes[3]
  
  cluster_cells <- seurat_obj@meta.data %>% filter(seurat_clusters == clust)
  aneuploid_pct <- sum(cluster_cells$copykat_pred == "aneuploid") / nrow(cluster_cells) * 100
  annotation_table$Aneuploid_Pct[i] <- round(aneuploid_pct, 1)
  
  cluster_scores <- cell_type_scores %>% 
    filter(Cluster == clust) %>% dplyr::select(-Cluster) %>% unlist()
  sorted_scores <- sort(cluster_scores, decreasing = TRUE)
  top_types <- names(sorted_scores)[1:2]
  
  annotation_table$Top_CellType_1[i] <- top_types[1]
  annotation_table$Top_CellType_2[i] <- top_types[2]
  annotation_table$Score_1[i] <- round(sorted_scores[1], 3)
  annotation_table$Score_2[i] <- round(sorted_scores[2], 3)
  
  top_type <- top_types[1]
  second_type <- top_types[2]
  is_tumor <- aneuploid_pct > 50
  
  if (is_tumor) {
    if (grepl("NPC_like", top_type)) {
      annotation_table$Cell_Type[i] <- "Glioma_NPC"
      annotation_table$Confidence[i] <- "High"
      annotation_table$Notes[i] <- "Neural progenitor-like glioma"
    } else if (grepl("AC_like", top_type)) {
      annotation_table$Cell_Type[i] <- "Glioma_AC"
      annotation_table$Confidence[i] <- "High"
      annotation_table$Notes[i] <- "Astrocyte-like glioma"
    } else if (grepl("OPC_like", top_type)) {
      annotation_table$Cell_Type[i] <- "Glioma_OPC"
      annotation_table$Confidence[i] <- "High"
      annotation_table$Notes[i] <- "OPC-like glioma"
    } else if (grepl("MES_like", top_type)) {
      annotation_table$Cell_Type[i] <- "Glioma_MES"
      annotation_table$Confidence[i] <- "High"
      annotation_table$Notes[i] <- "Mesenchymal-like glioma"
    } else if (grepl("Proliferating", top_type)) {
      prolif_subtype <- dplyr::case_when(
        grepl("NPC_like", second_type) ~ "Glioma_NPC_Prolif",
        grepl("AC_like",  second_type) ~ "Glioma_AC_Prolif",
        grepl("OPC_like", second_type) ~ "Glioma_OPC_Prolif",
        grepl("MES_like", second_type) ~ "Glioma_MES_Prolif",
        TRUE ~ "Glioma_Proliferating"
      )
      annotation_table$Cell_Type[i] <- prolif_subtype
      annotation_table$Confidence[i] <- "High"
      annotation_table$Notes[i] <- "Proliferating glioma"
    } else if (grepl("Hypoxic", top_type)) {
      annotation_table$Cell_Type[i] <- "Glioma_Hypoxic"
      annotation_table$Confidence[i] <- "Medium"
      annotation_table$Notes[i] <- "Hypoxic glioma"
    } else {
      annotation_table$Cell_Type[i] <- "Glioma_Unclassified"
      annotation_table$Confidence[i] <- "Low"
      annotation_table$Notes[i] <- "Tumor cells, unclear subtype"
    }
  } else {
    if (grepl("Microglia|Macrophages", top_type)) {
      subtype <- dplyr::case_when(
        grepl("M1", second_type) ~ "Microglia_M1",
        grepl("M2", second_type) ~ "Microglia_M2",
        TRUE ~ "Microglia_Macrophages"
      )
      annotation_table$Cell_Type[i] <- subtype
      annotation_table$Confidence[i] <- "High"
      annotation_table$Notes[i] <- "Microglia/TAM"
    } else if (grepl("Mast_cells", top_type)) {
      annotation_table$Cell_Type[i] <- "Mast_cells"
      annotation_table$Confidence[i] <- "High"
      annotation_table$Notes[i] <- "Mast_cells"
    } else if (grepl("Neutrophil", top_type)) {
      annotation_table$Cell_Type[i] <- "Neutrophil"
      annotation_table$Confidence[i] <- "High"
      annotation_table$Notes[i] <- "Neutrophil cells"
    } else if (grepl("DC|Dendritic|cDC|pDC", top_type)) {
      annotation_table$Cell_Type[i] <- "DC_cells"
      annotation_table$Confidence[i] <- "High"
      annotation_table$Notes[i] <- "Dendritic cells"
      } else if (grepl("T_cells", top_type)) {
      annotation_table$Cell_Type[i] <- "T_cells"
      annotation_table$Confidence[i] <- "High"
      annotation_table$Notes[i] <- "T lymphocytes"
    } else if (grepl("NK_cells", top_type)) {
      annotation_table$Cell_Type[i] <- "NK_cells"
      annotation_table$Confidence[i] <- "High"
      annotation_table$Notes[i] <- "NK cells"
    } else if (grepl("B_cells", top_type)) {
      annotation_table$Cell_Type[i] <- "B_cells"
      annotation_table$Confidence[i] <- "High"
      annotation_table$Notes[i] <- "B lymphocytes"
    } else if (grepl("Endothelial", top_type)) {
      annotation_table$Cell_Type[i] <- "Endothelial"
      annotation_table$Confidence[i] <- "High"
      annotation_table$Notes[i] <- "Endothelial cells"
    } else if (grepl("Pericytes", top_type)) {
      annotation_table$Cell_Type[i] <- "Pericytes"
      annotation_table$Confidence[i] <- "High"
      annotation_table$Notes[i] <- "Pericytes"
    } else if (grepl("Fibroblasts", top_type)) {
      annotation_table$Cell_Type[i] <- "Fibroblasts"
      annotation_table$Confidence[i] <- "High"
      annotation_table$Notes[i] <- "Fibroblasts"
    } else if (grepl("NPC_like|AC_like|OPC_like", top_type)) {
      annotation_table$Cell_Type[i] <- paste0("Normal_", top_type)
      annotation_table$Confidence[i] <- "Medium"
      annotation_table$Notes[i] <- "Normal neural cells"
    } else {
      annotation_table$Cell_Type[i] <- "Unknown"
      annotation_table$Confidence[i] <- "Low"
      annotation_table$Notes[i] <- "Needs manual review"
    }
  }
}
print(annotation_table[, c("Cluster", "N_Cells", "Aneuploid_Pct", 
                           "Top_Marker_1", "Top_Marker_2",
                           "Cell_Type", "Confidence")])

write.csv(annotation_table, 
          "outputs/NoGLIR/annotation/cluster_annotation_table.csv",
          row.names = FALSE)

cat("\n细胞类型注释结果:\n")
cat("========================================
")

cat("
")


# 步骤9：手动注释Seurat对象  -------------------

# 步骤9：将注释添加到Seurat对象
cat("步骤9: 将注释添加到Seurat对象...
")

annotation_table_manual <- data.frame(
  Cluster = levels(seurat_obj$seurat_clusters),
  N_Cells = as.numeric(table(seurat_obj$seurat_clusters)),
  Cell_Type = NA)
  


annotation_table_manual$Cell_Type[annotation_table_manual$Cluster %in% c(0, 3, 7, 20,22, 24)] <- "Malignant_Cells"
annotation_table_manual$Cell_Type[annotation_table_manual$Cluster %in% c(1, 2, 6, 9, 13, 25)] <- "Microglia_Macrophages"
annotation_table_manual$Cell_Type[annotation_table_manual$Cluster %in% c(4, 14,23)] <- "Endothelial_Cells"
annotation_table_manual$Cell_Type[annotation_table_manual$Cluster %in% c(15)] <- "Pericytes"
annotation_table_manual$Cell_Type[annotation_table_manual$Cluster %in% c(5)] <- "NKT_cells"
annotation_table_manual$Cell_Type[annotation_table_manual$Cluster %in% c(18)] <- "proliferative_NKT_cells"
annotation_table_manual$Cell_Type[annotation_table_manual$Cluster %in% c(10)] <- "T_cells"
annotation_table_manual$Cell_Type[annotation_table_manual$Cluster %in% c(11)] <- "NK_cells"
annotation_table_manual$Cell_Type[annotation_table_manual$Cluster %in% c(17)] <- "B_cells"
annotation_table_manual$Cell_Type[annotation_table_manual$Cluster %in% c(19)] <- "Neutrophils"
annotation_table_manual$Cell_Type[annotation_table_manual$Cluster %in% c(12)] <- "Dendritic_cells"
annotation_table_manual$Cell_Type[annotation_table_manual$Cluster %in% 21] <- "Astrocytes"
annotation_table_manual$Cell_Type[annotation_table_manual$Cluster %in% c(16)] <- "Radial_Glia_Cells"
annotation_table_manual$Cell_Type[annotation_table_manual$Cluster %in% c(8)] <- "Ribo_high_state"

annotation_table_manual[, c("Cluster", "Cell_Type")]
table(annotation_table_manual$Cell_Type, useNA = "ifany")

# seurat_obj[["percent.ribo"]] <- PercentageFeatureSet(seurat_obj, pattern = "^Rp[sl]")
# 
# malignant_clusters <- c("0","3","7","20","22","23","24")
# non_malignant_obj <- subset(
#   seurat_obj,
#   subset = !seurat_clusters %in% malignant_clusters
# )
# VlnPlot(
#   non_malignant_obj,
#   features = c("nFeature_RNA", "nCount_RNA", "percent.ribo"),
#   group.by = "seurat_clusters",
#   pt.size = 0
# )
# VlnPlot(
#   non_malignant_obj,
#   features = "percent.ribo",
#   group.by = "seurat_clusters",
#   pt.size = 0
# ) + NoLegend()
# 
# ribo_summary_nonmalignant <- non_malignant_obj@meta.data %>%
#   group_by(seurat_clusters) %>%
#   summarise(
#     n_cells = n(),
#     mean_ribo = mean(percent.ribo, na.rm = TRUE),
#     median_ribo = median(percent.ribo, na.rm = TRUE),
#     sd_ribo = sd(percent.ribo, na.rm = TRUE),
#     q25 = quantile(percent.ribo, 0.25, na.rm = TRUE),
#     q75 = quantile(percent.ribo, 0.75, na.rm = TRUE),
#     max_ribo = max(percent.ribo, na.rm = TRUE)
#   ) %>%
#   arrange(desc(mean_ribo))
# 
# print(ribo_summary_nonmalignant)
# ggplot(ribo_summary_nonmalignant,
#        aes(x = reorder(as.character(seurat_clusters), mean_ribo),
#            y = mean_ribo)) +
#   geom_col(fill = "steelblue") +
#   coord_flip() +
#   theme_bw() +
#   labs(
#     x = "Non-malignant clusters",
#     y = "Mean percent.ribo",
#     title = "Ribosomal proportion in non-malignant clusters"
#   )


print(annotation_table_manual[, c("Cluster", "N_Cells", 
                                  "Cell_Type")])
write.csv(annotation_table_manual, 
          "outputs/NoGLIR/annotation/cluster_annotation_table_manual.csv",
          row.names = FALSE)

cluster_to_celltype <- setNames(
  annotation_table_manual$Cell_Type,
  as.character(annotation_table_manual$Cluster)
)

seurat_obj$cell_type <- unname(
  cluster_to_celltype[as.character(seurat_obj$seurat_clusters)]
)


seurat_obj$cell_type <- factor(
  seurat_obj$cell_type,
  levels = c(
    "Malignant_Cells",
    "Endothelial_Cells",
    "Pericytes",
    "B_cells",
    "T_cells",
    "NK_cells",
    "NKT_cells",
    "proliferative_NKT_cells",
    "Neutrophils",
    "Dendritic_cells",
    "Microglia_Macrophages",
    "Radial_Glia_Cells",
    "Astrocytes",
    "Ribo_high_state"
  )
)


# 步骤10：生成注释后的可视化图
cat("步骤10: 生成注释后的可视化图...
")

celltype_colors <- c(
  "Malignant_Cells"         = "#D73027",
  "Microglia_Macrophages"   = "#FDBF6F",
  "Endothelial_Cells"       = "#33A02C",
  "Pericytes"               = "#B2DF8A",
  "NKT_cells"               = "#1F78B4",
  "proliferative_NKT_cells" = "#6A3D9A",
  "T_cells"                 = "#A6CEE3",
  "NK_cells"                = "#984EA3",
  "B_cells"                 = "#FB9A99",
  "Neutrophils"             = "#F4A6C1",
  "Dendritic_cells"         = "#CAB2D6",
  "Astrocytes"              = "#FF7F00",
  "Radial_Glia_Cells"       = "#8DA0CB",
  "Ribo_high_state"         = "#FFD92F"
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



existing_celltypes <- unique(seurat_obj$cell_type)
existing_colors <- celltype_colors[names(celltype_colors) %in% existing_celltypes]

missing_types <- setdiff(existing_celltypes, names(existing_colors))
if (length(missing_types) > 0) {
  extra_colors <- setNames(
    colorRampPalette(brewer.pal(8, "Set2"))(length(missing_types)),
    missing_types
  )
  existing_colors <- c(existing_colors, extra_colors)
}

# 10.1 UMAP - 细胞类型注释
p_umap_celltype_manual <- DimPlot(
  seurat_obj,
  reduction = "umap",
  group.by = "cell_type",
  cols = existing_colors,
  label = TRUE,
  label.size = 3.5,
  repel = TRUE,
  pt.size = 0.1,
  raster = FALSE
) +
  ggtitle("Cell Type Annotation_manual") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        legend.text = element_text(size = 9),
        legend.key.size = unit(0.4, "cm"))
p_umap_celltype_manual
ggsave("outputs/NoGLIR/annotation/umap_cell_type_manual_annotation.tiff",
       plot = p_umap_celltype_manual,
       width = 14,
       height = 10,
       dpi = 300)
ggsave("outputs/NoGLIR/annotation/umap_cell_type_manual_annotation.pdf",
       plot = p_umap_celltype_manual,
       width = 14,
       height = 10)
# # 10.2 UMAP - 胶质瘤亚型高亮
# glioma_types <- existing_celltypes[grepl("Glioma", existing_celltypes)]
# glioma_colors_sub <- existing_colors[glioma_types]
# non_glioma_color <- setNames(rep("grey85", sum(!grepl("Glioma", existing_celltypes))),
#                              existing_celltypes[!grepl("Glioma", existing_celltypes)])
# glioma_highlight_colors <- c(glioma_colors_sub, non_glioma_color)
# 
# p_umap_glioma_manual <- DimPlot(
#   seurat_obj,
#   reduction = "umap",
#   group.by = "cell_type",
#   cols = glioma_highlight_colors,
#   label = TRUE,
#   label.size = 3.5,
#   repel = TRUE,
#   pt.size = 0.1,
#   raster = FALSE
# ) +
#   ggtitle("Glioma Subtypes Highlighted") +
#   theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
#         legend.text = element_text(size = 9))
# p_umap_glioma_manual
# ggsave("outputs/NoGLIR/annotation/umap_glioma_subtypes.tiff",
#        plot = p_umap_glioma,
#        width = 14,
#        height = 10,
#        dpi = 300)

# 10.3 组合图：Cluster + CopyKAT + CellType + Group
p_overview_manual <- (
  DimPlot(seurat_obj, reduction = "umap", group.by = "seurat_clusters",cols = cluster_colors,
          label = TRUE, label.size = 3, raster = FALSE, pt.size = 0.1) +
    ggtitle("Clusters") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  |
    DimPlot(seurat_obj, reduction = "umap", group.by = "copykat_pred",
            cols = c("aneuploid" = "#E64B35", "diploid" = "#4DBBD5", 
                     "not.defined" = "grey80"),
            raster = FALSE, pt.size = 0.1) +
    ggtitle("CopyKAT") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
) /
  (
    DimPlot(seurat_obj, reduction = "umap", group.by = "cell_type",
            cols = existing_colors, label = TRUE, label.size = 3,
            repel = TRUE, raster = FALSE, pt.size = 0.1) +
      ggtitle("Cell Type") +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"),
            legend.text = element_text(size = 8))
    |
      DimPlot(seurat_obj, reduction = "umap", group.by = "group",
              raster = FALSE, pt.size = 0.1) +
      ggtitle("Group") +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  )

p_overview_manual <- p_overview_manual +
  plot_annotation(
    title = "Glioma Single Cell Annotation_manual Overview (NoGLIR)",
    theme = theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5))
  )
p_overview_manual
ggsave("outputs/NoGLIR/annotation/annotation_manual_overview.tiff",
       plot = p_overview_manual,
       width = 20,
       height = 16,
       dpi = 300)
ggsave("outputs/NoGLIR/annotation/annotation_manual_overview.pdf",
       plot = p_overview_manual,
       width = 20,
       height = 16
       )
# 10.4 按分组拆分的UMAP
p_split_group_manual <- DimPlot(
  seurat_obj,
  reduction = "umap",
  group.by = "cell_type",
  split.by = "group",
  cols = existing_colors,
  pt.size = 0.1,
  raster = FALSE,
  ncol = 2
) +
  ggtitle("Cell Types_manual by Group") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        legend.text = element_text(size = 8))
p_split_group_manual
ggsave("outputs/NoGLIR/annotation/umap_manual_split_by_group.tiff",
       plot = p_split_group_manual,
       width = 22,
       height = 12,
       dpi = 300)
ggsave("outputs/NoGLIR/annotation/umap_manual_split_by_group.pdf",
       plot = p_split_group_manual,
       width = 22,
       height = 12
       )

cat("UMAP可视化完成!\n\n")

# 步骤11：细胞类型组成分析
cat("步骤11: 细胞类型组成分析...
")

# 11.1 各分组中细胞类型比例
celltype_group_manual <- seurat_obj@meta.data %>%
  group_by(group, cell_type) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(group) %>%
  mutate(proportion = n / sum(n) * 100)

write.csv(celltype_group_manual,
          "outputs/NoGLIR/annotation/celltype_manual_by_group.csv",
          row.names = FALSE)

# 定义分组颜色
group_colors <- c(
  "Wildtype" = "#3C5488",
  "CIN"      = "#E64B35",
  "Treat"    = "#00A087",
  "Relapse"  = "#F39B7F"
)

p_celltype_group_manual <- ggplot(celltype_group_manual, 
                           aes(x = cell_type, y = proportion, fill = group)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(values = group_colors) +
  labs(title = "Cell Type_manual Composition by Group",
       x = "Cell Type", y = "Cell Count (%)") +
  scale_y_continuous(labels = percent_format(scale = 1)) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14))

ggsave("outputs/NoGLIR/annotation/celltype_manual_composition_by_group.tiff",
       plot = p_celltype_group_manual,
       width = 14,
       height = 8,
       dpi = 300)
ggsave("outputs/NoGLIR/annotation/celltype_manual_composition_by_group.pdf",
       plot = p_celltype_group_manual,
       width = 14,
       height = 8
          )
# 11.2 各分组中细胞类型比例（归一化）
p_group_celltype_manual <- ggplot(celltype_group_manual, 
                           aes(x = group, y = proportion, fill = cell_type)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_manual(values = existing_colors) +
  labs(title = "Cell Type_manual Proportion per Group",
       x = "Group", y = "Proportion") +
  scale_y_continuous(labels = percent) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        legend.text = element_text(size = 9))

ggsave("outputs/NoGLIR/annotation/group_celltype_manual_proportion.tiff",
       plot = p_group_celltype_manual,
       width = 10,
       height = 8,
       dpi = 300)
ggsave("outputs/NoGLIR/annotation/group_celltype_manual_proportion.pdf",
       plot = p_group_celltype_manual,
       width = 10,
       height = 8
      )
# # 11.3 胶质瘤亚型在各分组中的比例
# glioma_data <- seurat_obj@meta.data %>%
#   filter(grepl("Glioma", cell_type)) %>%
#   group_by(group, cell_type) %>%
#   summarise(n = n(), .groups = "drop") %>%
#   group_by(group) %>%
#   mutate(proportion = n / sum(n) * 100)
# 
# if (nrow(glioma_data) > 0) {
#   p_glioma_group <- ggplot(glioma_data, 
#                            aes(x = group, y = proportion, fill = cell_type)) +
#     geom_bar(stat = "identity", position = "fill") +
#     scale_fill_manual(values = existing_colors) +
#     labs(title = "Glioma Subtype Proportion per Group",
#          x = "Group", y = "Proportion") +
#     scale_y_continuous(labels = percent) +
#     theme_classic() +
#     theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
#           plot.title = element_text(hjust = 0.5, face = "bold", size = 14))
#   
#   ggsave("outputs/NoGLIR/annotation/glioma_subtype_by_group.tiff",
#          plot = p_glioma_group,
#          width = 10,
#          height = 8,
#          dpi = 300)
# }

# 11.4 各样本中细胞类型比例
celltype_sample_manual <- seurat_obj@meta.data %>%
  group_by(sample, cell_type) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(sample) %>%
  mutate(proportion = n / sum(n) * 100)

write.csv(celltype_sample_manual,
          "outputs/NoGLIR/annotation/celltype_manual_by_sample.csv",
          row.names = FALSE)

# 定义样本顺序（NoGLIR数据集不包含GLIR样本）
sample_order <- c("GL_1", "GL_2", "GL_3", "GL_4",
                  "AZ_1", "AZ_2", "AZ_3",
                  "AZIR_1", "AZIR_2", "AZIR_3", "AZIR_4",
                  "AZIRre_1", "AZIRre_2", "AZIRre_3")

celltype_sample_manual$sample <- factor(celltype_sample_manual$sample, 
                                 levels = sample_order[sample_order %in% unique(celltype_sample_manual$sample)])

p_celltype_sample_manual <- ggplot(celltype_sample_manual, 
                            aes(x = sample, y = proportion, fill = cell_type)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_manual(values = existing_colors) +
  labs(title = "Cell Type Proportion per Sample",
       x = "Sample", y = "Proportion") +
  scale_y_continuous(labels = percent) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        legend.text = element_text(size = 9))

ggsave("outputs/NoGLIR/annotation/celltype_manual_by_sample.tiff",
       plot = p_celltype_sample_manual,
       width = 14,
       height = 8,
       dpi = 300)
ggsave("outputs/NoGLIR/annotation/celltype_manual_by_sample.pdf",
       plot = p_celltype_sample_manual,
       width = 14,
       height = 8)

# 11.1 各分组中cluster类型比例
cluster_group_manual <- seurat_obj@meta.data %>%
  group_by(group, seurat_clusters) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(group) %>%
  mutate(proportion = n / sum(n) * 100)

write.csv(cluster_group_manual,
          "outputs/NoGLIR/annotation/cluster_manual_by_group.csv",
          row.names = FALSE)

# 定义分组颜色
group_colors <- c(
  "Wildtype" = "#3C5488",
  "CIN"      = "#E64B35",
  "Treat"    = "#00A087",
  "Relapse"  = "#F39B7F"
)

p_cluster_group_manual <- ggplot(cluster_group_manual, 
                                 aes(x = seurat_clusters, y = proportion, fill =group )) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(values = group_colors) +
  labs(title = "cluster_manual Composition by Group",
       x = "cluster", y = "Cell Count (%)") +
  scale_y_continuous(labels = percent_format(scale = 1)) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14))

ggsave("outputs/NoGLIR/annotation/cluster_manual_composition_by_group.tiff",
       plot = p_cluster_group_manual,
       width = 14,
       height = 8,
       dpi = 300)
ggsave("outputs/NoGLIR/annotation/cluster_manual_composition_by_group.pdf",
       plot = p_cluster_group_manual,
       width = 14,
       height = 8
)
# 11.3 各分组中cluster比例（归一化）
p_group_cluster_manual <- ggplot(cluster_group_manual, 
                                 aes(x = group, y = proportion, fill = seurat_clusters)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_manual(values = cluster_colors) +
  labs(title = "cluster_manual Proportion per Group",
       x = "Group", y = "Proportion") +
  scale_y_continuous(labels = percent) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        legend.text = element_text(size = 9))

ggsave("outputs/NoGLIR/annotation/group_cluster_proportion.tiff",
       plot = p_group_cluster_manual,
       width = 10,
       height = 8,
       dpi = 300)
ggsave("outputs/NoGLIR/annotation/group_cluster_proportion.pdf",
       plot = p_group_cluster_manual,
       width = 10,
       height = 8
)

cat("细胞类型组成分析完成!

")
# 
# # 步骤12：胶质瘤亚型marker基因DotPlot
# cat("步骤12: 生成胶质瘤亚型marker基因DotPlot...
# ")
# 
# glioma_display_markers <- c(
#   # NPC-like
#   "Sox2", "Nes", "Prom1", "Hes1", "Ascl1",
#   # AC-like
#   "Gfap", "S100b", "Aqp4", "Aldh1l1", "Nfia",
#   # OPC-like
#   "Pdgfra", "Olig2", "Sox10", "Cspg4", "Gpr17",
#   # MES-like
#   "Vim", "Fn1", "Cd44", "Mmp9", "Chi3l1",
#   # Proliferating
#   "Mki67", "Top2a", "Pcna", "Ccnb1", "Cdk1"
# )
# 
# glioma_display_present <- glioma_display_markers[glioma_display_markers %in% rownames(seurat_obj)]
# 
# if (length(glioma_display_present) > 0) {
#   p_glioma_dot <- DotPlot(
#     seurat_obj,
#     features = glioma_display_present,
#     group.by = "seurat_clusters",
#     dot.scale = 7
#   ) +
#     coord_flip() +
#     scale_color_gradientn(colors = c("lightblue", "white", "red")) +
#     theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
#           axis.text.y = element_text(size = 10)) +
#     ggtitle("Glioma Subtype Marker Expression per Cluster") +
#     theme(plot.title = element_text(hjust = 0.5, face = "bold"))
#   
#   ggsave("outputs/NoGLIR/annotation/glioma_subtype_markers_dotplot.tiff",
#          plot = p_glioma_dot,
#          width = 14,
#          height = 12,
#          dpi = 300)
# }

# 步骤13：保存最终注释的Seurat对象
cat("步骤13: 保存最终注释的Seurat对象...
")

saveRDS(seurat_obj, file = "outputs/NoGLIR/rds/seurat_harmony_NoGLIR_annotated_manual_new.rds")
cat("已保存: outputs/NoGLIR/rds/seurat_harmony_NoGLIR_annotated_manual_new.rds
\n")
