rm(list=ls())
gc()
# ==========================================================
# 1. 加载必要的包
# ==========================================================
library(SCENIC)
library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(pheatmap)
library(tibble)
library(clusterProfiler)
library(org.Hs.eg.db)

out.dir <- "outputs/res0.6/SCENIC/"
if (!dir.exists(out.dir)) dir.create(out.dir, recursive = TRUE)

All251_harmony0.6 <- readRDS("resource/All251_harmony0.6.rds")
All251_harmony0.6$time <- factor(
  All251_harmony0.6$time,
  levels = c("WT", "CIN", "Treat", "Relapse")
)

# ==========================================================
# 2. SCENIC 初始化设置与数据库加载
# ==========================================================
# 设置你下载的 cisTarget 数据库路径
db_dir <- "~/smzy_cell_scRNA/resource/cisTarget_databases"

# 推荐使用 mc9nr (v9) 版本，与 R-SCENIC 默认的 motif 注释库兼容性更好
mydbs <- c(
  "10kb" = "hg38__refseq-r80__10kb_up_and_down_tss.mc9nr.genes_vs_motifs.rankings.feather",
  "500bp" = "hg38__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.genes_vs_motifs.rankings.feather"
)

# 1. 加载处理 feather 文件的包 (RcisTarget 依赖它，你肯定已经装了)
library(arrow)

# 2. 找到你的数据库文件
db_files <- list.files(db_dir, pattern=".feather$", full.names=TRUE)

# 3. 批量读取、改名并覆写
for(db in db_files) {
  message("正在读取并修复: ", basename(db))
  
  # 读取数据库 (大概 1.2 GB)
  df <- read_feather(db)
  
  # 如果列名里有 motifs，就把它改成 features
  if("motifs" %in% colnames(df)) {
    colnames(df)[colnames(df) == "motifs"] <- "features"
    
    # 覆写原文件
    write_feather(df, db)
    message("修复成功！
")
  } else {
    message("无需修复。
")
  }
}

# 提前骗过 v9 注释名
data(motifAnnotations_hgnc_v9, package = "RcisTarget")
motifAnnotations_hgnc <- motifAnnotations_hgnc_v9

# 正式初始化
scenicOptions <- initializeScenic(
  org = "hgnc", 
  dbDir = db_dir, 
  dbs = mydbs, 
  datasetTitle = "scRNA_SCENIC", 
  nCores = 8
)

# ==========================================================
# 3. 运行标准 SCENIC 流程
# ==========================================================
# 获取原始 counts 表达矩阵
exprMat <- GetAssayData(All251_harmony0.6, assay = "RNA", layer = "counts")
exprMat <- as.matrix(exprMat)

# 3.1 基因过滤 (过滤掉极低表达的基因，减少计算量)
genesKept <- geneFiltering(exprMat, scenicOptions)
exprMat_filtered <- exprMat[genesKept, ]

# 3.2 运行相关性计算和 GENIE3 推断共表达网络 (此步骤非常耗时)
runCorrelation(exprMat_filtered, scenicOptions)
exprMat_filtered_log <- log2(exprMat_filtered + 1)
runGenie3(exprMat_filtered_log, scenicOptions)

# 3.3 运行 SCENIC 的核心三步法
# 步骤 1：共表达模块到 Regulons（结合 Motif 富集）
runSCENIC_1_coexNetwork2modules(scenicOptions)
runSCENIC_2_createRegulons(scenicOptions) # 这一步会利用你的 feather 数据库寻找直接靶标
# 步骤 2：对每个细胞进行 Regulon 活性评分 (AUCell)
runSCENIC_3_scoreCells(scenicOptions, exprMat_filtered_log)

# ==========================================================
# 4. 提取 AUCell 矩阵并整合回 Seurat 对象
# ==========================================================
# 读取生成的 AUC 矩阵
auc_matrix <- readRDS("int/3.4_regulonAUC.Rds")
# SCENIC 默认的 AUC 矩阵名字会带 "(+)" 后缀，去除后缀方便后续处理
auc_matrix_data <- getAUC(auc_matrix)
rownames(auc_matrix_data) <- gsub(" \\$\\+\\$", "", rownames(auc_matrix_data))

# 将 AUC 矩阵添加为 Seurat 的新 Assay
All251_harmony0.6[["SCENIC"]] <- CreateAssayObject(data = auc_matrix_data)

# 后续所有的 DefaultAssay 都设为 SCENIC
DefaultAssay(All251_harmony0.6) <- "SCENIC"

# ==========================================================
# 5. 按 time 分组的 TF 活性分析
# ==========================================================
Idents(All251_harmony0.6) <- "time"

# Relapse vs WT
tf_relapse_vs_wt <- FindMarkers(All251_harmony0.6, ident.1 = "Relapse", ident.2 = "WT", logfc.threshold = 0.05) # AUC 值差异一般较小，可稍微调低阈值
# Relapse vs CIN
tf_relapse_vs_cin <- FindMarkers(All251_harmony0.6, ident.1 = "Relapse", ident.2 = "CIN", logfc.threshold = 0.05)
# Relapse vs Treat
tf_relapse_vs_treat <- FindMarkers(All251_harmony0.6, ident.1 = "Relapse", ident.2 = "Treat", logfc.threshold = 0.05)

# 查看 top TFs
print("=== Top TFs: Relapse vs WT ===")
print(head(tf_relapse_vs_wt[order(tf_relapse_vs_wt$avg_log2FC, decreasing = TRUE), ], 20))

# 提取平均活性用于热图
avg_tf_activity <- AverageExpression(All251_harmony0.6, group.by = "time", assays = "SCENIC", layer = "data")$SCENIC

# ==========================================================
# 6. 可视化：热图与小提琴图
# ==========================================================
top_tfs <- c(rownames(tf_relapse_vs_wt)[1:30],
             rownames(tf_relapse_vs_treat)[1:30],
             rownames(tf_relapse_vs_cin)[1:30]) %>% unique()

pdf(paste0(out.dir, "TF_Activity_across_Time.pdf"))
pheatmap(avg_tf_activity[top_tfs, c("WT", "CIN", "Treat", "Relapse")],
         scale = "row",
         cluster_cols = FALSE,
         color = colorRampPalette(c("blue", "white", "red"))(100),
         main = "TF Activity across WT-CIN-Treat-Relapse",
         fontsize_row = 8)
dev.off()

# 小提琴图
key_tfs <- rownames(tf_relapse_vs_wt)[1:6]
pdf(paste0(out.dir, "Key_TFs_VlnPlot.pdf"), width = 12, height = 8)
VlnPlot(All251_harmony0.6, features = key_tfs, group.by = "time", pt.size = 0, ncol = 3) & 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
dev.off()

# 特征图
pdf(paste0(out.dir, "Key_TFs_FeaturePlot.pdf"), width = 16, height = 12)
FeaturePlot(All251_harmony0.6, features = key_tfs[1:4], split.by = "time", ncol = 4)
dev.off()

# ==========================================================
# 7. 轨迹分析与下游靶基因提取
# ==========================================================
# 轨迹分析
trajectory_order <- c("WT", "CIN", "Treat", "Relapse")
avg_tf_ordered <- avg_tf_activity[, trajectory_order]
tf_trends <- apply(avg_tf_ordered, 1, function(x) cor(1:4, x, method = "spearman"))
monotonic_increase_tfs <- names(tf_trends[tf_trends > 0.8])

# 提取 SCENIC 真实的 Regulon 靶基因
# 读取 SCENIC 步骤2 生成的直接靶向关系
regulonTargetsInfo <- readRDS("int/2.5_regulonTargetsInfo.Rds")
# 只提取高置信度（HighConf）的直接靶向基因
scenic_regulons <- regulonTargetsInfo %>% 
  dplyr::filter(highConfAnnot == TRUE) %>% 
  dplyr::select(TF, gene)

relapse_specific_tfs <- tf_relapse_vs_wt %>%
  rownames_to_column("TF") %>%
  dplyr::filter(avg_log2FC > 0.05, p_val_adj < 0.05) %>% # 同理，AUC logFC 较小
  arrange(desc(avg_log2FC))

# ==========================================================
# 8. 靶基因富集分析 (GO / KEGG)
# ==========================================================
top_n_tfs <- min(5, nrow(relapse_specific_tfs))
tf_enrichment_results <- list()

for (i in 1:top_n_tfs) {
  tf_name <- relapse_specific_tfs$TF[i]
  print(paste0("Analyzing TF ", i, "/", top_n_tfs, ": ", tf_name))
  
  targets <- scenic_regulons %>% dplyr::filter(TF == tf_name) %>% pull(gene)
  
  if (length(targets) > 10) {
    ego_temp <- tryCatch({
      enrichGO(gene = targets, OrgDb = org.Hs.eg.db, keyType = "SYMBOL", 
               ont = "BP", pAdjustMethod = "BH", qvalueCutoff = 0.05, readable = TRUE)
    }, error = function(e) { return(NULL) })
    
    if (!is.null(ego_temp) && nrow(ego_temp@result) > 0) {
      tf_enrichment_results[[tf_name]] <- ego_temp
    }
  }
}

# 保存基础结果
saveRDS(All251_harmony0.6, paste0(out.dir, "All251_harmony0.6_with_SCENIC.rds"))

# ==========================================================
# 9. 按 Cluster 分组的 TF 活性分析
# ==========================================================
Idents(All251_harmony0.6) <- "seurat_clusters"
All251_harmony0.6$seurat_clusters <- factor(
  All251_harmony0.6$seurat_clusters,
  levels = as.character(0:9)
)

# 寻找所有 Cluster 的 marker TF
tf_markers_all_clusters <- FindAllMarkers(
  All251_harmony0.6,
  only.pos = TRUE,
  min.pct = 0.1,
  logfc.threshold = 0.05 # AUC的FC较小，稍微下调阈值
)

top5_markers_per_cluster <- tf_markers_all_clusters %>%
  group_by(cluster) %>%
  top_n(n = 5, wt = avg_log2FC)

# 计算每个 cluster 的平均 TF 活性
avg_tf_activity_cluster <- AverageExpression(All251_harmony0.6, 
                                             group.by = "seurat_clusters", 
                                             assays = "SCENIC", 
                                             layer = "data")$SCENIC

# 提取并清理用于热图的数据
top_tfs_all_clusters <- unique(top5_markers_per_cluster$gene)
top_tfs_all_clusters <- top_tfs_all_clusters[top_tfs_all_clusters %in% rownames(avg_tf_activity_cluster)]
heatmap_data <- avg_tf_activity_cluster[top_tfs_all_clusters, ]

pdf(paste0(out.dir, "TF_heatmap_clusters_top_markers.pdf"), width = 10, height = 12)
pheatmap(heatmap_data,
         scale = "row",
         cluster_cols = TRUE,
         cluster_rows = TRUE,
         color = colorRampPalette(c("blue", "white", "red"))(100),
         main = "Top Marker TFs across All Clusters",
         fontsize_row = 6,
         angle_col = 45)
dev.off()

print("============================================")
print("Standard SCENIC analysis complete!")
print("============================================")
