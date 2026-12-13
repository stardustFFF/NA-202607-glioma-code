library(Seurat)
library(dplyr)
library(ggplot2)
library(scales)
library(patchwork)
library(tidyr)
library(tibble)
library(biomaRt)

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

cluster_colors<- c(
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
  "20" = "#FDAE61",  # Astrocytes_20
  "21" = "#E66101",  # Astrocytes_21
  "22" = "#B71C1C",  # Malignant_Cells_22
  "23" = "#1B7837",  # Endothelial_Cells_23
  "24" = "#8E1515",  # Malignant_Cells_24
  "25" = "#B35806"   # Microglia_Macrophages_25
)






# ============================================================
# 1. 读取数据并提取目标细胞
# ============================================================
seurat_obj <- readRDS("outputs/NoGLIR/rds/seurat_harmony_NoGLIR_annotated_manual.rds")

cat("原始数据信息：
")
cat("总细胞数:", ncol(seurat_obj), "
")
cat("细胞类型分布：
")
print(table(seurat_obj$cell_type))
cat("
")

library(dplyr)

cluster_celltype_map <- seurat_obj@meta.data %>%
  count(seurat_clusters, cell_type) %>%
  group_by(seurat_clusters) %>%
  slice_max(order_by = n, n = 1)

print(cluster_celltype_map,n=27)



# 提取Malignant_Cells细胞

glioma_cells <- subset(seurat_obj, subset = cell_type %in% "Malignant_Cells" )


# 读取基因集
conversion_summary <- read.csv("outputs/harmony/AddModuleScore_boxplot/geneset_mouse_conversion_summary.csv")

geneset_present <- setNames(
lapply(conversion_summary$Present_Genes, function(x) {
             if (x == "") character(0) else strsplit(x, ",\\s*")[[1]]
        }),
     conversion_summary$Geneset
  )
# ============================================================
# 通用绘图函数
# ============================================================
run_module_score_plot <- function(seurat_obj, mouse_genes, score_name, 
                                  out_dir, obj_label, colors) {
  # 检查基因数量
  if (length(mouse_genes) == 0) {
    cat("警告:", score_name, "没有可用的小鼠基因，跳过
")
    return(NULL)
  }
  
  cat("计算模块评分:", score_name, "| 使用", length(mouse_genes), "个基因
")
  
  # 计算模块评分
  obj_scored <- AddModuleScore(seurat_obj,
                               features = list(mouse_genes),
                               name     = score_name)
  
  score_col <- paste0(score_name, "1")
  
  p <- ggplot(obj_scored@meta.data, aes_string("seurat_clusters", score_col)) +
    stat_boxplot(geom = 'errorbar', width = 0.2, 
                 aes(color = seurat_clusters)) +
    geom_boxplot(aes(color = seurat_clusters)) +
    geom_jitter(aes(color = seurat_clusters), width = 0.2, size = 0.7) +
    scale_color_manual(values = colors) +
    labs(title  = paste0(score_name, " (", obj_label, ")"),
         x      = "Cluster",
         y      = "Module Score") +
    theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  
  plot(p)
  ggsave(p, file = file.path(out_dir, paste0(obj_label,score_name, ".png")),
         width = 8, height = 3)
  ggsave(p, file = file.path(out_dir, paste0(obj_label,score_name, ".pdf")),
         width = 9, height = 4.4)
  
  cat("  已保存图片\n\n")
  return(p)
}

# ============================================================
# 批量运行所有基因集
# ============================================================
cat("========================================
")
cat("开始计算模块评分并绘图\n")
cat("========================================\n
")

plot_list <- list()
out_dir    <- "outputs/NoGLIR/Glioma_Subtyping/NewAnno/newAnno_AddModuleScore_boxplot"
dir.create("outputs/NoGLIR/Glioma_Subtyping/NewAnno/newAnno_AddModuleScore_boxplot", recursive = TRUE, showWarnings = FALSE)
obj_label  <- "Malignant_sub"
for (set_name in names(geneset_present)) {
  plot_list[[set_name]] <- run_module_score_plot(
    seurat_obj  = glioma_cells,
    mouse_genes = geneset_present[[set_name]],
    score_name  = set_name,
    out_dir     = out_dir,
    obj_label   = obj_label,
    colors      = cluster_colors
  )
}

cat("========================================
")
cat("全部完成！\n")
cat("========================================\n")
cat("结果保存在:", out_dir, "
")
cat("生成的文件:
")
cat("  - geneset_mouse_conversion_summary.csv (基因转换汇总)
")
for (set_name in names(geneset_present)) {
  cat("  -", paste0(set_name, ".png"), "
")
  cat("  -", paste0(set_name, ".pdf"), "
")
}
