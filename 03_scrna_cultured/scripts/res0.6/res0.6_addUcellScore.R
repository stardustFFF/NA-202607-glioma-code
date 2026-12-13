library(openxlsx)
library(Seurat)
library(readr)
library(tibble)
library(dplyr)
library(tidyr)
library(ggpubr)
library(export)
library(UCell)
library(ggplot2)

if (!requireNamespace("ggsignif", quietly = TRUE)) install.packages("ggsignif")
library(ggsignif)

#===============================
# 1. 读取数据
#===============================
All251_harmony0.6 <- readRDS("resource/All251_harmony0.6.rds")
geneset <- read.csv("resource/geneset/geneset.csv", header = TRUE, check.names = FALSE)

# 设置时间顺序
All251_harmony0.6$time <- factor(
  All251_harmony0.6$time,
  levels = c("WT", "CIN", "Treat", "Relapse")
)

#===============================
# 2. 输出目录
#===============================
outdir <- "~/smzy_cell_scRNA/outputs/res0.6/AddUcellScore_boxplot"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

#===============================
# 3. 颜色
#===============================
named_colors_1 <- c(
  "0" = "#a6cee3", "1" = "#1f78b4", "2" = "#b2df8a",
  "3" = "#e31a1c", "4" = "#fb9a99", "5" = "#33a02c",
  "6" = "#fdbf6f", "7" = "#ff7f00", "8" = "#cab2d6", "9" = "#6a3d9a"
)

group_colors <- c(
  "WT"      = "#3C5488",
  "CIN"     = "#E64B35",
  "Treat"   = "#00A087",
  "Relapse" = "#F39B7F"
)

#===============================
# 4. 基因集清洗函数
#===============================
clean_genes <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x)]
  x <- trimws(x)
  x <- x[x != ""]
  x <- unique(x)
  return(x)
}

#===============================
# 5. 构建 gene set 列表
#===============================
gene_sets <- list(
  REACTOME_CELLULAR_SENESCENCE =
    clean_genes(geneset$REACTOME_CELLULAR_SENESCENCE),
  
  SAUL_SEN_MAYO =
    clean_genes(geneset$SAUL_SEN_MAYO),
  
  FRIDMAN_SENESCENCE_UP =
    clean_genes(geneset$FRIDMAN_SENESCENCE_UP),
  
  REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE =
    clean_genes(geneset$REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE.RE11),
  
  REACTOME_ONCOGENE_INDUCED_SENESCENCE =
    clean_genes(geneset$REACTOME_ONCOGENE_INDUCED_SENESCENCE),
  
  METASENESCENCE =
    clean_genes(geneset$WP_NAD_METABOLISM_IN_ONCOGENEINDUCED_SENESCENCE_AND_MITOCHONDRIAL_DYSFUNCTIONASSOCIATED_SENESCENCE),
  
  FRIDMAN_SENESCENCE_DN =
    clean_genes(geneset$FRIDMAN_SENESCENCE_DN)
)

# 查看每个gene set大小
cat("Gene set sizes:\n")
print(sapply(gene_sets, length))

#===============================
# 6. 检查基因是否在对象中存在
#===============================
# 默认使用 RNA assay
DefaultAssay(All251_harmony0.6) <- "RNA"
obj_genes <- rownames(All251_harmony0.6)

gene_sets_filtered <- lapply(gene_sets, function(gs) intersect(gs, obj_genes))

cat("\nFiltered gene set sizes (present in object):\n")
print(sapply(gene_sets_filtered, length))

# 如果某个gene set过滤后为0，提醒
empty_sets <- names(gene_sets_filtered)[sapply(gene_sets_filtered, length) == 0]
if (length(empty_sets) > 0) {
  warning("These gene sets have 0 genes present in the Seurat object: ",
          paste(empty_sets, collapse = ", "))
}

# 去掉空gene set，避免报错
gene_sets_filtered <- gene_sets_filtered[sapply(gene_sets_filtered, length) > 0]

#===============================
# 7. 一次性计算所有UCell score
#===============================
All251_harmony0.6_Sene <- AddModuleScore_UCell(
  All251_harmony0.6,
  features = gene_sets_filtered
)

meta_df <- All251_harmony0.6_Sene@meta.data

# 看一下新增的列名
cat("\nMeta data columns added/check:\n")
print(colnames(meta_df))

#===============================
# 8. 作图函数
#===============================
plot_ucell_box <- function(df, x_var, y_var, color_map, xlab = NULL, ylab = NULL) {
  ggplot(df, aes_string(x = x_var, y = y_var, color = x_var)) +
    stat_boxplot(geom = "errorbar", width = 0.2) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.2, size = 0.7, alpha = 0.7) +
    scale_color_manual(values = color_map) +
    theme_classic() +
    labs(
      x = ifelse(is.null(xlab), x_var, xlab),
      y = ifelse(is.null(ylab), y_var, ylab)
    ) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "none"
    )
}

#===============================
# 9. 按 cluster 出图
#===============================
for (gs_name in names(gene_sets_filtered)) {
  
  # AddModuleScore_UCell 返回的列名通常就是 gs_name
  # 如果你的版本生成的是 gs_name_UCell 或 gs_name1，可在这里改
  if (gs_name %in% colnames(meta_df)) {
    score_col <- gs_name
  } else if (paste0(gs_name, "_UCell") %in% colnames(meta_df)) {
    score_col <- paste0(gs_name, "_UCell")
  } else if (paste0(gs_name, "1") %in% colnames(meta_df)) {
    score_col <- paste0(gs_name, "1")
  } else {
    warning("Cannot find score column for: ", gs_name)
    next
  }
  
  p <- plot_ucell_box(
    df = meta_df,
    x_var = "seurat_clusters",
    y_var = score_col,
    color_map = named_colors_1,
    xlab = "seurat_clusters",
    ylab = score_col
  )
  
  print(p)
  
  ggsave(
    filename = file.path(outdir, paste0(gs_name, ".png")),
    plot = p,
    width = 8,
    height = 3
  )
  
  ggsave(
    filename = file.path(outdir, paste0(gs_name, ".pdf")),
    plot = p,
    width = 9,
    height = 4.4
  )
}

#===============================
# 10. 按 time 出图
#===============================
for (gs_name in names(gene_sets_filtered)) {
  
  if (gs_name %in% colnames(meta_df)) {
    score_col <- gs_name
  } else if (paste0(gs_name, "_UCell") %in% colnames(meta_df)) {
    score_col <- paste0(gs_name, "_UCell")
  } else if (paste0(gs_name, "1") %in% colnames(meta_df)) {
    score_col <- paste0(gs_name, "1")
  } else {
    warning("Cannot find score column for: ", gs_name)
    next
  }
  
  p <- plot_ucell_box(
    df = meta_df,
    x_var = "time",
    y_var = score_col,
    color_map = group_colors,
    xlab = "time",
    ylab = score_col
  )
  
  print(p)
  
  ggsave(
    filename = file.path(outdir, paste0("time_", gs_name, ".png")),
    plot = p,
    width = 8,
    height = 3
  )
  
  ggsave(
    filename = file.path(outdir, paste0("time_", gs_name, ".pdf")),
    plot = p,
    width = 9,
    height = 4.4
  )
}
