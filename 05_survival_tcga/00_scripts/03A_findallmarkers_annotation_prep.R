# ============================================================
# 03A_findallmarkers_annotation_prep.R
#
# 功能：
# 1. 读取 02D 输出的最终整合对象
# 2. 基于 final_clusters 做 FindAllMarkers
# 3. 导出每个 cluster 的 marker 和 top markers
# 4. 画大类 marker 的 DotPlot / FeaturePlot / VlnPlot
# 5. 输出 cluster 注释准备表，供 03B 手动注释使用
#
# 说明：
# - 兼容 Seurat v5 / Assay5 多 layer RNA assay
# - 不依赖 JoinLayers()
# - 手动合并 counts.* layers 后重建 marker 专用对象
# ============================================================

rm(list = ls())
gc()

options(stringsAsFactors = FALSE)
set.seed(1234)

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(Matrix)
})

cat("=================================================\n")
cat("03A FindAllMarkers + Annotation Prep (d50)\n")
cat("Assay5 / Seurat v5 no-JoinLayers compatible version
")
cat("=================================================\n
")

# =================================================
# 0. 参数区
# =================================================
input_rds <- "R:/SY_IDHwtScRNA/02_rds/merged_objects/GBM_merged_singlet_harmony_final_d50_res0p4.rds"

out_root <- "R:/SY_IDHwtScRNA/03_results/annotation/03A_annotation_prep_d50_res0p4"
plot_dir <- file.path(out_root, "plots")
table_dir <- file.path(out_root, "tables")
rds_dir <- file.path(out_root, "rds")

dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(rds_dir, recursive = TRUE, showWarnings = FALSE)

cluster_col <- "final_clusters"

only_pos <- TRUE
min_pct <- 0.25
logfc_threshold <- 0.25
test_use <- "wilcox"
top_n <- 10

dataset_tag <- "d50_res0p4"

final_tag <- paste0(
  dataset_tag,
  "_minpct", gsub("\\.", "", as.character(min_pct)),
  "_logfc", gsub("\\.", "", as.character(logfc_threshold)),
  "_", test_use
)

# 大类 marker 面板
major_marker_list <- list(
  Tumor_Glioma = c("EGFR", "PDGFRA", "SOX2", "NES", "VIM", "CD44", "CHI3L1", "OLIG1", "OLIG2"),
  Myeloid = c("AIF1", "TYROBP", "LST1", "C1QA", "C1QB", "C1QC", "FCER1G", "CTSB"),
  T_NK = c("CD3D", "CD3E", "TRBC1", "TRBC2", "NKG7", "GNLY", "KLRD1"),
  B_Plasma = c("CD79A", "MS4A1", "CD74", "MZB1", "JCHAIN", "SDC1"),
  Endothelial = c("PECAM1", "VWF", "KDR", "EMCN", "ESAM"),
  Pericyte = c("RGS5", "PDGFRB", "CSPG4", "MCAM", "ACTA2", "TAGLN"),
  Oligo_OPC = c("SOX10", "MOG", "MBP", "PLP1", "MAG", "PDGFRA"),
  Astrocyte = c("GFAP", "AQP4", "ALDOC", "SLC1A3", "CLU"),
  Cycling = c("MKI67", "TOP2A", "PCNA", "UBE2C", "STMN1")
)

# VlnPlot 展示少量代表 marker
vln_features <- c(
  "EGFR", "PDGFRA", "SOX2",
  "AIF1", "TYROBP",
  "CD3D", "NKG7",
  "PECAM1", "RGS5",
  "GFAP", "SOX10",
  "MKI67"
)

# =================================================
# 1. 读取对象
# =================================================
cat("读取对象：", input_rds, "\n")
if (!file.exists(input_rds)) {
  stop("输入文件不存在：", input_rds)
}

seu <- readRDS(input_rds)

cat("对象类别：", class(seu), "\n")
cat("assays：", paste(names(seu@assays), collapse = ", "), "\n")
cat("默认 assay：", DefaultAssay(seu), "\n")
cat("细胞数：", ncol(seu), "\n")
cat("基因数：", nrow(seu), "\n
")

cat("meta.data 列名预览：\n")
print(colnames(seu@meta.data))
cat("\n")

if (!cluster_col %in% colnames(seu@meta.data)) {
  stop("meta.data 中不存在聚类列：", cluster_col)
}

Idents(seu) <- seu@meta.data[[cluster_col]]

cat("聚类分布：\n")
print(table(Idents(seu)))
cat("\n")

# =================================================
# 2. 检查 RNA assay 和 layers
# =================================================
if (!"RNA" %in% names(seu@assays)) {
  stop("对象中不存在 RNA assay，无法进行 marker 分析")
}

DefaultAssay(seu) <- "RNA"

rna_assay <- seu[["RNA"]]
cat("RNA assay class: ", class(rna_assay), "\n", sep = "")

rna_layers <- Layers(rna_assay)
cat("RNA layers:\n")
print(rna_layers)
cat("\n")

count_layers <- grep("^counts\\.", rna_layers, value = TRUE)

if (length(count_layers) == 0) {
  stop("RNA assay 中未找到 counts.* layers，无法手动重建 marker 对象")
}

cat("检测到 ", length(count_layers), " 个 counts layers
", sep = "")
print(count_layers)
cat("\n")

# =================================================
# 3. 手动合并 counts layers，构建 marker 专用对象
# =================================================
cat("=================================================\n")
cat("构建 marker 专用对象（手动合并 Assay5 counts layers）...\n")
cat("=================================================\n")

count_list <- lapply(count_layers, function(ly) {
  cat("读取 layer: ", ly, "\n", sep = "")
  mat <- LayerData(seu[["RNA"]], layer = ly)
  if (is.null(mat) || nrow(mat) == 0 || ncol(mat) == 0) {
    stop("layer 为空或维度异常：", ly)
  }
  cat("  维度: ", nrow(mat), " x ", ncol(mat), "\n", sep = "")
  return(mat)
})

gene_lists <- lapply(count_list, rownames)
gene_signatures <- vapply(
  gene_lists,
  function(x) paste(x, collapse = "|"),
  FUN.VALUE = character(1)
)
all_same_genes <- length(unique(gene_signatures)) == 1

if (all_same_genes) {
  cat("所有 counts layers 的基因集合一致，直接按列合并。\n")
  expr_counts <- do.call(cbind, count_list)
} else {
  cat("counts layers 的基因集合不完全一致，按并集补零后合并。\n")
  all_genes <- unique(unlist(gene_lists))
  
  count_list_aligned <- lapply(count_list, function(mat) {
    miss_genes <- setdiff(all_genes, rownames(mat))
    if (length(miss_genes) > 0) {
      zero_mat <- Matrix(
        0,
        nrow = length(miss_genes),
        ncol = ncol(mat),
        sparse = TRUE,
        dimnames = list(miss_genes, colnames(mat))
      )
      mat <- rbind(mat, zero_mat)
    }
    mat <- mat[all_genes, , drop = FALSE]
    return(mat)
  })
  
  expr_counts <- do.call(cbind, count_list_aligned)
}

cat("合并后的 expr_counts 维度：", nrow(expr_counts), " x ", ncol(expr_counts), "\n", sep = "")

if (anyDuplicated(colnames(expr_counts)) > 0) {
  dup_cells <- unique(colnames(expr_counts)[duplicated(colnames(expr_counts))])
  stop("合并后的 expr_counts 存在重复细胞名，例如：", paste(head(dup_cells, 10), collapse = ", "))
}

if (!all(colnames(expr_counts) %in% rownames(seu@meta.data))) {
  bad_cells <- setdiff(colnames(expr_counts), rownames(seu@meta.data))
  stop("expr_counts 中存在不在 meta.data 中的细胞，示例：", paste(head(bad_cells, 10), collapse = ", "))
}

meta_use <- seu@meta.data[colnames(expr_counts), , drop = FALSE]

if (!identical(rownames(meta_use), colnames(expr_counts))) {
  stop("meta.data 行名与 expr_counts 列名未完全对齐")
}

cat("meta.data 已与 expr_counts 对齐。\n")

seu_marker <- CreateSeuratObject(
  counts = expr_counts,
  meta.data = meta_use,
  project = "GBM_marker"
)

seu_marker <- NormalizeData(seu_marker, verbose = FALSE)

# 尝试复制 reductions，便于画图
if (length(seu@reductions) > 0) {
  for (red_name in names(seu@reductions)) {
    emb <- seu@reductions[[red_name]]@cell.embeddings
    emb_cells <- rownames(emb)
    
    if (setequal(colnames(seu_marker), emb_cells)) {
      emb <- emb[colnames(seu_marker), , drop = FALSE]
      red_obj <- seu@reductions[[red_name]]
      red_obj@cell.embeddings <- emb
      seu_marker@reductions[[red_name]] <- red_obj
      cat("已复制 reduction: ", red_name, "\n", sep = "")
    } else {
      cat("跳过 reduction（细胞集合不一致）: ", red_name, "\n", sep = "")
    }
  }
}

if (!cluster_col %in% colnames(seu_marker@meta.data)) {
  stop("seu_marker@meta.data 中不存在聚类列：", cluster_col)
}

Idents(seu_marker) <- seu_marker@meta.data[[cluster_col]]
DefaultAssay(seu_marker) <- "RNA"

cat("marker 对象构建完成。\n")
cat("seu_marker 细胞数：", ncol(seu_marker), "\n")
cat("seu_marker 基因数：", nrow(seu_marker), "\n
")

# =================================================
# 4. FindAllMarkers
# =================================================
cat("=================================================\n")
cat("运行 FindAllMarkers ...\n")
cat("=================================================\n")

all_markers <- FindAllMarkers(
  object = seu_marker,
  only.pos = only_pos,
  min.pct = min_pct,
  logfc.threshold = logfc_threshold,
  test.use = test_use
)

if (is.null(all_markers) || nrow(all_markers) == 0) {
  stop("FindAllMarkers 未返回任何结果")
}

if (!"gene" %in% colnames(all_markers)) {
  all_markers$gene <- rownames(all_markers)
}

if (!"cluster" %in% colnames(all_markers)) {
  stop("FindAllMarkers 结果缺少 cluster 列")
}

fc_col <- if ("avg_log2FC" %in% colnames(all_markers)) {
  "avg_log2FC"
} else if ("avg_logFC" %in% colnames(all_markers)) {
  "avg_logFC"
} else {
  stop("FindAllMarkers 结果中找不到 avg_log2FC 或 avg_logFC 列")
}

cat("FindAllMarkers 完成，共得到 ", nrow(all_markers), " 行 marker 结果。\n
", sep = "")

# =================================================
# 5. 保存 marker 表格
# =================================================
markers_file <- file.path(table_dir, paste0("all_markers_", final_tag, ".csv"))
write.csv(all_markers, markers_file, row.names = FALSE)
cat("已保存 all_markers: ", markers_file, "\n", sep = "")

top_markers <- all_markers %>%
  group_by(cluster) %>%
  arrange(desc(.data[[fc_col]]), .by_group = TRUE) %>%
  slice_head(n = top_n) %>%
  ungroup()

top_markers_file <- file.path(
  table_dir,
  paste0("top", top_n, "_markers_per_cluster_", final_tag, ".csv")
)
write.csv(top_markers, top_markers_file, row.names = FALSE)
cat("已保存 top markers: ", top_markers_file, "\n", sep = "")

top_marker_summary <- top_markers %>%
  group_by(cluster) %>%
  summarise(
    top_genes = paste(gene, collapse = ", "),
    .groups = "drop"
  )

top_summary_file <- file.path(
  table_dir,
  paste0("top", top_n, "_marker_summary_", final_tag, ".csv")
)
write.csv(top_marker_summary, top_summary_file, row.names = FALSE)
cat("已保存 top marker summary: ", top_summary_file, "\n
", sep = "")

cat("=================================================\n")
cat("各 cluster Top markers 概览
")
cat("=================================================\n")
print(top_marker_summary)
cat("\n")

# =================================================
# 6. 大类 marker 图
# =================================================
cat("=================================================\n")
cat("绘制 DotPlot / FeaturePlot / VlnPlot ...\n")
cat("=================================================\n")

all_major_markers <- unique(unlist(major_marker_list))
available_major_markers <- all_major_markers[all_major_markers %in% rownames(seu_marker)]

cat("可用于绘图的常见 marker 数量：", length(available_major_markers), "\n")
cat("可用 marker：", paste(available_major_markers, collapse = ", "), "\n
")

if (length(available_major_markers) == 0) {
  warning("没有 major markers 出现在 seu_marker 中，跳过 marker 图绘制")
}

dotplot_dir <- file.path(plot_dir, "DotPlot")
feature_dir <- file.path(plot_dir, "FeaturePlot_major_markers")
vln_dir <- file.path(plot_dir, "VlnPlot_major_markers")

dir.create(dotplot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(feature_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(vln_dir, recursive = TRUE, showWarnings = FALSE)

# =================================================
# 7. DotPlot
# =================================================
if (length(available_major_markers) > 0) {
  
  p_dot_all <- DotPlot(
    seu_marker,
    features = rev(available_major_markers),
    group.by = cluster_col
  ) +
    RotatedAxis() +
    ggtitle("Major lineage markers by final clusters") +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.x = element_text(size = 9, angle = 45, hjust = 1, vjust = 1),
      axis.text.y = element_text(size = 9),
      axis.title = element_blank(),
      panel.grid.major = element_line(linewidth = 0.2, colour = "grey90"),
      panel.grid.minor = element_blank(),
      legend.position = "right"
    ) +
    scale_color_gradientn(colors = c("#F7FBFF", "#6BAED6", "#08306B"))
  
  ggsave(
    filename = file.path(dotplot_dir, paste0("DotPlot_major_lineage_markers_", final_tag, ".png")),
    plot = p_dot_all,
    width = 18,
    height = 9,
    dpi = 300
  )
  
  ggsave(
    filename = file.path(dotplot_dir, paste0("DotPlot_major_lineage_markers_", final_tag, ".pdf")),
    plot = p_dot_all,
    width = 18,
    height = 9
  )
  
  for (panel_name in names(major_marker_list)) {
    genes_now <- major_marker_list[[panel_name]]
    genes_now <- genes_now[genes_now %in% rownames(seu_marker)]
    if (length(genes_now) == 0) next
    
    p_panel <- DotPlot(
      seu_marker,
      features = rev(genes_now),
      group.by = cluster_col
    ) +
      RotatedAxis() +
      ggtitle(paste0("Marker panel: ", panel_name)) +
      theme_bw(base_size = 12) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.text.x = element_text(size = 9, angle = 45, hjust = 1, vjust = 1),
        axis.text.y = element_text(size = 9),
        axis.title = element_blank(),
        panel.grid.major = element_line(linewidth = 0.2, colour = "grey90"),
        panel.grid.minor = element_blank(),
        legend.position = "right"
      ) +
      scale_color_gradientn(colors = c("#F7FBFF", "#6BAED6", "#08306B"))
    
    ggsave(
      filename = file.path(dotplot_dir, paste0("DotPlot_panel_", panel_name, "_", final_tag, ".png")),
      plot = p_panel,
      width = 10,
      height = 5,
      dpi = 300
    )
    
    ggsave(
      filename = file.path(dotplot_dir, paste0("DotPlot_panel_", panel_name, "_", final_tag, ".pdf")),
      plot = p_panel,
      width = 10,
      height = 5
    )
  }
  
  cat("DotPlot 已保存。\n
")
}

# =================================================
# 8. FeaturePlot
# =================================================
red_for_feature <- NULL
if ("umap" %in% names(seu_marker@reductions)) {
  red_for_feature <- "umap"
} else if ("tsne" %in% names(seu_marker@reductions)) {
  red_for_feature <- "tsne"
}

if (length(available_major_markers) > 0) {
  if (!is.null(red_for_feature)) {
    cat("绘制 FeaturePlot，使用 reduction: ", red_for_feature, "\n", sep = "")
    
    for (g in available_major_markers) {
      p_feat <- FeaturePlot(
        seu_marker,
        features = g,
        reduction = red_for_feature
      ) +
        ggtitle(g) +
        theme(
          plot.title = element_text(hjust = 0.5, face = "bold")
        )
      
      ggsave(
        filename = file.path(feature_dir, paste0("FeaturePlot_", g, "_", final_tag, ".png")),
        plot = p_feat,
        width = 6,
        height = 5,
        dpi = 300
      )
      
      ggsave(
        filename = file.path(feature_dir, paste0("FeaturePlot_", g, "_", final_tag, ".pdf")),
        plot = p_feat,
        width = 6,
        height = 5
      )
    }
    
    cat("FeaturePlot 已保存。\n
")
  } else {
    warning("seu_marker 中不存在 umap/tsne reduction，跳过 FeaturePlot")
  }
}

# =================================================
# 9. VlnPlot
# =================================================
available_vln <- vln_features[vln_features %in% rownames(seu_marker)]

if (length(available_vln) > 0) {
  cat("绘制 VlnPlot...\n")
  
  for (g in available_vln) {
    p_vln <- VlnPlot(
      seu_marker,
      features = g,
      group.by = cluster_col,
      pt.size = 0
    ) +
      ggtitle(paste0("VlnPlot: ", g)) +
      theme_bw(base_size = 12) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title.x = element_blank()
      )
    
    ggsave(
      filename = file.path(vln_dir, paste0("VlnPlot_", g, "_", final_tag, ".png")),
      plot = p_vln,
      width = 9,
      height = 5,
      dpi = 300
    )
    
    ggsave(
      filename = file.path(vln_dir, paste0("VlnPlot_", g, "_", final_tag, ".pdf")),
      plot = p_vln,
      width = 9,
      height = 5
    )
  }
  
  cat("VlnPlot 已保存。\n
")
}

# =================================================
# 10. cluster 注释准备表
# =================================================
cat("=================================================\n")
cat("输出 cluster 注释准备表 ...\n")
cat("=================================================\n")

meta_cols_needed <- c(cluster_col, "sample_id", "copykat.pred")
missing_meta_cols <- setdiff(meta_cols_needed, colnames(seu@meta.data))

if (length(missing_meta_cols) > 0) {
  warning(
    "以下列在 meta.data 中不存在，无法完整生成注释准备表：",
    paste(missing_meta_cols, collapse = ", ")
  )
} else {
  cluster_basic_summary <- seu@meta.data %>%
    dplyr::select(all_of(cluster_col), sample_id, copykat.pred) %>%
    dplyr::group_by(.data[[cluster_col]]) %>%
    dplyr::summarise(
      n_cells = dplyr::n(),
      n_samples = dplyr::n_distinct(sample_id),
      prop_aneuploid = mean(copykat.pred == "aneuploid", na.rm = TRUE),
      prop_diploid = mean(copykat.pred == "diploid", na.rm = TRUE),
      prop_not_defined = mean(copykat.pred == "not.defined", na.rm = TRUE),
      .groups = "drop"
    )
  
  colnames(cluster_basic_summary)[1] <- "final_clusters"
  
  cluster_annotation_prep <- cluster_basic_summary %>%
    left_join(top_marker_summary, by = c("final_clusters" = "cluster")) %>%
    mutate(
      malignancy_class = "",
      celltype_major = "",
      celltype_minor = "",
      annotation_note = ""
    )
  
  annotation_prep_file <- file.path(
    table_dir,
    paste0("cluster_annotation_prep_template_", final_tag, ".csv")
  )
  write.csv(cluster_annotation_prep, annotation_prep_file, row.names = FALSE)
  cat("已保存 cluster annotation prep 表: ", annotation_prep_file, "\n
", sep = "")
}

# =================================================
# 11. 保存 annotation prep 对象
# =================================================
cat("保存对象...\n")

saveRDS(
  seu,
  file = file.path(rds_dir, paste0("GBM_merged_for_annotation_prep_", final_tag, ".rds"))
)

saveRDS(
  seu_marker,
  file = file.path(rds_dir, paste0("GBM_marker_object_", final_tag, ".rds"))
)

cat("已保存原始 annotation prep 对象与 marker 专用对象。\n
")

# =================================================
# 12. session info
# =================================================
writeLines(
  capture.output(sessionInfo()),
  con = file.path(out_root, paste0("sessionInfo_03A_", final_tag, ".txt"))
)

cat("=================================================\n")
cat("03A 完成
")
cat("输出目录：", out_root, "\n")
cat("主要输出：\n")
cat("- all_markers
")
cat("- top markers 表
")
cat("- DotPlot / FeaturePlot / VlnPlot
")
cat("- cluster_annotation_prep_template
")
cat("=================================================\n")
