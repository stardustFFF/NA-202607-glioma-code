suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(copykat)
  library(tibble)
  library(scales)
  library(pheatmap)
})

## 1. read object
All251_harmony0.6 <- readRDS("resource/All251_harmony0.6.rds")
DefaultAssay(All251_harmony0.6) <- "RNA"
Idents(All251_harmony0.6) <- "seurat_clusters"

## 2. colors
named_colors_1 <- c(
  "0" = "#a6cee3", "1" = "#1f78b4", "2" = "#b2df8a",
  "3" = "#e31a1c", "4" = "#fb9a99", "5" = "#33a02c",
  "6" = "#fdbf6f", "7" = "#ff7f00", "8" = "#cab2d6", "9" = "#6a3d9a"
)

copykat_cols <- c(
  "aneuploid" = "#E64B35",
  "diploid" = "#4DBBD5",
  "not.defined" = "grey80",
  "not defined" = "grey80"
)

outdir <- "outputs/res0.6All251_copykat"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

## 3. run copykat
expr_mat <- GetAssayData(All251_harmony0.6, assay = "RNA", layer = "counts")

copykat_res <- copykat(
  rawmat = as.matrix(expr_mat),
  id.type = "S",
  ngene.chr = 5,
  win.size = 25,
  sam.name = "All251",
  distance = "euclidean",
  norm.cell.names = NULL,
  n.cores = 1
)

## 4. add prediction to metadata
ck_pred_df <- copykat_res$prediction %>%
  dplyr::rename(cell = cell.names, copykat_pred = copykat.pred)

meta_df <- All251_harmony0.6@meta.data %>%
  tibble::rownames_to_column("cell") %>%
  left_join(ck_pred_df, by = "cell")

rownames(meta_df) <- meta_df$cell
All251_harmony0.6@meta.data <- meta_df[, setdiff(colnames(meta_df), "cell"), drop = FALSE]

write.csv(meta_df, file.path(outdir, "All251_metadata_with_copykat.csv"), row.names = TRUE)

## 5. plots
p_cluster <- DimPlot(
  All251_harmony0.6,
  reduction = "umap",
  group.by = "seurat_clusters",
  cols = named_colors_1,
  label = TRUE,
  repel = TRUE
) + ggtitle("UMAP by Cluster") + theme_classic(base_size = 13)

ggsave(file.path(outdir, "UMAP_by_cluster.png"), p_cluster, width = 8, height = 6, dpi = 300)

p_copykat <- DimPlot(
  All251_harmony0.6,
  reduction = "umap",
  group.by = "copykat_pred",
  cols = copykat_cols
) + ggtitle("UMAP by CopyKAT Prediction") + theme_classic(base_size = 13)

ggsave(file.path(outdir, "UMAP_by_copykat.png"), p_copykat, width = 8, height = 6, dpi = 300)

## 6. cluster x copykat summary
cnv_cluster_tab <- All251_harmony0.6@meta.data %>%
  dplyr::select(seurat_clusters, copykat_pred) %>%
  dplyr::filter(!is.na(copykat_pred)) %>%
  dplyr::count(seurat_clusters, copykat_pred) %>%
  dplyr::group_by(seurat_clusters) %>%
  dplyr::mutate(freq = n / sum(n)) %>%
  dplyr::ungroup()

write.csv(cnv_cluster_tab, file.path(outdir, "cluster_copykat_fraction.csv"), row.names = FALSE)

p_bar <- ggplot(cnv_cluster_tab, aes(x = factor(seurat_clusters), y = freq, fill = copykat_pred)) +
  geom_bar(stat = "identity", width = 0.8) +
  scale_fill_manual(values = copykat_cols) +
  scale_y_continuous(labels = percent_format()) +
  labs(
    title = "CopyKAT Prediction by Cluster",
    x = "Cluster",
    y = "Fraction",
    fill = "CopyKAT"
  ) +
  theme_classic(base_size = 13)

ggsave(file.path(outdir, "CopyKAT_by_cluster_barplot.png"), p_bar, width = 8, height = 5, dpi = 300)

## 7. CNV heatmap ordered by cluster
cnv_mat <- copykat_res$CNAmat

cell_order_df <- All251_harmony0.6@meta.data %>%
  tibble::rownames_to_column("cell") %>%
  dplyr::filter(cell %in% colnames(cnv_mat)) %>%
  dplyr::mutate(seurat_clusters = factor(seurat_clusters, levels = as.character(0:9))) %>%
  dplyr::arrange(seurat_clusters)

cnv_mat_ord <- cnv_mat[, cell_order_df$cell, drop = FALSE]

ann_col <- data.frame(cluster = cell_order_df$seurat_clusters)
rownames(ann_col) <- cell_order_df$cell

ann_colors <- list(cluster = named_colors_1)

png(file.path(outdir, "CopyKAT_CNV_heatmap_by_cluster.png"), width = 1800, height = 900, res = 150)
pheatmap(
  cnv_mat_ord,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  show_colnames = FALSE,
  show_rownames = FALSE,
  annotation_col = ann_col,
  annotation_colors = ann_colors,
  color = colorRampPalette(c("#3B4CC0", "white", "#B40426"))(100),
  main = "CNV heatmap ordered by cluster"
)
dev.off()
