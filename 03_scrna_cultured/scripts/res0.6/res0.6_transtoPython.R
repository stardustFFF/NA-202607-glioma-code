library(Seurat)
library(Matrix)

counts <- GetAssayData(sce, slot = "counts", assay = "RNA")
writeMM(counts, file = "counts.mtx")

# 导出基因名
write.csv(rownames(counts), file = "genes.csv", row.names = FALSE)

# 导出细胞名
write.csv(colnames(counts), file = "barcodes.csv", row.names = FALSE)

metadata <- sce@meta.data
write.csv(metadata, "metadata.csv", row.names = TRUE)

# 这里可以导出不同的降维坐标，如 UMAP, PCA, tSNE, Harmony
umap_coords <- Embeddings(sce, reduction = "umap")
pca_coords <- Embeddings(sce, reduction = "pca")
#tsne_coords <- Embeddings(sce, reduction = "tsne")
harmony_coords <- Embeddings(sce, reduction = "harmony")

# 分别保存不同降维坐标
write.csv(umap_coords, "umap_coords.csv", row.names = TRUE)
write.csv(pca_coords, "pca_coords.csv", row.names = TRUE)
#write.csv(tsne_coords, "tsne_coords.csv", row.names = TRUE)
write.csv(harmony_coords, "harmony_coords.csv", row.names = TRUE)

celltype_colors <- c("0" = "#a6cee3", "1" = "#1f78b4", "2" = "#b2df8a",
                     "3" = "#e31a1c", "4" = "#fb9a99", "5" ="#33a02c" ,
                     "6" = "#fdbf6f", "7" = "#ff7f00", "8" = "#cab2d6", "9" = "#6a3d9a")

DimPlot(sce, reduction = "umap", cols = celltype_colors)

color_mapping <- data.frame(cell_type = names(celltype_colors), color = unname(celltype_colors))
write.csv(color_mapping, "celltype_colors.csv", row.names = FALSE)
