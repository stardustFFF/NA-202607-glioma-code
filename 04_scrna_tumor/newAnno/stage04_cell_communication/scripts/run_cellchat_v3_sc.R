# CellChat analysis (V3, SC x non-malignant types) — Mouse Glioma Model
# group.by = celltype_group: 16 malignant subclusters (SC0-SC15) +
#            9 non-malignant cell types (per-cluster semantics)
setwd("D:/wisp-sci/ScMice/newAnno/stage04_cell_communication/outputs/cellchat")
library(CellChat)

counts <- t(as.matrix(read.csv("counts_matrix_v3_sc.csv", row.names = 1, check.names = FALSE)))
meta <- read.csv("cell_metadata_v3_sc.csv", row.names = 1)
cat(sprintf("Counts: %d genes x %d cells\n", nrow(counts), ncol(counts)))
cat(sprintf("Groups: %d\n", length(unique(meta$celltype_group))))

set.seed(42)
keep_cells <- c()
for(grp in unique(meta$celltype_group)) {
  g_cells <- rownames(meta)[meta$celltype_group == grp]
  if(length(g_cells) > 3000) g_cells <- sample(g_cells, 3000)
  keep_cells <- c(keep_cells, g_cells)
}
cat(sprintf("Subsampled to %d cells\n", length(keep_cells)))
counts_sub <- counts[, keep_cells, drop = FALSE]
meta_sub <- meta[keep_cells, , drop = FALSE]

cellchat <- createCellChat(object = counts_sub, meta = meta_sub, group.by = "celltype_group")
cellchat@DB <- CellChatDB.mouse
cellchat@DB <- subsetDB(cellchat@DB, search = c("Secreted Signaling", "Cell-Cell Contact", "ECM-Receptor"))
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(cellchat, type = "triMean", trim = 0.1)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

saveRDS(cellchat, "cellchat_result_v3_sc.rds")

pdf("cellchat_v3_sc_circle.pdf", width=14, height=14)
netVisual_circle(cellchat@net$count, vertex.weight = as.numeric(table(cellchat@idents)),
                 weight.scale = TRUE, label.edge = FALSE,
                 title.name = "Number of interactions (SC x types)")
dev.off()

pdf("cellchat_v3_sc_heatmap.pdf", width=15, height=13)
netVisual_heatmap(cellchat, color.heatmap = "Reds")
dev.off()

# Per-group analysis
groups <- unique(meta$group)
for(grp in groups) {
  grp_cells <- rownames(meta)[meta$group == grp]
  grp_cells <- intersect(grp_cells, colnames(counts))
  if(length(grp_cells) < 100) next
  set.seed(42)
  if(length(grp_cells) > 5000) grp_cells <- sample(grp_cells, 5000)
  cc_grp <- createCellChat(object = counts[, grp_cells, drop=FALSE],
                           meta = meta[grp_cells, , drop=FALSE],
                           group.by = "celltype_group")
  cc_grp@DB <- CellChatDB.mouse
  cc_grp@DB <- subsetDB(cc_grp@DB, search = c("Secreted Signaling", "Cell-Cell Contact", "ECM-Receptor"))
  cc_grp <- subsetData(cc_grp)
  cc_grp <- identifyOverExpressedGenes(cc_grp)
  cc_grp <- identifyOverExpressedInteractions(cc_grp)
  cc_grp <- computeCommunProb(cc_grp, type = "triMean", trim = 0.1)
  cc_grp <- filterCommunication(cc_grp, min.cells = 10)
  cc_grp <- computeCommunProbPathway(cc_grp)
  cc_grp <- aggregateNet(cc_grp)
  saveRDS(cc_grp, sprintf("cellchat_v3_%s_sc.rds", grp))
  cat(sprintf("  [OK] %s\n", grp))
}

interactions <- subsetCommunication(cellchat)
interactions <- interactions[order(-interactions$prob), ]
write.csv(interactions, "cellchat_v3_sc_interactions_all.csv", row.names = FALSE)
write.csv(head(interactions, 100), "cellchat_v3_sc_interactions_top100.csv", row.names = FALSE)

cat("\nCellChat V3 SC DONE!\n")
cat(sprintf("Total interactions: %d\n", nrow(interactions)))

