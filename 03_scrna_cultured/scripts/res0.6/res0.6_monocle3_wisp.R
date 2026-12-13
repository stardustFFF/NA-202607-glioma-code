suppressPackageStartupMessages({
  library(Seurat); library(monocle3); library(ggplot2); library(dplyr)
  library(patchwork); library(ggridges)
})
set.seed(42)

out_dir <- "R:/smzy_cell_scRNA/outputs/res0.6/monocle3_wisp"
for(sub in c("01_monocle3_trajectory","02_seurat_mapping","03_cluster_features","04_data"))
  dir.create(file.path(out_dir,sub), showWarnings=FALSE, recursive=TRUE)

sobj <- readRDS("R:/smzy_cell_scRNA/resource/All251_harmony0.6.rds")
cat(sprintf("Seurat: %d cells x %d genes\n", ncol(sobj), nrow(sobj)))
DefaultAssay(sobj) <- "RNA"
expr_matrix <- GetAssayData(sobj, assay="RNA", layer="counts")

cds <- new_cell_data_set(
  expression_data = expr_matrix, cell_metadata = sobj@meta.data,
  gene_metadata = data.frame(gene_short_name=rownames(sobj), row.names=rownames(sobj)))
cat(sprintf("CDS: %d genes x %d cells\n", nrow(cds), ncol(cds)))

cds <- preprocess_cds(cds, num_dim=50)
cds <- align_cds(cds, alignment_group="group")
cds <- reduce_dimension(cds, reduction_method="UMAP", cores=1, umap.fast_sgd=FALSE)
cds <- cluster_cells(cds, reduction_method="UMAP")
cds <- learn_graph(cds, use_partition=FALSE)

get_root <- function(cds) {
  cell_ids <- which(colData(cds)[,"time"] == "WT")
  cv_raw <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  cv_raw <- cv_raw[colnames(cds), ]
  cv <- if(is.null(dim(cv_raw))) cv_raw else cv_raw[,1]
  names(cv) <- colnames(cds)
  root_node <- igraph::V(principal_graph(cds)[["UMAP"]])$name[
    as.numeric(names(which.max(table(cv[cell_ids]))))]
  return(root_node)
}

cds <- order_cells(cds, root_pr_nodes=get_root(cds))
pt <- pseudotime(cds)
cat(sprintf("Pseudotime: WT=%.1f CIN=%.1f Treat=%.1f Relapse=%.1f\n",
  mean(pt[colData(cds)$time=="WT"],na.rm=T), mean(pt[colData(cds)$time=="CIN"],na.rm=T),
  mean(pt[colData(cds)$time=="Treat"],na.rm=T), mean(pt[colData(cds)$time=="Relapse"],na.rm=T)))

sobj$pseudotime <- pt[colnames(sobj)]
sobj$pseudotime[is.infinite(sobj$pseudotime)] <- NA

TC <- c(WT="#4DBBD5", CIN="#E64B35", Treat="#00A087", Relapse="#7E6148")
NC <- c("0"="#a6cee3","1"="#1f78b4","2"="#b2df8a","3"="#e31a1c","4"="#fb9a99",
        "5"="#33a02c","6"="#fdbf6f","7"="#ff7f00","8"="#cab2d6","9"="#6a3d9a")

# ---- M1-M5 ----
p1 <- plot_cells(cds, color_cells_by="pseudotime", label_cell_groups=FALSE,
  label_leaves=FALSE, label_branch_points=FALSE, cell_size=0.2,
  show_trajectory_graph=TRUE, graph_label_size=2,
  trajectory_graph_color="grey40", trajectory_graph_segment_size=0.4) +
  scale_color_viridis_c(option="plasma") + labs(title="Pseudotime (WT to Relapse)") +
  theme(legend.position="right")
ggsave(file.path(out_dir,"01_monocle3_trajectory/M1_pseudotime.tiff"),p1,w=12,h=9,dpi=300,device="tiff")
ggsave(file.path(out_dir,"01_monocle3_trajectory/M1_pseudotime.pdf"),p1,w=12,h=9)

p2 <- plot_cells(cds, color_cells_by="time", label_cell_groups=FALSE,
  label_leaves=FALSE, label_branch_points=FALSE, cell_size=0.2,
  show_trajectory_graph=TRUE, graph_label_size=2,
  trajectory_graph_color="grey40", trajectory_graph_segment_size=0.4) +
  scale_color_manual(values=TC) + labs(title="Time Points") + theme(legend.position="right")
ggsave(file.path(out_dir,"01_monocle3_trajectory/M2_time.tiff"),p2,w=12,h=9,dpi=300,device="tiff")
ggsave(file.path(out_dir,"01_monocle3_trajectory/M2_time.pdf"),p2,w=12,h=9)

p3 <- plot_cells(cds, color_cells_by="seurat_clusters",
  label_cell_groups=TRUE, label_leaves=TRUE, label_branch_points=TRUE, cell_size=0.2,
  show_trajectory_graph=TRUE, graph_label_size=3, group_label_size=5,
  trajectory_graph_color="grey40", trajectory_graph_segment_size=0.4) +
  scale_color_manual(values=NC, name="Cluster") + labs(title="Seurat Clusters") +
  theme(legend.position="right")
ggsave(file.path(out_dir,"01_monocle3_trajectory/M3_clusters.tiff"),p3,w=14,h=10,dpi=300,device="tiff")
ggsave(file.path(out_dir,"01_monocle3_trajectory/M3_clusters.pdf"),p3,w=14,h=10)

p4 <- p1 + p2 + p3 + plot_layout(ncol=3)
ggsave(file.path(out_dir,"01_monocle3_trajectory/M4_3panel.tiff"),p4,w=30,h=9,dpi=300,device="tiff")
ggsave(file.path(out_dir,"01_monocle3_trajectory/M4_3panel.pdf"),p4,w=30,h=9)

genes_plot <- c("FOXP2","NTRK2","CDKN1A","MKI67","SERPINE1","BDNF")
p5 <- plot_genes_in_pseudotime(cds[genes_plot,], color_cells_by="pseudotime",
  min_expr=0.1, ncol=3, cell_size=0.3) + scale_color_viridis_c(option="plasma")
ggsave(file.path(out_dir,"01_monocle3_trajectory/M5_genes_pseudotime.tiff"),p5,w=16,h=9,dpi=300,device="tiff")
ggsave(file.path(out_dir,"01_monocle3_trajectory/M5_genes_pseudotime.pdf"),p5,w=16,h=9)
cat("M1-M5 done\n")

# ---- S1-S4 ----
s1 <- DimPlot(sobj, reduction="umap", group.by="seurat_clusters",
  label=TRUE, cols=NC, pt.size=0.1) + NoLegend() + ggtitle("Clusters")
s2 <- DimPlot(sobj, reduction="umap", group.by="time",
  cols=TC, pt.size=0.1) + ggtitle("Time")
s3 <- FeaturePlot(sobj, features="pseudotime", reduction="umap",
  cols=viridis::plasma(100), pt.size=0.1, order=TRUE) + ggtitle("Pseudotime")
ggsave(file.path(out_dir,"02_seurat_mapping/S1_UMAP_3panel.tiff"),
  s1+s2+s3+plot_layout(ncol=3), w=21, h=6, dpi=300, device="tiff")
ggsave(file.path(out_dir,"02_seurat_mapping/S1_UMAP_3panel.pdf"),
  s1+s2+s3+plot_layout(ncol=3), w=21, h=6)

df <- sobj@meta.data; df$cluster <- factor(df$seurat_clusters)
s5 <- ggplot(df, aes(x=reorder(cluster,pseudotime,median,na.rm=T),
  y=pseudotime, fill=cluster)) + geom_boxplot(outlier.size=0.1, alpha=0.8) +
  scale_fill_manual(values=NC) + labs(title="Pseudotime by Cluster", x="Cluster", y="Pseudotime") +
  theme_classic(base_size=14) + theme(legend.position="none")
ggsave(file.path(out_dir,"02_seurat_mapping/S2_boxplot.tiff"),s5,w=12,h=6,dpi=300,device="tiff")
ggsave(file.path(out_dir,"02_seurat_mapping/S2_boxplot.pdf"),s5,w=12,h=6)

s6 <- ggplot(df, aes(x=pseudotime, y=cluster, fill=cluster)) +
  geom_density_ridges(scale=2.5, alpha=0.8) + scale_fill_manual(values=NC) +
  labs(title="Pseudotime Density by Cluster", x="Pseudotime", y="Cluster") +
  theme_classic(base_size=14) + theme(legend.position="none")
ggsave(file.path(out_dir,"02_seurat_mapping/S3_ridges.tiff"),s6,w=10,h=7,dpi=300,device="tiff")
ggsave(file.path(out_dir,"02_seurat_mapping/S3_ridges.pdf"),s6,w=10,h=7)

s7 <- ggplot(df, aes(x=pseudotime, fill=time, color=time)) +
  geom_density(alpha=0.4) + scale_fill_manual(values=TC) +
  scale_color_manual(values=TC) + labs(title="Pseudotime by Time", x="Pseudotime", y="Density") +
  theme_classic(base_size=14)
ggsave(file.path(out_dir,"02_seurat_mapping/S4_density_time.tiff"),s7,w=10,h=6,dpi=300,device="tiff")
ggsave(file.path(out_dir,"02_seurat_mapping/S4_density_time.pdf"),s7,w=10,h=6)
cat("S1-S4 done\n")

# ---- F1-F3 ----
sen_genes <- intersect(c("CDKN1A","CDKN2A","CDKN2B","TP53","RB1","CCND1","CCNE1",
  "CDK4","CDK6","E2F1","E2F3","MDM2","MDM4","CHEK1","CHEK2","ATM","ATR",
  "SERPINE1","IGFBP3","IGFBP5","IGFBP7","IL6","CXCL8","CCL2","GLB1"), rownames(sobj))
sobj <- AddModuleScore(sobj, features=list(sen_genes), name="SEN", ctrl=100)
e <- FetchData(sobj, vars=c("FOXP2","NTRK2","CDKN1A","MKI67"))
sobj$FOXP2_expr <- e$FOXP2; sobj$NTRK2_expr <- e$NTRK2
sobj$p21_ki67 <- ifelse(e$CDKN1A>0.5 & e$MKI67>0.5, "P21+Ki67+",
  ifelse(e$CDKN1A>0.5, "P21+Ki67-", ifelse(e$MKI67>0.5, "P21-Ki67+", "P21-Ki67-")))

f1 <- FeaturePlot(sobj, features="SEN1", reduction="umap",
  cols=c("lightgrey","darkblue","red"), pt.size=0.1, order=TRUE) +
  ggtitle("Senescence (REACTOME)") + theme(legend.position="right")
f2 <- FeaturePlot(sobj, features="FOXP2_expr", reduction="umap",
  cols=c("lightgrey","darkblue","red"), pt.size=0.1, order=TRUE) +
  ggtitle("FOXP2") + theme(legend.position="right")
f3 <- FeaturePlot(sobj, features="NTRK2_expr", reduction="umap",
  cols=c("lightgrey","darkblue","red"), pt.size=0.1, order=TRUE) +
  ggtitle("NTRK2 (TrkB)") + theme(legend.position="right")
ggsave(file.path(out_dir,"03_cluster_features/F1_features_UMAP.tiff"),
  f1+f2+f3+plot_layout(ncol=3), w=21, h=6, dpi=300, device="tiff")
ggsave(file.path(out_dir,"03_cluster_features/F1_features_UMAP.pdf"),
  f1+f2+f3+plot_layout(ncol=3), w=21, h=6)

meta <- sobj@meta.data
tbl <- meta %>% group_by(seurat_clusters) %>%
  summarise(n=n(), SEN=round(mean(SEN1,na.rm=T),3),
    FOXP2=round(mean(FOXP2_expr,na.rm=T),3), NTRK2=round(mean(NTRK2_expr,na.rm=T),3),
    Pseudotime=round(mean(pseudotime,na.rm=T),1),
    P21Ki67_pct=round(mean(p21_ki67=="P21+Ki67+")*100,1),
    Dominant_time=names(sort(table(time),decreasing=T))[1], .groups="drop") %>%
  arrange(Pseudotime)
write.csv(tbl, file.path(out_dir,"03_cluster_features/cluster_summary.csv"), row.names=FALSE)
print(as.data.frame(tbl))

save_monocle_objects(cds=cds, directory_path=file.path(out_dir,"04_data/monocle3_cds"))
saveRDS(sobj, file.path(out_dir,"04_data/All251_annotated.rds"))
cat(sprintf("ALL DONE: %s\n", out_dir))
