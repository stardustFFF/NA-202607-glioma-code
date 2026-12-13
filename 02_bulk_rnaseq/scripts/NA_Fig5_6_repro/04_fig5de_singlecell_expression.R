###############################################################################
## 04_fig5de_singlecell_expression.R  --  Fig. 5d, Fig. 5e
##
## Both panels already exist in R:/smzy_cell_scRNA.  No analysis is redone here:
## no trajectory, no clustering, no differential expression.  Only the drawing is
## reproduced, in Nature Aging house style, from the same numbers the published
## panels used.
##
## panel 5d  published source  R:/smzy_cell_scRNA/outputs/res0.6/FOXP2_cluster.pdf
##           Seurat VlnPlot(All251, features = "FOXP2")
##           y = Seurat LogNormalize, log1p(count / nCount_RNA * 1e4)
##           x = Identity, i.e. seurat_clusters 0..9
##           Rebuilt from the per-cell table and checked against the printed
##           panel: ceiling 4.70 in cluster 8, 4.25 in cluster 0, 3.46 in
##           cluster 4 -- the printed axis and the three visible peaks.
##
## panel 5e  published source  R:/smzy_cell_scRNA/outputs/res0.6/monocle3/N2_pseudotime.pdf
##           monocle3::plot_genes_in_pseudotime(cds["FOXP2"], color_cells_by="pseudotime")
##           The two layers are taken from monocle3 itself through
##           ggplot_build(), so the normalisation is monocle3's own
##           (counts / size_factors, clipped at min_expr) and the log10 axis is
##           the one scale_y_log10() produced in the original.  Nothing is
##           re-implemented.  ggplot_build returns y already log10-transformed,
##           so the drawn value is recovered as 10^y.
##
## inputs   cellline_user_cds_percell_v1.csv                48,159 cells
##          cellline_user_cds_reference_plot_values_v1.csv  stored published layer
##          All251_CDS0.6/cds_object.rds                   monocle3 CDS
##
## outputs  tables/04_fig5d_cluster_summary.csv
##          tables/04_fig5e_drawn_values.csv               cell level, reused by 05
##          tables/04_fig5e_trend.csv
##          tables/04_fig5de_reproduction_check.csv
##          figures/Fig5d_clusters.{pdf,jpg}
##          figures/Fig5e_pseudotime.{pdf,jpg}
##
## RULES THAT MUST STAY DOCUMENTED
##  * 5d keeps every cell of all six samples; clusters stay in numeric order and
##    none is merged.  The six sample labels collapse to four stages per
##    GROUP2TIME, and that collapse is asserted, not assumed.
##  * 5e can only draw the cells the trajectory ordered.  pseudotime() is not
##    finite for the cells learn_graph(use_partition = TRUE) left out of the
##    principal graph, so those cells carry no pseudotime in the published panel
##    either.  Their count is written to the check table, not dropped silently.
##  * cells are not replicates, so no P value appears anywhere on 5d or 5e
##  * monocle3 clips values below min_expr to min_expr before drawing; the
##    y axis therefore starts at min_expr rather than at 0
###############################################################################

source(file.path(Sys.getenv("REPRO_DIR", "R:/BulkSeq/scripts/NA_Fig5_6_repro"), "00_config.R"))
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(scales)
  library(monocle3); library(SingleCellExperiment)
})

STEM <- "04_fig5de"
record_input("sc_percell",     P_SC_CELL)
record_input("sc_plot_values", P_SC_PLOTVAL)
record_input("sc_cds",         P_CDS_RDS)
record_input("ref_5d_pdf",     P_REF_5D)
record_input("ref_5e_pdf",     P_REF_5E)

## ---- 1. cells --------------------------------------------------------------
cl <- fread(P_SC_CELL)
cat("cells:", nrow(cl), " clusters:", length(unique(cl$seurat_clusters)), "\n")

chk_map <- cl[, .(times = paste(sort(unique(time)), collapse = "/")), by = group]
chk_map[, expected := GROUP2TIME[group]]
if (!all(chk_map$times == chk_map$expected))
  stop("group -> time collapse does not match GROUP2TIME")
print(chk_map[order(group)])

## ---- 2. Fig. 5d : FOXP2 by cluster (Seurat VlnPlot) -------------------------
## Seurat LogNormalize is log1p(count / nCount_RNA * 1e4).  size_factor belongs
## to the monocle3 object and must NOT be used here.
cl[, lognorm := log1p(FOXP2_counts / nCount_RNA * 1e4)]
d5d <- cl[is.finite(lognorm)]
d5d[, cluster := factor(as.character(seurat_clusters), levels = CLUSTER_LEVELS)]

med <- d5d[, .(n_cells        = .N,
               mean_lognorm   = round(mean(lognorm), 5),
               median_lognorm = round(median(lognorm), 5),
               max_lognorm    = round(max(lognorm), 5),
               pct_expressing = round(100 * mean(FOXP2_counts > 0), 3)),
           by = cluster]
setorder(med, cluster)
write_tab(med, "04_fig5d_cluster_summary", STEM)

## landmarks read off the printed panel, used only as a sanity assertion
stopifnot(abs(max(d5d$lognorm) - 4.70) < 0.02)
cat("5d y max =", round(max(d5d$lognorm), 3),
    "in cluster", d5d[which.max(lognorm), seurat_clusters], "\n")

set.seed(20260701)
p5d <- ggplot(d5d, aes(cluster, lognorm)) +
  geom_violin(aes(fill = cluster), colour = NA, scale = "width", width = 0.9,
              alpha = 1, trim = TRUE) +
  geom_jitter(width = 0.24, height = 0, size = 0.18, alpha = 0.55,
              colour = "black", stroke = 0) +
  scale_fill_manual(values = CLUSTER_COL, drop = FALSE, name = NULL) +
  scale_y_continuous(limits = c(0, 4.75), breaks = 0:4,
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Identity", y = "FOXP2  Expression Level") +
  theme_na() +
  theme(axis.text.x  = element_text(angle = 0, hjust = 0.5, vjust = 1),
        legend.position = "right",
        legend.key.size = unit(3.4, "mm"),
        legend.text = element_text(size = 6)) +
  guides(fill = guide_legend(override.aes = list(alpha = 1, colour = NA),
                             ncol = 1, byrow = TRUE))
save_fig(p5d, "Fig5d_clusters", width_mm = MM_SINGLE + 10, height_mm = 56)

## ---- 3. Fig. 5e : FOXP2 along pseudotime -----------------------------------
## The printed points come from the stored ggplot_build() dump of the published
## panel, so the plotted layer is the published layer.  monocle3 is run on the
## CDS object only for (a) the trajectory membership, (b) the sample label of
## each cell, (c) the loess trend, and (d) a drift diagnostic.
cds <- readRDS(P_CDS_RDS)
pt  <- pseudotime(cds)
traj <- unname(which(is.finite(pt)))
cat("cds:", paste(dim(cds), collapse = " x "),
    "| cells on trajectory:", length(traj), "\n")

g  <- plot_genes_in_pseudotime(cds["FOXP2", ], color_cells_by = "pseudotime")
bd <- ggplot_build(g)
L1 <- as.data.table(bd$data[[1]])            # monocle3's recomputed points
L2 <- as.data.table(bd$data[[2]])            # monocle3's loess trend

rv <- fread(P_SC_PLOTVAL)[gene == "FOXP2"]
if (nrow(rv) != length(traj))
  stop("stored layer does not have one row per cell on the trajectory")
if (nrow(L1) != length(traj))
  stop("monocle3 layer does not have one row per cell on the trajectory")

## Two independent orderings of the same cells, both strictly increasing with no
## ties (checked: zero duplicated pseudotime values in either vector), so rank
## pairing is an exact 1:1 map from a stored point to a cell.
if (anyDuplicated(sort(pt[traj]))) stop("pseudotime has ties; rank pairing unsafe")
if (anyDuplicated(sort(rv$pseudotime))) stop("stored pseudotime has ties")

cell_of_point <- traj[order(pt[traj])]

pts5e <- data.table(pseudotime = rv$pseudotime,      # x axis, from the print
                    y_log10    = rv$expression,      # y, log10, from the print
                    colour     = rv$colour)
setorder(pts5e, pseudotime)
pts5e[, cell_idx := cell_of_point]
pts5e <- cbind(pts5e, cl[cell_of_point,
                         .(cell, group, time, seurat_clusters, FOXP2_counts)])
pts5e[, expr := 10 ^ y_log10]
pts5e[, group := factor(group, levels = GROUP_LEVELS)]

## drift diagnostic: how far the CDS object's own recomputation now sits from
## the stored published layer.  Never used for drawing -- reported so that the
## gap is on the record instead of hidden.
drift <- abs(sort(log10(10 ^ L1$y[is.finite(L1$y)])) -
             sort(rv$expression[is.finite(rv$expression)]))
visible <- pts5e[expr > 0]
cat("drift of the CDS recomputation vs the published layer: max",
    signif(max(drift), 4), "median", signif(median(drift), 4), "log10\n")

pts <- data.table(
  item = c("n_cells_total", "n_cells_on_trajectory", "n_cells_not_on_trajectory",
           "n_points_drawn", "n_points_visible", "n_points_at_or_below_min_expr",
           "stored_published_rows", "stored_published_visible_rows",
           "max_abs_pseudotime_diff_trajectory_vs_stored",
           "cds_recompute_drift_median_log10", "cds_recompute_drift_max_log10",
           "reference_pdf"),
  value = c(nrow(cl), length(traj), nrow(cl) - length(traj),
            nrow(pts5e), nrow(visible), nrow(pts5e) - nrow(visible),
            nrow(rv), sum(is.finite(rv$expression)),
            signif(max(abs(sort(rv$pseudotime) - sort(pt[traj]))), 4),
            signif(median(drift), 4), signif(max(drift), 4),
            NA_character_))
pts$value[pts$item == "reference_pdf"] <- P_REF_5E
write_tab(pts, "04_fig5de_reproduction_check", STEM)
print(pts)

## hard assertions: the drawn layer is the published layer, on the same cells
stopifnot(max(abs(sort(rv$pseudotime) - sort(pt[traj]))) < 1e-6)
stopifnot(nrow(visible) == sum(is.finite(rv$expression)))

## cell-level values, reused by 05_fig6c
out5e <- visible[, .(cell, group, time, seurat_clusters, pseudotime,
                     FOXP2_counts, FOXP2_expr = expr)]
write_tab(out5e, "04_fig5e_drawn_values", STEM)
cat("5e points drawn:", nrow(out5e), "of", nrow(pts5e), "cells on the trajectory\n")

## monocle3's own loess trend, drawn in the same log10 space
L2 <- L2[is.finite(x) & is.finite(y)]
setorder(L2, x)
tr <- unique(L2[, .(pseudotime = x, trend_expr = 10 ^ y)])[trend_expr > 0]
write_tab(tr, "04_fig5e_trend", STEM)

y_lo <- min(c(tr$trend_expr, out5e$FOXP2_expr))
p5e <- ggplot(out5e, aes(pseudotime, FOXP2_expr)) +
  geom_point(aes(colour = pseudotime), size = 0.45, alpha = 0.8, stroke = 0) +
  geom_line(data = tr, aes(pseudotime, trend_expr), colour = "black",
            linewidth = 0.55, inherit.aes = FALSE) +
  scale_colour_gradientn(colours = PSEUDOTIME_PAL(256), name = "pseudotime",
                         limits = c(0, max(out5e$pseudotime)),
                         breaks = c(0, 5, 10, 15),
                         guide = guide_colourbar(barheight = unit(13, "mm"),
                                                 barwidth = unit(2.2, "mm"),
                                                 ticks = TRUE, frame.colour = NA,
                                                 direction = "vertical")) +
  scale_y_log10(breaks = c(0.1, 1, 10), labels = c("0.1", "1.0", "10.0"),
                expand = expansion(mult = c(0.03, 0.06))) +
  scale_x_continuous(breaks = c(0, 5, 10, 15),
                     expand = expansion(mult = c(0.02, 0.02))) +
  labs(x = "pseudotime", y = "Expression") +
  theme_na() +
  theme(legend.position = "right",
        legend.title = element_text(size = 6),
        legend.text  = element_text(size = 5.5),
        legend.key.height = unit(2.6, "mm"),
        legend.key.width  = unit(2.2, "mm"))
save_fig(p5e, "Fig5e_pseudotime", width_mm = MM_SINGLE + 16, height_mm = 52)

flush_ledger(STEM)
msg("04_fig5de done")
