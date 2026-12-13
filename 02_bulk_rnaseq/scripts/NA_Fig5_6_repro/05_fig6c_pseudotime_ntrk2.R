###############################################################################
## 05_fig6c_pseudotime_ntrk2.R  --  Fig. 6c
##
## NTRK2 expression along pseudotime in the U251 model.
##
## Fig. 6c is the same assay as Fig. 5e with a different gene, so it is built the
## same way and from the same object -- only the gene changes.  Keeping one code
## path is the point: if 5e is right, 6c is right.
##
## published source  R:/smzy_cell_scRNA/outputs/res0.6/monocle3/N2_pseudotime.pdf
##                   monocle3::plot_genes_in_pseudotime(cds[c("FOXP2","NTRK2",...)],
##                                                       color_cells_by = "pseudotime")
##                   The stored ggplot_build() dump covers FOUR genes
##                   (FOXP2, NTRK2, HEY1, PCSK5), so 6c reads NTRK2 from the same
##                   file 5e reads FOXP2 from.  No separate export, no re-fitting.
##
## inputs   cellline_user_cds_reference_plot_values_v1.csv  (gene == "NTRK2")
##          cellline_user_cds_percell_v1.csv                 cell labels
##          All251_CDS0.6/cds_object.rds                     trend + membership
##
## outputs  tables/05_fig6c_drawn_values.csv
##          tables/05_fig6c_trend.csv
##          tables/05_fig6c_check.csv
##          figures/Fig6c_NTRK2_pseudotime.{pdf,jpg}
##
## RULES THAT MUST STAY DOCUMENTED
##  * the points are NTRK2, but the trend curve is monocle3's loess on NTRK2 from
##    the same call, so the two layers belong to one model
##  * 11,811 cells carry no pseudotime (learn_graph(use_partition = TRUE) left
##    them out of the principal graph) and cannot appear on any pseudotime axis;
##    their number is written to the check table rather than dropped silently
##  * cells are not replicates, so no P value appears on this panel
###############################################################################

source(file.path(Sys.getenv("REPRO_DIR", "R:/BulkSeq/scripts/NA_Fig5_6_repro"), "00_config.R"))
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(scales)
  library(monocle3); library(SingleCellExperiment)
})

STEM <- "05_fig6c"
GENE <- "NTRK2"

record_input("sc_percell",     P_SC_CELL)
record_input("sc_plot_values", P_SC_PLOTVAL)
record_input("sc_cds",         P_CDS_RDS)
record_input("ref_6c_pdf",     P_REF_6C)

cl <- fread(P_SC_CELL)
cds <- readRDS(P_CDS_RDS)
pt  <- pseudotime(cds)
traj <- unname(which(is.finite(pt)))

g  <- plot_genes_in_pseudotime(cds[GENE, ], color_cells_by = "pseudotime")
bd <- ggplot_build(g)
L1 <- as.data.table(bd$data[[1]])            # monocle3 recomputed points
L2 <- as.data.table(bd$data[[2]])            # monocle3 loess trend

rv <- fread(P_SC_PLOTVAL)[gene == GENE]
if (nrow(rv) != length(traj))
  stop("stored layer does not have one row per cell on the trajectory")
if (anyDuplicated(sort(rv$pseudotime))) stop("stored pseudotime has ties")

cell_of_point <- traj[order(pt[traj])]

d <- data.table(pseudotime = rv$pseudotime, y_log10 = rv$expression)
setorder(d, pseudotime)
d[, cell_idx := cell_of_point]
d <- cbind(d, cl[cell_of_point, .(cell, group, time, seurat_clusters,
                                 counts = get(paste0(GENE, "_counts")))])
d[, expr  := 10 ^ y_log10]
d[, group := factor(group, levels = GROUP_LEVELS)]

## every stored row must be an NTRK2 row of the same trajectory, in the same order
drift <- abs(sort(log10(10 ^ L1$y[is.finite(L1$y)])) -
             sort(rv$expression[is.finite(rv$expression)]))
cat("NTRK2: stored rows", nrow(rv), "| trajectory cells", length(traj),
    "| visible points", sum(d$expr > 0), "\n")

chk <- data.table(
  item = c("gene", "n_cells_total", "n_cells_on_trajectory",
           "n_cells_not_on_trajectory", "n_points_drawn", "n_points_visible",
           "pct_cells_expressing_on_trajectory",
           "max_abs_pseudotime_diff_trajectory_vs_stored",
           "cds_recompute_drift_median_log10", "cds_recompute_drift_max_log10",
           "reference_pdf"),
  value = c(GENE, nrow(cl), length(traj), nrow(cl) - length(traj),
            nrow(d), sum(d$expr > 0),
            round(100 * mean(d$counts > 0), 3),
            signif(max(abs(sort(rv$pseudotime) - sort(pt[traj]))), 4),
            signif(median(drift), 4), signif(max(drift), 4),
            NA_character_))
chk$value[chk$item == "reference_pdf"] <- P_REF_6C
write_tab(chk, "05_fig6c_check", STEM)
print(chk)

stopifnot(max(abs(sort(rv$pseudotime) - sort(pt[traj]))) < 1e-6)

vis <- d[expr > 0]
setnames(vis, c("counts", "expr"), c("NTRK2_counts", "NTRK2_expr"))
write_tab(vis[, .(cell, group, time, seurat_clusters, pseudotime,
                  NTRK2_counts, NTRK2_expr)],
          "05_fig6c_drawn_values", STEM)

L2 <- L2[is.finite(x) & is.finite(y)]
setorder(L2, x)
tr <- unique(L2[, .(pseudotime = x, trend_expr = 10 ^ y)])[trend_expr > 0]
write_tab(tr, "05_fig6c_trend", STEM)

## 6c prints a horizontal colour bar above the panel with its title to the left
p6c <- ggplot(vis, aes(pseudotime, NTRK2_expr)) +
  geom_point(aes(colour = pseudotime), size = 0.5, alpha = 0.85, stroke = 0) +
  geom_line(data = tr, aes(pseudotime, trend_expr), colour = "black",
            linewidth = 0.55, inherit.aes = FALSE) +
  scale_colour_gradientn(
    colours = PSEUDOTIME_PAL(256), name = "pseudotime",
    limits = c(0, max(vis$pseudotime)), breaks = c(0, 5, 10, 15),
    guide = guide_colourbar(direction = "horizontal",
                            barheight = unit(2.4, "mm"),
                            barwidth = unit(34, "mm"),
                            title.position = "left",
                            title.vjust = 0.9,
                            ticks = TRUE, frame.colour = NA)) +
  scale_y_log10(breaks = c(0.1, 1, 10), labels = c("0.1", "1.0", "10.0"),
                expand = expansion(mult = c(0.03, 0.06))) +
  scale_x_continuous(breaks = c(0, 5, 10, 15),
                     expand = expansion(mult = c(0.02, 0.02))) +
  labs(x = "pseudotime", y = "Expression",
       title = paste(GENE, "expression along pseudotime")) +
  theme_na() +
  theme(plot.title = element_text(size = 7, face = "plain", hjust = 0,
                                  margin = margin(b = 2)),
        legend.position = "top",
        legend.direction = "horizontal",
        legend.title = element_text(size = 6, vjust = 0.9),
        legend.text  = element_text(size = 5.5),
        legend.margin = margin(0, 0, 1, 0),
        legend.box.margin = margin(0, 0, 2, 0),
        legend.key.height = unit(2.4, "mm"),
        legend.key.width  = unit(4.2, "mm"))
save_fig(p6c, "Fig6c_NTRK2_pseudotime", width_mm = MM_SINGLE + 18, height_mm = 56)

flush_ledger(STEM)
msg("05_fig6c done")
