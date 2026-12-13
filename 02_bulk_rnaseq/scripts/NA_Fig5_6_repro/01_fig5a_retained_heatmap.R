###############################################################################
## 01_fig5a_retained_heatmap.R  --  Fig. 5a
## Heatmap of WT-based retained-trace genes across the four U251 stages.
##
## inputs  : outputs/senescence/251_4stage_gene_trace_v3_WT0/tables/
##             07_WT_based_retained_trace_strict_genes.csv   (n = 68, the set)
##             07_stage_mean_expression_WT0_reference.csv    (stage means)
##           data/processed/vst_matrix_251_4groups.csv       (repro check)
##           config/Fig5a_gene_order.csv                     (draw order)
## rule    : 40 genes drawn = the 40 printed in the panel (curated input, see
##           README section Fig5a); colour = log2 VST stage mean minus the WT
##           stage mean (the WT row is therefore exactly 0 / white).
## outputs : figures/Fig5a_retained_heatmap.{pdf,jpg}
##           tables/01_fig5a_{retained68_stage_means,stage_mean_check,
##                            heatmap_matrix,gene_order_provenance}.csv
##           tables/01_fig5a_manifest.csv
###############################################################################

## locate this script's own directory so it runs from any working directory
.this_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) return(normalizePath(dirname(f)))
  if (!is.null(sys.frames()[[1]]$ofile)) return(normalizePath(dirname(sys.frames()[[1]]$ofile)))
  normalizePath("R:/BulkSeq/scripts/NA_Fig5_6_repro")
}
source(file.path(.this_dir(), "00_config.R"))

STEM <- "01_fig5a"
msg("== Fig. 5a: WT-based retained-trace gene heatmap ==")

## ---- 1. inputs ---------------------------------------------------------------
record_input("retained_strict_68", P_RETAINED)
record_input("stage_means",        P_STAGEMEAN)
record_input("gene_order",         F5A_ORDER)

ret <- data.table::fread(P_RETAINED)
sm  <- data.table::fread(P_STAGEMEAN)
if (nrow(ret) != RETAINED_N)
  stop("retained set is ", nrow(ret), " genes, manuscript says ", RETAINED_N)
genes68 <- unique(ret$gene_symbol)
msg("retained strict genes: n = ", length(genes68))

## ---- 2. stage means recomputed from the vst matrix, then checked -------------
record_input("vst_4groups",      P_VST)
record_input("metadata_4groups", P_META)
vst  <- data.table::fread(P_VST)
meta <- data.table::fread(P_META)
data.table::setnames(vst, "gene_name", "gene_symbol", skip_absent = TRUE)
samp_cols <- intersect(names(vst), meta$sample)
if (length(samp_cols) < 8) stop("vst/metadata sample join failed: ", length(samp_cols))

lg <- data.table::melt(vst[gene_symbol %in% genes68], id.vars = "gene_symbol",
                       measure.vars = samp_cols, variable.name = "sample",
                       value.name = "vst")
lg[, stage := factor(meta$sample_type[match(sample, meta$sample)], levels = STAGE_LEVELS)]
recomputed <- data.table::dcast(lg[, .(m = mean(vst, na.rm = TRUE)),
                                   by = .(gene_symbol, stage)],
                                gene_symbol ~ stage, value.var = "m")
recomputed <- recomputed[match(genes68, gene_symbol)]

ref <- sm[match(genes68, sm$gene_symbol), c("gene_symbol", STAGE_LEVELS), with = FALSE]
if (anyNA(ref$gene_symbol)) stop("retained genes missing from the stage-mean table")

## the reference table is WT-0 anchored: its WT column is 0 by construction, so the
## check covers the three measured stages and asserts the anchor separately
CMP_REF <- setdiff(STAGE_LEVELS, WT_REFERENCE_STAGE)
d_ref <- as.matrix(recomputed[, CMP_REF, with = FALSE]) -
         as.matrix(ref[, CMP_REF, with = FALSE])
wt_anchor_ok <- all(ref[[WT_REFERENCE_STAGE]] == 0)
msg(sprintf("stage-mean repro: max |delta| = %.2e over %s (%d/%d genes identical); WT-0 anchor: %s",
            max(abs(d_ref)), paste(CMP_REF, collapse = "/"),
            sum(apply(abs(d_ref) < 1e-8, 1, all)), nrow(d_ref), wt_anchor_ok))
if (max(abs(d_ref)) > 1e-6) stop("stage means do not reproduce from the vst matrix")
if (!wt_anchor_ok) stop("expected a WT-0 anchored reference table")

write_tab(data.table::data.table(
  gene_symbol    = genes68,
  stages_checked = paste(CMP_REF, collapse = "/"),
  max_abs_delta  = apply(abs(d_ref), 1, max),
  identical_1e8  = apply(abs(d_ref) < 1e-8, 1, all),
  WT_anchor_zero = wt_anchor_ok),
  "01_fig5a_stage_mean_check", STEM)
write_tab(ref, "01_fig5a_retained68_stage_means", STEM)

## ---- 3. draw order (curated, documented) ------------------------------------
ord_tab <- data.table::fread(F5A_ORDER)
hm_genes <- ord_tab$gene_symbol
if (length(hm_genes) != N_HEATMAP)
  stop("order table has ", length(hm_genes), " genes, expected ", N_HEATMAP)
if (!all(hm_genes %in% genes68))
  stop("order-table genes not in the retained set: ",
       paste(setdiff(hm_genes, genes68), collapse = ", "))
msg("drawing ", length(hm_genes), " of ", length(genes68), " retained genes")

prior <- data.table::fread(P_PRIORITY)
ord_tab[, in_retained_68  := gene_symbol %in% genes68]
ord_tab[, rank_in_priority := match(gene_symbol, prior$gene_symbol)]
write_tab(ord_tab, "01_fig5a_gene_order_provenance", STEM)

## ---- 4. matrix: log2 expression relative to the WT stage mean ---------------
m40 <- as.matrix(recomputed[match(hm_genes, gene_symbol), STAGE_LEVELS, with = FALSE])
rownames(m40) <- hm_genes
if (any(!is.finite(m40))) stop("non-finite stage mean in the 40-gene matrix")
delta <- m40 - m40[, WT_REFERENCE_STAGE]
delta[, WT_REFERENCE_STAGE] <- 0          # exact zero row, as printed

M <- max(abs(range(delta)))
long <- data.table::data.table(
  gene  = factor(rep(hm_genes, times = length(STAGE_LEVELS)), levels = hm_genes),
  stage = factor(rep(STAGE_LEVELS, each = length(hm_genes)), levels = rev(STAGE_LEVELS)),
  delta = as.vector(t(delta)))
write_tab(data.table::data.table(gene_symbol = hm_genes,
                                 as.data.frame(round(delta, 6))),
          "01_fig5a_heatmap_matrix", STEM)

## ---- 5. figure --------------------------------------------------------------
lab <- ifelse(hm_genes == "FOXP2",
              'bolditalic("FOXP2")',
              paste0('italic("', hm_genes, '")'))
lab <- parse(text = lab)

strip <- data.table::data.table(stage = factor(STAGE_LEVELS, levels = rev(STAGE_LEVELS)))
p_strip <- ggplot2::ggplot(strip, ggplot2::aes(x = 1, y = stage, fill = stage)) +
  ggplot2::geom_tile(width = 1, height = 0.97) +
  ggplot2::scale_fill_manual(values = STAGE_COL, guide = "none") +
  ggplot2::scale_x_continuous(expand = c(0, 0)) +
  ggplot2::theme_void() +
  ggplot2::theme(plot.margin = ggplot2::margin(0, 0.6, 0, 0, "mm"))

p_title <- ggplot2::ggplot() +
  ggplot2::annotate("text", x = 0.5, y = 0.5,
                    label = "WT-based retained\ntrace genes",
                    angle = 90, size = 6.5 / ggplot2::.pt, family = "sans",
                    lineheight = 0.95) +
  ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
  ggplot2::theme_void() +
  ggplot2::theme(plot.margin = ggplot2::margin(0, 0.4, 0, 0, "mm"))

p_hm <- ggplot2::ggplot(long, ggplot2::aes(x = gene, y = stage, fill = delta)) +
  ggplot2::geom_tile(colour = "white", linewidth = 0.25, height = 0.97, width = 0.97) +
  ggplot2::scale_fill_gradientn(
    colours = COL_DIVERGING, limits = c(-M, M),
    breaks = c(-M, 0, M), labels = formatC(c(-M, 0, M), format = "f", digits = 1),
    name = expression(Delta * "log"[2] * " vs WT"),
    guide = ggplot2::guide_colourbar(
      barwidth = ggplot2::unit(17, "mm"), barheight = ggplot2::unit(2.2, "mm"),
      title.position = "top", ticks = FALSE, frame.colour = NA)) +
  ggplot2::scale_x_discrete(labels = lab) +
  ggplot2::scale_y_discrete(labels = rev(STAGE_LEVELS)) +
  ggplot2::labs(x = NULL, y = NULL) +
  theme_na(base_size = 7) +
  ggplot2::theme(
    axis.line  = ggplot2::element_blank(),
    axis.ticks = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6),
    axis.text.y = ggplot2::element_text(size = 7),
    legend.position = "bottom", legend.direction = "horizontal",
    legend.justification = "left",
    legend.margin = ggplot2::margin(0, 0, 0, 0),
    legend.box.margin = ggplot2::margin(1.5, 0, 0, 0),
    plot.margin = ggplot2::margin(0.5, 1, 0, 0.4, "mm"))

p_full <- patchwork::wrap_plots(p_title, p_strip, p_hm,
                                nrow = 1, widths = c(0.045, 0.022, 1))
save_fig(p_full, "Fig5a_retained_heatmap", width_mm = MM_DOUBLE, height_mm = 46)

flush_ledger(STEM)
msg("01_fig5a done")
