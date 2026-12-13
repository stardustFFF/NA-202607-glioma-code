###############################################################################
## 00_config.R  --  NA-202607 Fig. 5 / Fig. 6 data-reproduction pipeline
## Shared configuration: paths, thresholds, palettes, Nature Aging sizing,
## figure export (PDF vector + JPG 600 dpi from the same plot object),
## input checksums and session capture.
## Sourced by every 0N_*.R script. Nothing here draws a figure.
###############################################################################

## ---- 0. environment ---------------------------------------------------------
options(stringsAsFactors = FALSE)
options(bitmapType = "cairo")          # anti-aliased JPG on Windows
set.seed(20260701)                      # only affects jitter if ever used

## ---- 1. paths ---------------------------------------------------------------
PROJ      <- "R:/BulkSeq"
REPRO_DIR <- file.path(PROJ, "scripts", "NA_Fig5_6_repro")
OUT_ROOT  <- file.path(PROJ, "outputs", "NA_Fig5_6_repro")
TAB_DIR   <- file.path(OUT_ROOT, "tables")
FIG_DIR   <- file.path(OUT_ROOT, "figures")
LOG_DIR   <- file.path(OUT_ROOT, "logs")
for (d in c(TAB_DIR, FIG_DIR, LOG_DIR)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

## project-local (analysis-ready) inputs
P_VST      <- file.path(PROJ, "data/processed/vst_matrix_251_4groups.csv")
P_META     <- file.path(PROJ, "data/processed/sample_metadata_251_4groups.csv")
P_RETAINED <- file.path(PROJ, "outputs/senescence/251_4stage_gene_trace_v3_WT0/tables/07_WT_based_retained_trace_strict_genes.csv")
P_STAGEMEAN<- file.path(PROJ, "outputs/senescence/251_4stage_gene_trace_v3_WT0/tables/07_stage_mean_expression_WT0_reference.csv")
P_GENESET  <- file.path(PROJ, "resource/geneset/geneset.csv")
P_PRIORITY <- file.path(PROJ, "outputs/senescence/251_4stage_foxp2_priority_final/tables/08_retained_gene_priority_ranking_bulk_fixed.csv")
P_NTRK_TXT <- "R:/NTRKs.txt"

## curated inputs (small, versioned under config/)
CFG_DIR    <- file.path(REPRO_DIR, "config")
F5A_ORDER  <- file.path(CFG_DIR, "Fig5a_gene_order.csv")

## single-cell tables (harness already exported by the ScMice analysis)
P_SC_CELL  <- "D:/wisp-sci/ScMice/newAnno/results/tables/cellline_pseudotime_user_cds_v1/cellline_user_cds_percell_v1.csv"
P_SC_TREND <- "D:/wisp-sci/ScMice/newAnno/results/tables/cellline_pseudotime_user_cds_v1/cellline_user_cds_reference_trend_v1.csv"
P_SC_STRUCT<- "D:/wisp-sci/ScMice/newAnno/results/tables/cellline_pseudotime_user_cds_v1/cellline_user_cds_object_structure_v1.txt"
P_SC_BINS  <- "D:/wisp-sci/ScMice/newAnno/results/tables/cellline_pseudotime_user_cds_v1/cellline_user_cds_pseudotime_bins_v1.csv"
## exact ggplot_build() dump of the PUBLISHED panels 5e / 6c:
##   monocle3::plot_genes_in_pseudotime(cds[gene], color_cells_by = "pseudotime")
P_SC_PLOTVAL <- "D:/wisp-sci/ScMice/newAnno/results/tables/cellline_pseudotime_user_cds_v1/cellline_user_cds_reference_plot_values_v1.csv"
## read-only published reference panels (used only to compare, never modified)
P_REF_5D     <- "R:/smzy_cell_scRNA/outputs/res0.6/FOXP2_cluster.pdf"
P_REF_5E     <- "R:/smzy_cell_scRNA/outputs/res0.6/monocle3/N2_pseudotime.pdf"
P_REF_6C     <- "R:/smzy_cell_scRNA/outputs/res0.6/monocle3/N2_pseudotime.pdf"

## ---- Fig. 6a: vendor ORA output for FOXP2-OE vs NC, human U251 -------------
P_F2OE_DIR   <- Sys.glob("D:/ALL Data/SMZY/*/20250213-F2OE")[1]  # vendor batch dir, resolved by glob to keep the CJK path out of a literal
P_GO_UP_XLSX <- file.path(P_F2OE_DIR, "results/7.Enrichment/GO/U251_FOXP2_vs_U251_NC.up/U251_FOXP2_vs_U251_NC.goEnrich.xlsx")
P_GO_DE_XLSX <- file.path(P_F2OE_DIR, "results/6.Differential/DiffGenes/U251_FOXP2_vs_U251_NC.diffGenes.xlsx")

## ---- Fig. 6b: the four sets and the frozen intersection tables -------------
P_FIG6B_DIR  <- "D:/wisp-sci/ScMice/newAnno/results/tables/fig6b_venn_v1"
P_NTRK_LIST  <- "R:/NTRKs.txt"
P_CDS_RDS    <- "R:/smzy_cell_scRNA/resource/All251_CDS0.6/cds_object.rds"

## vendor (外部公司) inputs -- read-only, never modified
V_TISSUE_DE <- "D:/ALL Data/SMZY/202404TIssue-Seq/6.Differential/DiffGenes/WT_High_vs_WT_Low.diffGenes.xlsx"
V_F2OE_DE   <- "D:/ALL Data/SMZY/20240410生命知源cell/20250213-F2OE/results/6.Differential/DiffGenes/U251_FOXP2_vs_U251_NC.diffGenes.xlsx"
V_F2OE_GO   <- "D:/ALL Data/SMZY/20240410生命知源cell/20250213-F2OE/results/7.Enrichment/GO/U251_FOXP2_vs_U251_NC.up/U251_FOXP2_vs_U251_NC.goEnrich.xlsx"
V_CIN_A     <- "D:/ALL Data/SMZY/20240410生命知源cell/CIN induce/0429/6.Differential/DiffGenes/WT251AZ_vs_WT251.diffGenes.xlsx"
V_REL_C2    <- "D:/ALL Data/SMZY/20240410生命知源cell/CIN induce/0429/6.Differential/DiffGenes/CR251_2_vs_WT251.diffGenes.xlsx"
V_REL_C1    <- "D:/ALL Data/SMZY/20240410生命知源cell/CIN induce/0429/6.Differential/DiffGenes/CR251_1_vs_WT251.diffGenes.xlsx"
V_NTRK_TXT  <- "R:/NTRKs.txt"

## ---- 2. biological / statistical parameters (single source of truth) --------
STAGE_LEVELS <- c("WT", "CIN", "Treat", "Relapse")
## the stage-mean reference table is anchored on this stage (its column is 0)
WT_REFERENCE_STAGE <- "WT"

## Fig. 5a: retained-trace genes, ranked by FOXP2-adjacent priority
N_HEATMAP         <- 40     # genes drawn in Fig. 5a
HEATMAP_Z_LIMIT   <- 2      # z-score colour scale is clipped at +/- 2
RETAINED_N        <- 68     # manuscript value, asserted not assumed

## Fig. 5b: three-set intersection
TISSUE_PC_ONLY    <- TRUE   # senescence DEG set is restricted to protein_coding
TISSUE_LFC_MIN    <- 1      # log2FC > 1 (manuscript: "a fold change above 1")
TISSUE_P_MAX      <- 0.05   # unadjusted p
SETC_DECLARED_N   <- 384    # size printed in the manuscript figure

## Fig. 5c: FOXP2 vs SenMayo score
SENMAYO_COL       <- "SAUL_SEN_MAYO"

## Fig. 6a: GO over-representation, top-N terms as drawn in the panel
GO_TOP_N          <- 10

## Fig. 6b: four-set intersection (A/B/C = DE up-sets, D = Reactome NTRK module)
DE_LFC_MIN        <- 1
DE_P_MAX          <- 0.05
DE_USE_PADJ       <- FALSE  # screening on unadjusted P -- disclosed in the caption
FOXP2PC_SET_SIZE  <- 671    # B restricted to protein_coding (manuscript number)
CENTRE_USE_C1     <- TRUE   # sensitivity: C = CR251_1 (AZ3146 arm) instead of _2

## ---- 3. palettes (Okabe-Ito; deuteranopia-safe, no red/green binary) --------
STAGE_COL <- c(WT = "#0072B2", CIN = "#009E73", Treat = "#E69F00", Relapse = "#D55E00")
STAGE_LAB <- STAGE_LEVELS

## diverging scale for row z-scores: semantic zero at 0
COL_DIVERGING <- grDevices::colorRampPalette(c("#2166AC", "#67A9CF", "#F7F7F7",
                                               "#EF8A62", "#B2182B"))(201)
## sequential white -> red scale, matching the printed Fig. 5a heatmap
COL_SEQ_RED <- grDevices::colorRampPalette(c("#FFFFFF", "#FEE0D2", "#FC9272",
                                             "#DE2D26", "#67000D"))(201)
## Fig. 5a colour variant. "published" = white->red on the observed z-range,
## which is what the printed panel shows; "diverging" = symmetric +/-2
## blue-white-red z-scale (the earlier draft).
FIG5A_SCALE <- "published"

## sequential scale for adjusted P (dark = more significant)
COL_ADJP <- grDevices::colorRampPalette(c("#FFF7BC", "#FEC44F", "#D95F0E", "#993404"))(101)
## set identity for the Fig. 6b Venn (4 colours, no red/green pair)
SET_COL <- c(A_CIN_vs_WT          = "#D55E00",
             B_FOXP2OE_vs_NC      = "#009E73",
             C_Relapse_vs_WT      = "#0072B2",
             D_Signaling_by_NTRKs = "#CC79A7")
HILITE_COL <- "#A50F15"   # FOXP2 label accent (text only, never a data mark)

## ---- 3b. single-cell annotation (Fig. 5d/5e, Fig. 6c) -----------------------
## `group` has SIX sample labels; `time` collapses them to the four manuscript
## stages. Both are carried by the same 48,159 cells, so neither is re-derived.
GROUP_LEVELS <- c("U251", "A251", "A251T", "A251R", "A251Tr", "A251Rr")
## group -> four-stage collapse (proved by the cross-tab in
## stage10_cellline_pseudotime/PSEUDOTIME_PROVENANCE.md section 5)
GROUP2TIME <- c(U251 = "WT", A251 = "CIN", A251T = "Treat", A251R = "Treat",
                A251Tr = "Relapse", A251Rr = "Relapse")
## Seurat default discrete palette, sampled from the printed Fig. 5d legend
CLUSTER_LEVELS <- as.character(0:9)
CLUSTER_COL <- c("0" = "#A5CEE2", "1" = "#1E78B4", "2" = "#B2DF8A", "3" = "#E21A1C",
                 "4" = "#FA9B99", "5" = "#33A02B", "6" = "#FCBF6E", "7" = "#FF7F00",
                 "8" = "#CAB2D6", "9" = "#6A3D9A")
## monocle3 colour scale for pseudotime (viridis::plasma); the printed 5e/6c
## colour key runs #0D0887 -> #F0F921, which is plasma, not viridis.
PSEUDOTIME_PAL <- function(n = 256) viridisLite::plasma(n)

## Fig. 5d: y = Seurat LogNormalize(log1p(count / nCount_RNA * 1e4)); the axis
## runs to 4.70, i.e. the raw LogNormalize value, NOT the z-scored one.
FIG5D_ASSAY <- "LogNormalize"
## Fig. 5e / 6c: y = monocle3 size_only normalisation round(count / size_factor)
## plotted on a log10 axis (min_expr = 0.1), i.e. what
## plot_genes_in_pseudotime() draws; the raw plotted value is kept in the table.
FIG5E_LOG_Y    <- TRUE
FIG5E_MIN_EXPR <- 0.1

## ---- 4. Nature Aging geometry (mm) -----------------------------------------
MM_SINGLE <- 89     # single column
MM_1P5    <- 120
MM_DOUBLE <- 183    # full width (<= 180 mm text box + bleed)

## ---- 5. packages -----------------------------------------------------------
need <- c("ggplot2", "data.table", "readxl", "openxlsx", "pheatmap", "grid", "patchwork",
          "scales", "digest", "AnnotationDbi", "org.Hs.eg.db", "GO.db",
          "msigdbr", "VennDiagram", "ggrepel", "dplyr", "tidyr", "tibble")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) stop("missing packages: ", paste(miss, collapse = ", "))
suppressPackageStartupMessages({
  library(ggplot2); library(data.table); library(grid); library(scales)
})
## clusterProfiler is only required by the optional independent Fig.6a re-run
HAS_CLUSTERPROFILER <- requireNamespace("clusterProfiler", quietly = TRUE)

## ---- 6. helpers -------------------------------------------------------------
msg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", sep = "")

## mm -> inch
`%||%` <- function(a, b) if (is.null(a)) b else a

mm <- function(x) x / 25.4

## ggplot theme: 3 type sizes mapped to roles, outward ticks, frameless legend
theme_na <- function(base_size = 7, base_family = "sans") {
  ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      axis.line        = ggplot2::element_line(linewidth = 0.35, colour = "black"),
      axis.ticks       = ggplot2::element_line(linewidth = 0.35, colour = "black"),
      axis.ticks.length= ggplot2::unit(1.2, "pt"),
      axis.text        = ggplot2::element_text(size = base_size - 1, colour = "black"),
      axis.title       = ggplot2::element_text(size = base_size, colour = "black"),
      plot.title       = ggplot2::element_text(size = base_size, hjust = 0,
                                               face = "plain", colour = "black"),
      plot.subtitle    = ggplot2::element_text(size = base_size - 1, hjust = 0,
                                               colour = "grey25"),
      legend.title     = ggplot2::element_text(size = base_size - 1),
      legend.text      = ggplot2::element_text(size = base_size - 1),
      legend.key.size  = ggplot2::unit(7, "pt"),
      legend.background= ggplot2::element_blank(),
      legend.key       = ggplot2::element_blank(),
      strip.background = ggplot2::element_blank(),
      strip.text       = ggplot2::element_text(size = base_size - 1, hjust = 0),
      plot.margin      = ggplot2::margin(2, 2, 2, 2, "pt")
    )
}

## bold panel letter outside the axes box
panel_letter <- function(letter, x = -0.02, y = 1.04, size = 8) {
  grid::textGrob(toupper(letter), x = grid::unit(x, "npc"), y = grid::unit(y, "npc"),
                 hjust = 0, vjust = 0, gp = grid::gpar(fontface = "bold", fontsize = size))
}

## ---- 7. mandatory dual export ----------------------------------------------
## One plotting call per device; PDF = vector, JPG = 600 dpi raster.
save_fig <- function(plot, name, width_mm, height_mm, dpi = 600) {
  stopifnot(inherits(plot, c("ggplot", "grob", "gTree", "gList")))
  f_pdf <- file.path(FIG_DIR, paste0(name, ".pdf"))
  f_jpg <- file.path(FIG_DIR, paste0(name, ".jpg"))
  unlink(c(f_pdf, f_jpg))
  w <- mm(width_mm); h <- mm(height_mm)

  pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else "pdf"
  ggplot2::ggsave(filename = f_pdf, plot = plot, width = w, height = h, units = "in",
                  device = pdf_device, bg = "white", limitsize = FALSE)
  ggplot2::ggsave(filename = f_jpg, plot = plot, width = w, height = h, units = "in",
                  dpi = dpi, device = "jpeg", bg = "white", quality = 95,
                  limitsize = FALSE)

  assert_file(f_pdf); assert_file(f_jpg)
  msg(sprintf("  figure  %-44s pdf %7.1f kB | jpg %8.1f kB",
              name, file.size(f_pdf) / 1024, file.size(f_jpg) / 1024))
  invisible(c(pdf = f_pdf, jpg = f_jpg))
}

## base-graphics variant (pheatmap / VennDiagram / grid compositions)
save_fig_base <- function(draw_fun, name, width_mm, height_mm, dpi = 600,
                          res_pdf = 72) {
  f_pdf <- file.path(FIG_DIR, paste0(name, ".pdf"))
  f_jpg <- file.path(FIG_DIR, paste0(name, ".jpg"))
  unlink(c(f_pdf, f_jpg))
  w <- mm(width_mm); h <- mm(height_mm)

  if (capabilities("cairo")) grDevices::cairo_pdf(f_pdf, width = w, height = h)
  else grDevices::pdf(f_pdf, width = w, height = h, useDingbats = FALSE)
  draw_fun(); grDevices::dev.off()

  grDevices::jpeg(f_jpg, width = w, height = h, units = "in", res = dpi,
                  type = "cairo", quality = 95, bg = "white")
  draw_fun(); grDevices::dev.off()

  assert_file(f_pdf); assert_file(f_jpg)
  msg(sprintf("  figure  %-44s pdf %7.1f kB | jpg %8.1f kB",
              name, file.size(f_pdf) / 1024, file.size(f_jpg) / 1024))
  invisible(c(pdf = f_pdf, jpg = f_jpg))
}

assert_file <- function(p, min_bytes = 2000) {
  if (!file.exists(p)) stop("missing output: ", p, call. = FALSE)
  if (file.size(p) < min_bytes)
    stop("suspiciously small output (blank render?): ", p, " = ", file.size(p), " B",
         call. = FALSE)
  invisible(TRUE)
}

## ---- 8. ledger: every input hashed, every table written through write_tab ----
LEDGER <- new.env(parent = emptyenv()); LEDGER$rows <- list()

record_input <- function(label, path) {
  if (!file.exists(path)) stop("input not found: ", path, call. = FALSE)
  f <- normalizePath(path, winslash = "/", mustWork = TRUE)
  LEDGER$rows[[length(LEDGER$rows) + 1L]] <- data.frame(
    kind = "input", label = label, path = f,
    bytes = file.size(f),
    sha256 = digest::digest(file = f, algo = "sha256"),
    stringsAsFactors = FALSE)
  invisible(f)
}

record_output <- function(label, path) {
  f <- normalizePath(path, winslash = "/", mustWork = TRUE)
  LEDGER$rows[[length(LEDGER$rows) + 1L]] <- data.frame(
    kind = "output", label = label, path = f,
    bytes = file.size(f),
    sha256 = digest::digest(file = f, algo = "sha256"),
    stringsAsFactors = FALSE)
  invisible(f)
}

flush_ledger <- function(stem) {
  if (!length(LEDGER$rows)) return(invisible(NULL))
  out <- do.call(rbind, LEDGER$rows)
  f <- file.path(TAB_DIR, paste0(stem, "_manifest.csv"))
  utils::write.csv(out, f, row.names = FALSE)
  record_output(paste0(stem, "_manifest"), f)
  invisible(f)
}

## CSV output with the manifest entry recorded automatically
write_tab <- function(df, name, stem) {
  f <- file.path(TAB_DIR, paste0(name, ".csv"))
  utils::write.csv(df, f, row.names = FALSE)
  record_output(name, f)
  msg(sprintf("  table   %-44s %6d rows", name, nrow(df)))
  invisible(f)
}

## ---- 9. small numeric helpers ----------------------------------------------
zrow <- function(m, na.rm = TRUE) {
  t(apply(m, 1, function(v) {
    s <- stats::sd(v, na.rm = na.rm)
    if (!is.finite(s) || s == 0) return(rep(0, length(v)))
    (v - mean(v, na.rm = na.rm)) / s
  }))
}

clip <- function(x, lim) pmax(pmin(x, lim), -lim)

fmt_p <- function(p, digits = 2) {
  ifelse(is.na(p), "NA",
         ifelse(p < 1e-3, formatC(p, format = "e", digits = digits),
                formatC(p, format = "f", digits = 3)))
}

## row-wise Wilson-free percentage with a fixed denominator
pct <- function(x, n) round(100 * x / n, 1)
