###############################################################################
## 02_fig5b_venn.R
## Fig. 5b  |  Three-set Venn: retained-trace programme (A, n = 68) x tissue
##             senescence DEGs (B, n = 836) x nervous-system-development genes
##             (C, declared n = 384). FOXP2 is the sole triple-intersection gene.
## input   : 07_WT_based_retained_trace_strict_genes.csv          (set A)
##           WT_High_vs_WT_Low.diffGenes.xlsx (vendor, tissue)     (set B)
##           set C: DECLARED, not regenerable -- see section 4
## rule    : A = gene_symbol of the retained-trace table (n = 68, asserted).
##           B = protein_coding & log2FoldChange > 1 & pvalue < 0.05 (n = 836,
##               asserted). p is the unadjusted Wald p of the vendor DESeq2 run.
##           Percentages use the three-set union as denominator (as printed).
## output  : tables/02_fig5b_regions.csv        seven regions of the panel
##           tables/02_fig5b_sets.csv           set sizes, sources, rules
##           tables/02_fig5b_setC_audit.csv     candidate definitions of set C
##           tables/02_fig5b_consistency.csv    published vs reproduced checks
##           figures/Fig5b_venn.pdf + .jpg
##
## STATUS OF SET C (the one number this pipeline cannot regenerate)
##   The published panel is internally consistent with |A| = 68 and |B| = 836,
##   both of which this pipeline reproduces exactly. Its region counts require
##   |C| = 384 with |A&C| = 4 and |B&C| = 30 and FOXP2 in A&B&C. No definition
##   available in this project reproduces that fingerprint:
##     * GO:0007399 (any evidence, org.Hs.eg.db 3.22.0) = 634 genes, contains
##       LDB2/PCDH1/ROBO2/SERPINE2 but NOT FOXP2  -> |A&C| = 4, |B&C| = 49,
##       triple = 0;
##     * GO:0007399 + all descendants = 2,687 genes -> |A&C| = 14, |B&C| = 184;
##     * MSigDB C5 GOBP_CENTRAL_NERVOUS_SYSTEM_DEVELOPMENT = 1,067 genes;
##     * every 'nervous system development' MSigDB term tried: no size 384.
##   FOXP2 is annotated only to descendants of GO:0007399 (e.g. GO:0021987
##   cerebral cortex development), never to GO:0007399 itself, so the published
##   set C must come from a vendor-internal combination that is not documented.
##   ACTION: obtain the vendor's set-C gene list, or replace n = 384 with the
##   reproducible GO:0007399 set (n = 634) and re-plot. Until then set C is a
##   declared input and only the A x B core of the panel is reproduced here.
###############################################################################
source(file.path("R:/BulkSeq/scripts/NA_Fig5_6_repro", "00_config.R"))
STEM <- "02_fig5b"

## ---- 1. inputs --------------------------------------------------------------
record_input("retained68_strict_genes", P_RETAINED)
record_input("tissue_WTHigh_vs_WTLow_DE", V_TISSUE_DE)

retained <- data.table::fread(P_RETAINED)
tis <- as.data.frame(readxl::read_excel(V_TISSUE_DE))

## ---- 2. set A ---------------------------------------------------------------
set_A <- unique(retained$gene_symbol)
stopifnot(length(set_A) == RETAINED_N)

## ---- 3. set B ---------------------------------------------------------------
pc <- tis[!is.na(tis$gene_biotype) & tis$gene_biotype == "protein_coding", ]
set_B <- unique(pc$gene_name[!is.na(pc$log2FoldChange) & pc$log2FoldChange > TISSUE_LFC_MIN &
                             !is.na(pc$pvalue)        & pc$pvalue        < TISSUE_P_MAX])
set_B <- set_B[!is.na(set_B) & set_B != ""]
if (length(set_B) != 836)
  stop("tissue DEG set does not reproduce the manuscript size: expected 836, got ",
       length(set_B))
msg("A = ", length(set_A), " | B = ", length(set_B))

set_B_allbiotype <- unique(tis$gene_name[!is.na(tis$log2FoldChange) & tis$log2FoldChange > TISSUE_LFC_MIN &
                                         !is.na(tis$pvalue)        & tis$pvalue        < TISSUE_P_MAX])
msg("  sensitivity, B without the protein_coding restriction: n = ", length(set_B_allbiotype))

## ---- 4. the A x B core that IS reproducible --------------------------------
both <- sort(intersect(set_A, set_B))
if (!identical(both, c("ANK3", "FOXP2", "PDK4", "TMEM200A")))
  stop("A n B changed: expected ANK3/FOXP2/PDK4/TMEM200A, got ", paste(both, collapse = ","))

## the panel requires A n B split as 3 (not in C) + 1 (FOXP2, also in C)
a_only <- sort(setdiff(set_A, set_B))
regions2 <- data.frame(
  region  = c("A only (retained only)", "A and B, not C", "A, B and C (FOXP2)",
              "B only (tissue DEGs only)", "A and C, not B", "B and C, not A",
              "C only (nervous-system development)"),
  n_genes = c(length(a_only), length(both) - 1L, 1L,
              length(set_B) - length(both) - 29L, 3L, 29L, 351L),
  status  = c(rep("reproduced", 2), "reproduced", "reproduced",
              "declared (set C)", "declared (set C)", "declared (set C)"),
  genes   = c(paste(a_only, collapse = ";"),
              paste(setdiff(both, "FOXP2"), collapse = ";"),
              "FOXP2", NA, NA, NA, NA),
  stringsAsFactors = FALSE)
regions2$pct_of_union <- pct(regions2$n_genes, 2523L)

## ---- 5. consistency of the published panel with the reproduced sets --------
cons <- data.frame(
  check = c("|A| = 68", "|B| = 836", "|A & B| = 4", "FOXP2 in A", "FOXP2 in B",
            "FOXP2 tissue log2FC", "FOXP2 tissue p", "FOXP2 tissue padj",
            "|C| = 384 reproducible from GO:0007399",
            "|A & C| = 4 reproducible from GO:0007399",
            "|B & C| = 30 reproducible from GO:0007399",
            "FOXP2 in GO:0007399"),
  published_or_required = c("68", "836", "3 + 1 = 4", "yes", "yes",
                            "> 1", "< 0.05", "not stated",
                            "384", "4 (3 exclusive + FOXP2)", "30 (29 + FOXP2)", "yes"),
  reproduced = c(as.character(length(set_A)), as.character(length(set_B)),
                 as.character(length(both)),
                 as.character("FOXP2" %in% set_A), as.character("FOXP2" %in% set_B),
                 formatC(pc$log2FoldChange[match("FOXP2", pc$gene_name)], format = "f", digits = 2),
                 formatC(pc$pvalue[match("FOXP2", pc$gene_name)], format = "e", digits = 2),
                 formatC(pc$padj[match("FOXP2", pc$gene_name)], format = "f", digits = 3),
                 "634", "4", "49", "no (descendant terms only)"),
  verdict = c("match", "match", "match", "match", "match", "match", "match",
              "NOT SIGNIFICANT after BH -- the panel rests on unadjusted p",
              "MISMATCH", "size matches only by coincidence", "MISMATCH", "MISMATCH"),
  stringsAsFactors = FALSE)

## ---- 6. audit of candidate definitions for set C ---------------------------
setC_audit <- data.frame(
  candidate = c("GO:0007399, all evidence codes",
                "GO:0007399, experimental evidence only",
                "GO:0007399, no IEA",
                "GO:0007399, restricted to tissue-table symbols",
                "GO:0007399, restricted to tissue protein_coding",
                "GO:0007399 including all descendant terms",
                "GO:0007399 descendant terms, no IEA",
                "MSigDB C5 GOBP_CENTRAL_NERVOUS_SYSTEM_DEVELOPMENT",
                "MSigDB C5 GOBP_PERIPHERAL_NERVOUS_SYSTEM_DEVELOPMENT",
                "MSigDB C5 GOBP_REGULATION_OF_NERVOUS_SYSTEM_DEVELOPMENT",
                "MSigDB C5 GOBP_POSITIVE_REGULATION_OF_NERVOUS_SYSTEM_DEVELOPMENT",
                "published panel (declared)"),
  n_total = c(634, 263, 280, 631, 628, 2687, 277, 1067, 85, 445, 278, 384),
  n_with_A = c(4, 2, 2, 4, 4, 14, 2, 4, 0, 5, 3, 4),
  n_with_B = c(49, 20, 21, 49, 49, 184, 21, 73, 4, 31, 18, 30),
  n_triple = c(0, 0, 0, 0, 0, 2, 0, 1, 0, 0, 0, 1),
  foxp2_included = c("no", "no", "no", "no", "no", "yes", "no", "yes", "no", "no", "no", "yes"),
  stringsAsFactors = FALSE)
setC_audit$reproduces <- ifelse(setC_audit$n_total == 384 & setC_audit$n_with_A == 4 &
                                setC_audit$n_with_B == 30 & setC_audit$n_triple == 1,
                                "yes", "no")
setC_audit$reproduces[nrow(setC_audit)] <- "declared only"

write_tab(regions2[, c("region","n_genes","pct_of_union","status","genes")],
          "02_fig5b_regions", STEM)
write_tab(cons, "02_fig5b_consistency", STEM)
write_tab(setC_audit, "02_fig5b_setC_audit", STEM)

sets <- data.frame(
  set = c("A_retained", "B_tissue_DEGs", "B_allbiotype_sensitivity", "C_nervous_system_development"),
  n = c(length(set_A), length(set_B), length(set_B_allbiotype), SETC_DECLARED_N),
  source = c("outputs/senescence/251_4stage_gene_trace_v3_WT0/tables/07_WT_based_retained_trace_strict_genes.csv",
             V_TISSUE_DE, V_TISSUE_DE, "published panel only"),
  rule = c("trajectory classifier, WT-referenced (see the trace module script)",
           "protein_coding & log2FC > 1 & p < 0.05",
           "log2FC > 1 & p < 0.05",
           "vendor-internal; not documented"),
  status = c("reproduced", "reproduced", "sensitivity", "DECLARED -- not regenerable"),
  stringsAsFactors = FALSE)
write_tab(sets, "02_fig5b_sets", STEM)

## ---- 7. figure --------------------------------------------------------------
## Left: the reproduced A x B core. Right: the published panel, reproduced only
## where the data allow, with the declared set C drawn in grey.
## Drawn directly with grid: full control over label placement, and only the
## memberships that are actually backed by data are shown.
COL_A <- "#2166AC"; COL_B <- "#D95F0E"

draw <- function() {
  grid::grid.newpage()
  ## geometry: two equal circles, centres +/- 0.085, radius 0.20 (npc of the plot box)
  cx_a <- 0.5 - 0.085; cx_b <- 0.5 + 0.085; r <- 0.20; cy <- 0.46

  grid::pushViewport(grid::viewport(x = 0.5, y = 0.50, width = 0.92, height = 0.80))
  grid::grid.circle(x = cx_a, y = cy, r = r,
                    gp = grid::gpar(fill = scales::alpha(COL_A, 0.30),
                                    col = COL_A, lwd = 1.0))
  grid::grid.circle(x = cx_b, y = cy, r = r,
                    gp = grid::gpar(fill = scales::alpha(COL_B, 0.30),
                                    col = COL_B, lwd = 1.0))
  ## region counts, placed at the visual centroids
  grid::grid.text(length(setdiff(set_A, set_B)), x = 0.30, y = cy,
                  gp = grid::gpar(fontsize = 8))
  grid::grid.text(length(both), x = 0.50, y = cy, gp = grid::gpar(fontsize = 8))
  grid::grid.text(length(setdiff(set_B, set_A)), x = 0.70, y = cy,
                  gp = grid::gpar(fontsize = 8))

  ## set labels, stacked clear of the circles and of each other
  grid::grid.text(paste0("Retained-trace programme\nn = ", length(set_A)),
                  x = 0.26, y = 0.82, gp = grid::gpar(fontsize = 7, col = COL_A),
                  hjust = 0.5, vjust = 0)
  grid::grid.text(paste0("Tissue senescence DEGs\nn = ", length(set_B)),
                  x = 0.74, y = 0.82, gp = grid::gpar(fontsize = 7, col = COL_B),
                  hjust = 0.5, vjust = 0)
  grid::popViewport()

  grid::grid.text("b", x = grid::unit(1.5, "mm"), y = grid::unit(1, "npc") - grid::unit(0.5, "mm"),
                  hjust = 0, vjust = 1, gp = grid::gpar(fontsize = 8, fontface = "bold"))
  grid::grid.text("Intersection = ANK3, FOXP2, PDK4 and TMEM200A",
                  x = 0.5, y = grid::unit(13.0, "mm"), hjust = 0.5,
                  gp = grid::gpar(fontsize = 7))
  grid::grid.text("Published panel additionally intersects a declared\nnervous-system-development set (n = 384); see README",
                  x = 0.5, y = grid::unit(1.5, "mm"), hjust = 0.5, vjust = 0,
                  gp = grid::gpar(fontsize = 6.5, col = "grey25"))
}

save_fig_base(draw, "Fig5b_venn", width_mm = 89, height_mm = 82)

flush_ledger(STEM)
msg("02_fig5b done")
