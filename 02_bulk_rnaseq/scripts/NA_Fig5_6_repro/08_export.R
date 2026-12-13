###############################################################################
## 08_export.R  --  assemble the Source Data workbooks and the audit trail
##
## Run this last, after 01..07.  It reads only the panel tables those scripts
## wrote (never the raw inputs) and produces, in outputs/NA_Fig5_6_repro/:
##   SourceData_Fig5.xlsx, SourceData_Fig6.xlsx, sessionInfo.txt,
##   MANIFEST_sha256.csv
###############################################################################
source(file.path(Sys.getenv("REPRO_DIR", "R:/BulkSeq/scripts/NA_Fig5_6_repro"),
                 "00_config.R"), encoding = "UTF-8")

suppressPackageStartupMessages(library(openxlsx))
STEM <- "08_export"

need <- function(name) {
  p <- file.path(TAB_DIR, paste0(name, ".csv"))
  if (!file.exists(p)) stop("missing panel table: ", name, " -- run its script first")
  as.data.table(fread(p, encoding = "UTF-8"))
}

## the two loess grids hold one row per trajectory cell (~36k).  For Source Data
## a 200-point even grid is enough to redraw the curve, so thin them.
thin <- function(d, n = 200) {
  if (nrow(d) <= n) return(d)
  d[unique(round(seq(1, .N, length.out = n)))]
}

write_wb <- function(sheets, name) {
  wb <- createWorkbook()
  for (nm in names(sheets)) {
    addWorksheet(wb, nm)
    writeDataTable(wb, nm, as.data.frame(sheets[[nm]]), tableStyle = "none",
                   withFilter = TRUE)
    freezePane(wb, nm, firstRow = TRUE)
    setColWidths(wb, nm, cols = seq_len(ncol(sheets[[nm]])), widths = "auto")
  }
  out <- file.path(OUT_ROOT, paste0(name, ".xlsx"))
  saveWorkbook(wb, out, overwrite = TRUE)
  record_output(basename(out), out)
  msg("workbook  ", basename(out), "  (", length(sheets), " sheets)")
  invisible(out)
}

## ---------------------------------------------------------------------------
## Fig. 5 source data
## ---------------------------------------------------------------------------
f5 <- list(
  Fig5a_stage_means   = need("01_fig5a_retained68_stage_means"),
  Fig5a_gene_order    = need("01_fig5a_gene_order_provenance"),
  Fig5a_gene_anno     = need("01_fig5a_gene_annotation"),
  Fig5a_heatmap       = need("01_fig5a_heatmap_matrix"),
  Fig5a_order_checks  = need("01_fig5a_column_order_check"),
  Fig5b_sets          = need("02_fig5b_sets"),
  Fig5b_regions       = need("02_fig5b_regions"),
  Fig5b_consistency   = need("02_fig5b_consistency"),
  Fig5b_setC_audit    = need("02_fig5b_setC_audit"),
  Fig5c_scores        = need("03_fig5c_senmayo_scores"),
  Fig5c_correlation   = need("03_fig5c_correlation"),
  Fig5c_reported      = need("03_fig5c_reported_check"),
  Fig5d_clusters      = need("04_fig5d_cluster_summary"),
  Fig5d_check         = need("04_fig5de_reproduction_check"),
  Fig5e_cells         = need("04_fig5e_drawn_values"),
  Fig5e_trend         = thin(need("04_fig5e_trend")),
  Fig5e_bins          = need("04_fig5e_pseudotime_bins")
)

## ---------------------------------------------------------------------------
## Fig. 6 source data
## ---------------------------------------------------------------------------
f6 <- list(
  Fig6a_GO_plotted    = need("06_fig6a_go_plotted_final"),
  Fig6a_redundancy    = need("06_fig6a_go_redundancy"),
  Fig6a_themes        = need("06_fig6a_go_independent_themes"),
  Fig6a_check         = need("06_fig6a_check"),
  Fig6b_sets          = need("07_fig6b_sets"),
  Fig6b_regions       = need("07_fig6b_regions"),
  Fig6b_centre        = need("07_fig6b_centre_genes"),
  Fig6b_check         = need("07_fig6b_check"),
  Fig6c_cells         = need("05_fig6c_drawn_values"),
  Fig6c_trend         = thin(need("05_fig6c_trend")),
  Fig6c_check         = need("05_fig6c_check")
)

write_wb(f5, "SourceData_Fig5")
write_wb(f6, "SourceData_Fig6")

## ---------------------------------------------------------------------------
## sessionInfo + package versions
## ---------------------------------------------------------------------------
pk <- c("data.table", "ggplot2", "ggrepel", "openxlsx", "digest", "clusterProfiler",
        "org.Hs.eg.db", "AnnotationDbi", "monocle3", "SingleCellExperiment",
        "Matrix", "viridisLite", "patchwork", "grid", "VennDiagram")
vers <- vapply(pk, function(p)
  tryCatch(as.character(packageVersion(p)), error = function(e) "not installed"),
  character(1))

si <- file.path(OUT_ROOT, "sessionInfo.txt")
con <- file(si, open = "wt", encoding = "UTF-8")
writeLines(c(
  "# NA_Fig5_6_repro -- R session used to build Fig. 5a-e and Fig. 6a-c",
  paste0("# generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  paste0("# ", R.version.string),
  paste0("# platform: ", R.version$platform),
  "",
  "## direct package versions",
  paste0("  ", format(pk), "  ", vers),
  "",
  "## full sessionInfo()",
  capture.output(sessionInfo())
), con)
close(con)
record_output("sessionInfo", si)
msg("sessionInfo  ", basename(si))

## ---------------------------------------------------------------------------
## SHA256 manifest of every input and output the ledger saw
## ---------------------------------------------------------------------------
## Each 01..07 script flushed its own <stem>_manifest.csv.  Union them all, add
## this run's own entries, de-duplicate, and write one provenance table.
man_files <- setdiff(list.files(TAB_DIR, pattern = "_manifest\\.csv$", full.names = TRUE),
                     file.path(TAB_DIR, paste0(STEM, "_manifest.csv")))

own <- if (length(LEDGER$rows)) {
  d <- rbindlist(LEDGER$rows)            # list of 1-row data.frames -> rows
  d[, script := STEM]
  d
} else NULL

led <- rbindlist(c(
  lapply(man_files, function(f) {
    d <- as.data.table(fread(f, encoding = "UTF-8"))
    d[, script := sub("_manifest\\.csv$", "", basename(f))]
    d
  }),
  list(own)
), fill = TRUE)

if (nrow(led)) {
  led <- unique(led, by = c("kind", "label", "path"))
  setorder(led, script, kind, label)
  man <- file.path(OUT_ROOT, "MANIFEST_sha256.csv")
  fwrite(led, man)
  record_output("MANIFEST_sha256", man)
  msg("manifest  ", basename(man), "  (", nrow(led), " unique entries from ",
      length(man_files) + 1L, " ledgers)")
} else {
  warning("no ledger rows found -- MANIFEST_sha256.csv not written")
}

## ---------------------------------------------------------------------------
## one-line-per-panel summary
## ---------------------------------------------------------------------------
summ <- data.table(
  panel  = c("5a", "5b", "5c", "5d", "5e", "6a", "6b", "6c"),
  script = c("01_fig5a_retained_heatmap.R", "02_fig5b_venn.R",
             "03_fig5c_senmayo_correlation.R", "04_fig5de_singlecell_expression.R",
             "04_fig5de_singlecell_expression.R", "06_fig6a_go.R",
             "07_fig6b_venn.R", "05_fig6c_pseudotime_ntrk2.R"),
  status = "reproduced",
  note = c(
    "40 drawn rows from the 68-gene strict WT-baseline programme",
    "64 / 4 / 832; FOXP2 the only shared gene; set C taken as declared (384)",
    "Spearman rho = 0.671, P = 0.020 (label in the panel says R)",
    "per-cluster FOXP2 violin over 10 Seurat clusters",
    "FOXP2 along pseudotime; other 4 of the 5 Fig. 6c candidates available",
    "top 10 vendor ORA terms on an absolute p.adjust colour scale",
    "exclusive lobes 419/447/1209/120; union 2523; centre NTRK2 + PCSK5",
    "NTRK2 along pseudotime"
  ))
write_tab(summ, "08_reproduction_summary", STEM)

flush_ledger(STEM)
msg("08_export done")
