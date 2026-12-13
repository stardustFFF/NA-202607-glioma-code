# Probe: can the cell-line (All251 / U251) monocle3 cell_data_set written by
# R:/smzy_cell_scRNA/scripts/res0.6/res0.6_monocle3_wisp.R be reloaded here?
# Determines whether fig6c can be re-rendered with monocle3's own plotter
# (maximum fidelity to the reference panel) or must be rebuilt in ggplot2.
suppressPackageStartupMessages({
  library(monocle3)
  library(Matrix)
})

d <- "R:/smzy_cell_scRNA/outputs/res0.6/monocle3_wisp/04_data/monocle3_cds"
cat("dir exists:", dir.exists(d), "\n")
cat("files:", paste(list.files(d), collapse = ", "), "\n")
print(file.info(list.files(d, full.names = TRUE))[, c("size", "mtime")])

t0 <- Sys.time()
cds <- load_monocle_objects(directory_path = d)
cat("load_secs:", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "\n")
cat("class:", paste(class(cds), collapse = ", "), "\n")
cat("dim:", paste(dim(cds), collapse = " x "), "\n")
cat("assays:", paste(names(assays(cds)), collapse = ", "), "\n")
cat("colData cols:", paste(colnames(colData(cds)), collapse = ", "), "\n")

pt <- pseudotime(cds)
cat("pseudotime range:", paste(round(range(pt, na.rm = TRUE), 2), collapse = " .. "), "\n")
cat("n NA pseudotime:", sum(is.na(pt)), "\n")

g <- c("FOXP2", "NTRK2", "CDKN1A", "MKI67", "SERPINE1", "BDNF")
cat("gene present:\n")
print(setNames(g %in% rownames(cds), g))

cat("\nexprs(cds) summary for NTRK2:\n")
e <- exprs(cds)[g[g %in% rownames(cds)], , drop = FALSE]
print(summary(as.numeric(e["NTRK2", ])))
cat("NTRK2 positive cells:", sum(e["NTRK2", ] > 0), "/", ncol(cds), "\n")
cat("NTRK2 max:", max(e["NTRK2", ]), "\n")

cat("\ncounts(cds) summary for NTRK2:\n")
cc <- counts(cds)["NTRK2", ]
print(summary(as.numeric(cc)))
cat("counts NTRK2 positive:", sum(cc > 0), "\n")

cat("\ntime table:\n"); print(table(colData(cds)$time))
cat("\nclusters:\n"); print(table(clusters(cds)))
cat("done\n")
