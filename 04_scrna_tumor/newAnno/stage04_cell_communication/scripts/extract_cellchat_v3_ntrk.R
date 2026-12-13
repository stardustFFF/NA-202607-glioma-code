## stage04 — Port of the V2 "filter to the NTRK / neurotrophin axis" step (Gap #3)
##
## V2 shipped `wisp_analysis/stage04_cell_communication/scripts/04a_filter_ntrk.R`, a
## REPL scratch file that filtered the CellChat result down to the NTRK family and
## concluded, in one line, "ntrk 没有被富集到". That step was never ported into the
## newAnno V3 CellChat pipeline. This script is that port, made explicit.
##
## It is deliberately a *diagnostic* extractor, not a re-run of CellChat: it reports
## what the existing V3 objects do and do not contain for the NT family, so the
## negative can be quoted with its mechanism attached.
##
## Known mechanism (verified in installed CellChat 1.6.1):
##   computeCommunProb() scales `data.signaling` by max(data) and averages each gene
##   over the cells of a group with triMean(). A gene positive in <25% of a group's
##   cells has triMean exactly 0, and the interaction probability is set to 0 as soon
##   as the ligand or receptor pool sums to 0. The V3 objects are built on a 5,000-cell
##   subsample in which Bdnf is positive in ~6% and Ntrk2 in ~1% of cells, so the NT
##   interactions collapse to 0 in every group of every stage and the pathway is then
##   dropped by the netP significance filter.
##
## Inputs : newAnno/stage04_cell_communication/outputs/cellchat/
##            cellchat_result_v3_{ctcl,sc}.rds            (global)
##            cellchat_v3_<stage>_{ctcl,sc}.rds           (per stage)
## Outputs: newAnno/stage04_cell_communication/outputs/cellchat/cellchat_v3_ntrk_extract/
##            ntrk_db_mouse_interactions.csv      NT-family rows of CellChatDB.mouse
##            ntrk_pathway_status.csv             pathway x grouping x stage status
##            ntrk_lr_prob.csv                    nonzero NT LR probabilities (long)
##            ntrk_gene_diagnostic.csv            per gene x group detection + trimean
##            ntrk_summary.csv                    one row per object, headline counts
## Run from the project root:
##   S:\R-4.5.2\bin\Rscript.exe newAnno/stage04_cell_communication/scripts/extract_cellchat_v3_ntrk.R

suppressMessages(library(CellChat))

IN  <- "newAnno/stage04_cell_communication/outputs/cellchat"
OUT <- file.path(IN, "cellchat_v3_ntrk_extract")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

STAGES  <- c("Wildtype", "CIN", "Treat", "Relapse")
NT_GENES <- c("Bdnf", "Ngf", "Ntf3", "Ntf5", "Ntrk1", "Ntrk2", "Ntrk3", "Ngfr", "Sort1", "Slc1a1")

triMean <- function(x) {
  q <- quantile(x, probs = c(0.25, 0.5, 0.75), na.rm = TRUE)
  (q[1] + 2 * q[2] + q[3]) / 4
}

objects <- list()
for (grp in c("ctcl", "sc")) {
  objects[[length(objects) + 1]] <- list(grouping = grp, stage = "all",
    file = sprintf("cellchat_result_v3_%s.rds", grp))
  for (st in STAGES) {
    objects[[length(objects) + 1]] <- list(grouping = grp, stage = st,
      file = sprintf("cellchat_v3_%s_%s.rds", st, grp))
  }
}

## ---------- reference: NT-family interactions in CellChatDB.mouse ----------
db  <- CellChatDB.mouse$interaction
sel <- grepl("Ntrk", db$ligand) | grepl("Ntrk", db$receptor) |
       grepl("Ntrk", db$interaction_name) |
       toupper(db$pathway_name) %in% c("BDNF", "NGF", "NTF3", "NTF5", "NT")
nt  <- db[sel, c("interaction_name", "pathway_name", "ligand", "receptor", "agonist", "antagonist")]
nt  <- nt[order(nt$pathway_name, nt$interaction_name), ]
write.csv(nt, file.path(OUT, "ntrk_db_mouse_interactions.csv"), row.names = FALSE)
cat("NT-family interactions in CellChatDB.mouse:", nrow(nt), "\n")
print(nt[, c("interaction_name", "pathway_name", "ligand", "receptor")], row.names = FALSE)

path_rows <- list(); lr_rows <- list(); gene_rows <- list(); summ_rows <- list()

for (obj in objects) {
  f <- file.path(IN, obj$file)
  if (!file.exists(f)) { cat("[SKIP] missing", obj$file, "\n"); next }
  o <- readRDS(f)
  p   <- o@net$prob
  pv  <- o@net$pval
  src <- dimnames(p)[[1]]; tgt <- dimnames(p)[[2]]; ints <- dimnames(p)[[3]]
  pw  <- o@netP$pathways
  ints_nt <- intersect(nt$interaction_name, ints)
  nz <- if (length(ints_nt)) sapply(ints_nt, function(i) sum(p[, , i] > 0)) else numeric(0)

  cat(sprintf("\n[%s / %s] groups=%d | LR interactions=%d | NT-family in LR set=%d | netP pathways=%d\n",
              obj$grouping, obj$stage, length(src), length(ints), length(ints_nt), length(pw)))
  if (length(ints_nt)) cat("       nonzero (source,target) pairs per NT interaction:",
                           paste(names(nz), nz, sep = ":", collapse = " "), "\n")

  path_of <- function(i) nt$pathway_name[match(i, nt$interaction_name)]

  for (q in sort(unique(c(nt$pathway_name, "NT")))) {
    path_rows[[length(path_rows) + 1]] <- data.frame(
      grouping = obj$grouping, stage = obj$stage, pathway = q,
      in_DB = q %in% unique(db$pathway_name),
      passed_netP = q %in% pw,
      n_nt_interactions_in_LR_set = sum(nt$pathway_name == q & nt$interaction_name %in% ints),
      n_nonzero_probs = if (length(nz)) sum(nz[path_of(names(nz)) == q], na.rm = TRUE) else 0L,
      n_cells_signaling = ncol(o@data.signaling),
      n_genes_signaling = nrow(o@data.signaling),
      stringsAsFactors = FALSE)
  }

  ## per gene x group detection and the CellChat default average (trimean of scaled data)
  d  <- as.matrix(o@data.signaling)
  du <- d / max(d)
  grp <- as.character(o@idents)
  for (g in intersect(NT_GENES, rownames(d))) {
    tm <- tapply(du[g, ], grp, triMean)
    ps <- tapply(d[g, ], grp, function(x) as.numeric(sum(x > 0)))
    pc <- tapply(d[g, ], grp, function(x) round(100 * mean(x > 0), 2))
    for (lvl in names(tm)) {
      if (is.na(tm[lvl])) next
      gene_rows[[length(gene_rows) + 1]] <- data.frame(
        grouping = obj$grouping, stage = obj$stage, gene = g, group = lvl,
        n_cells_group = sum(grp == lvl),
        n_cells_positive = as.numeric(ps[lvl]),
        pct_pos = as.numeric(pc[lvl]),
        trimean_scaled = round(as.numeric(tm[lvl]), 6),
        trimean_is_zero = as.numeric(tm[lvl]) == 0,
        max_data_scaled = round(max(d), 1), stringsAsFactors = FALSE)
    }
  }

  for (i in ints_nt) {
    for (s in src) for (t in tgt) {
      v <- as.numeric(p[s, t, i])[1]
      if (length(v) == 0 || is.na(v) || v == 0) next
      lr_rows[[length(lr_rows) + 1]] <- data.frame(
        grouping = obj$grouping, stage = obj$stage, interaction = i,
        pathway = path_of(i), source = s, target = t, prob = v,
        pval = as.numeric(pv[s, t, i])[1],
        stringsAsFactors = FALSE)
    }
  }

  summ_rows[[length(summ_rows) + 1]] <- data.frame(
    grouping = obj$grouping, stage = obj$stage,
    n_groups = length(src), n_lr_interactions = length(ints),
    n_nt_interactions = length(ints_nt),
    n_nonzero_nt_probs = sum(nz, na.rm = TRUE),
    nt_pathways_passed_netP = paste(intersect(unique(c(nt$pathway_name, "NT")), pw), collapse = ";"),
    n_cells_signaling = ncol(o@data.signaling), stringsAsFactors = FALSE)

  rm(o, d, du); gc(verbose = FALSE)
}

path_df <- do.call(rbind, path_rows)
gene_df <- do.call(rbind, gene_rows)
summ_df <- do.call(rbind, summ_rows)
lr_df <- if (length(lr_rows)) do.call(rbind, lr_rows) else
  data.frame(grouping = character(0), stage = character(0), interaction = character(0),
             pathway = character(0), source = character(0), target = character(0),
             prob = numeric(0), pval = numeric(0))

write.csv(path_df, file.path(OUT, "ntrk_pathway_status.csv"), row.names = FALSE)
write.csv(gene_df, file.path(OUT, "ntrk_gene_diagnostic.csv"), row.names = FALSE)
write.csv(summ_df, file.path(OUT, "ntrk_summary.csv"), row.names = FALSE)
write.csv(lr_df,   file.path(OUT, "ntrk_lr_prob.csv"), row.names = FALSE)

cat("\n=== per-object summary ===\n"); print(summ_df, row.names = FALSE)
cat("\n=== nonzero NT LR probabilities:", nrow(lr_df), "rows ===\n")
if (nrow(lr_df)) print(head(lr_df[order(-lr_df$prob), ], 20), row.names = FALSE)
cat("\n=== why they are zero: Bdnf / Ntrk2 / Ntrk3 detection (ctcl, all stages) ===\n")
sel_g <- gene_df$grouping == "ctcl" & gene_df$gene %in% c("Bdnf", "Ntrk2", "Ntrk3")
agg <- aggregate(cbind(n_cells_positive, pct_pos, trimean_scaled) ~ gene + stage,
                 data = gene_df[sel_g, ], FUN = function(x) round(mean(x), 3))
print(agg[order(agg$gene, agg$stage), ], row.names = FALSE)
cat("\n=== DONE ===\n")
