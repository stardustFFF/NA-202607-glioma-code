#!/usr/bin/env Rscript
# 03_regulons_rcistarget.R -- SCENIC step 2: cisTarget motif enrichment -> regulons.
#
# For every TF in the GRNBoost2 network, the top `--max-targets` targets (ranked by
# GRNBoost2 importance, restricted to genes present in the cisTarget ranking DB)
# form one gene set.  RcisTarget::cisTarget() then asks, for each set, which motif
# collection is significantly enriched in the ranking of those genes, and returns
# the leading-edge genes per significant motif.  Regulons are built from the
# *annotated* TF of each significant motif (high-confidence categories only:
# directAnnotation + inferredBy_Orthology), exactly as pySCENIC does -- a gene set
# named after TF X can therefore contribute genes to the regulon of the TF that
# the motif is actually annotated to.
#
# Why a cap on the number of targets per set
# ------------------------------------------
# The merged GRNBoost2 network is dense (every TF was a predictor for every
# target), so an uncapped gene set would carry a large fraction of the
# transcriptome and the recovery AUC would be uninformative.  The cap keeps each
# gene set in the range where motif recovery carries signal, mirroring the R
# SCENIC design (modules built from the top-ranked targets of each TF).  It is a
# reported, result-changing parameter.
#
# The work is sharded by TF (`--shard i --n-shards N`) so several R processes can
# run in parallel; each shard writes its own raw table and `--merge-only`
# combines them, so an interrupted run resumes.
#
# Input : newAnno/stage08_grn/outputs/grn/adjacencies.tsv
#         newAnno/stage08_grn/ref/cistarget/mm10__refseq-r80__10kb_up_and_down_tss.mc9nr.genes_vs_motifs.rankings.feather
# Output: newAnno/stage08_grn/outputs/regulons/regulons_raw_shard<i>of<N>.tsv
#         newAnno/stage08_grn/outputs/regulons/motif_enrichment.tsv   significant motifs (all shards)
#         newAnno/stage08_grn/outputs/regulons/regulons.tsv           TF, target, n_motifs, max_NES
#         newAnno/stage08_grn/outputs/regulons/regulons_summary.tsv
#         newAnno/stage08_grn/outputs/regulons/regulon_run_meta.json
#
# Run from the project root.  Usage:
#   S:\R-4.5.2\bin\Rscript.exe newAnno/stage08_grn/scripts/03_regulons_rcistarget.R \
#       --shard 1 --n-shards 4 --n-cores 4
#   S:\R-4.5.2\bin\Rscript.exe newAnno/stage08_grn/scripts/03_regulons_rcistarget.R --merge-only

suppressPackageStartupMessages({
  library(RcisTarget)
  library(data.table)
  library(BiocParallel)
})

if (!dir.exists("newAnno")) stop("run this script from the project root (newAnno/ not found)")
OUT_DIR <- "newAnno/stage08_grn/outputs/regulons"

# ------------------------------------------------------------------ arguments --
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default) {
  i <- match(flag, args)
  if (is.na(i)) return(default)
  if (i == length(args)) stop("missing value for ", flag)
  args[i + 1]
}
has_flag <- function(flag) flag %in% args

ADJ         <- get_arg("--adj", "newAnno/stage08_grn/outputs/grn/adjacencies.tsv")
RANKINGS    <- get_arg("--rankings",
                       "newAnno/stage08_grn/ref/cistarget/mm10__refseq-r80__10kb_up_and_down_tss.mc9nr.genes_vs_motifs.rankings.feather")
OUT_DIR     <- get_arg("--out-dir", OUT_DIR)
MAX_TARGETS <- as.integer(get_arg("--max-targets", "100"))
N_SHARDS    <- as.integer(get_arg("--n-shards", "1"))
SHARD       <- as.integer(get_arg("--shard", "1"))
N_CORES     <- as.integer(get_arg("--n-cores", "4"))
NES_THR     <- as.numeric(get_arg("--nes", "3"))
AUC_FRAC    <- as.numeric(get_arg("--auc-frac", "0.05"))
GERN_RANK   <- as.integer(get_arg("--gene-ern-max-rank", "5000"))
MIN_GENES   <- as.integer(get_arg("--min-genes", "10"))
MAX_TFS     <- as.integer(get_arg("--max-tfs", "0"))     # smoke tests
MERGE_ONLY  <- has_flag("--merge-only")

raw_file <- function(i) file.path(OUT_DIR, sprintf("regulons_raw_shard%02dof%02d.tsv", i, N_SHARDS))

# RcisTarget::addMotifAnnotation() calls BiocParallel::bplapply() without an explicit
# BPPARAM, so the backend is the *registered* default -- SnowParam (SOCK) on Windows.
# Building a socket cluster is pure overhead for a single-core shard, and because every
# concurrently launched shard picks a random port, collisions killed 5 of 12 shards with
# "port ... cannot be opened" on the first full run (2026-09-30).  A serial backend
# removes both problems.  nCores > 1 is kept for completeness but was measured to be
# slower here (each socket worker receives its own copy of the ~1 GB ranking database).
if (N_CORES <= 1) {
  BiocParallel::register(BiocParallel::SerialParam(progressbar = FALSE), default = TRUE)
} else {
  BiocParallel::register(BiocParallel::SnowParam(workers = N_CORES, type = "SOCK",
                                                 progressbar = FALSE), default = TRUE)
}

cat("=== 03_regulons_rcistarget.R\n")
cat("adj          :", ADJ, "\n")
cat("rankings     :", RANKINGS, "\n")
cat(sprintf("shard        : %d/%d   cores: %d   max-targets: %d   NES >= %.2f\n",
            SHARD, N_SHARDS, N_CORES, MAX_TARGETS, NES_THR))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# -------------------------------------------------------------- gene sets -----
build_gene_sets <- function(adj_path, db_genes) {
  adj <- fread(adj_path, sep = "\t", select = c("TF", "target", "importance"),
               showProgress = FALSE)
  adj <- adj[target %in% db_genes]
  setorder(adj, TF, -importance)
  keep <- adj[, .I[seq_len(min(.N, MAX_TARGETS))], by = TF]$V1
  adj <- adj[keep]
  genes <- split(adj$target, adj$TF)
  cat(sprintf("gene sets: %d TFs, median %.0f genes/set (cap %d)\n",
              length(genes), median(lengths(genes)), MAX_TARGETS))
  genes
}

# ------------------------------------------------------- regulon assembly -----
# "Fos (inferredBy_Orthology). Atf3 (directAnnotation). " -> c("Fos", "Atf3")
parse_tfs <- function(x) {
  if (is.na(x) || !nzchar(x)) return(character(0))
  hit <- regmatches(x, gregexpr("([^ ()]+) \\(([A-Za-z_]+)\\)", x))[[1]]
  sub(" \\(.*$", "", hit)
}

# enrichedGenes is "A;B;C" as character, but may come back as a list column
parse_genes <- function(x) {
  if (is.list(x)) x <- x[[1]]
  if (is.null(x) || length(x) == 0 || is.na(x[1]) || !nzchar(x[1])) return(character(0))
  g <- strsplit(x, ";", fixed = TRUE)[[1]]
  g[nzchar(g)]
}

merge_regulons <- function() {
  files <- list.files(OUT_DIR, pattern = "^regulons_raw_shard[0-9]+of[0-9]+\\.tsv$",
                      full.names = TRUE)
  if (!length(files)) stop("no shard outputs in ", OUT_DIR)
  cat(sprintf("merging %d shard file(s)\n", length(files)))
  raw <- rbindlist(lapply(files, fread, sep = "\t"), fill = TRUE)
  raw <- raw[NES >= NES_THR]
  cat(sprintf("significant motif rows: %d (NES >= %.2f) over %d gene sets\n",
              nrow(raw), NES_THR, uniqueN(raw$geneSet)))

  # leading edge of every significant motif, attributed to each annotated TF
  long <- raw[, .(geneSet, motif, NES, enrichedGenes, TF_highConf)]
  long <- long[, {
    g <- parse_genes(enrichedGenes)
    t <- parse_tfs(TF_highConf)
    if (!length(g) || !length(t)) data.table(TF = character(0), gene = character(0))
    else CJ(TF = t, gene = g)
  }, by = .(geneSet, motif, NES)]
  long <- long[nzchar(TF) & !is.na(gene)]
  long <- long[, .(n_motifs = uniqueN(motif), max_NES = max(NES)),
               by = .(TF, target = gene)]

  # every TF is part of its own regulon (SCENIC convention, cf. R SCENIC addTF)
  tf_panel <- unique(fread(ADJ, sep = "\t", select = "TF")$TF)
  self <- data.table(TF = tf_panel, target = tf_panel,
                     n_motifs = 0L, max_NES = NA_real_)
  long <- rbind(long, self[!self[, paste0(TF, "\r", target)] %in%
                             long[, paste0(TF, "\r", target)]], fill = TRUE)

  sizes <- long[, .(n_targets = .N), by = TF]
  dropped <- sizes[n_targets < MIN_GENES]
  long <- long[TF %in% sizes[n_targets >= MIN_GENES]$TF]
  setorder(long, TF, -n_motifs, -max_NES, target)
  long[, tf_in_panel := TF %in% tf_panel]

  summ <- long[, .(n_targets = .N,
                   n_targets_with_motif = sum(n_motifs > 0),
                   sum_motif_support = sum(n_motifs),
                   max_NES = suppressWarnings(max(max_NES, na.rm = TRUE))),
               by = TF]
  summ[is.infinite(max_NES), max_NES := NA_real_]
  summ[, tf_in_panel := TF %in% tf_panel]
  setorder(summ, -n_targets)

  fwrite(raw,  file.path(OUT_DIR, "motif_enrichment.tsv"), sep = "\t")
  fwrite(long, file.path(OUT_DIR, "regulons.tsv"), sep = "\t")
  fwrite(summ, file.path(OUT_DIR, "regulons_summary.tsv"), sep = "\t")

  # `--n-cores` at merge time is not the shards' value; read the real one from the
  # per-shard timing tables so the provenance record is not misleading.
  tf_files <- list.files(OUT_DIR, pattern = "^shard[0-9]+_timing\\.tsv$", full.names = TRUE)
  shard_cores <- if (length(tf_files)) {
    unique(unlist(lapply(tf_files, function(f) fread(f, sep = "\t")$n_cores)))
  } else NA_integer_

  meta <- list(
    step = "cisTarget (RcisTarget 1.29.0) -> regulons",
    adjacency = ADJ,
    rankings = RANKINGS,
    rankings_org = "mm10 mc9nr gene-based (10kb up/down TSS)",
    motif_annot = "RcisTarget::motifAnnotations_mgi_v9 (package data), high-confidence categories only",
    gene_sets = sprintf("top %d targets per TF by GRNBoost2 importance (DB genes only)", MAX_TARGETS),
    nes_threshold = NES_THR, auc_max_rank_frac = AUC_FRAC,
    gene_ern_max_rank = GERN_RANK, min_genes = MIN_GENES,
    n_shards = N_SHARDS, n_cores_per_shard = shard_cores,
    n_tfs_in_network = length(tf_panel),
    n_tfs_dropped_small = nrow(dropped),
    n_regulons = nrow(summ),
    n_regulons_for_panel_tfs = sum(summ$tf_in_panel),
    median_regulon_size = as.numeric(median(summ$n_targets)),
    total_tf_target_edges = nrow(long),
    n_significant_motif_rows = nrow(raw),
    shard_files = basename(files),
    generated = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
  jsonlite::write_json(meta, file.path(OUT_DIR, "regulon_run_meta.json"),
                       pretty = TRUE, auto_unbox = TRUE)
  cat(sprintf("regulons: %d (%d for panel TFs), median size %.0f genes, %d TF-target edges\n",
              meta$n_regulons, meta$n_regulons_for_panel_tfs,
              meta$median_regulon_size, meta$total_tf_target_edges))
  cat(sprintf("regulons with < %d genes dropped: %d\n", MIN_GENES, nrow(dropped)))
  invisible(NULL)
}

# ---------------------------------------------------------------- main --------
if (MERGE_ONLY) {
  merge_regulons()
  cat("\n03 (merge) done\n")
  quit(save = "no", status = 0)
}

rankings <- importRankings(RANKINGS)
db_genes <- colnames(rankings)
auc_max_rank <- round(AUC_FRAC * length(db_genes))
cat(sprintf("ranking DB: %d motifs x %d genes; aucMaxRank = %d\n",
            nrow(rankings), length(db_genes), auc_max_rank))

genesets_all <- build_gene_sets(ADJ, db_genes)
if (MAX_TFS > 0) genesets_all <- genesets_all[seq_len(min(MAX_TFS, length(genesets_all)))]
idx <- split(seq_along(genesets_all), (seq_along(genesets_all) - 1L) %% N_SHARDS + 1L)
if (SHARD > length(idx)) stop("shard ", SHARD, " of ", N_SHARDS, " has no gene sets")
geneSets <- genesets_all[idx[[SHARD]]]
cat(sprintf("shard %d/%d: %d gene sets\n", SHARD, N_SHARDS, length(geneSets)))

# motif annotations: dataset `motifAnnotations_mgi_v9` holds the table matching the
# v9 (mc9nr) motif collection used here; the unsuffixed `motifAnnotations*` names
# either do not load or belong to the older collection.
e1 <- new.env()
data("motifAnnotations_mgi_v9", package = "RcisTarget", envir = e1)
motifAnnot <- get("motifAnnotations_mgi_v9", envir = e1)
cat(sprintf("motif annotations (mgi): %d rows, %d motifs, %d TFs\n",
            nrow(motifAnnot), uniqueN(motifAnnot$motif), uniqueN(motifAnnot$TF)))

t0 <- Sys.time()
res <- cisTarget(geneSets, rankings, motifAnnot = motifAnnot,
                 nesThreshold = NES_THR, aucMaxRank = auc_max_rank,
                 geneErnMethod = "aprox", geneErnMaxRank = GERN_RANK,
                 nCores = N_CORES, verbose = FALSE)
el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
cat(sprintf("cisTarget: %d sets in %.1f s (%.2f s/set, %d cores)\n",
            length(geneSets), el, el / length(geneSets), N_CORES))
fwrite(as.data.table(res), raw_file(SHARD), sep = "\t")
cat("written ->", raw_file(SHARD), "\n")

fwrite(data.table(
  shard = SHARD, n_shards = N_SHARDS, n_gene_sets = length(geneSets),
  seconds = round(el, 1), sec_per_set = round(el / length(geneSets), 3),
  n_cores = N_CORES, max_targets = MAX_TARGETS, auc_max_rank = auc_max_rank,
  n_significant_rows = nrow(res),
  db_motifs = nrow(rankings), db_genes = length(db_genes),
  r_version = R.version.string, rcistarget = as.character(packageVersion("RcisTarget")),
  generated = format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  file.path(OUT_DIR, sprintf("shard%02d_timing.tsv", SHARD)), sep = "\t")
cat("\n03 done\n")
