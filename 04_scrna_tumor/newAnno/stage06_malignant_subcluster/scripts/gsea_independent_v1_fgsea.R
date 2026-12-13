# 独立分析（2026-08-28）：fgsea 独立 GSEA（不复现/不验证归档 v4 输出）
# ===========================================================================
# 引擎：R fgsea 1.36.2（adaptive multilevel splitting；与归档 gseapy prerank
#       permutation 引擎不同）。排序输入来自 dge_independent_v1.py 的自实现
#       Mann-Whitney z（全基因组，无过滤）。
# 参数：minSize=5, maxSize=500, nperm=10000（nperm 提高以解析 fgsea 尾部 NA；
#       归档 v4 用 1000，独立分析取 10000 更严格），set.seed(2026)
# 基因集：Enrichr mouse GMT（GOBP 4,461 / KEGG 300 / Reactome 1,619；注释数据，
#       与 v4 归档共用同一输入文件，但结果完全独立计算）
# 输出：results/tables/gsea_independent_v1/{GOBP,KEGG,Reactome}/cluster_SC{0..15}_fgsea_{DB}.csv
#       results/tables/gsea_independent_v1/gsea_independent_v1_all_results.csv
suppressPackageStartupMessages({
  library(fgsea); library(data.table); library(BiocParallel)
})

base     <- "D:/wisp-sci/ScMice/newAnno"
gmt_dir  <- file.path(base, "stage06_malignant_subcluster/outputs/enrichment_v2/_mouse_gmt")
rank_dir <- file.path(base, "results/tables/gsea_independent_v1/ranked")
out_dir  <- file.path(base, "results/tables/gsea_independent_v1")

dbs <- c(GOBP    = "mouse_GO_Biological_Process_2023.gmt",
         KEGG    = "mouse_KEGG_2019_Mouse.gmt",
         Reactome= "mouse_Reactome_2022.gmt")

# Enrichr GMT：第 1 列 term 名，第 2 列起为基因（无 description 列，已核实）
read_gmt <- function(path) {
  lines <- readLines(path, warn = FALSE)
  str   <- strsplit(lines, "\t", fixed = TRUE)
  nms   <- vapply(str, function(x) x[1], character(1))
  genes <- lapply(str, function(x) unique(toupper(x[-1])))
  names(genes) <- nms
  genes
}

clusters <- sprintf("SC%d", 0:15)
set.seed(2026)
all_res <- list()

for (sc in clusters) {
  rk <- fread(file.path(rank_dir, paste0("cluster_", sc, "_ranked_z.tsv")), header = TRUE)
  stats <- setNames(rk$z, rk$gene)
  for (db in names(dbs)) {
    pathways <- read_gmt(file.path(gmt_dir, dbs[[db]]))
    res <- fgsea(pathways = pathways, stats = stats,
                 minSize = 5, maxSize = 500, nperm = 10000,
                 BPPARAM = SerialParam())
    dt <- as.data.table(res)[, .(pathway, pval, padj, ES, NES, size,
                                 leadingEdge = vapply(leadingEdge, paste, "", collapse = ","))]
    dt[, cluster := sc][, db := db]
    dir.create(file.path(out_dir, db), showWarnings = FALSE, recursive = TRUE)
    fwrite(dt, file.path(out_dir, db, paste0("cluster_", sc, "_fgsea_", db, ".csv")))
    all_res[[length(all_res) + 1]] <- dt
    cat(sprintf("%s %-8s %d sets\n", sc, db, nrow(dt))); flush.console()
  }
}
big <- rbindlist(all_res)
fwrite(big, file.path(out_dir, "gsea_independent_v1_all_results.csv"))

ver <- data.frame(
  R = R.version.string,
  fgsea = as.character(packageVersion("fgsea")),
  data.table = as.character(packageVersion("data.table")),
  BiocParallel = as.character(packageVersion("BiocParallel"))
)
fwrite(ver, file.path(out_dir, "versions_independent_v1.csv"))
cat("DONE total rows:", nrow(big), "\n")
