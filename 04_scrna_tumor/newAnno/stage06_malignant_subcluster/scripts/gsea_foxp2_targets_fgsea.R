# 独立分析：FOXP2 靶基因集 GSEA（2026-08-28）
# ===========================================================================
# 背景：用户「继续通过靶基因找 FOXP2 的内容」——即不做 FOXP2 自身表达，
#       而是用 FOXP2 作为转录因子的 ChIP-seq / OE 扰动靶基因集做 GSEA，
#       看这些靶基因程序沿 16 个恶性亚群（尤其 SC8 outflow）的富集方向。
# 引擎：与 v2 相同 —— R fgsea 1.36.2 普通置换（fgsea() 传 nperm -> fgseaSimple），
#       排序统计量为 van der Waerden 正态得分 ns = qnorm(rank(z)/(n+1))，
#       nperm=10000, set.seed(2026), minSize=5, SerialParam。
# 与 v2 唯一差异：maxSize=2000（v2 为 500）——FOXP2 靶基因集天然较大
#       （NEURO2A ChIP 集 1164 基因），放宽上限避免核心集被滤除。
# 基因集：results/tables/foxp2_targets/FOXP2_targets_mouse.gmt（9 集，
#       mouse UPPER 符号：ChEA NEURO2A-MOUSE ChIP 直接可用；human 集
#       ENCODE/PFSK1/SK-N-MC/SHSY5Y OE/TRRUST/Oswald-80 经 MGI HomoloGene
#       报告 HOM_MouseHumanSequence.rpt 映射到 mouse 同源符号）。
# 输入：results/tables/gsea_independent_v1/ranked 的 cluster_SC{0..15}_ranked_z.tsv
# 输出：results/tables/gsea_independent_v2/foxp2_targets/cluster_SC{0..15}_fgsea_foxp2.csv
#       results/tables/gsea_independent_v2/foxp2_targets/foxp2_targets_all_results.csv
#       results/tables/gsea_independent_v2/foxp2_targets/versions_foxp2_targets.csv
suppressPackageStartupMessages({
  library(fgsea); library(data.table); library(BiocParallel)
})

base     <- "D:/wisp-sci/ScMice/newAnno"
gmt_file <- file.path(base, "results/tables/foxp2_targets/FOXP2_targets_mouse.gmt")
rank_dir <- file.path(base, "results/tables/gsea_independent_v1/ranked")
out_dir  <- file.path(base, "results/tables/gsea_independent_v2/foxp2_targets")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

read_gmt <- function(path) {
  lines <- readLines(path, warn = FALSE)
  str   <- strsplit(lines, "\t", fixed = TRUE)
  nms   <- vapply(str, function(x) x[1], character(1))
  genes <- lapply(str, function(x) unique(toupper(x[-1])))
  names(genes) <- nms
  genes
}
pathways <- read_gmt(gmt_file)
cat("FOXP2 target sets:", length(pathways), "\n")
for (nm in names(pathways)) cat("  ", nm, "size:", length(pathways[[nm]]), "\n")

clusters <- sprintf("SC%d", 0:15)
set.seed(2026)
all_res <- list()

for (sc in clusters) {
  rk <- fread(file.path(rank_dir, paste0("cluster_", sc, "_ranked_z.tsv")), header = TRUE)
  ns <- qnorm(rank(rk$z, ties.method = "average") / (nrow(rk) + 1))
  stats <- setNames(ns, rk$gene)
  res <- fgsea(pathways = pathways, stats = stats,
               minSize = 5, maxSize = 2000, nperm = 10000,
               BPPARAM = SerialParam())
  dt <- as.data.table(res)[, .(pathway, pval, padj, ES, NES, size,
                               leadingEdge = vapply(leadingEdge, paste, "", collapse = ","))]
  dt[, cluster := sc][, db := "FOXP2_targets"]
  fwrite(dt, file.path(out_dir, paste0("cluster_", sc, "_fgsea_foxp2.csv")))
  all_res[[length(all_res) + 1]] <- dt
  cat(sprintf("%s: %d sets, NA pval/padj/NES: %d/%d/%d\n", sc, nrow(dt),
              sum(is.na(dt$pval)), sum(is.na(dt$padj)), sum(is.na(dt$NES)))); flush.console()
}
big <- rbindlist(all_res)
fwrite(big, file.path(out_dir, "foxp2_targets_all_results.csv"))

ver <- data.frame(
  R = R.version.string,
  fgsea = as.character(packageVersion("fgsea")),
  rank_transform = "qnorm(rank(z, ties='average')/(n+1))",
  nperm = 10000, seed = 2026, minSize = 5, maxSize = 2000,
  note = "maxSize=2000 differs from v2 (500): FOXP2 target sets are large (ChIP sets ~1000+ genes)"
)
fwrite(ver, file.path(out_dir, "versions_foxp2_targets.csv"))
cat("DONE total rows:", nrow(big), "\n")
