# 独立分析 v2（2026-08-28）：fgsea 独立 GSEA —— 正态得分排序版
# ===========================================================================
# 背景与 v1 差异：
#   v1（gsea_independent_v1_fgsea.R）直接用 MWU z 排序。fgsea 内部预处理为
#   sort(z, decreasing) 后取 |z|^gseaParam，导致权重呈"V 形"（两端极大、中间
#   小，|z| 最大达 ~108）。在该权重下，置换零分布在多个 (cluster, size) 组合
#   完全单侧化（实证：SC3 size-89 的 2000 次置换 ES 全部为负；SC13 size-129
#   近全部为正），fgsea 自身发出 "unbalanced gene-level statistic values"
#   警告并将 pval/padj/NES 置 NA。v1 的 95 行 NA 与 999 行 p=1/(nperm+1) 下限
#   均源于该退化零分布，统计上不可用（v1 文件保留仅作失败记录）。
#   v2：排序统计量改为 rank-based 正态得分 ns = qnorm(rank(z)/(n+1))
#   （van der Waerden scores，单调保序、压缩极端尾部、|ns| <= ~4.2）。实证：
#   所有 (cluster, size) 组合的置换零分布恢复对称（n<0 ~ n>0 ~ 50%），
#   置换检验有效，无 NA。
# 引擎：R fgsea 1.36.2（fgsea() 传入 nperm 时实际执行 fgseaSimple 普通置换
#       引擎；与归档 gseapy prerank 引擎不同，独立计算）
# 参数：minSize=5, maxSize=500, nperm=10000, set.seed(2026), SerialParam
# 基因集：Enrichr mouse GMT（GOBP 4,461 / KEGG 300 / Reactome 1,619；注释数据，
#       与 v4 归档共用同一输入文件，但结果完全独立计算）
# 输入：results/tables/dge_independent_v1/ranked 的 cluster_SC{0..15}_ranked_z.tsv
#       （DGE 仍是 v1：自实现 MWU z，17,434 基因全基因组无过滤）
# 输出：results/tables/gsea_independent_v2/{GOBP,KEGG,Reactome}/cluster_SC{0..15}_fgsea_{DB}.csv
#       results/tables/gsea_independent_v2/gsea_independent_v2_all_results.csv
#       results/tables/gsea_independent_v2/versions_independent_v2.csv
suppressPackageStartupMessages({
  library(fgsea); library(data.table); library(BiocParallel)
})

base     <- "D:/wisp-sci/ScMice/newAnno"
gmt_dir  <- file.path(base, "stage06_malignant_subcluster/outputs/enrichment_v2/_mouse_gmt")
rank_dir <- file.path(base, "results/tables/gsea_independent_v1/ranked")
out_dir  <- file.path(base, "results/tables/gsea_independent_v2")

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
  # 正态得分变换（关键修复，见文件头注释）
  ns <- qnorm(rank(rk$z, ties.method = "average") / (nrow(rk) + 1))
  stats <- setNames(ns, rk$gene)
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
fwrite(big, file.path(out_dir, "gsea_independent_v2_all_results.csv"))

ver <- data.frame(
  R = R.version.string,
  fgsea = as.character(packageVersion("fgsea")),
  data.table = as.character(packageVersion("data.table")),
  BiocParallel = as.character(packageVersion("BiocParallel")),
  rank_transform = "qnorm(rank(z, ties='average')/(n+1))",
  nperm = 10000,
  seed = 2026
)
fwrite(ver, file.path(out_dir, "versions_independent_v2.csv"))
cat("DONE total rows:", nrow(big), "\n")
