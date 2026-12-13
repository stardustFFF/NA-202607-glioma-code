#!/usr/bin/env Rscript
# 03_fig5b_venn_3set_reading.R
#
# 目的
#   stage09 的 01_foxp2_intersection_genes.py 只把 fig5b 记为 2 个集合
#   (U251 retained 68 x IDHwt-GB-Sene DEGs 836)。高分辨率回读参考图后确认:
#   该 Venn 实际是 3 个集合, 第三个是 "Nervous System Development n=384",
#   而 FOXP2 位于三集合中心区 (即 A∩B∩C 的唯一成员)。
#   本脚本把参考图读数固定成表, 并在本地可复现资源上检验第三集合的来源。
#
# 输入 (只读)
#   参考图 (人工读数, 见 deck_reading 段; 原图 F:/华为云盘/汇报/组图/20260915/figure5 F2  0930-01.jpg)
#   R:/BulkSeq/outputs/senescence/251_4stage_gene_trace_v3_WT0/tables/07_WT_based_retained_trace_strict_genes.csv
#   R:/BulkSeq/outputs/senescence/251_4stage_gene_trace_v3_WT0_tissue_priority_final/tables/08_tissue_deg_standardized.csv
#   newAnno/results/tables/foxp2_human_pathways/raw/*.gmt            (本地 Enrichr 人类库)
#   msigdbr 26.1.0                                                   (MSigDB 人类全集)
#
# 输出
#   newAnno/results/tables/foxp2_intersection_v1/fig5b_venn_3set_deck_reading_v1.csv
#   newAnno/results/tables/foxp2_intersection_v1/fig5b_candidateC_named_v1.csv
#   newAnno/results/tables/foxp2_intersection_v1/fig5b_candidateC_signature_matches_v1.csv
#
# 运行
#   Rscript newAnno/stage09_foxp2/scripts/04_fig5b_venn_3set_reading.R   (项目根目录)

suppressMessages(library(msigdbr))

OUT <- "newAnno/results/tables/foxp2_intersection_v1"
RET_FILE <- "R:/BulkSeq/outputs/senescence/251_4stage_gene_trace_v3_WT0/tables/07_WT_based_retained_trace_strict_genes.csv"
DEG_FILE <- "R:/BulkSeq/outputs/senescence/251_4stage_gene_trace_v3_WT0_tissue_priority_final/tables/08_tissue_deg_standardized.csv"
GMT_DIR <- "newAnno/results/tables/foxp2_human_pathways/raw"

# ---- 1. 参考图读数 (ground truth) -----------------------------------------
# 集合: A = Retained genes n=68 (蓝), B = IDHwt-GB-Sene DEGs n=836 (橙),
#       C = Nervous System Development n=384 (紫); 分母 = |A∪B∪C| = 1251
deck <- data.frame(
  region = c("A_only", "A_and_B_only", "B_only", "A_and_C_only", "B_and_C_only", "C_only", "A_B_C"),
  region_cn = c("仅 retained", "retained ∩ DEGs", "仅 DEGs", "retained ∩ NSD",
                "DEGs ∩ NSD", "仅 NSD", "三集合交集"),
  label_in_figure = c("61 (4.9%)", "3 (0.2%)", "803 (64.2%)", "3 (0.2%)", "29 (2.3%)",
                      "351 (28.1%)", "FOXP2 (红色, 未标数)"),
  n = c(61, 3, 803, 3, 29, 351, 1),
  pct_in_figure = c(4.9, 0.2, 64.2, 0.2, 2.3, 28.1, NA),
  stringsAsFactors = FALSE)
# 一致性: 每个集合的 n= 与其分区之和必须吻合 (这是判定中心区=1 的唯一解)
stopifnot(61 + 3 + 3 + 1 == 68, 3 + 803 + 29 + 1 == 836, 3 + 29 + 351 + 1 == 384)

deck$pct_recomputed_union1251 <- round(100 * deck$n / 1251, 2)
deck$set_size_check <- c("|A|=61+3+3+1=68", "|A∩B|=3+1=4", "|B|=3+803+29+1=836",
                         "|A∩C|=3+1=4", "|B∩C|=29+1=30", "|C|=3+29+351+1=384",
                         "A∩B∩C={FOXP2}")
write.csv(deck, file.path(OUT, "fig5b_venn_3set_deck_reading_v1.csv"), row.names = FALSE)

# ---- 2. 本地重建 A 与 B ----------------------------------------------------
A <- toupper(unique(read.csv(RET_FILE, stringsAsFactors = FALSE)$gene_symbol))
Bd <- read.csv(DEG_FILE, stringsAsFactors = FALSE)
Bd <- Bd[is.finite(Bd$tissue_pvalue), ]
B <- toupper(unique(Bd$gene_symbol[order(Bd$tissue_pvalue)][seq_len(836)]))
AB <- sort(intersect(A, B))
cat("A =", length(A), " B =", length(B), " A∩B =", length(AB), ":", paste(AB, collapse = ", "), "\n")

# ---- 3. 候选第三集合池: MSigDB 人类全集 + 本地 Enrichr 人类库 --------------
pool <- list()
d <- msigdbr(species = "Homo sapiens")
for (nm in unique(d$gs_name)) pool[[nm]] <- unique(d$gene_symbol[d$gs_name == nm])
for (f in list.files(GMT_DIR, pattern = "\\.gmt$", full.names = TRUE)) {
  for (ln in readLines(f, warn = FALSE)) {
    p <- strsplit(ln, "\t", fixed = TRUE)[[1]]
    if (length(p) >= 3) pool[[paste0(basename(f), ":", p[1])]] <- unique(toupper(p[-(1:2)]))
  }
}
cat("candidate pool:", length(pool), "sets\n")

sig <- t(vapply(pool, function(g) {
  c(n = length(g), n_A = length(intersect(A, g)), n_B = length(intersect(B, g)),
    n_ABC = length(intersect(intersect(A, B), g)),
    n_C_only = length(setdiff(g, union(A, B))), foxp2 = as.integer("FOXP2" %in% g))
}, numeric(6)))
sig <- as.data.frame(sig)
sig$set <- rownames(sig)
sig$database <- ifelse(grepl("\\.gmt:", sig$set), sub("\\.gmt:.*", ".gmt", sig$set), "MSigDB")

# 3a. 具名候选 (名字含 nervous system development / neuron development)
named <- sig[grepl("Nervous System Development|NEURON_DEVELOPMENT|CENTRAL_NERVOUS_SYSTEM_DEVELOPMENT",
                   sig$set, ignore.case = TRUE), ]
named <- named[order(-named$n), c("set", "database", "n", "n_A", "n_B", "n_ABC", "n_C_only", "foxp2")]
named$deck_expected <- "n=384, n_A=4, n_B=30, n_ABC=1"
write.csv(named, file.path(OUT, "fig5b_candidateC_named_v1.csv"), row.names = FALSE)

# 3b. 全池签名匹配: 参考图要求 (|A∩C|, |B∩C|, |A∩B∩C|) = (4, 30, 1) 且含 FOXP2
hit <- sig[sig$n_A == 4 & sig$n_B == 30 & sig$n_ABC == 1 & sig$foxp2 == 1,
           c("set", "database", "n", "n_A", "n_B", "n_ABC", "n_C_only")]
write.csv(hit, file.path(OUT, "fig5b_candidateC_signature_matches_v1.csv"), row.names = FALSE)

cat("named candidates:\n"); print(named, row.names = FALSE)
cat("\nsets matching the deck signature (n_A=4, n_B=30, n_ABC=1, FOXP2 in set):", nrow(hit), "\n")
if (nrow(hit)) print(hit, row.names = FALSE)
cat("\nwrote 3 tables to", OUT, "\n")
