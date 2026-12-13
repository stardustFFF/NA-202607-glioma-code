#!/usr/bin/env Rscript
# ============================================================
# 病例分子指纹对比 mini-panel v5
# 列排序: ODG-IDHmut -> AST-IDHmut -> GBM-IDHwt
# 突变格加线框
# ============================================================
suppressPackageStartupMessages({library(ComplexHeatmap); library(circlize); library(grid)})

OUT <- "/home/user/WGS/results/full_run"
df <- read.table("/home/user/WGS/clinical/clinical_enriched.tsv",
  header=TRUE, sep="\t", stringsAsFactors=FALSE)

# 列顺序: ODG -> AST -> GBM (少突 -> 星形 -> 胶母)
pairs <- list(
  ODG = c(High="RP066", Low="RP091"),
  AST = c(High="RP069", Low="RP079"),
  GB  = c(High="RF418TH2", Low="RF450TH2")
)
cases <- c(pairs$ODG["High"],pairs$ODG["Low"],
           pairs$AST["High"],pairs$AST["Low"],
           pairs$GB["High"],pairs$GB["Low"])
sub <- df[df$Sample_ID %in% cases, ]
rownames(sub) <- sub$Sample_ID
sub <- sub[cases, ]

# 19 个诊断关键分子
gene_names <- c("IDH1","IDH2","TERT","ATRX","TP53","CIC","FUBP1",
                "EGFR","PDGFRA","PTEN","NF1","PIK3CA","PIK3R1","BRAF",
                "NOTCH1","RB1","MET","SETD2","LRP1B")
markers <- c("MUT_IDH1","MUT_IDH2",NA,"MUT_ATRX","MUT_TP53","MUT_CIC","MUT_FUBP1",
             "MUT_EGFR","MUT_PDGFRA","MUT_PTEN","MUT_NF1","MUT_PIK3CA","MUT_PIK3R1","MUT_BRAF",
             "MUT_NOTCH1","MUT_RB1","MUT_MET","MUT_SETD2","MUT_LRP1B")

G <- length(gene_names); N <- length(cases)
mut_mat <- matrix(0L, G, N, dimnames=list(gene_names, cases))
for (i in seq_len(G)) {
  if (gene_names[i] == "TERT") {
    for (j in seq_len(N)) if (sub[cases[j], "TERT"] == "Mut") mut_mat[i,j] <- 1L
  } else {
    for (j in seq_len(N)) if (sub[cases[j], markers[i]] == "Mut") mut_mat[i,j] <- 1L
  }
}

# 列注释
ha <- HeatmapAnnotation(
  wGII = anno_barplot(sub$wGII, gp=gpar(fill="#2166AC", col=NA),
    height=unit(1.4,"cm"), axis_param=list(gp=gpar(fontsize=7))),
  AS = anno_barplot(sub$Aneuploidy_score, gp=gpar(fill="#D6604D", col=NA),
    height=unit(1.4,"cm"), axis_param=list(gp=gpar(fontsize=7))),
  WGD = sub$WGD_status,
  col = list(WGD = c(Positive="#E31A1C", Negetive="#BDBDBD", Negative="#BDBDBD")),
  OS = anno_barplot(sub$OS_months, gp=gpar(fill="#4DAF4A", col=NA),
    height=unit(1.4,"cm"), axis_param=list(gp=gpar(fontsize=7))),
  annotation_name_gp = gpar(fontsize=8),
  simple_anno_size = unit(0.3,"cm"))

# 列分组: ODG -> AST -> GBM
pair_split <- factor(rep(c("ODG-IDHmut","AST-IDHmut","GBM-IDHwt"), each=2),
                     levels=c("ODG-IDHmut","AST-IDHmut","GBM-IDHwt"))
col_lab <- rep(c("High\nCIN","Low\nCIN"), 3)

ht <- Heatmap(mut_mat,
  name="Alteration",
  col=c("0"="white","1"="#1F78B4"),
  rect_gp = gpar(col="grey60", lwd=0.6),   # 突变格线框
  cluster_rows=FALSE, cluster_columns=FALSE,
  row_order=1:G, column_order=1:N,
  top_annotation=ha,
  column_labels=col_lab,
  column_names_gp=gpar(fontsize=8, fontface="bold"),
  column_names_rot=0,
  column_split=pair_split,
  column_gap=unit(5,"mm"),
  row_names_gp=gpar(fontsize=8.5, fontface="italic"),
  show_row_names=TRUE,
  row_names_side="left",
  heatmap_legend_param=list(title="Alteration",
    at=c("0","1"), labels=c("WT","Mut"),
    title_gp=gpar(fontsize=8), labels_gp=gpar(fontsize=7)))

save_fig <- function(filepath, w, h) {
  if (grepl("\\.pdf$", filepath)) pdf(filepath, width=w, height=h)
  else tiff(filepath, width=w, height=h, units="in", res=300, compression="lzw")
  draw(ht, padding=unit(c(1,1,1,1),"cm"),
       heatmap_legend_side="right", annotation_legend_side="bottom")
  dev.off()
  cat(sprintf("  -> %s\n", basename(filepath)))
}

save_fig(file.path(OUT,"Panel_case_molecular_v5.pdf"), 7.5, 6)
save_fig(file.path(OUT,"Panel_case_molecular_v5.tiff"), 7.5, 6)
cat("DONE\n")
