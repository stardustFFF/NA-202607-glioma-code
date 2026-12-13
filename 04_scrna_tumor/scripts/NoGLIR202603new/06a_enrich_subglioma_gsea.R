# ============================================================================
# 小鼠胶质瘤 malignant/sub-glioma 单细胞数据
# 每个 subcluster 的 Marker 基因富集分析（ORA + GSEA）
#
# 输入:
#   outputs/NoGLIR/Glioma_Subtyping/glioma_subclustered.rds
#
# 输出:
#   outputs/NoGLIR/Glioma_Subtyping/subgliomaEnrichment
#
# ORA:
#   HALLMARK, GO BP, GO CC, GO MF, KEGG, Reactome
#
# GSEA:
#   HALLMARK, GO BP, KEGG, Reactome
#
# 说明:
#   1. 对 sub-glioma/malignant subclusters: 0, 3, 7, 22, 24 进行分析
#   2. 如果 marker 文件已存在，则直接读取
#   3. 如果 marker 文件不存在，则自动运行 FindAllMarkers
#   4. GSEA 使用所有 marker 排序
#   5. ORA 使用显著上调 marker
# ============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(msigdbr)
  library(ReactomePA)
  library(enrichplot)
  library(tidyr)
  library(stringr)
  library(patchwork)
  library(viridis)
  library(readr)
})

# ----------------------------------------------------------------------------
# 1. 创建输出目录
# ----------------------------------------------------------------------------

OUT_DIR <- "outputs/NoGLIR/Glioma_Subtyping/subgliomaEnrichment"

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

sub_dirs <- c(
  "HALLMARK",
  "GOBP",
  "GOCC",
  "GOMF",
  "KEGG",
  "Reactome",
  "GSEA_HALLMARK",
  "GSEA_GOBP",
  "GSEA_KEGG",
  "GSEA_Reactome",
  "Summary"
)

for (d in sub_dirs) {
  dir.create(file.path(OUT_DIR, d), recursive = TRUE, showWarnings = FALSE)
}

cat("========================================\n")
cat("NoGLIR sub-glioma/malignant subcluster Marker富集分析流程（ORA + GSEA）\n")
cat("输出目录:", OUT_DIR, "\n")
cat("========================================\n
")

# ----------------------------------------------------------------------------
# 2. 读取 sub-glioma/malignant subcluster Seurat 对象
# ----------------------------------------------------------------------------

cat("步骤1: 读取 glioma subcluster 数据...\n")

glioma_cells <- readRDS("outputs/NoGLIR/Glioma_Subtyping/glioma_subclustered.rds")

# 如果这个对象就是 malignant subclusters，固定顺序
glioma_cells$seurat_clusters <- factor(
  as.character(glioma_cells$seurat_clusters),
  levels = c("0", "3", "7", "22", "24")
)

DefaultAssay(glioma_cells) <- "RNA"
Idents(glioma_cells) <- "seurat_clusters"

cat("数据概览:\n")
cat("  细胞数:", ncol(glioma_cells), "\n")
cat("  基因数:", nrow(glioma_cells), "\n")
cat("  Cluster数:", length(levels(droplevels(glioma_cells$seurat_clusters))), "\n")
cat("  Cluster分布:\n")
print(table(glioma_cells$seurat_clusters))
cat("\n")

write.csv(
  as.data.frame(table(glioma_cells$seurat_clusters)),
  file.path(OUT_DIR, "Summary", "subglioma_subcluster_cell_count.csv"),
  row.names = FALSE
)

# ----------------------------------------------------------------------------
# 3. 提取背景基因
# ----------------------------------------------------------------------------

cat("步骤2: 准备背景基因...\n")

background_symbols <- rownames(glioma_cells)

bg_gene_map <- bitr(
  background_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Mm.eg.db
)

bg_gene_map <- bg_gene_map[!duplicated(bg_gene_map$SYMBOL), ]
background_entrez <- unique(bg_gene_map$ENTREZID)

cat("背景基因数（SYMBOL）:", length(background_symbols), "\n")
cat("背景基因数（可映射ENTREZ）:", length(background_entrez), "\n
")

write.csv(
  bg_gene_map,
  file.path(OUT_DIR, "Summary", "background_gene_symbol_to_entrez.csv"),
  row.names = FALSE
)

# ----------------------------------------------------------------------------
# 4. 获取 sub-glioma/malignant subcluster marker 结果
# ----------------------------------------------------------------------------

cat("步骤3: 获取 sub-glioma subcluster marker 基因结果...\n")

marker_file <- file.path(OUT_DIR, "Summary", "subglioma_subcluster_all_markers.csv")

if (file.exists(marker_file)) {
  
  cat("检测到已有 marker 文件，直接读取:\n")
  cat("  ", marker_file, "\n")
  
  all_markers <- read.csv(marker_file)
  
} else {
  
  cat("未检测到已有 marker 文件，开始使用 FindAllMarkers 计算...\n")
  
  Idents(glioma_cells) <- "seurat_clusters"
  
  all_markers <- FindAllMarkers(
    object = glioma_cells,
    assay = "RNA",
    only.pos = FALSE,
    min.pct = 0.1,
    logfc.threshold = 0.0,
    test.use = "wilcox"
  )
  
  write.csv(
    all_markers,
    marker_file,
    row.names = FALSE
  )
  
  cat("marker 结果已保存:\n")
  cat("  ", marker_file, "\n")
}

cat("Marker基因总条目数:", nrow(all_markers), "\n
")

required_cols <- c("cluster", "gene", "avg_log2FC", "p_val_adj")
missing_cols <- setdiff(required_cols, colnames(all_markers))

if (length(missing_cols) > 0) {
  stop("all_markers 缺少以下必要列: ", paste(missing_cols, collapse = ", "))
}

if (!"p_val" %in% colnames(all_markers)) {
  all_markers$p_val <- all_markers$p_val_adj
}

if (!"pct.1" %in% colnames(all_markers)) all_markers$pct.1 <- NA
if (!"pct.2" %in% colnames(all_markers)) all_markers$pct.2 <- NA

# 固定 cluster 顺序
all_markers$cluster <- as.character(all_markers$cluster)

# ----------------------------------------------------------------------------
# 5. 筛选 ORA 用 marker
# ----------------------------------------------------------------------------

cat("步骤4: 筛选用于 ORA 富集分析的 marker 基因...\n")

markers_for_enrich <- all_markers %>%
  filter(
    p_val_adj < 0.05,
    avg_log2FC > 0.5,
    pct.1 > 0.25
  ) %>%
  arrange(cluster, desc(avg_log2FC))

write.csv(
  markers_for_enrich,
  file.path(OUT_DIR, "Summary", "markers_for_enrichment.csv"),
  row.names = FALSE
)

marker_count_summary <- markers_for_enrich %>%
  group_by(cluster) %>%
  summarise(
    n_marker = n(),
    .groups = "drop"
  )

write.csv(
  marker_count_summary,
  file.path(OUT_DIR, "Summary", "marker_count_per_cluster.csv"),
  row.names = FALSE
)

cat("用于 ORA 富集分析的 marker 统计:\n")
print(marker_count_summary)
cat("\n")

# ----------------------------------------------------------------------------
# 6. 检查 GSEA 可行性
# ----------------------------------------------------------------------------

cat("步骤5: 检查 GSEA 输入数据是否合理...\n")

gsea_check <- all_markers %>%
  group_by(cluster) %>%
  summarise(
    n_gene = n(),
    n_pos = sum(avg_log2FC > 0, na.rm = TRUE),
    n_neg = sum(avg_log2FC < 0, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(
  gsea_check,
  file.path(OUT_DIR, "Summary", "GSEA_input_check_per_cluster.csv"),
  row.names = FALSE
)

print(gsea_check)
cat("\n")
cat("提示：如果某些 cluster 的 n_neg 很少或为 0，说明当前 marker 可能不是全量差异结果，GSEA解释需谨慎。\n
")

# ----------------------------------------------------------------------------
# 7. 准备 HALLMARK 基因集
# ----------------------------------------------------------------------------

cat("步骤6: 准备 MSigDB Hallmark 基因集...\n")

hallmark_gmt <- "resource/mh.all.v2026.1.Mm.symbols.gmt"

if (!file.exists(hallmark_gmt)) {
  stop("找不到 Hallmark GMT 文件: ", hallmark_gmt)
}

msig_hallmark <- read.gmt(hallmark_gmt)

hallmark_term2gene <- msig_hallmark %>%
  dplyr::distinct()

write.csv(
  hallmark_term2gene,
  file.path(OUT_DIR, "HALLMARK", "hallmark_TERM2GENE.csv"),
  row.names = FALSE
)

cat("Hallmark基因集数:", length(unique(hallmark_term2gene$term)), "\n
")

# ----------------------------------------------------------------------------
# 8. 定义辅助函数
# ----------------------------------------------------------------------------

save_enrich_dotplot <- function(enrich_obj, out_file, title_text, show_n = 15) {
  if (is.null(enrich_obj)) return(NULL)
  
  df <- as.data.frame(enrich_obj)
  if (nrow(df) == 0) return(NULL)
  
  p <- dotplot(enrich_obj, showCategory = min(show_n, nrow(df))) +
    ggtitle(title_text) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      axis.text.y = element_text(size = 10)
    )
  
  ggsave(
    filename = out_file,
    plot = p,
    width = 10,
    height = 7,
    dpi = 300
  )
}

save_gsea_dotplot <- function(gsea_obj, out_file, title_text, show_n = 15) {
  if (is.null(gsea_obj)) return(NULL)
  
  df <- as.data.frame(gsea_obj)
  if (nrow(df) == 0) return(NULL)
  
  if (".sign" %in% colnames(df)) {
    p <- dotplot(gsea_obj, showCategory = min(show_n, nrow(df)), split = ".sign") +
      facet_grid(. ~ .sign) +
      ggtitle(title_text) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        axis.text.y = element_text(size = 10)
      )
  } else {
    p <- dotplot(gsea_obj, showCategory = min(show_n, nrow(df))) +
      ggtitle(title_text) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        axis.text.y = element_text(size = 10)
      )
  }
  
  ggsave(
    filename = out_file,
    plot = p,
    width = 12,
    height = 7,
    dpi = 300
  )
}

format_enrich_result <- function(enrich_obj, cluster_id, db_name) {
  if (is.null(enrich_obj)) return(NULL)
  
  df <- as.data.frame(enrich_obj)
  if (nrow(df) == 0) return(NULL)
  
  df$Cluster <- cluster_id
  df$Database <- db_name
  
  return(df)
}

# 构建 symbol 级 GSEA 排序向量，确保返回 numeric named vector
make_ranked_gene_list <- function(df_cluster) {
  
  rank_df <- df_cluster %>%
    dplyr::select(gene, avg_log2FC, p_val_adj) %>%
    filter(!is.na(gene), !is.na(avg_log2FC), !is.na(p_val_adj)) %>%
    mutate(
      p_val_adj = ifelse(p_val_adj <= 0, 1e-300, p_val_adj),
      rank_score = avg_log2FC * -log10(p_val_adj)
    ) %>%
    group_by(gene) %>%
    summarise(
      rank_score = mean(rank_score, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    filter(!is.na(rank_score)) %>%
    arrange(desc(rank_score))
  
  gene_list <- as.numeric(rank_df$rank_score)
  names(gene_list) <- rank_df$gene
  gene_list <- sort(gene_list, decreasing = TRUE)
  
  return(gene_list)
}

# symbol ranking 转 ENTREZ ranking，确保返回 numeric named vector
convert_symbol_rank_to_entrez <- function(gene_list_symbol) {
  
  gene_map <- bitr(
    names(gene_list_symbol),
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Mm.eg.db
  )
  
  if (is.null(gene_map) || nrow(gene_map) == 0) return(NULL)
  
  gene_map <- gene_map[!duplicated(gene_map$SYMBOL), ]
  
  common_symbols <- intersect(gene_map$SYMBOL, names(gene_list_symbol))
  if (length(common_symbols) == 0) return(NULL)
  
  gene_df <- data.frame(
    SYMBOL = common_symbols,
    score = as.numeric(gene_list_symbol[common_symbols]),
    stringsAsFactors = FALSE
  )
  
  gene_df <- gene_df %>%
    inner_join(gene_map, by = "SYMBOL") %>%
    group_by(ENTREZID) %>%
    summarise(
      score = mean(score, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    filter(!is.na(score)) %>%
    arrange(desc(score))
  
  gene_list_entrez <- as.numeric(gene_df$score)
  names(gene_list_entrez) <- gene_df$ENTREZID
  gene_list_entrez <- sort(gene_list_entrez, decreasing = TRUE)
  
  return(gene_list_entrez)
}

save_gsea_running_plot <- function(gsea_obj, out_file, title_text, geneSetID = 1) {
  if (is.null(gsea_obj)) return(NULL)
  
  df <- as.data.frame(gsea_obj)
  if (nrow(df) == 0) return(NULL)
  
  p <- tryCatch({
    gseaplot2(gsea_obj, geneSetID = geneSetID, title = title_text)
  }, error = function(e) {
    message("    gseaplot2 绘图失败: ", e$message)
    return(NULL)
  })
  
  if (!is.null(p)) {
    ggsave(
      filename = out_file,
      plot = p,
      width = 9,
      height = 7,
      dpi = 300
    )
  }
}

# ----------------------------------------------------------------------------
# 9. ORA 分析函数
# ----------------------------------------------------------------------------

run_cluster_enrichment <- function(cluster_id, cluster_genes_symbol) {
  
  cat("  正在进行 ORA - Cluster", cluster_id, "...\n")
  
  cluster_genes_symbol <- unique(cluster_genes_symbol)
  
  gene_map <- tryCatch({
    bitr(
      cluster_genes_symbol,
      fromType = "SYMBOL",
      toType = "ENTREZID",
      OrgDb = org.Mm.eg.db
    )
  }, error = function(e) {
    message("    SYMBOL转ENTREZ失败: ", e$message)
    return(NULL)
  })
  
  if (is.null(gene_map) || nrow(gene_map) == 0) {
    cat("    无法映射到 ENTREZID，跳过该 cluster 的 ORA
")
    return(NULL)
  }
  
  gene_map <- gene_map[!duplicated(gene_map$SYMBOL), ]
  cluster_genes_entrez <- unique(gene_map$ENTREZID)
  
  write.csv(
    gene_map,
    file = file.path(
      OUT_DIR,
      "Summary",
      paste0("cluster_", cluster_id, "_ORA_gene_symbol_to_entrez.csv")
    ),
    row.names = FALSE
  )
  
  cat("    Marker基因数(SYMBOL):", length(cluster_genes_symbol), "\n")
  cat("    可映射ENTREZ数:", length(cluster_genes_entrez), "\n")
  
  if (length(cluster_genes_symbol) < 5 || length(cluster_genes_entrez) < 5) {
    cat("    可用于 ORA 富集的基因过少，跳过该 cluster
")
    return(NULL)
  }
  
  result_list <- list()
  
  # ------------------------
  # ORA HALLMARK
  # ------------------------
  
  hallmark_res <- tryCatch({
    enricher(
      gene = cluster_genes_symbol,
      universe = background_symbols,
      TERM2GENE = hallmark_term2gene,
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH",
      qvalueCutoff = 0.2,
      minGSSize = 5,
      maxGSSize = 500
    )
  }, error = function(e) {
    message("    HALLMARK富集失败: ", e$message)
    return(NULL)
  })
  
  hallmark_df <- format_enrich_result(hallmark_res, cluster_id, "HALLMARK")
  
  if (!is.null(hallmark_df)) {
    write.csv(
      hallmark_df,
      file.path(OUT_DIR, "HALLMARK", paste0("cluster_", cluster_id, "_HALLMARK.csv")),
      row.names = FALSE
    )
    
    save_enrich_dotplot(
      hallmark_res,
      file.path(OUT_DIR, "HALLMARK", paste0("cluster_", cluster_id, "_HALLMARK_dotplot.pdf")),
      paste0("Cluster ", cluster_id, " - HALLMARK")
    )
  }
  
  result_list$HALLMARK <- hallmark_df
  
  # ------------------------
  # ORA GO BP
  # ------------------------
  
  gobp_res <- tryCatch({
    enrichGO(
      gene = cluster_genes_entrez,
      universe = background_entrez,
      OrgDb = org.Mm.eg.db,
      keyType = "ENTREZID",
      ont = "BP",
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.2,
      readable = TRUE
    )
  }, error = function(e) {
    message("    GOBP富集失败: ", e$message)
    return(NULL)
  })
  
  gobp_df <- format_enrich_result(gobp_res, cluster_id, "GOBP")
  
  if (!is.null(gobp_df)) {
    write.csv(
      gobp_df,
      file.path(OUT_DIR, "GOBP", paste0("cluster_", cluster_id, "_GOBP.csv")),
      row.names = FALSE
    )
    
    save_enrich_dotplot(
      gobp_res,
      file.path(OUT_DIR, "GOBP", paste0("cluster_", cluster_id, "_GOBP_dotplot.pdf")),
      paste0("Cluster ", cluster_id, " - GO Biological Process")
    )
  }
  
  result_list$GOBP <- gobp_df
  
  # ------------------------
  # ORA GO CC
  # ------------------------
  
  gocc_res <- tryCatch({
    enrichGO(
      gene = cluster_genes_entrez,
      universe = background_entrez,
      OrgDb = org.Mm.eg.db,
      keyType = "ENTREZID",
      ont = "CC",
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.2,
      readable = TRUE
    )
  }, error = function(e) {
    message("    GOCC富集失败: ", e$message)
    return(NULL)
  })
  
  gocc_df <- format_enrich_result(gocc_res, cluster_id, "GOCC")
  
  if (!is.null(gocc_df)) {
    write.csv(
      gocc_df,
      file.path(OUT_DIR, "GOCC", paste0("cluster_", cluster_id, "_GOCC.csv")),
      row.names = FALSE
    )
    
    save_enrich_dotplot(
      gocc_res,
      file.path(OUT_DIR, "GOCC", paste0("cluster_", cluster_id, "_GOCC_dotplot.pdf")),
      paste0("Cluster ", cluster_id, " - GO Cellular Component")
    )
  }
  
  result_list$GOCC <- gocc_df
  
  # ------------------------
  # ORA GO MF
  # ------------------------
  
  gomf_res <- tryCatch({
    enrichGO(
      gene = cluster_genes_entrez,
      universe = background_entrez,
      OrgDb = org.Mm.eg.db,
      keyType = "ENTREZID",
      ont = "MF",
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.2,
      readable = TRUE
    )
  }, error = function(e) {
    message("    GOMF富集失败: ", e$message)
    return(NULL)
  })
  
  gomf_df <- format_enrich_result(gomf_res, cluster_id, "GOMF")
  
  if (!is.null(gomf_df)) {
    write.csv(
      gomf_df,
      file.path(OUT_DIR, "GOMF", paste0("cluster_", cluster_id, "_GOMF.csv")),
      row.names = FALSE
    )
    
    save_enrich_dotplot(
      gomf_res,
      file.path(OUT_DIR, "GOMF", paste0("cluster_", cluster_id, "_GOMF_dotplot.pdf")),
      paste0("Cluster ", cluster_id, " - GO Molecular Function")
    )
  }
  
  result_list$GOMF <- gomf_df
  
  # ------------------------
  # ORA KEGG
  # ------------------------
  
  kegg_res <- tryCatch({
    enrichKEGG(
      gene = cluster_genes_entrez,
      universe = background_entrez,
      organism = "mmu",
      keyType = "ncbi-geneid",
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH",
      qvalueCutoff = 0.2
    )
  }, error = function(e) {
    message("    KEGG富集失败: ", e$message)
    return(NULL)
  })
  
  kegg_df <- format_enrich_result(kegg_res, cluster_id, "KEGG")
  
  if (!is.null(kegg_df)) {
    write.csv(
      kegg_df,
      file.path(OUT_DIR, "KEGG", paste0("cluster_", cluster_id, "_KEGG.csv")),
      row.names = FALSE
    )
    
    save_enrich_dotplot(
      kegg_res,
      file.path(OUT_DIR, "KEGG", paste0("cluster_", cluster_id, "_KEGG_dotplot.pdf")),
      paste0("Cluster ", cluster_id, " - KEGG")
    )
  }
  
  result_list$KEGG <- kegg_df
  
  # ------------------------
  # ORA Reactome
  # ------------------------
  
  reactome_res <- tryCatch({
    enrichPathway(
      gene = cluster_genes_entrez,
      universe = background_entrez,
      organism = "mouse",
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH",
      qvalueCutoff = 0.2,
      readable = TRUE
    )
  }, error = function(e) {
    message("    Reactome富集失败: ", e$message)
    return(NULL)
  })
  
  reactome_df <- format_enrich_result(reactome_res, cluster_id, "Reactome")
  
  if (!is.null(reactome_df)) {
    write.csv(
      reactome_df,
      file.path(OUT_DIR, "Reactome", paste0("cluster_", cluster_id, "_Reactome.csv")),
      row.names = FALSE
    )
    
    save_enrich_dotplot(
      reactome_res,
      file.path(OUT_DIR, "Reactome", paste0("cluster_", cluster_id, "_Reactome_dotplot.pdf")),
      paste0("Cluster ", cluster_id, " - Reactome")
    )
  }
  
  result_list$Reactome <- reactome_df
  
  return(result_list)
}

# ----------------------------------------------------------------------------
# 10. GSEA 分析函数
# ----------------------------------------------------------------------------

run_cluster_gsea <- function(cluster_id, cluster_marker_df) {
  
  cat("  正在进行 GSEA - Cluster", cluster_id, "...\n")
  
  gene_list_symbol <- tryCatch({
    make_ranked_gene_list(cluster_marker_df)
  }, error = function(e) {
    message("    构建 symbol 排名失败: ", e$message)
    return(NULL)
  })
  
  if (!is.null(gene_list_symbol)) {
    tmp_names <- names(gene_list_symbol)
    gene_list_symbol <- as.numeric(gene_list_symbol)
    names(gene_list_symbol) <- tmp_names
    gene_list_symbol <- sort(gene_list_symbol, decreasing = TRUE)
  }
  
  if (is.null(gene_list_symbol) || length(gene_list_symbol) < 10) {
    cat("    可用于 GSEA 的排序基因数过少，跳过该 cluster
")
    return(NULL)
  }
  
  write.csv(
    data.frame(
      gene = names(gene_list_symbol),
      rank_score = as.numeric(gene_list_symbol)
    ),
    file.path(OUT_DIR, "Summary", paste0("cluster_", cluster_id, "_GSEA_ranked_gene_symbol.csv")),
    row.names = FALSE
  )
  
  gene_list_entrez <- tryCatch({
    convert_symbol_rank_to_entrez(gene_list_symbol)
  }, error = function(e) {
    message("    转 ENTREZ 排名失败: ", e$message)
    return(NULL)
  })
  
  if (!is.null(gene_list_entrez)) {
    tmp_names <- names(gene_list_entrez)
    gene_list_entrez <- as.numeric(gene_list_entrez)
    names(gene_list_entrez) <- tmp_names
    gene_list_entrez <- sort(gene_list_entrez, decreasing = TRUE)
    
    write.csv(
      data.frame(
        ENTREZID = names(gene_list_entrez),
        rank_score = as.numeric(gene_list_entrez)
      ),
      file.path(OUT_DIR, "Summary", paste0("cluster_", cluster_id, "_GSEA_ranked_gene_entrez.csv")),
      row.names = FALSE
    )
  }
  
  result_list <- list()
  
  # ------------------------
  # GSEA HALLMARK
  # ------------------------
  
  gsea_hallmark <- tryCatch({
    GSEA(
      geneList = gene_list_symbol,
      TERM2GENE = hallmark_term2gene,
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH",
      minGSSize = 10,
      maxGSSize = 500,
      verbose = FALSE
    )
  }, error = function(e) {
    message("    GSEA HALLMARK失败: ", e$message)
    return(NULL)
  })
  
  gsea_hallmark_df <- format_enrich_result(gsea_hallmark, cluster_id, "GSEA_HALLMARK")
  
  if (!is.null(gsea_hallmark_df)) {
    write.csv(
      gsea_hallmark_df,
      file.path(OUT_DIR, "GSEA_HALLMARK", paste0("cluster_", cluster_id, "_GSEA_HALLMARK.csv")),
      row.names = FALSE
    )
    
    save_gsea_dotplot(
      gsea_hallmark,
      file.path(OUT_DIR, "GSEA_HALLMARK", paste0("cluster_", cluster_id, "_GSEA_HALLMARK_dotplot.pdf")),
      paste0("Cluster ", cluster_id, " - GSEA HALLMARK")
    )
    
    save_gsea_running_plot(
      gsea_hallmark,
      file.path(OUT_DIR, "GSEA_HALLMARK", paste0("cluster_", cluster_id, "_GSEA_HALLMARK_top1_curve.pdf")),
      paste0("Cluster ", cluster_id, " - Top1 HALLMARK")
    )
  }
  
  result_list$GSEA_HALLMARK <- gsea_hallmark_df
  
  if (is.null(gene_list_entrez) || length(gene_list_entrez) < 10) {
    cat("    ENTREZ排序基因数不足，跳过 GO/KEGG/Reactome GSEA
")
    return(result_list)
  }
  
  # ------------------------
  # GSEA GO BP
  # ------------------------
  
  gsea_gobp <- tryCatch({
    gseGO(
      geneList = gene_list_entrez,
      OrgDb = org.Mm.eg.db,
      keyType = "ENTREZID",
      ont = "BP",
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH",
      minGSSize = 10,
      maxGSSize = 500,
      verbose = FALSE
    )
  }, error = function(e) {
    message("    GSEA GOBP失败: ", e$message)
    return(NULL)
  })
  
  gsea_gobp_df <- format_enrich_result(gsea_gobp, cluster_id, "GSEA_GOBP")
  
  if (!is.null(gsea_gobp_df)) {
    write.csv(
      gsea_gobp_df,
      file.path(OUT_DIR, "GSEA_GOBP", paste0("cluster_", cluster_id, "_GSEA_GOBP.csv")),
      row.names = FALSE
    )
    
    save_gsea_dotplot(
      gsea_gobp,
      file.path(OUT_DIR, "GSEA_GOBP", paste0("cluster_", cluster_id, "_GSEA_GOBP_dotplot.pdf")),
      paste0("Cluster ", cluster_id, " - GSEA GO Biological Process")
    )
    
    save_gsea_running_plot(
      gsea_gobp,
      file.path(OUT_DIR, "GSEA_GOBP", paste0("cluster_", cluster_id, "_GSEA_GOBP_top1_curve.pdf")),
      paste0("Cluster ", cluster_id, " - Top1 GO BP")
    )
  }
  
  result_list$GSEA_GOBP <- gsea_gobp_df
  
  # ------------------------
  # GSEA KEGG
  # ------------------------
  
  gsea_kegg <- tryCatch({
    gseKEGG(
      geneList = gene_list_entrez,
      organism = "mmu",
      keyType = "ncbi-geneid",
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH",
      minGSSize = 10,
      maxGSSize = 500,
      verbose = FALSE
    )
  }, error = function(e) {
    message("    GSEA KEGG失败: ", e$message)
    return(NULL)
  })
  
  gsea_kegg_df <- format_enrich_result(gsea_kegg, cluster_id, "GSEA_KEGG")
  
  if (!is.null(gsea_kegg_df)) {
    write.csv(
      gsea_kegg_df,
      file.path(OUT_DIR, "GSEA_KEGG", paste0("cluster_", cluster_id, "_GSEA_KEGG.csv")),
      row.names = FALSE
    )
    
    save_gsea_dotplot(
      gsea_kegg,
      file.path(OUT_DIR, "GSEA_KEGG", paste0("cluster_", cluster_id, "_GSEA_KEGG_dotplot.pdf")),
      paste0("Cluster ", cluster_id, " - GSEA KEGG")
    )
    
    save_gsea_running_plot(
      gsea_kegg,
      file.path(OUT_DIR, "GSEA_KEGG", paste0("cluster_", cluster_id, "_GSEA_KEGG_top1_curve.pdf")),
      paste0("Cluster ", cluster_id, " - Top1 KEGG")
    )
  }
  
  result_list$GSEA_KEGG <- gsea_kegg_df
  
  # ------------------------
  # GSEA Reactome
  # ------------------------
  
  gsea_reactome <- tryCatch({
    gsePathway(
      geneList = gene_list_entrez,
      organism = "mouse",
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH",
      minGSSize = 10,
      maxGSSize = 500,
      verbose = FALSE
    )
  }, error = function(e) {
    message("    GSEA Reactome失败: ", e$message)
    return(NULL)
  })
  
  gsea_reactome_df <- format_enrich_result(gsea_reactome, cluster_id, "GSEA_Reactome")
  
  if (!is.null(gsea_reactome_df)) {
    write.csv(
      gsea_reactome_df,
      file.path(OUT_DIR, "GSEA_Reactome", paste0("cluster_", cluster_id, "_GSEA_Reactome.csv")),
      row.names = FALSE
    )
    
    save_gsea_dotplot(
      gsea_reactome,
      file.path(OUT_DIR, "GSEA_Reactome", paste0("cluster_", cluster_id, "_GSEA_Reactome_dotplot.pdf")),
      paste0("Cluster ", cluster_id, " - GSEA Reactome")
    )
    
    save_gsea_running_plot(
      gsea_reactome,
      file.path(OUT_DIR, "GSEA_Reactome", paste0("cluster_", cluster_id, "_GSEA_Reactome_top1_curve.pdf")),
      paste0("Cluster ", cluster_id, " - Top1 Reactome")
    )
  }
  
  result_list$GSEA_Reactome <- gsea_reactome_df
  
  return(result_list)
}

# ----------------------------------------------------------------------------
# 11. 对所有 cluster 做 ORA 和 GSEA
# ----------------------------------------------------------------------------

cat("步骤7: 对所有 sub-glioma cluster 进行 ORA 和 GSEA 分析...\n")

cluster_order <- c("0", "3", "7", "22", "24")

all_clusters <- cluster_order[
  cluster_order %in% as.character(unique(all_markers$cluster))
]

cat("将分析的 clusters:\n")
print(all_clusters)
cat("\n")

all_enrichment_results <- list()

for (clust in all_clusters) {
  
  cat("\n----------------------------------------\n")
  cat("开始分析 Cluster", clust, "\n")
  cat("----------------------------------------\n")
  
  cluster_genes <- markers_for_enrich %>%
    filter(as.character(cluster) == clust) %>%
    arrange(desc(avg_log2FC)) %>%
    pull(gene) %>%
    unique()
  
  ora_res <- run_cluster_enrichment(
    cluster_id = clust,
    cluster_genes_symbol = cluster_genes
  )
  
  cluster_marker_df <- all_markers %>%
    filter(as.character(cluster) == clust) %>%
    dplyr::select(gene, avg_log2FC, p_val_adj, p_val, pct.1, pct.2)
  
  gsea_res <- run_cluster_gsea(
    cluster_id = clust,
    cluster_marker_df = cluster_marker_df
  )
  
  all_enrichment_results[[as.character(clust)]] <- list(
    ORA = ora_res,
    GSEA = gsea_res
  )
}

saveRDS(
  all_enrichment_results,
  file.path(OUT_DIR, "Summary", "all_subglioma_cluster_enrichment_results_with_GSEA.rds")
)

cat("\n所有 sub-glioma cluster 的 ORA 和 GSEA 分析完成！\n
")

# ----------------------------------------------------------------------------
# 12. 汇总所有 cluster 所有数据库结果
# ----------------------------------------------------------------------------

cat("步骤8: 汇总所有 ORA/GSEA 结果...\n")

all_enrichment_df <- data.frame()

for (clust in names(all_enrichment_results)) {
  
  res_main <- all_enrichment_results[[clust]]
  if (is.null(res_main)) next
  
  for (analysis_type in names(res_main)) {
    
    res_list <- res_main[[analysis_type]]
    if (is.null(res_list)) next
    
    for (db_name in names(res_list)) {
      
      df <- res_list[[db_name]]
      
      if (!is.null(df) && nrow(df) > 0) {
        df$AnalysisType <- analysis_type
        all_enrichment_df <- bind_rows(all_enrichment_df, df)
      }
    }
  }
}

write.csv(
  all_enrichment_df,
  file.path(OUT_DIR, "Summary", "all_subglioma_clusters_all_enrichment_results_with_GSEA.csv"),
  row.names = FALSE
)

cat("总富集结果条目数:", nrow(all_enrichment_df), "\n
")

# ----------------------------------------------------------------------------
# 13. 提取每个 cluster 每种数据库 top 结果
# ----------------------------------------------------------------------------

cat("步骤9: 提取每个 cluster 各数据库 Top 富集条目...\n")

if (nrow(all_enrichment_df) > 0) {
  
  top_enrichment_summary <- all_enrichment_df %>%
    group_by(Cluster, AnalysisType, Database) %>%
    arrange(p.adjust, .by_group = TRUE) %>%
    slice_head(n = 10) %>%
    ungroup()
  
  write.csv(
    top_enrichment_summary,
    file.path(OUT_DIR, "Summary", "top10_terms_per_cluster_per_database_with_GSEA.csv"),
    row.names = FALSE
  )
  
  top1_enrichment_summary <- all_enrichment_df %>%
    group_by(Cluster, AnalysisType, Database) %>%
    arrange(p.adjust, .by_group = TRUE) %>%
    slice_head(n = 1) %>%
    ungroup()
  
  write.csv(
    top1_enrichment_summary,
    file.path(OUT_DIR, "Summary", "top1_term_per_cluster_per_database_with_GSEA.csv"),
    row.names = FALSE
  )
  
  print(top1_enrichment_summary)
  
} else {
  
  top_enrichment_summary <- data.frame()
  top1_enrichment_summary <- data.frame()
}

# ----------------------------------------------------------------------------
# 14. 可视化：每个 cluster 每个数据库 Top1 通路
# ----------------------------------------------------------------------------

cat("\n步骤10: 绘制总览气泡图...\n")

if (nrow(top1_enrichment_summary) > 0) {
  
  point_size <- if ("Count" %in% colnames(top1_enrichment_summary)) {
    top1_enrichment_summary$Count
  } else if ("setSize" %in% colnames(top1_enrichment_summary)) {
    top1_enrichment_summary$setSize
  } else {
    rep(1, nrow(top1_enrichment_summary))
  }
  
  plot_df <- top1_enrichment_summary %>%
    mutate(
      Cluster = factor(as.character(Cluster), levels = cluster_order),
      AnalysisCluster = paste0(AnalysisType, "_", Cluster),
      PointSize = point_size
    )
  
  p_top1 <- ggplot(
    plot_df,
    aes(x = AnalysisCluster, y = Database)
  ) +
    geom_point(aes(size = PointSize, color = -log10(p.adjust))) +
    scale_color_viridis_c(option = "D") +
    theme_bw() +
    labs(
      title = "Top Enriched Term per Sub-glioma Cluster and Database (ORA + GSEA)",
      x = "AnalysisType_Cluster",
      y = "Database",
      size = "Gene Count / Set Size",
      color = "-log10(adj.P)"
    ) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      axis.text.x = element_text(angle = 60, hjust = 1)
    )
  
  ggsave(
    file.path(OUT_DIR, "Summary", "top1_enrichment_bubble_with_GSEA.tiff"),
    plot = p_top1,
    width = 14,
    height = 6,
    dpi = 300
  )
  
  ggsave(
    file.path(OUT_DIR, "Summary", "top1_enrichment_bubble_with_GSEA.pdf"),
    plot = p_top1,
    width = 14,
    height = 6
  )
}

# ----------------------------------------------------------------------------
# 15. 可视化：展示 Top term 名称
# ----------------------------------------------------------------------------

if (nrow(top1_enrichment_summary) > 0) {
  
  label_df <- top1_enrichment_summary %>%
    mutate(
      Cluster = factor(as.character(Cluster), levels = cluster_order),
      AnalysisCluster = paste0(AnalysisType, "_", Cluster),
      Label = stringr::str_trunc(Description, width = 45)
    )
  
  p_label <- ggplot(
    label_df,
    aes(x = AnalysisCluster, y = Database, label = Label)
  ) +
    geom_tile(fill = "white", color = "grey80") +
    geom_text(size = 3) +
    theme_minimal() +
    labs(
      title = "Top Enriched Term Labels per Sub-glioma Cluster (ORA + GSEA)",
      x = "AnalysisType_Cluster",
      y = "Database"
    ) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.x = element_text(angle = 60, hjust = 1)
    )
  
  ggsave(
    file.path(OUT_DIR, "Summary", "top1_enrichment_labels_with_GSEA.tiff"),
    plot = p_label,
    width = 16,
    height = 7,
    dpi = 300
  )
  
  ggsave(
    file.path(OUT_DIR, "Summary", "top1_enrichment_labels_with_GSEA.pdf"),
    plot = p_label,
    width = 16,
    height = 7
  )
}

# ----------------------------------------------------------------------------
# 16. 按 cluster 输出简要总结表
# ----------------------------------------------------------------------------

cat("步骤11: 生成按 Cluster 汇总的注释辅助表...\n")

if (nrow(top1_enrichment_summary) > 0) {
  
  count_vec <- if ("Count" %in% colnames(top1_enrichment_summary)) {
    top1_enrichment_summary$Count
  } else {
    rep(NA, nrow(top1_enrichment_summary))
  }
  
  cluster_annotation_enrich_summary <- top1_enrichment_summary %>%
    mutate(
      effective_count = count_vec,
      DB_with_type = paste0(AnalysisType, "_", Database),
      term_info = paste0(
        Description,
        " (adjP=", signif(p.adjust, 3),
        ifelse(!is.na(effective_count), paste0(", n=", effective_count), ""),
        ")"
      )
    ) %>%
    dplyr::select(Cluster, DB_with_type, term_info) %>%
    pivot_wider(
      names_from = DB_with_type,
      values_from = term_info
    ) %>%
    mutate(
      Cluster = factor(as.character(Cluster), levels = cluster_order)
    ) %>%
    arrange(Cluster)
  
  write.csv(
    cluster_annotation_enrich_summary,
    file.path(OUT_DIR, "Summary", "cluster_annotation_enrichment_summary_with_GSEA.csv"),
    row.names = FALSE
  )
  
  print(cluster_annotation_enrich_summary)
}

# ----------------------------------------------------------------------------
# 17. 保存 sessionInfo
# ----------------------------------------------------------------------------

sink(file.path(OUT_DIR, "Summary", "sessionInfo.txt"))
print(sessionInfo())
sink()

cat("\n========================================\n")
cat("所有 ORA + GSEA 富集分析完成！\n")
cat("结果输出目录:", OUT_DIR, "\n")
cat("========================================\n")
