#scripts/plot_pathway_netplot_from_enrichment_results.R
# ============================================================================
# 通路富集结果 netplot / enrichment map 补充脚本
#
# 功能:
#   1. 读取已经完成的富集结果 CSV
#   2. 不重新运行富集分析
#   3. 根据通路共享基因构建 pathway-pathway 网络
#   4. 节点大小 = Count
#   5. 节点颜色 = p.adjust
#   6. 边粗细 = 通路间共享基因相似度
#   7. 自动对通路网络进行社区聚类
#   8. 生成类似 enrichment map / netplot 的通路汇总图
#
# 输入:
#   outputs/NoGLIR/Glioma_Subtyping/subgliomaEnrichment/Summary/
#
# 输出:
#   outputs/NoGLIR/Glioma_Subtyping/subgliomaEnrichment/Pathway_Netplot/
# ============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(igraph)
  library(ggraph)
  library(tidygraph)
  library(ggforce)
  library(ggrepel)
  library(viridis)
  library(readr)
})

# ----------------------------------------------------------------------------
# 1. 参数设置
# ----------------------------------------------------------------------------

OUT_DIR <- "outputs/NoGLIR/Glioma_Subtyping/subgliomaEnrichment"
SUMMARY_DIR <- file.path(OUT_DIR, "Summary")
NETPLOT_DIR <- file.path(OUT_DIR, "Pathway_Netplot")

dir.create(NETPLOT_DIR, recursive = TRUE, showWarnings = FALSE)

# 优先读取 KEGG repaired 汇总文件，如果没有就读取原始汇总文件
summary_file_repaired <- file.path(
  SUMMARY_DIR,
  "all_subglioma_clusters_all_enrichment_results_with_GSEA_KEGG_repaired.csv"
)

summary_file_original <- file.path(
  SUMMARY_DIR,
  "all_subglioma_clusters_all_enrichment_results_with_GSEA.csv"
)

if (file.exists(summary_file_repaired)) {
  enrichment_file <- summary_file_repaired
} else if (file.exists(summary_file_original)) {
  enrichment_file <- summary_file_original
} else {
  stop("找不到富集结果汇总文件。请检查 Summary 目录。")
}

cat("读取富集结果文件:\n")
cat("  ", enrichment_file, "\n
")

enrich_df_all <- read.csv(enrichment_file, stringsAsFactors = FALSE)

# ----------------------------------------------------------------------------
# 2. 检查必要列
# ----------------------------------------------------------------------------

required_cols <- c(
  "ID",
  "Description",
  "GeneRatio",
  "p.adjust",
  "geneID",
  "Count",
  "Cluster",
  "Database"
)

missing_cols <- setdiff(required_cols, colnames(enrich_df_all))

if (length(missing_cols) > 0) {
  stop("富集结果文件缺少必要列: ", paste(missing_cols, collapse = ", "))
}

if (!"AnalysisType" %in% colnames(enrich_df_all)) {
  enrich_df_all$AnalysisType <- "ORA"
}

# ----------------------------------------------------------------------------
# 3. 工具函数
# ----------------------------------------------------------------------------

parse_gene_ratio <- function(x) {
  sapply(strsplit(as.character(x), "/"), function(z) {
    if (length(z) != 2) return(NA_real_)
    as.numeric(z[1]) / as.numeric(z[2])
  })
}

split_geneID <- function(x) {
  x <- as.character(x)
  x <- gsub(";", "/", x)
  x <- gsub(",", "/", x)
  genes <- unlist(strsplit(x, "/"))
  genes <- genes[genes != ""]
  unique(genes)
}

# 计算两个通路之间的 Jaccard 和 overlap coefficient
calc_pair_similarity <- function(gene_list_1, gene_list_2) {
  
  inter_n <- length(intersect(gene_list_1, gene_list_2))
  union_n <- length(union(gene_list_1, gene_list_2))
  min_n <- min(length(gene_list_1), length(gene_list_2))
  
  jaccard <- ifelse(union_n > 0, inter_n / union_n, 0)
  overlap_coef <- ifelse(min_n > 0, inter_n / min_n, 0)
  
  return(c(
    shared_gene_n = inter_n,
    jaccard = jaccard,
    overlap_coef = overlap_coef
  ))
}

# 自动生成每个网络模块的标签
make_module_label <- function(terms) {
  
  stop_words <- c(
    "by", "of", "the", "and", "or", "to", "in", "on", "with", "via",
    "pathway", "pathways", "signaling", "signal", "cycle", "process",
    "regulation", "positive", "negative", "response", "cellular",
    "mouse", "mus", "musculus", "mmu", "r", "mmu"
  )
  
  words <- terms %>%
    tolower() %>%
    str_replace_all("[^a-z0-9 ]", " ") %>%
    str_split("\\s+") %>%
    unlist()
  
  words <- words[nchar(words) >= 3]
  words <- words[!words %in% stop_words]
  
  if (length(words) == 0) {
    return(str_trunc(terms[1], 35))
  }
  
  word_tab <- sort(table(words), decreasing = TRUE)
  top_words <- names(word_tab)[seq_len(min(3, length(word_tab)))]
  
  paste(top_words, collapse = " ")
}

# ----------------------------------------------------------------------------
# 4. 核心函数：画 pathway-pathway netplot
# ----------------------------------------------------------------------------

plot_pathway_netplot <- function(
    enrich_df,
    cluster_id = "7",
    database = "Reactome",
    analysis_type = "ORA",
    top_n = 30,
    padj_cutoff = 0.05,
    min_shared_gene = 2,
    min_jaccard = 0.05,
    min_overlap = 0.15,
    label_top_n = 12,
    remove_broad_terms = TRUE,
    width = 14,
    height = 10
) {
  
  cat("========================================\n")
  cat("绘制 Pathway Netplot
")
  cat("Cluster:", cluster_id, "\n")
  cat("Database:", database, "\n")
  cat("AnalysisType:", analysis_type, "\n")
  cat("========================================\n
")
  
  df <- enrich_df %>%
    filter(
      as.character(Cluster) == as.character(cluster_id),
      Database == database,
      AnalysisType == analysis_type
    )
  
  if (nrow(df) == 0) {
    cat("没有找到对应结果，跳过。\n
")
    return(NULL)
  }
  
  # 可选：去掉过于宽泛的 parent terms
  if (remove_broad_terms) {
    broad_pattern <- paste(
      c(
        "^Cellular responses to stimuli$",
        "^Cellular responses to stress$",
        "^Metabolism$",
        "^Signal Transduction$",
        "^Immune System$",
        "^Disease$",
        "^Developmental Biology$",
        "^Gene expression",
        "^Cell Cycle$"
      ),
      collapse = "|"
    )
    
    df <- df %>%
      filter(!str_detect(Description, broad_pattern))
  }
  
  df <- df %>%
    filter(!is.na(p.adjust), p.adjust <= padj_cutoff) %>%
    arrange(p.adjust) %>%
    slice_head(n = top_n) %>%
    mutate(
      TermID = ID,
      Term = Description,
      GeneRatio_num = parse_gene_ratio(GeneRatio),
      GeneSet = lapply(geneID, split_geneID)
    )
  
  if (nrow(df) < 2) {
    cat("可用于网络的通路少于 2 个，跳过。\n
")
    return(NULL)
  }
  
  cat("用于绘图的通路数:", nrow(df), "\n")
  
  # --------------------------------------------------------------------------
  # 构建 edge 表
  # --------------------------------------------------------------------------
  
  edge_list <- list()
  idx <- 1
  
  for (i in 1:(nrow(df) - 1)) {
    for (j in (i + 1):nrow(df)) {
      
      sim <- calc_pair_similarity(df$GeneSet[[i]], df$GeneSet[[j]])
      
      edge_list[[idx]] <- data.frame(
        from = df$TermID[i],
        to = df$TermID[j],
        from_term = df$Term[i],
        to_term = df$Term[j],
        shared_gene_n = sim["shared_gene_n"],
        jaccard = sim["jaccard"],
        overlap_coef = sim["overlap_coef"],
        stringsAsFactors = FALSE
      )
      
      idx <- idx + 1
    }
  }
  
  edges <- bind_rows(edge_list) %>%
    filter(
      shared_gene_n >= min_shared_gene,
      jaccard >= min_jaccard | overlap_coef >= min_overlap
    )
  
  # 如果边太少，自动放宽阈值
  if (nrow(edges) < 2) {
    cat("边数量过少，自动放宽网络阈值。\n")
    
    edges <- bind_rows(edge_list) %>%
      filter(
        shared_gene_n >= 1,
        jaccard >= 0.02 | overlap_coef >= 0.08
      )
  }
  
  if (nrow(edges) == 0) {
    cat("没有足够共享基因形成网络，跳过。\n
")
    return(NULL)
  }
  
  cat("网络边数:", nrow(edges), "\n")
  
  # --------------------------------------------------------------------------
  # 构建 node 表
  # --------------------------------------------------------------------------
  
  nodes <- df %>%
    transmute(
      name = TermID,
      Term = Term,
      Description = Description,
      Count = Count,
      p.adjust = p.adjust,
      GeneRatio = GeneRatio,
      GeneRatio_num = GeneRatio_num,
      geneID = geneID
    )
  
  # 只保留参与网络的节点
  node_keep <- unique(c(edges$from, edges$to))
  
  nodes <- nodes %>%
    filter(name %in% node_keep)
  
  edges <- edges %>%
    filter(from %in% nodes$name, to %in% nodes$name)
  
  # --------------------------------------------------------------------------
  # igraph + 社区聚类
  # --------------------------------------------------------------------------
  
  g <- graph_from_data_frame(
    d = edges,
    vertices = nodes,
    directed = FALSE
  )
  
  E(g)$weight <- E(g)$overlap_coef
  
  comm <- cluster_louvain(g, weights = E(g)$weight)
  V(g)$module <- as.factor(membership(comm))
  
  # 把 module 写回 nodes
  node_module_df <- data.frame(
    name = V(g)$name,
    module = as.factor(V(g)$module),
    stringsAsFactors = FALSE
  )
  
  nodes <- nodes %>%
    left_join(node_module_df, by = "name")
  
  # 保存网络数据
  prefix <- paste0(
    "cluster_", cluster_id,
    "_", analysis_type,
    "_", database,
    "_top", top_n
  )
  
  write.csv(
    nodes,
    file.path(NETPLOT_DIR, paste0(prefix, "_netplot_nodes.csv")),
    row.names = FALSE
  )
  
  write.csv(
    edges,
    file.path(NETPLOT_DIR, paste0(prefix, "_netplot_edges.csv")),
    row.names = FALSE
  )
  
  # --------------------------------------------------------------------------
  # ggraph 布局
  # --------------------------------------------------------------------------
  
  tg <- as_tbl_graph(g)
  
  set.seed(123)
  layout_df <- create_layout(tg, layout = "fr")
  
  # create_layout 通常已经包含节点属性，包括 module
  layout_node_df <- as.data.frame(layout_df)
  
  # 防御性检查：如果 layout_node_df 没有 module，则手动补上
  if (!"module" %in% colnames(layout_node_df)) {
    layout_node_df <- layout_node_df %>%
      left_join(node_module_df, by = "name")
  }
  
  # 防御性检查：如果 Term/Count/p.adjust 丢失，则补上
  need_join_cols <- setdiff(
    c("Term", "Description", "Count", "p.adjust", "GeneRatio", "GeneRatio_num", "geneID"),
    colnames(layout_node_df)
  )
  
  if (length(need_join_cols) > 0) {
    layout_node_df <- layout_node_df %>%
      left_join(
        nodes %>%
          dplyr::select(
            name,
            any_of(need_join_cols)
          ),
        by = "name"
      )
  }
  
  # 确保 module 是 factor
  layout_node_df$module <- as.factor(layout_node_df$module)
  
  # --------------------------------------------------------------------------
  # 生成模块标签
  # --------------------------------------------------------------------------
  
  module_label_df <- layout_node_df %>%
    group_by(module) %>%
    summarise(
      x = median(x, na.rm = TRUE),
      y = median(y, na.rm = TRUE),
      module_label = make_module_label(Term),
      n_terms = n(),
      .groups = "drop"
    )
  
  # 标记最显著的若干通路
  label_terms <- nodes %>%
    arrange(p.adjust) %>%
    slice_head(n = label_top_n) %>%
    pull(name)
  
  layout_node_df <- layout_node_df %>%
    mutate(
      show_label = name %in% label_terms,
      Term_label = str_wrap(Term, width = 30)
    )
  
  # --------------------------------------------------------------------------
  # 绘图
  # 注意：
  #   这里不要让 geom_mark_ellipse 的 color 映射 module，
  #   否则会和节点的 p.adjust color scale 冲突。
  # --------------------------------------------------------------------------
  
  p <- ggraph(layout_df) +
    
    ggforce::geom_mark_ellipse(
      data = layout_node_df,
      aes(
        x = x,
        y = y,
        group = module,
        fill = module
      ),
      color = "grey50",
      alpha = 0.18,
      expand = unit(6, "mm"),
      show.legend = FALSE
    ) +
    
    geom_edge_link(
      aes(
        width = overlap_coef,
        alpha = overlap_coef
      ),
      color = "grey40",
      show.legend = TRUE
    ) +
    scale_edge_width(
      range = c(0.3, 2.5),
      name = "overlap"
    ) +
    scale_edge_alpha(
      range = c(0.25, 0.75),
      guide = "none"
    ) +
    
    geom_point(
      data = layout_node_df,
      aes(
        x = x,
        y = y,
        size = Count,
        color = p.adjust
      ),
      alpha = 0.95
    ) +
    
    scale_size_continuous(
      range = c(3, 10),
      name = "number of genes"
    ) +
    scale_color_viridis_c(
      option = "plasma",
      direction = -1,
      name = "p.adjust"
    ) +
    scale_fill_brewer(
      palette = "Set3",
      name = "module"
    ) +
    
    ggrepel::geom_text_repel(
      data = layout_node_df %>% filter(show_label),
      aes(
        x = x,
        y = y,
        label = Term_label
      ),
      size = 4.5,
      color = "black",
      fontface = "bold",
      bg.color = "white",
      bg.r = 0.15,
      box.padding = 0.5,
      point.padding = 0.4,
      max.overlaps = Inf,
      segment.color = "grey60"
    ) +
    
    ggrepel::geom_label_repel(
      data = module_label_df,
      aes(
        x = x,
        y = y,
        label = module_label,
        fill = module
      ),
      color = "black",
      fontface = "bold",
      size = 5,
      alpha = 0.8,
      show.legend = FALSE,
      max.overlaps = Inf
    ) +
    
    labs(
      title = paste0(
        "Cluster ", cluster_id,
        " ", database,
        " pathway similarity network"
      ),
      subtitle = paste0(
        "Top ", top_n,
        " enriched terms ranked by adjusted P value"
      )
    ) +
    
    theme_void() +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 18
      ),
      plot.subtitle = element_text(
        hjust = 0.5,
        size = 12
      ),
      legend.position = "right"
    )
  
  pdf_file <- file.path(NETPLOT_DIR, paste0(prefix, "_pathway_netplot.pdf"))
  tiff_file <- file.path(NETPLOT_DIR, paste0(prefix, "_pathway_netplot.tiff"))
  
  ggsave(
    filename = pdf_file,
    plot = p,
    width = width,
    height = height
  )
  
  ggsave(
    filename = tiff_file,
    plot = p,
    width = width,
    height = height,
    dpi = 300,
    compression = "lzw"
  )
  
  cat("netplot 已保存:\n")
  cat("  ", pdf_file, "\n")
  cat("  ", tiff_file, "\n
")
  
  return(
    list(
      plot = p,
      nodes = nodes,
      edges = edges,
      graph = g,
      modules = module_label_df,
      layout = layout_node_df
    )
  )
}


# ----------------------------------------------------------------------------
# 5. 示例 1：画 Cluster 7 Reactome pathway netplot
# ----------------------------------------------------------------------------

res_c7_reactome <- plot_pathway_netplot(
  enrich_df = enrich_df_all,
  cluster_id = "7",
  database = "Reactome",
  analysis_type = "ORA",
  top_n = 30,
  padj_cutoff = 0.05,
  min_shared_gene = 2,
  min_jaccard = 0.05,
  min_overlap = 0.15,
  label_top_n = 15,
  remove_broad_terms = TRUE,
  width = 15,
  height = 11
)

# ----------------------------------------------------------------------------
# 6. 示例 2：如果想画 Cluster 7 KEGG
# ----------------------------------------------------------------------------

res_c7_kegg <- plot_pathway_netplot(
  enrich_df = enrich_df_all,
  cluster_id = "7",
  database = "KEGG",
  analysis_type = "ORA",
  top_n = 25,
  padj_cutoff = 0.05,
  min_shared_gene = 2,
  min_jaccard = 0.05,
  min_overlap = 0.15,
  label_top_n = 12,
  remove_broad_terms = FALSE,
  width = 14,
  height = 10
)

# ----------------------------------------------------------------------------
# 7. 示例 3：批量绘制所有 Cluster 的 Reactome / KEGG / GOBP
# ----------------------------------------------------------------------------

cluster_order <- c("0", "3", "7", "22", "24")
db_to_plot <- c("Reactome", "KEGG", "GOBP", "HALLMARK")

batch_results <- list()

for (cl in cluster_order) {
  
  for (db in db_to_plot) {
    
    cat("\n----------------------------------------\n")
    cat("批量绘图:", cl, db, "\n")
    cat("----------------------------------------\n")
    
    tmp <- tryCatch({
      plot_pathway_netplot(
        enrich_df = enrich_df_all,
        cluster_id = cl,
        database = db,
        analysis_type = "ORA",
        top_n = 30,
        padj_cutoff = 0.05,
        min_shared_gene = 2,
        min_jaccard = 0.05,
        min_overlap = 0.15,
        label_top_n = 12,
        remove_broad_terms = TRUE,
        width = 15,
        height = 11
      )
    }, error = function(e) {
      message("绘图失败: Cluster ", cl, " ", db, " : ", e$message)
      return(NULL)
    })
    
    batch_results[[paste(cl, db, sep = "_")]] <- tmp
  }
}

saveRDS(
  batch_results,
  file.path(NETPLOT_DIR, "all_cluster_pathway_netplot_results.rds")
)

cat("\n========================================\n")
cat("所有 pathway netplot 绘制完成。\n")
cat("输出目录:\n")
cat("  ", NETPLOT_DIR, "\n")
cat("========================================\n")
