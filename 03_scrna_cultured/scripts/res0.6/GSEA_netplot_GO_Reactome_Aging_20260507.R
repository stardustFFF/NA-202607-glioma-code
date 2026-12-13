# ============================================================================
# GSEA GO + Reactome + Pathway Volcano + Netplot
# 完整合并版
# 不包含衰老相关通路计算
# ============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(ReactomePA)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(ggrepel)
  library(pheatmap)
  library(stringr)
  library(igraph)
  library(ggraph)
  library(tidygraph)
  library(scales)
})

# ============================================================================
# 1. 基础参数
# ============================================================================

INPUT_FILE <- "outputs/res0.6/All2510.6Marker.csv"

BASE_DIR <- "outputs/res0.6/cluster_enrichment20260507/GSEA"

DIR_RANKED <- file.path(BASE_DIR, "00_ranked_gene")

DIR_TABLE <- file.path(BASE_DIR, "01_tables")
DIR_TABLE_GO <- file.path(DIR_TABLE, "GO")
DIR_TABLE_REACTOME <- file.path(DIR_TABLE, "Reactome")
DIR_TABLE_SUMMARY <- file.path(DIR_TABLE, "Summary")

DIR_PLOT <- file.path(BASE_DIR, "02_plots")

DIR_PLOT_GENE_VOLCANO <- file.path(DIR_PLOT, "gene_volcano")

DIR_PLOT_PATHWAY_VOLCANO <- file.path(DIR_PLOT, "pathway_volcano")
DIR_PLOT_GO_VOLCANO <- file.path(DIR_PLOT_PATHWAY_VOLCANO, "GO")
DIR_PLOT_REACTOME_VOLCANO <- file.path(DIR_PLOT_PATHWAY_VOLCANO, "Reactome")

DIR_PLOT_DOTPLOT <- file.path(DIR_PLOT, "dotplot")
DIR_PLOT_DOTPLOT_GO <- file.path(DIR_PLOT_DOTPLOT, "GO")
DIR_PLOT_DOTPLOT_REACTOME <- file.path(DIR_PLOT_DOTPLOT, "Reactome")

DIR_PLOT_RIDGEPLOT <- file.path(DIR_PLOT, "ridgeplot")
DIR_PLOT_RIDGEPLOT_GO <- file.path(DIR_PLOT_RIDGEPLOT, "GO")
DIR_PLOT_RIDGEPLOT_REACTOME <- file.path(DIR_PLOT_RIDGEPLOT, "Reactome")

DIR_PLOT_GSEA_CURVE <- file.path(DIR_PLOT, "gsea_curve")
DIR_PLOT_CROSS <- file.path(DIR_PLOT, "cross_cluster")
DIR_PLOT_HEATMAP <- file.path(DIR_PLOT, "heatmap")

DIR_NETPLOT <- file.path(DIR_PLOT, "netplot")
DIR_NETPLOT_GO <- file.path(DIR_NETPLOT, "GO")
DIR_NETPLOT_REACTOME <- file.path(DIR_NETPLOT, "Reactome")
DIR_NETPLOT_TABLE <- file.path(DIR_TABLE_SUMMARY, "netplot_tables")

DIR_RDS <- file.path(BASE_DIR, "03_rds")

dir_vec <- c(
  BASE_DIR,
  DIR_RANKED,
  DIR_TABLE,
  DIR_TABLE_GO,
  DIR_TABLE_REACTOME,
  DIR_TABLE_SUMMARY,
  DIR_PLOT,
  DIR_PLOT_GENE_VOLCANO,
  DIR_PLOT_PATHWAY_VOLCANO,
  DIR_PLOT_GO_VOLCANO,
  DIR_PLOT_REACTOME_VOLCANO,
  DIR_PLOT_DOTPLOT,
  DIR_PLOT_DOTPLOT_GO,
  DIR_PLOT_DOTPLOT_REACTOME,
  DIR_PLOT_RIDGEPLOT,
  DIR_PLOT_RIDGEPLOT_GO,
  DIR_PLOT_RIDGEPLOT_REACTOME,
  DIR_PLOT_GSEA_CURVE,
  DIR_PLOT_CROSS,
  DIR_PLOT_HEATMAP,
  DIR_NETPLOT,
  DIR_NETPLOT_GO,
  DIR_NETPLOT_REACTOME,
  DIR_NETPLOT_TABLE,
  DIR_RDS
)

invisible(
  lapply(
    dir_vec,
    dir.create,
    recursive = TRUE,
    showWarnings = FALSE
  )
)

cluster_vec <- 0:9

padj_cutoff_gene <- 0.05
logfc_cutoff_gene <- 0.5

gsea_p_cutoff <- 0.05
gsea_q_cutoff_report <- 0.05

# ============================================================================
# 2. 通用辅助函数
# ============================================================================

safe_nrow <- function(x) {
  if (is.null(x)) return(0)
  
  df <- tryCatch(
    as.data.frame(x),
    error = function(e) NULL
  )
  
  if (is.null(df)) return(0)
  nrow(df)
}

safe_df <- function(x) {
  if (is.null(x)) return(data.frame())
  
  df <- tryCatch(
    as.data.frame(x),
    error = function(e) data.frame()
  )
  
  df
}

safe_ggsave_pdf <- function(plot, filename, width = 8, height = 6) {
  tryCatch({
    ggsave(
      filename = filename,
      plot = plot,
      width = width,
      height = height,
      device = cairo_pdf
    )
  }, error = function(e) {
    message("保存PDF失败: ", filename)
    message("原因: ", e$message)
  })
}

safe_ggsave_png <- function(plot, filename, width = 8, height = 6, dpi = 300) {
  tryCatch({
    ggsave(
      filename = filename,
      plot = plot,
      width = width,
      height = height,
      dpi = dpi
    )
  }, error = function(e) {
    message("保存PNG失败: ", filename)
    message("原因: ", e$message)
  })
}

safe_write_csv <- function(df, filename) {
  if (!is.null(df) && nrow(df) > 0) {
    write.csv(
      df,
      file = filename,
      row.names = FALSE
    )
  }
}

# ============================================================================
# 3. GSEA geneList 准备函数
# ============================================================================

prepare_gsea_gene_list_entrez <- function(diff_genes) {
  
  required_cols <- c("gene", "avg_log2FC")
  missing_cols <- setdiff(required_cols, colnames(diff_genes))
  
  if (length(missing_cols) > 0) {
    stop("diff_genes 缺少必要列: ", paste(missing_cols, collapse = ", "))
  }
  
  gene_list_symbol <- diff_genes$avg_log2FC
  names(gene_list_symbol) <- diff_genes$gene
  
  gene_list_symbol <- gene_list_symbol[
    !is.na(gene_list_symbol) &
      !is.na(names(gene_list_symbol)) &
      names(gene_list_symbol) != ""
  ]
  
  gene_df_symbol <- data.frame(
    SYMBOL = names(gene_list_symbol),
    score = as.numeric(gene_list_symbol),
    stringsAsFactors = FALSE
  ) %>%
    group_by(SYMBOL) %>%
    summarise(
      score = mean(score, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    filter(!is.na(score))
  
  if (nrow(gene_df_symbol) < 10) {
    return(NULL)
  }
  
  gene_map <- tryCatch({
    bitr(
      gene_df_symbol$SYMBOL,
      fromType = "SYMBOL",
      toType = "ENTREZID",
      OrgDb = org.Hs.eg.db
    )
  }, error = function(e) {
    message("SYMBOL 转 ENTREZID 失败: ", e$message)
    return(NULL)
  })
  
  if (is.null(gene_map) || nrow(gene_map) == 0) {
    return(NULL)
  }
  
  gene_map <- gene_map[!duplicated(gene_map$SYMBOL), ]
  
  gene_df_entrez <- gene_df_symbol %>%
    inner_join(gene_map, by = "SYMBOL") %>%
    group_by(ENTREZID) %>%
    summarise(
      score = mean(score, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    filter(!is.na(score)) %>%
    arrange(desc(score))
  
  if (nrow(gene_df_entrez) < 10) {
    return(NULL)
  }
  
  gene_list_entrez <- as.numeric(gene_df_entrez$score)
  names(gene_list_entrez) <- gene_df_entrez$ENTREZID
  
  gene_list_entrez <- sort(gene_list_entrez, decreasing = TRUE)
  
  return(gene_list_entrez)
}

# ============================================================================
# 4. pathway 分类函数
# ============================================================================

classify_pathway_general <- function(description) {
  case_when(
    grepl("cell cycle|mitotic|DNA replication|chromosome", description, ignore.case = TRUE) ~ "Cell cycle",
    grepl("DNA damage|DNA repair|p53", description, ignore.case = TRUE) ~ "DNA damage/repair",
    grepl("immune|inflammation|cytokine|interferon|interleukin", description, ignore.case = TRUE) ~ "Immune/Inflammation",
    grepl("apoptosis|cell death|senescence", description, ignore.case = TRUE) ~ "Cell death",
    grepl("metabolism|metabolic|glycolysis|oxidative|respiratory", description, ignore.case = TRUE) ~ "Metabolism",
    grepl("signal|signaling|MAPK|PI3K|mTOR", description, ignore.case = TRUE) ~ "Signaling",
    TRUE ~ "Other"
  )
}

# ============================================================================
# 5. 绘图函数：基因火山图
# ============================================================================

plot_gene_volcano <- function(diff_genes, cluster_id) {
  
  gene_volcano_data <- diff_genes %>%
    mutate(
      log10p = -log10(p_val_adj + 1e-300),
      significance = case_when(
        p_val_adj < padj_cutoff_gene & avg_log2FC > logfc_cutoff_gene ~ "Up",
        p_val_adj < padj_cutoff_gene & avg_log2FC < -logfc_cutoff_gene ~ "Down",
        TRUE ~ "NS"
      )
    )
  
  top_genes <- gene_volcano_data %>%
    filter(significance != "NS") %>%
    arrange(desc(abs(avg_log2FC))) %>%
    slice_head(n = 20)
  
  p <- ggplot(gene_volcano_data, aes(x = avg_log2FC, y = log10p)) +
    geom_point(aes(color = significance), alpha = 0.6, size = 1.5) +
    scale_color_manual(
      values = c(
        "Up" = "#E64B35",
        "Down" = "#4DBBD5",
        "NS" = "grey70"
      )
    ) +
    geom_hline(
      yintercept = -log10(padj_cutoff_gene),
      linetype = "dashed",
      color = "grey30"
    ) +
    geom_vline(
      xintercept = c(-logfc_cutoff_gene, logfc_cutoff_gene),
      linetype = "dashed",
      color = "grey30"
    ) +
    geom_text_repel(
      data = top_genes,
      aes(label = gene),
      size = 3,
      max.overlaps = 20,
      box.padding = 0.5
    ) +
    labs(
      title = paste0("Cluster ", cluster_id, " - Differential Gene Expression"),
      x = "Log2 Fold Change",
      y = "-Log10 Adjusted P-value",
      color = "Regulation"
    ) +
    theme_bw() +
    theme(
      legend.position = "top",
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
  
  outfile <- file.path(
    DIR_PLOT_GENE_VOLCANO,
    paste0("cluster_", cluster_id, "_gene_volcano.pdf")
  )
  
  safe_ggsave_pdf(p, outfile, width = 8, height = 7)
  
  return(gene_volcano_data)
}

# ============================================================================
# 6. 绘图函数：pathway volcano
# ============================================================================

plot_pathway_volcano <- function(gsea_df, cluster_id, database = "GO") {
  
  if (nrow(gsea_df) == 0) return(NULL)
  
  plot_df <- gsea_df %>%
    mutate(
      log10q = -log10(qvalue + 1e-300),
      pathway_category = classify_pathway_general(Description),
      significance = case_when(
        qvalue < 0.001 ~ "q < 0.001",
        qvalue < 0.01 ~ "q < 0.01",
        qvalue < 0.05 ~ "q < 0.05",
        TRUE ~ "NS"
      )
    )
  
  top_pathways <- plot_df %>%
    filter(qvalue < gsea_q_cutoff_report) %>%
    arrange(desc(abs(NES))) %>%
    slice_head(n = 20)
  
  color_values <- c(
    "Cell cycle" = "#E64B35",
    "DNA damage/repair" = "#F39B7F",
    "Immune/Inflammation" = "#4DBBD5",
    "Cell death" = "#00A087",
    "Metabolism" = "#3C5488",
    "Signaling" = "#8491B4",
    "Other" = "grey70"
  )
  
  p <- ggplot(plot_df, aes(x = NES, y = log10q)) +
    geom_point(
      aes(color = pathway_category, size = significance),
      alpha = 0.7
    ) +
    scale_color_manual(values = color_values) +
    scale_size_manual(
      values = c(
        "q < 0.001" = 4,
        "q < 0.01" = 3,
        "q < 0.05" = 2,
        "NS" = 1
      )
    ) +
    geom_hline(
      yintercept = -log10(0.05),
      linetype = "dashed",
      color = "grey30"
    ) +
    geom_vline(
      xintercept = 0,
      linetype = "solid",
      color = "grey30"
    ) +
    geom_text_repel(
      data = top_pathways,
      aes(label = Description),
      size = 2.5,
      max.overlaps = 20,
      box.padding = 0.3,
      segment.color = "grey50"
    ) +
    labs(
      title = paste0("Cluster ", cluster_id, " - ", database, " Pathway Enrichment GSEA"),
      x = "Normalized Enrichment Score NES",
      y = "-Log10 FDR q-value",
      color = "Pathway Category",
      size = "Significance"
    ) +
    theme_bw() +
    theme(
      legend.position = "right",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      axis.title = element_text(size = 12),
      legend.text = element_text(size = 9)
    )
  
  out_dir <- ifelse(
    database == "GO",
    DIR_PLOT_GO_VOLCANO,
    DIR_PLOT_REACTOME_VOLCANO
  )
  
  outfile <- file.path(
    out_dir,
    paste0("cluster_", cluster_id, "_", database, "_pathway_volcano.pdf")
  )
  
  safe_ggsave_pdf(p, outfile, width = 14, height = 10)
  
  return(plot_df)
}

# ============================================================================
# 7. Netplot 辅助函数
# ============================================================================

split_core_genes <- function(x) {
  
  if (length(x) == 0 || is.na(x) || x == "") {
    return(character(0))
  }
  
  x <- as.character(x)
  x <- gsub(";", "/", x)
  x <- gsub(",", "/", x)
  
  genes <- unlist(strsplit(x, "/"))
  genes <- trimws(genes)
  genes <- genes[genes != ""]
  
  unique(genes)
}

calc_overlap <- function(g1, g2) {
  
  shared <- intersect(g1, g2)
  union_genes <- union(g1, g2)
  
  shared_n <- length(shared)
  union_n <- length(union_genes)
  min_n <- min(length(g1), length(g2))
  
  jaccard <- ifelse(union_n > 0, shared_n / union_n, 0)
  overlap_coef <- ifelse(min_n > 0, shared_n / min_n, 0)
  
  data.frame(
    shared_gene_n = shared_n,
    jaccard = jaccard,
    overlap_coef = overlap_coef,
    shared_genes = paste(shared, collapse = "/"),
    stringsAsFactors = FALSE
  )
}

make_clean_label <- function(x, width = 35) {
  stringr::str_wrap(x, width = width)
}

get_netplot_output_dir <- function(database) {
  
  if (database == "GO") {
    return(DIR_NETPLOT_GO)
  }
  
  if (database == "Reactome") {
    return(DIR_NETPLOT_REACTOME)
  }
  
  return(DIR_NETPLOT)
}

read_cluster_gsea_rds <- function(cluster_id) {
  
  rds_file <- file.path(
    DIR_RDS,
    paste0("cluster_", cluster_id, "_GSEA_all.rds")
  )
  
  if (!file.exists(rds_file)) {
    message("RDS 不存在: ", rds_file)
    return(NULL)
  }
  
  readRDS(rds_file)
}

# ============================================================================
# 8. Netplot 核心函数
# ============================================================================

plot_gsea_netplot <- function(
    gsea_obj,
    cluster_id,
    database = "Reactome",
    top_n = 40,
    qvalue_cutoff = 0.05,
    min_shared_gene = 2,
    min_jaccard = 0.03,
    min_overlap = 0.10,
    label_top_n = 15,
    width = 14,
    height = 11,
    seed = 123
) {
  
  message("\n----------------------------------------")
  message("Cluster ", cluster_id, " | ", database, " netplot")
  message("----------------------------------------")
  
  gsea_df <- safe_df(gsea_obj)
  
  if (nrow(gsea_df) == 0) {
    message("GSEA 结果为空，跳过。")
    return(NULL)
  }
  
  required_cols <- c("ID", "Description", "NES", "qvalue")
  missing_cols <- setdiff(required_cols, colnames(gsea_df))
  
  if (length(missing_cols) > 0) {
    message("缺少必要列: ", paste(missing_cols, collapse = ", "))
    return(NULL)
  }
  
  if ("core_enrichment" %in% colnames(gsea_df)) {
    gene_col <- "core_enrichment"
  } else if ("geneID" %in% colnames(gsea_df)) {
    gene_col <- "geneID"
  } else {
    message("未找到 core_enrichment 或 geneID 列，无法构建共享基因网络。")
    return(NULL)
  }
  
  gsea_df <- gsea_df %>%
    mutate(
      NES = as.numeric(NES),
      qvalue = as.numeric(qvalue),
      p.adjust = ifelse(
        "p.adjust" %in% colnames(.),
        as.numeric(p.adjust),
        qvalue
      ),
      log10q = -log10(qvalue + 1e-300),
      Direction = ifelse(NES >= 0, "Activated", "Suppressed")
    ) %>%
    filter(!is.na(NES), !is.na(qvalue))
  
  if (nrow(gsea_df) == 0) {
    message("清理 NA 后无数据，跳过。")
    return(NULL)
  }
  
  gsea_df_sig <- gsea_df %>%
    filter(qvalue <= qvalue_cutoff) %>%
    arrange(qvalue)
  
  if (nrow(gsea_df_sig) < 3) {
    message("显著通路少于3个，改用 qvalue 排序 top_n 通路。")
    
    gsea_df_sig <- gsea_df %>%
      arrange(qvalue) %>%
      slice_head(n = top_n)
  } else {
    gsea_df_sig <- gsea_df_sig %>%
      slice_head(n = top_n)
  }
  
  if (nrow(gsea_df_sig) < 2) {
    message("可用于网络的通路少于2个，跳过。")
    return(NULL)
  }
  
  nodes <- gsea_df_sig %>%
    mutate(
      name = make.unique(as.character(ID)),
      Term = Description,
      core_gene_string = .data[[gene_col]],
      CoreGenes = lapply(core_gene_string, split_core_genes),
      core_gene_n = sapply(CoreGenes, length)
    ) %>%
    filter(core_gene_n > 0) %>%
    select(
      name,
      ID,
      Term,
      Description,
      NES,
      qvalue,
      p.adjust,
      log10q,
      Direction,
      core_gene_string,
      core_gene_n,
      CoreGenes
    )
  
  if (nrow(nodes) < 2) {
    message("有核心基因的通路少于2个，跳过。")
    return(NULL)
  }
  
  edge_list <- list()
  edge_id <- 1
  
  for (a in 1:(nrow(nodes) - 1)) {
    for (b in (a + 1):nrow(nodes)) {
      
      ov <- calc_overlap(
        nodes$CoreGenes[[a]],
        nodes$CoreGenes[[b]]
      )
      
      edge_list[[edge_id]] <- data.frame(
        from = nodes$name[a],
        to = nodes$name[b],
        from_term = nodes$Term[a],
        to_term = nodes$Term[b],
        shared_gene_n = ov$shared_gene_n,
        jaccard = ov$jaccard,
        overlap_coef = ov$overlap_coef,
        shared_genes = ov$shared_genes,
        stringsAsFactors = FALSE
      )
      
      edge_id <- edge_id + 1
    }
  }
  
  all_edges <- bind_rows(edge_list)
  
  edges <- all_edges %>%
    filter(
      shared_gene_n >= min_shared_gene,
      jaccard >= min_jaccard | overlap_coef >= min_overlap
    )
  
  if (nrow(edges) < 1) {
    message("边太少，自动放宽阈值。")
    
    edges <- all_edges %>%
      filter(
        shared_gene_n >= 1,
        jaccard >= 0.01 | overlap_coef >= 0.05
      )
  }
  
  if (nrow(edges) < 1) {
    message("仍无有效边，跳过。")
    return(NULL)
  }
  
  keep_nodes <- unique(c(edges$from, edges$to))
  
  nodes_plot <- nodes %>%
    filter(name %in% keep_nodes)
  
  edges_plot <- edges %>%
    filter(from %in% nodes_plot$name, to %in% nodes_plot$name)
  
  if (nrow(nodes_plot) < 2 || nrow(edges_plot) < 1) {
    message("过滤后节点或边不足，跳过。")
    return(NULL)
  }
  
  nodes_table <- nodes_plot %>%
    mutate(
      CoreGenesText = sapply(CoreGenes, paste, collapse = "/")
    ) %>%
    select(-CoreGenes)
  
  out_dir <- get_netplot_output_dir(database)
  
  prefix <- paste0(
    "cluster_",
    cluster_id,
    "_",
    database,
    "_GSEA_netplot"
  )
  
  prefix <- gsub("[^A-Za-z0-9_\\-\\.]", "_", prefix)
  
  write.csv(
    nodes_table,
    file = file.path(
      DIR_NETPLOT_TABLE,
      paste0(prefix, "_nodes.csv")
    ),
    row.names = FALSE
  )
  
  write.csv(
    edges_plot,
    file = file.path(
      DIR_NETPLOT_TABLE,
      paste0(prefix, "_edges.csv")
    ),
    row.names = FALSE
  )
  
  graph_obj <- igraph::graph_from_data_frame(
    d = edges_plot,
    vertices = nodes_table,
    directed = FALSE
  )
  
  E(graph_obj)$weight <- E(graph_obj)$overlap_coef
  
  comm <- tryCatch({
    igraph::cluster_louvain(
      graph_obj,
      weights = E(graph_obj)$weight
    )
  }, error = function(e) {
    NULL
  })
  
  if (!is.null(comm)) {
    V(graph_obj)$module <- as.factor(igraph::membership(comm))
  } else {
    V(graph_obj)$module <- as.factor(1)
  }
  
  label_nodes <- nodes_table %>%
    arrange(qvalue) %>%
    slice_head(n = min(label_top_n, n())) %>%
    pull(name)
  
  V(graph_obj)$label_show <- ifelse(
    V(graph_obj)$name %in% label_nodes,
    make_clean_label(V(graph_obj)$Term, width = 32),
    ""
  )
  
  tg <- tidygraph::as_tbl_graph(graph_obj)
  
  set.seed(seed)
  
  p <- ggraph(tg, layout = "fr") +
    geom_edge_link(
      aes(
        width = shared_gene_n,
        alpha = overlap_coef
      ),
      color = "grey45"
    ) +
    scale_edge_width(
      range = c(0.3, 2.8),
      name = "Shared genes"
    ) +
    scale_edge_alpha(
      range = c(0.15, 0.75),
      guide = "none"
    ) +
    geom_node_point(
      aes(
        size = log10q,
        color = NES,
        shape = Direction
      ),
      alpha = 0.95
    ) +
    scale_color_gradient2(
      low = "#4DBBD5",
      mid = "white",
      high = "#E64B35",
      midpoint = 0,
      name = "NES"
    ) +
    scale_size_continuous(
      range = c(3, 10),
      name = "-log10(q)"
    ) +
    scale_shape_manual(
      values = c(
        "Activated" = 16,
        "Suppressed" = 17
      ),
      name = "Direction"
    ) +
    geom_node_text(
      aes(label = label_show),
      repel = TRUE,
      size = 3.5,
      fontface = "bold",
      max.overlaps = Inf,
      bg.color = "white",
      bg.r = 0.15
    ) +
    labs(
      title = paste0(
        "Cluster ",
        cluster_id,
        " - ",
        database,
        " GSEA Pathway Network"
      ),
      subtitle = paste0(
        "Nodes: enriched pathways | Edges: shared core enrichment genes | ",
        "nodes = ",
        nrow(nodes_table),
        ", edges = ",
        nrow(edges_plot)
      )
    ) +
    theme_void() +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 16
      ),
      plot.subtitle = element_text(
        hjust = 0.5,
        size = 11
      ),
      legend.position = "right"
    )
  
  pdf_file <- file.path(
    out_dir,
    paste0(prefix, ".pdf")
  )
  
  png_file <- file.path(
    out_dir,
    paste0(prefix, ".png")
  )
  
  safe_ggsave_pdf(p, pdf_file, width = width, height = height)
  safe_ggsave_png(p, png_file, width = width, height = height, dpi = 300)
  
  message("netplot saved:")
  message("  ", pdf_file)
  message("  ", png_file)
  
  return(
    list(
      plot = p,
      nodes = nodes_table,
      edges = edges_plot,
      graph = graph_obj
    )
  )
}

# ============================================================================
# 9. 读取输入数据
# ============================================================================

cat("========================================\n")
cat("GSEA GO + Reactome + Netplot Analysis
")
cat("Input file: ", INPUT_FILE, "\n")
cat("Output dir: ", BASE_DIR, "\n")
cat("========================================\n
")

Alldiff_genes <- read.csv(
  file = INPUT_FILE,
  row.names = 1,
  stringsAsFactors = FALSE
)

required_cols <- c("cluster", "gene", "avg_log2FC", "p_val_adj")
missing_cols <- setdiff(required_cols, colnames(Alldiff_genes))

if (length(missing_cols) > 0) {
  stop("输入文件缺少必要列: ", paste(missing_cols, collapse = ", "))
}

summary_file <- file.path(DIR_TABLE_SUMMARY, "GSEA_summary.csv")

if (file.exists(summary_file)) {
  file.remove(summary_file)
}

# ============================================================================
# 10. 主循环：每个 cluster 做 GSEA
# ============================================================================

for (i in cluster_vec) {
  
  message("\n========== Processing Cluster ", i, " ==========")
  
  diff_genes <- Alldiff_genes %>%
    filter(cluster == i)
  
  message("Cluster ", i, " total genes: ", nrow(diff_genes))
  
  if (nrow(diff_genes) < 10) {
    message("Cluster ", i, " 基因数过少，跳过。")
    next
  }
  
  # --------------------------------------------------------------------------
  # 10.1 准备 geneList
  # --------------------------------------------------------------------------
  
  gene_list_gsea_entrez <- prepare_gsea_gene_list_entrez(diff_genes)
  
  if (is.null(gene_list_gsea_entrez) || length(gene_list_gsea_entrez) < 10) {
    message("Cluster ", i, " 可用于 GSEA 的 ENTREZ 基因过少，跳过。")
    next
  }
  
  message("Cluster ", i, " ENTREZ genes for GSEA: ", length(gene_list_gsea_entrez))
  
  write.csv(
    data.frame(
      ENTREZID = names(gene_list_gsea_entrez),
      rank_score = as.numeric(gene_list_gsea_entrez)
    ),
    file = file.path(
      DIR_RANKED,
      paste0("cluster_", i, "_ranked_gene_entrez.csv")
    ),
    row.names = FALSE
  )
  
  # --------------------------------------------------------------------------
  # 10.2 GSEA GO
  # --------------------------------------------------------------------------
  
  message("Running GSEA GO...")
  
  gsea_go <- tryCatch({
    gseGO(
      geneList = gene_list_gsea_entrez,
      OrgDb = org.Hs.eg.db,
      ont = "ALL",
      keyType = "ENTREZID",
      pvalueCutoff = gsea_p_cutoff,
      pAdjustMethod = "BH",
      verbose = FALSE
    )
  }, error = function(e) {
    message("GO GSEA failed for cluster ", i, ": ", e$message)
    return(NULL)
  })
  
  # --------------------------------------------------------------------------
  # 10.3 GSEA Reactome
  # --------------------------------------------------------------------------
  
  message("Running GSEA Reactome...")
  
  gsea_reactome <- tryCatch({
    gsePathway(
      geneList = gene_list_gsea_entrez,
      organism = "human",
      pvalueCutoff = gsea_p_cutoff,
      pAdjustMethod = "BH",
      verbose = FALSE
    )
  }, error = function(e) {
    message("Reactome GSEA failed for cluster ", i, ": ", e$message)
    return(NULL)
  })
  
  gsea_go_df <- safe_df(gsea_go)
  gsea_reactome_df <- safe_df(gsea_reactome)
  
  # --------------------------------------------------------------------------
  # 10.4 保存 GSEA 表格
  # --------------------------------------------------------------------------
  
  if (nrow(gsea_go_df) > 0) {
    write.csv(
      gsea_go_df,
      file = file.path(
        DIR_TABLE_GO,
        paste0("cluster_", i, "_GSEA_GO.csv")
      ),
      row.names = FALSE
    )
    
    message(
      "GO GSEA significant pathways: ",
      sum(gsea_go_df$qvalue < 0.05, na.rm = TRUE)
    )
  }
  
  if (nrow(gsea_reactome_df) > 0) {
    write.csv(
      gsea_reactome_df,
      file = file.path(
        DIR_TABLE_REACTOME,
        paste0("cluster_", i, "_GSEA_Reactome.csv")
      ),
      row.names = FALSE
    )
    
    message(
      "Reactome GSEA significant pathways: ",
      sum(gsea_reactome_df$qvalue < 0.05, na.rm = TRUE)
    )
  }
  
  # --------------------------------------------------------------------------
  # 10.5 基因火山图
  # --------------------------------------------------------------------------
  
  message("Creating gene volcano plot...")
  
  gene_volcano_data <- plot_gene_volcano(
    diff_genes = diff_genes,
    cluster_id = i
  )
  
  # --------------------------------------------------------------------------
  # 10.6 GO pathway volcano
  # --------------------------------------------------------------------------
  
  if (nrow(gsea_go_df) > 0) {
    message("Creating GO pathway volcano plot...")
    
    plot_pathway_volcano(
      gsea_df = gsea_go_df,
      cluster_id = i,
      database = "GO"
    )
  }
  
  # --------------------------------------------------------------------------
  # 10.7 Reactome pathway volcano
  # --------------------------------------------------------------------------
  
  if (nrow(gsea_reactome_df) > 0) {
    message("Creating Reactome pathway volcano plot...")
    
    plot_pathway_volcano(
      gsea_df = gsea_reactome_df,
      cluster_id = i,
      database = "Reactome"
    )
  }
  
  # --------------------------------------------------------------------------
  # 10.8 Dotplot / Ridgeplot
  # --------------------------------------------------------------------------
  
  if (!is.null(gsea_go) && safe_nrow(gsea_go) > 0) {
    
    tryCatch({
      p_go_dot <- dotplot(gsea_go, showCategory = 15, split = ".sign") +
        facet_grid(~.sign) +
        ggtitle(paste0("Cluster ", i, " - GSEA GO")) +
        theme_bw()
      
      safe_ggsave_pdf(
        p_go_dot,
        file.path(
          DIR_PLOT_DOTPLOT_GO,
          paste0("cluster_", i, "_GSEA_GO_dotplot.pdf")
        ),
        width = 12,
        height = 7
      )
    }, error = function(e) {
      message("GO dotplot failed: ", e$message)
    })
    
    tryCatch({
      p_go_ridge <- ridgeplot(gsea_go, showCategory = 20) +
        ggtitle(paste0("Cluster ", i, " - GSEA GO Ridge Plot")) +
        theme_bw()
      
      safe_ggsave_pdf(
        p_go_ridge,
        file.path(
          DIR_PLOT_RIDGEPLOT_GO,
          paste0("cluster_", i, "_GSEA_GO_ridgeplot.pdf")
        ),
        width = 10,
        height = 8
      )
    }, error = function(e) {
      message("GO ridgeplot failed: ", e$message)
    })
  }
  
  if (!is.null(gsea_reactome) && safe_nrow(gsea_reactome) > 0) {
    
    tryCatch({
      p_reactome_dot <- dotplot(gsea_reactome, showCategory = 15, split = ".sign") +
        facet_grid(~.sign) +
        ggtitle(paste0("Cluster ", i, " - GSEA Reactome")) +
        theme_bw()
      
      safe_ggsave_pdf(
        p_reactome_dot,
        file.path(
          DIR_PLOT_DOTPLOT_REACTOME,
          paste0("cluster_", i, "_GSEA_Reactome_dotplot.pdf")
        ),
        width = 12,
        height = 7
      )
    }, error = function(e) {
      message("Reactome dotplot failed: ", e$message)
    })
    
    tryCatch({
      p_reactome_ridge <- ridgeplot(gsea_reactome, showCategory = 20) +
        ggtitle(paste0("Cluster ", i, " - GSEA Reactome Ridge Plot")) +
        theme_bw()
      
      safe_ggsave_pdf(
        p_reactome_ridge,
        file.path(
          DIR_PLOT_RIDGEPLOT_REACTOME,
          paste0("cluster_", i, "_GSEA_Reactome_ridgeplot.pdf")
        ),
        width = 10,
        height = 8
      )
    }, error = function(e) {
      message("Reactome ridgeplot failed: ", e$message)
    })
  }
  
  # --------------------------------------------------------------------------
  # 10.9 Reactome top5 GSEA curve
  # --------------------------------------------------------------------------
  
  if (!is.null(gsea_reactome) && safe_nrow(gsea_reactome) > 0) {
    
    top_pathways <- gsea_reactome_df %>%
      filter(qvalue < 0.05) %>%
      arrange(qvalue) %>%
      slice_head(n = 5)
    
    if (nrow(top_pathways) > 0) {
      
      pdf_file <- file.path(
        DIR_PLOT_GSEA_CURVE,
        paste0("cluster_", i, "_Reactome_top5_GSEA_curve.pdf")
      )
      
      tryCatch({
        pdf(pdf_file, width = 10, height = 12)
        
        for (j in seq_len(nrow(top_pathways))) {
          p <- gseaplot2(
            gsea_reactome,
            geneSetID = top_pathways$ID[j],
            title = top_pathways$Description[j],
            pvalue_table = TRUE,
            ES_geom = "line"
          )
          print(p)
        }
        
        dev.off()
      }, error = function(e) {
        message("GSEA curve failed: ", e$message)
        try(dev.off(), silent = TRUE)
      })
    }
  }
  
  # --------------------------------------------------------------------------
  # 10.10 保存 RDS
  # --------------------------------------------------------------------------
  
  saveRDS(
    list(
      gsea_go = gsea_go,
      gsea_reactome = gsea_reactome,
      gene_volcano_data = gene_volcano_data
    ),
    file = file.path(
      DIR_RDS,
      paste0("cluster_", i, "_GSEA_all.rds")
    )
  )
  
  # --------------------------------------------------------------------------
  # 10.11 Summary table
  # --------------------------------------------------------------------------
  
  summary_table <- data.frame(
    Cluster = i,
    Total_Genes = nrow(diff_genes),
    Sig_Genes = sum(gene_volcano_data$significance != "NS", na.rm = TRUE),
    GO_GSEA_Pathways = ifelse(
      nrow(gsea_go_df) > 0,
      sum(gsea_go_df$qvalue < 0.05, na.rm = TRUE),
      0
    ),
    Reactome_GSEA_Pathways = ifelse(
      nrow(gsea_reactome_df) > 0,
      sum(gsea_reactome_df$qvalue < 0.05, na.rm = TRUE),
      0
    )
  )
  
  if (!file.exists(summary_file)) {
    write.csv(
      summary_table,
      file = summary_file,
      row.names = FALSE
    )
  } else {
    write.table(
      summary_table,
      file = summary_file,
      append = TRUE,
      sep = ",",
      row.names = FALSE,
      col.names = FALSE
    )
  }
  
  message("Cluster ", i, " completed.")
  print(summary_table)
}

# ============================================================================
# 11. 跨 cluster 汇总分析
# ============================================================================

message("\n========== Starting Cross-Cluster Analysis ==========")

all_clusters_go <- list()
all_clusters_reactome <- list()

for (i in cluster_vec) {
  
  go_file <- file.path(
    DIR_TABLE_GO,
    paste0("cluster_", i, "_GSEA_GO.csv")
  )
  
  if (file.exists(go_file)) {
    all_clusters_go[[paste0("Cluster_", i)]] <- read.csv(
      go_file,
      stringsAsFactors = FALSE
    ) %>%
      mutate(Cluster = paste0("Cluster_", i))
  }
  
  reactome_file <- file.path(
    DIR_TABLE_REACTOME,
    paste0("cluster_", i, "_GSEA_Reactome.csv")
  )
  
  if (file.exists(reactome_file)) {
    all_clusters_reactome[[paste0("Cluster_", i)]] <- read.csv(
      reactome_file,
      stringsAsFactors = FALSE
    ) %>%
      mutate(Cluster = paste0("Cluster_", i))
  }
}

all_go_combined <- bind_rows(all_clusters_go)
all_reactome_combined <- bind_rows(all_clusters_reactome)

safe_write_csv(
  all_go_combined,
  file.path(DIR_TABLE_SUMMARY, "all_clusters_GO_GSEA.csv")
)

safe_write_csv(
  all_reactome_combined,
  file.path(DIR_TABLE_SUMMARY, "all_clusters_Reactome_GSEA.csv")
)

# ============================================================================
# 12. 跨 cluster Reactome pathway volcano
# ============================================================================

pathway_prevalence <- data.frame()

if (nrow(all_reactome_combined) > 0) {
  
  message("Creating cross-cluster Reactome pathway volcano plot...")
  
  pathway_prevalence <- all_reactome_combined %>%
    filter(qvalue < 0.05) %>%
    group_by(Description) %>%
    summarise(
      n_clusters = n_distinct(Cluster),
      mean_NES = mean(NES, na.rm = TRUE),
      min_qvalue = min(qvalue, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    filter(n_clusters >= 3)
  
  if (nrow(pathway_prevalence) > 0) {
    
    cross_cluster_volcano_data <- all_reactome_combined %>%
      filter(Description %in% pathway_prevalence$Description) %>%
      group_by(Description) %>%
      summarise(
        mean_NES = mean(NES, na.rm = TRUE),
        mean_qvalue = mean(qvalue, na.rm = TRUE),
        n_clusters = n_distinct(Cluster),
        .groups = "drop"
      ) %>%
      mutate(
        log10q = -log10(mean_qvalue + 1e-300),
        pathway_category = classify_pathway_general(Description)
      )
    
    top_cross_pathways <- cross_cluster_volcano_data %>%
      arrange(desc(abs(mean_NES))) %>%
      slice_head(n = 20)
    
    p_cross_volcano <- ggplot(
      cross_cluster_volcano_data,
      aes(x = mean_NES, y = log10q)
    ) +
      geom_point(
        aes(color = pathway_category, size = n_clusters),
        alpha = 0.7
      ) +
      scale_color_manual(
        values = c(
          "Cell cycle" = "#E64B35",
          "DNA damage/repair" = "#F39B7F",
          "Immune/Inflammation" = "#4DBBD5",
          "Cell death" = "#00A087",
          "Metabolism" = "#3C5488",
          "Signaling" = "#8491B4",
          "Other" = "grey70"
        )
      ) +
      scale_size_continuous(range = c(3, 8)) +
      geom_hline(
        yintercept = -log10(0.05),
        linetype = "dashed",
        color = "grey30"
      ) +
      geom_vline(
        xintercept = 0,
        linetype = "solid",
        color = "grey30"
      ) +
      geom_text_repel(
        data = top_cross_pathways,
        aes(label = Description),
        size = 3,
        max.overlaps = 20,
        box.padding = 0.4,
        segment.color = "grey50"
      ) +
      labs(
        title = "Cross-Cluster Reactome Pathway Enrichment",
        subtitle = "Pathways significant in >= 3 clusters",
        x = "Mean Normalized Enrichment Score NES",
        y = "-Log10 Mean FDR q-value",
        color = "Pathway Category",
        size = "Number of Clusters"
      ) +
      theme_bw() +
      theme(
        legend.position = "right",
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        plot.subtitle = element_text(hjust = 0.5, size = 11),
        axis.title = element_text(size = 12)
      )
    
    safe_ggsave_pdf(
      p_cross_volcano,
      file.path(DIR_PLOT_CROSS, "cross_cluster_Reactome_volcano.pdf"),
      width = 14,
      height = 10
    )
  }
}

# ============================================================================
# 13. 跨 cluster Reactome heatmap
# ============================================================================

if (nrow(all_reactome_combined) > 0) {
  
  message("Creating cross-cluster Reactome heatmap...")
  
  pathway_counts <- all_reactome_combined %>%
    filter(qvalue < 0.05) %>%
    group_by(Description) %>%
    summarise(
      n_clusters = n_distinct(Cluster),
      .groups = "drop"
    ) %>%
    filter(n_clusters >= 3) %>%
    arrange(desc(n_clusters))
  
  if (nrow(pathway_counts) > 0) {
    
    nes_matrix <- all_reactome_combined %>%
      filter(Description %in% pathway_counts$Description) %>%
      select(Description, Cluster, NES) %>%
      pivot_wider(
        names_from = Cluster,
        values_from = NES,
        values_fill = 0
      )
    
    nes_mat <- as.matrix(nes_matrix[, -1])
    rownames(nes_mat) <- nes_matrix$Description
    
    pdf(
      file.path(DIR_PLOT_HEATMAP, "cross_cluster_Reactome_heatmap.pdf"),
      width = 10,
      height = 12
    )
    
    pheatmap(
      nes_mat,
      color = colorRampPalette(c("#4DBBD5", "white", "#E64B35"))(100),
      breaks = seq(-3, 3, length.out = 101),
      cluster_rows = TRUE,
      cluster_cols = TRUE,
      show_rownames = TRUE,
      show_colnames = TRUE,
      fontsize_row = 8,
      main = "GSEA Reactome NES Across Clusters"
    )
    
    dev.off()
  }
}

# ============================================================================
# 14. Overall summary plot
# ============================================================================

if (file.exists(summary_file)) {
  
  summary_data <- read.csv(summary_file, stringsAsFactors = FALSE)
  
  p_summary <- summary_data %>%
    pivot_longer(
      cols = c(
        GO_GSEA_Pathways,
        Reactome_GSEA_Pathways
      ),
      names_to = "Database",
      values_to = "Count"
    ) %>%
    mutate(
      Database = case_when(
        Database == "GO_GSEA_Pathways" ~ "GO",
        Database == "Reactome_GSEA_Pathways" ~ "Reactome"
      )
    ) %>%
    ggplot(aes(x = factor(Cluster), y = Count, fill = Database)) +
    geom_bar(stat = "identity", position = "dodge") +
    scale_fill_manual(
      values = c(
        "GO" = "#E64B35",
        "Reactome" = "#4DBBD5"
      )
    ) +
    labs(
      title = "Significant GSEA Pathways Across All Clusters",
      x = "Cluster",
      y = "Number of Significant Pathways q < 0.05",
      fill = "Database"
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "right"
    )
  
  safe_ggsave_pdf(
    p_summary,
    file.path(DIR_PLOT_CROSS, "overall_summary.pdf"),
    width = 12,
    height = 6
  )
}

# ============================================================================
# 15. Summary tables
# ============================================================================

if (nrow(all_reactome_combined) > 0) {
  
  top_pathways_all <- all_reactome_combined %>%
    filter(qvalue < 0.05) %>%
    group_by(Description) %>%
    summarise(
      n_clusters = n_distinct(Cluster),
      mean_NES = mean(NES, na.rm = TRUE),
      min_qvalue = min(qvalue, na.rm = TRUE),
      max_abs_NES = max(abs(NES), na.rm = TRUE),
      clusters = paste(unique(Cluster), collapse = ", "),
      .groups = "drop"
    ) %>%
    arrange(desc(n_clusters), desc(abs(mean_NES))) %>%
    slice_head(n = 50)
  
  write.csv(
    top_pathways_all,
    file = file.path(
      DIR_TABLE_SUMMARY,
      "top50_reactome_pathways_across_clusters.csv"
    ),
    row.names = FALSE
  )
}

# ============================================================================
# 16. Markdown report
# ============================================================================

message("Creating final markdown report...")

report_lines <- c(
  "# GSEA Analysis Report",
  "",
  paste0("**Analysis Date:** ", Sys.Date()),
  "",
  "## Output Directory",
  "",
  paste0("`", BASE_DIR, "`"),
  "",
  "## Summary Statistics",
  ""
)

if (file.exists(summary_file)) {
  
  summary_data <- read.csv(summary_file, stringsAsFactors = FALSE)
  
  for (cl in cluster_vec) {
    
    cluster_summary <- summary_data[summary_data$Cluster == cl, ]
    
    if (nrow(cluster_summary) > 0) {
      report_lines <- c(
        report_lines,
        paste0("### Cluster ", cl),
        paste0("- Total genes: ", cluster_summary$Total_Genes),
        paste0("- Significant genes: ", cluster_summary$Sig_Genes),
        paste0("- GO GSEA pathways: ", cluster_summary$GO_GSEA_Pathways),
        paste0("- Reactome GSEA pathways: ", cluster_summary$Reactome_GSEA_Pathways),
        ""
      )
    }
  }
}

report_lines <- c(
  report_lines,
  "",
  "## Cross-Cluster Reactome Pathways",
  ""
)

if (nrow(pathway_prevalence) > 0) {
  
  top_cross <- pathway_prevalence %>%
    arrange(desc(n_clusters)) %>%
    slice_head(n = 10)
  
  for (j in seq_len(nrow(top_cross))) {
    report_lines <- c(
      report_lines,
      paste0(
        j,
        ". ",
        top_cross$Description[j],
        " (",
        top_cross$n_clusters[j],
        " clusters, mean NES = ",
        round(top_cross$mean_NES[j], 2),
        ")"
      )
    )
  }
} else {
  report_lines <- c(
    report_lines,
    "No Reactome pathway significant in >= 3 clusters."
  )
}

report_lines <- c(
  report_lines,
  "",
  "## Main Output Files",
  "",
  "### Per-cluster tables",
  "- `01_tables/GO/cluster_X_GSEA_GO.csv`",
  "- `01_tables/Reactome/cluster_X_GSEA_Reactome.csv`",
  "",
  "### Per-cluster plots",
  "- `02_plots/gene_volcano/`",
  "- `02_plots/pathway_volcano/GO/`",
  "- `02_plots/pathway_volcano/Reactome/`",
  "- `02_plots/dotplot/`",
  "- `02_plots/ridgeplot/`",
  "- `02_plots/gsea_curve/`",
  "",
  "### Cross-cluster plots",
  "- `02_plots/cross_cluster/cross_cluster_Reactome_volcano.pdf`",
  "- `02_plots/heatmap/cross_cluster_Reactome_heatmap.pdf`",
  "- `02_plots/cross_cluster/overall_summary.pdf`",
  "",
  "### Netplot",
  "- `02_plots/netplot/GO/`",
  "- `02_plots/netplot/Reactome/`",
  "- `01_tables/Summary/netplot_tables/`",
  "",
  "### Summary tables",
  "- `01_tables/Summary/GSEA_summary.csv`",
  "- `01_tables/Summary/top50_reactome_pathways_across_clusters.csv`"
)

writeLines(
  report_lines,
  file.path(DIR_TABLE_SUMMARY, "GSEA_Analysis_Report.md")
)

# ============================================================================
# 17. Netplot 批量绘制
# ============================================================================

message("\n========== Starting GSEA Netplot Analysis ==========")

all_netplot_results <- list()

for (cl in cluster_vec) {
  
  message("\n========================================")
  message("Batch netplot for Cluster ", cl)
  message("========================================")
  
  obj <- read_cluster_gsea_rds(cl)
  
  if (is.null(obj)) {
    next
  }
  
  # --------------------------------------------------------------------------
  # GO netplot
  # --------------------------------------------------------------------------
  
  res_go <- tryCatch({
    plot_gsea_netplot(
      gsea_obj = obj$gsea_go,
      cluster_id = cl,
      database = "GO",
      top_n = 50,
      qvalue_cutoff = 0.05,
      min_shared_gene = 2,
      min_jaccard = 0.03,
      min_overlap = 0.10,
      label_top_n = 18,
      width = 15,
      height = 12
    )
  }, error = function(e) {
    message("Cluster ", cl, " GO netplot failed: ", e$message)
    return(NULL)
  })
  
  all_netplot_results[[paste0("Cluster_", cl, "_GO")]] <- res_go
  
  # --------------------------------------------------------------------------
  # Reactome netplot
  # --------------------------------------------------------------------------
  
  res_reactome <- tryCatch({
    plot_gsea_netplot(
      gsea_obj = obj$gsea_reactome,
      cluster_id = cl,
      database = "Reactome",
      top_n = 40,
      qvalue_cutoff = 0.05,
      min_shared_gene = 2,
      min_jaccard = 0.03,
      min_overlap = 0.10,
      label_top_n = 15,
      width = 14,
      height = 11
    )
  }, error = function(e) {
    message("Cluster ", cl, " Reactome netplot failed: ", e$message)
    return(NULL)
  })
  
  all_netplot_results[[paste0("Cluster_", cl, "_Reactome")]] <- res_reactome
}

saveRDS(
  all_netplot_results,
  file = file.path(
    DIR_NETPLOT_TABLE,
    "all_clusters_GSEA_netplot_results.rds"
  )
)

# ============================================================================
# 18. 完成
# ============================================================================

cat("\n========================================\n")
cat("All GSEA GO + Reactome + Netplot analyses completed successfully!\n")
cat("Results saved in:\n")
cat(BASE_DIR, "\n")
cat("Main report:\n")
cat(file.path(DIR_TABLE_SUMMARY, "GSEA_Analysis_Report.md"), "\n")
cat("Netplot figures:\n")
cat(DIR_NETPLOT, "\n")
cat("Netplot node/edge tables:\n")
cat(DIR_NETPLOT_TABLE, "\n")
cat("========================================\n")
