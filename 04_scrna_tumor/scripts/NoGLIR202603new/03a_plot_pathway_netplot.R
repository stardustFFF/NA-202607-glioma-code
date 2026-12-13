# ============================================================================
# 人胶质瘤细胞系 GSEA结果 netplot 脚本
#
# 适配输入:
#   outputs/res0.6/cluster_enrichment/GSEA/cluster_0_GSEA_GO.csv
#   outputs/res0.6/cluster_enrichment/GSEA/cluster_0_GSEA_KEGG.csv
#   outputs/res0.6/cluster_enrichment/GSEA/cluster_0_GSEA_Reactome.csv
#   ...
#
# 输出:
#   outputs/res0.6/cluster_enrichment/GSEA/Netplot/
#
# 图形含义:
#   node = enriched pathway
#   node size = setSize
#   node color = qvalue or p.adjust
#   edge = shared core_enrichment genes
#   edge width = overlap coefficient
#   ellipse = pathway module/community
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
  library(grid)
})

# ----------------------------------------------------------------------------
# 1. 路径设置
# ----------------------------------------------------------------------------

GSEA_DIR <- "outputs/res0.6/cluster_enrichment/GSEA"
NETPLOT_DIR <- file.path(GSEA_DIR, "Netplot")

dir.create(NETPLOT_DIR, recursive = TRUE, showWarnings = FALSE)

# 你的cluster范围
cluster_vec <- 0:9

# 数据库
db_vec <- c("GO", "KEGG", "Reactome")

cat("GSEA netplot 输出目录:\n")
cat("  ", NETPLOT_DIR, "\n
")

# ----------------------------------------------------------------------------
# 2. 工具函数
# ----------------------------------------------------------------------------

split_gene_string <- function(x) {
  x <- as.character(x)
  
  if (length(x) == 0 || is.na(x) || x == "") {
    return(character(0))
  }
  
  # clusterProfiler GSEA的 core_enrichment 一般用 / 分隔
  x <- gsub(";", "/", x)
  x <- gsub(",", "/", x)
  
  genes <- unlist(strsplit(x, "/"))
  genes <- trimws(genes)
  genes <- genes[genes != ""]
  
  unique(genes)
}

calc_pair_similarity <- function(gene_list_1, gene_list_2) {
  
  inter_n <- length(intersect(gene_list_1, gene_list_2))
  union_n <- length(union(gene_list_1, gene_list_2))
  min_n <- min(length(gene_list_1), length(gene_list_2))
  
  jaccard <- ifelse(union_n > 0, inter_n / union_n, 0)
  overlap_coef <- ifelse(min_n > 0, inter_n / min_n, 0)
  
  c(
    shared_gene_n = inter_n,
    jaccard = jaccard,
    overlap_coef = overlap_coef
  )
}

make_module_label <- function(terms) {
  
  stop_words <- c(
    "by", "of", "the", "and", "or", "to", "in", "on", "with", "via",
    "pathway", "pathways", "signaling", "signal", "cycle", "process",
    "regulation", "positive", "negative", "response", "responses",
    "cellular", "cell", "cells", "human", "homo", "sapiens",
    "system", "biological", "activity", "metabolism", "organization",
    "development", "associated", "dependent", "mediated", "protein",
    "complex", "factor", "gene", "genes"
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

read_one_gsea_file <- function(cluster_id, database) {
  
  file <- file.path(
    GSEA_DIR,
    paste0("cluster_", cluster_id, "_GSEA_", database, ".csv")
  )
  
  if (!file.exists(file)) {
    cat("文件不存在，跳过: ", file, "\n")
    return(NULL)
  }
  
  df <- read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)
  
  if (nrow(df) == 0) {
    cat("文件为空，跳过: ", file, "\n")
    return(NULL)
  }
  
  # write.csv 默认可能生成第一列 rownames，例如 X
  # 不影响分析，这里不强制删除
  
  df$Cluster <- cluster_id
  df$Database <- database
  
  return(df)
}

# ----------------------------------------------------------------------------
# 3. 核心函数：单个cluster、单个数据库的GSEA pathway netplot
# ----------------------------------------------------------------------------

plot_gsea_pathway_netplot <- function(
    cluster_id,
    database = "KEGG",
    top_n = 30,
    q_cutoff = 0.05,
    use_qvalue = TRUE,
    min_shared_gene = 2,
    min_jaccard = 0.04,
    min_overlap = 0.12,
    label_top_n = 12,
    remove_broad_terms = TRUE,
    width = 15,
    height = 11,
    layout_seed = 123
) {
  
  cat("========================================\n")
  cat("绘制 GSEA pathway netplot
")
  cat("Cluster:", cluster_id, "\n")
  cat("Database:", database, "\n")
  cat("========================================\n")
  
  df <- read_one_gsea_file(cluster_id, database)
  
  if (is.null(df) || nrow(df) == 0) {
    cat("没有可用结果，跳过。\n
")
    return(NULL)
  }
  
  required_cols <- c("ID", "Description", "NES", "core_enrichment")
  missing_cols <- setdiff(required_cols, colnames(df))
  
  if (length(missing_cols) > 0) {
    cat("缺少必要列，跳过: ", paste(missing_cols, collapse = ", "), "\n
")
    return(NULL)
  }
  
  # 确定显著性列
  sig_col <- NULL
  
  if (use_qvalue && "qvalue" %in% colnames(df)) {
    sig_col <- "qvalue"
  } else if ("p.adjust" %in% colnames(df)) {
    sig_col <- "p.adjust"
  } else if ("qvalue" %in% colnames(df)) {
    sig_col <- "qvalue"
  } else if ("pvalue" %in% colnames(df)) {
    sig_col <- "pvalue"
  } else {
    cat("没有 qvalue / p.adjust / pvalue 列，跳过。\n
")
    return(NULL)
  }
  
  cat("用于显著性筛选和颜色映射的列:", sig_col, "\n")
  
  if (!"setSize" %in% colnames(df)) {
    df$setSize <- sapply(df$core_enrichment, function(x) length(split_gene_string(x)))
  }
  
  # 去掉过宽泛的term
  if (remove_broad_terms) {
    
    broad_pattern <- paste(
      c(
        "^cellular process$",
        "^biological process$",
        "^metabolic process$",
        "^cellular metabolic process$",
        "^primary metabolic process$",
        "^organic substance metabolic process$",
        "^cellular component organization$",
        "^cellular component organization or biogenesis$",
        "^regulation of biological process$",
        "^response to stimulus$",
        "^immune system process$"
      ),
      collapse = "|"
    )
    
    df <- df %>%
      filter(!str_detect(tolower(Description), tolower(broad_pattern)))
  }
  
  # 筛选并排序
  df <- df %>%
    mutate(
      SigValue = as.numeric(.data[[sig_col]]),
      NES = as.numeric(NES),
      setSize = as.numeric(setSize),
      Direction = ifelse(NES > 0, "Activated", "Suppressed")
    ) %>%
    filter(!is.na(SigValue), SigValue <= q_cutoff) %>%
    arrange(SigValue) %>%
    slice_head(n = top_n) %>%
    mutate(
      TermID = make.unique(as.character(ID)),
      Term = Description,
      GeneSet = lapply(core_enrichment, split_gene_string),
      CoreGeneCount = sapply(GeneSet, length)
    ) %>%
    filter(CoreGeneCount > 0)
  
  if (nrow(df) < 2) {
    cat("显著通路少于2个，无法构建网络。\n
")
    return(NULL)
  }
  
  cat("用于绘图的通路数:", nrow(df), "\n")
  
  # --------------------------------------------------------------------------
  # 构建edge表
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
        shared_gene_n = as.numeric(sim["shared_gene_n"]),
        jaccard = as.numeric(sim["jaccard"]),
        overlap_coef = as.numeric(sim["overlap_coef"]),
        stringsAsFactors = FALSE
      )
      
      idx <- idx + 1
    }
  }
  
  all_edges <- bind_rows(edge_list)
  
  edges <- all_edges %>%
    filter(
      shared_gene_n >= min_shared_gene,
      jaccard >= min_jaccard | overlap_coef >= min_overlap
    )
  
  # 如果边太少，自动放宽阈值
  if (nrow(edges) < 2) {
    cat("边数量过少，自动放宽网络阈值。\n")
    
    edges <- all_edges %>%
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
  # 构建node表
  # --------------------------------------------------------------------------
  
  nodes <- df %>%
    transmute(
      name = TermID,
      ID = ID,
      Term = Term,
      Description = Description,
      NES = NES,
      Direction = Direction,
      setSize = setSize,
      CoreGeneCount = CoreGeneCount,
      SigValue = SigValue,
      pvalue = if ("pvalue" %in% colnames(df)) pvalue else NA,
      p.adjust = if ("p.adjust" %in% colnames(df)) p.adjust else NA,
      qvalue = if ("qvalue" %in% colnames(df)) qvalue else NA,
      core_enrichment = core_enrichment,
      Cluster = Cluster,
      Database = Database
    )
  
  # 只保留有边的节点
  node_keep <- unique(c(edges$from, edges$to))
  
  nodes <- nodes %>%
    filter(name %in% node_keep)
  
  edges <- edges %>%
    filter(from %in% nodes$name, to %in% nodes$name)
  
  if (nrow(nodes) < 2 || nrow(edges) == 0) {
    cat("过滤后节点或边不足，跳过。\n
")
    return(NULL)
  }
  
  # --------------------------------------------------------------------------
  # igraph + Louvain社区聚类
  # --------------------------------------------------------------------------
  
  g <- graph_from_data_frame(
    d = edges,
    vertices = nodes,
    directed = FALSE
  )
  
  E(g)$weight <- E(g)$overlap_coef
  
  comm <- cluster_louvain(g, weights = E(g)$weight)
  V(g)$module <- as.factor(membership(comm))
  
  node_module_df <- data.frame(
    name = V(g)$name,
    module = as.factor(V(g)$module),
    stringsAsFactors = FALSE
  )
  
  nodes <- nodes %>%
    left_join(node_module_df, by = "name")
  
  # --------------------------------------------------------------------------
  # 保存nodes和edges
  # --------------------------------------------------------------------------
  
  prefix <- paste0(
    "cluster_", cluster_id,
    "_GSEA_", database,
    "_top", top_n,
    "_q", q_cutoff
  )
  
  prefix <- gsub("[^A-Za-z0-9_\\-\\.]", "_", prefix)
  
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
  # ggraph布局
  # --------------------------------------------------------------------------
  
  tg <- as_tbl_graph(g)
  
  set.seed(layout_seed)
  layout_df <- create_layout(tg, layout = "fr")
  
  layout_node_df <- as.data.frame(layout_df)
  
  # 防御性补充module
  if (!"module" %in% colnames(layout_node_df)) {
    layout_node_df <- layout_node_df %>%
      left_join(node_module_df, by = "name")
  }
  
  # 防御性补充节点属性
  need_cols <- setdiff(
    c(
      "Term", "Description", "NES", "Direction", "setSize",
      "CoreGeneCount", "SigValue", "qvalue", "p.adjust", "pvalue",
      "core_enrichment", "Database", "Cluster"
    ),
    colnames(layout_node_df)
  )
  
  if (length(need_cols) > 0) {
    layout_node_df <- layout_node_df %>%
      left_join(
        nodes %>%
          dplyr::select(name, any_of(need_cols)),
        by = "name"
      )
  }
  
  layout_node_df$module <- as.factor(layout_node_df$module)
  
  # 模块标签
  module_label_df <- layout_node_df %>%
    group_by(module) %>%
    summarise(
      x = median(x, na.rm = TRUE),
      y = median(y, na.rm = TRUE),
      module_label = make_module_label(Term),
      n_terms = n(),
      .groups = "drop"
    )
  
  # 标记最显著通路
  label_terms <- nodes %>%
    arrange(SigValue) %>%
    slice_head(n = min(label_top_n, n())) %>%
    pull(name)
  
  layout_node_df <- layout_node_df %>%
    mutate(
      show_label = name %in% label_terms,
      Term_label = str_wrap(Term, width = 32)
    )
  
  # --------------------------------------------------------------------------
  # 绘图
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
      color = "grey35",
      show.legend = TRUE
    ) +
    scale_edge_width(
      range = c(0.3, 2.8),
      name = "overlap"
    ) +
    scale_edge_alpha(
      range = c(0.20, 0.75),
      guide = "none"
    ) +
    
    geom_point(
      data = layout_node_df,
      aes(
        x = x,
        y = y,
        size = setSize,
        color = SigValue
      ),
      alpha = 0.95
    ) +
    
    scale_size_continuous(
      range = c(3, 10),
      name = "setSize"
    ) +
    scale_color_viridis_c(
      option = "plasma",
      direction = -1,
      name = sig_col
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
      size = 4.0,
      color = "black",
      fontface = "bold",
      bg.color = "white",
      bg.r = 0.15,
      box.padding = 0.55,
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
      size = 4.8,
      alpha = 0.82,
      show.legend = FALSE,
      max.overlaps = Inf
    ) +
    
    labs(
      title = paste0(
        "Cluster ", cluster_id,
        " GSEA ", database,
        " pathway similarity network"
      ),
      subtitle = paste0(
        "Top ", top_n,
        " significant terms | node color = ",
        sig_col,
        " | edge = shared core genes"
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
  png_file <- file.path(NETPLOT_DIR, paste0(prefix, "_pathway_netplot.png"))
  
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
  
  ggsave(
    filename = png_file,
    plot = p,
    width = width,
    height = height,
    dpi = 300
  )
  
  cat("netplot 已保存:\n")
  cat("  ", pdf_file, "\n")
  cat("  ", tiff_file, "\n")
  cat("  ", png_file, "\n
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
# 4. 可选函数：单个cluster整合 GO + KEGG + Reactome 一起画
# ----------------------------------------------------------------------------

plot_combined_gsea_netplot <- function(
    cluster_id,
    databases = c("GO", "KEGG", "Reactome"),
    top_n_each_db = 15,
    q_cutoff = 0.05,
    min_shared_gene = 2,
    min_jaccard = 0.04,
    min_overlap = 0.12,
    label_top_n = 18,
    width = 16,
    height = 12,
    layout_seed = 123
) {
  
  cat("========================================\n")
  cat("绘制整合 GSEA netplot
")
  cat("Cluster:", cluster_id, "\n")
  cat("Databases:", paste(databases, collapse = ", "), "\n")
  cat("========================================\n")
  
  df_list <- list()
  
  for (db in databases) {
    
    tmp <- read_one_gsea_file(cluster_id, db)
    
    if (is.null(tmp) || nrow(tmp) == 0) next
    
    if (!all(c("ID", "Description", "NES", "core_enrichment") %in% colnames(tmp))) {
      next
    }
    
    if (!"qvalue" %in% colnames(tmp)) {
      if ("p.adjust" %in% colnames(tmp)) {
        tmp$qvalue <- tmp$p.adjust
      } else {
        next
      }
    }
    
    if (!"setSize" %in% colnames(tmp)) {
      tmp$setSize <- sapply(tmp$core_enrichment, function(x) length(split_gene_string(x)))
    }
    
    tmp2 <- tmp %>%
      mutate(
        qvalue = as.numeric(qvalue),
        NES = as.numeric(NES),
        setSize = as.numeric(setSize),
        Database = db,
        TermID = paste0(db, "_", make.unique(as.character(ID)))
      ) %>%
      filter(!is.na(qvalue), qvalue <= q_cutoff) %>%
      arrange(qvalue) %>%
      slice_head(n = top_n_each_db)
    
    df_list[[db]] <- tmp2
  }
  
  df <- bind_rows(df_list)
  
  if (nrow(df) < 2) {
    cat("整合后显著通路少于2个，跳过。\n
")
    return(NULL)
  }
  
  df <- df %>%
    mutate(
      Term = Description,
      GeneSet = lapply(core_enrichment, split_gene_string),
      CoreGeneCount = sapply(GeneSet, length),
      Direction = ifelse(NES > 0, "Activated", "Suppressed")
    ) %>%
    filter(CoreGeneCount > 0)
  
  if (nrow(df) < 2) {
    cat("有效core gene通路少于2个，跳过。\n
")
    return(NULL)
  }
  
  cat("用于整合netplot的通路数:", nrow(df), "\n")
  
  # 构建边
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
        from_db = df$Database[i],
        to_db = df$Database[j],
        shared_gene_n = as.numeric(sim["shared_gene_n"]),
        jaccard = as.numeric(sim["jaccard"]),
        overlap_coef = as.numeric(sim["overlap_coef"]),
        stringsAsFactors = FALSE
      )
      
      idx <- idx + 1
    }
  }
  
  all_edges <- bind_rows(edge_list)
  
  edges <- all_edges %>%
    filter(
      shared_gene_n >= min_shared_gene,
      jaccard >= min_jaccard | overlap_coef >= min_overlap
    )
  
  if (nrow(edges) < 2) {
    cat("边数量过少，自动放宽网络阈值。\n")
    
    edges <- all_edges %>%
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
  
  nodes <- df %>%
    transmute(
      name = TermID,
      ID = ID,
      Term = Term,
      Description = Description,
      Database = Database,
      NES = NES,
      Direction = Direction,
      setSize = setSize,
      CoreGeneCount = CoreGeneCount,
      qvalue = qvalue,
      core_enrichment = core_enrichment
    )
  
  node_keep <- unique(c(edges$from, edges$to))
  
  nodes <- nodes %>%
    filter(name %in% node_keep)
  
  edges <- edges %>%
    filter(from %in% nodes$name, to %in% nodes$name)
  
  g <- graph_from_data_frame(
    d = edges,
    vertices = nodes,
    directed = FALSE
  )
  
  E(g)$weight <- E(g)$overlap_coef
  
  comm <- cluster_louvain(g, weights = E(g)$weight)
  V(g)$module <- as.factor(membership(comm))
  
  node_module_df <- data.frame(
    name = V(g)$name,
    module = as.factor(V(g)$module),
    stringsAsFactors = FALSE
  )
  
  nodes <- nodes %>%
    left_join(node_module_df, by = "name")
  
  prefix <- paste0(
    "cluster_", cluster_id,
    "_GSEA_combined_GO_KEGG_Reactome"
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
  
  tg <- as_tbl_graph(g)
  
  set.seed(layout_seed)
  layout_df <- create_layout(tg, layout = "fr")
  
  layout_node_df <- as.data.frame(layout_df)
  
  if (!"module" %in% colnames(layout_node_df)) {
    layout_node_df <- layout_node_df %>%
      left_join(node_module_df, by = "name")
  }
  
  need_cols <- setdiff(
    c(
      "Term", "Description", "Database", "NES", "Direction",
      "setSize", "CoreGeneCount", "qvalue", "core_enrichment"
    ),
    colnames(layout_node_df)
  )
  
  if (length(need_cols) > 0) {
    layout_node_df <- layout_node_df %>%
      left_join(
        nodes %>%
          dplyr::select(name, any_of(need_cols)),
        by = "name"
      )
  }
  
  layout_node_df$module <- as.factor(layout_node_df$module)
  
  module_label_df <- layout_node_df %>%
    group_by(module) %>%
    summarise(
      x = median(x, na.rm = TRUE),
      y = median(y, na.rm = TRUE),
      module_label = make_module_label(Term),
      n_terms = n(),
      .groups = "drop"
    )
  
  label_terms <- nodes %>%
    arrange(qvalue) %>%
    slice_head(n = min(label_top_n, n())) %>%
    pull(name)
  
  layout_node_df <- layout_node_df %>%
    mutate(
      show_label = name %in% label_terms,
      Term_label = str_wrap(Term, width = 32)
    )
  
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
      color = "grey35"
    ) +
    scale_edge_width(
      range = c(0.3, 2.8),
      name = "overlap"
    ) +
    scale_edge_alpha(
      range = c(0.20, 0.75),
      guide = "none"
    ) +
    
    geom_point(
      data = layout_node_df,
      aes(
        x = x,
        y = y,
        size = setSize,
        color = qvalue,
        shape = Database
      ),
      alpha = 0.95
    ) +
    
    scale_size_continuous(
      range = c(3, 10),
      name = "setSize"
    ) +
    scale_color_viridis_c(
      option = "plasma",
      direction = -1,
      name = "qvalue"
    ) +
    scale_shape_manual(
      values = c(
        "GO" = 16,
        "KEGG" = 17,
        "Reactome" = 15
      )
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
      size = 4.0,
      color = "black",
      fontface = "bold",
      bg.color = "white",
      bg.r = 0.15,
      box.padding = 0.55,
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
      size = 4.8,
      alpha = 0.82,
      show.legend = FALSE,
      max.overlaps = Inf
    ) +
    
    labs(
      title = paste0(
        "Cluster ", cluster_id,
        " combined GSEA pathway similarity network"
      ),
      subtitle = paste0(
        "GO + KEGG + Reactome | Top ",
        top_n_each_db,
        " terms per database"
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
  png_file <- file.path(NETPLOT_DIR, paste0(prefix, "_pathway_netplot.png"))
  
  ggsave(pdf_file, p, width = width, height = height)
  ggsave(tiff_file, p, width = width, height = height, dpi = 300, compression = "lzw")
  ggsave(png_file, p, width = width, height = height, dpi = 300)
  
  cat("整合netplot已保存:\n")
  cat("  ", pdf_file, "\n")
  cat("  ", tiff_file, "\n")
  cat("  ", png_file, "\n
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
# 5. 单个示例：Cluster 0 KEGG GSEA netplot
# ----------------------------------------------------------------------------

res_c0_kegg <- plot_gsea_pathway_netplot(
  cluster_id = 0,
  database = "KEGG",
  top_n = 30,
  q_cutoff = 0.05,
  min_shared_gene = 2,
  min_jaccard = 0.04,
  min_overlap = 0.12,
  label_top_n = 12,
  remove_broad_terms = TRUE,
  width = 15,
  height = 11
)

# ----------------------------------------------------------------------------
# 6. 单个示例：Cluster 0 Reactome GSEA netplot
# ----------------------------------------------------------------------------

res_c0_reactome <- plot_gsea_pathway_netplot(
  cluster_id = 0,
  database = "Reactome",
  top_n = 30,
  q_cutoff = 0.05,
  min_shared_gene = 2,
  min_jaccard = 0.04,
  min_overlap = 0.12,
  label_top_n = 12,
  remove_broad_terms = TRUE,
  width = 15,
  height = 11
)

# ----------------------------------------------------------------------------
# 7. 单个示例：Cluster 0 GO GSEA netplot
# ----------------------------------------------------------------------------
# GO通常term很多，网络容易很密，建议top_n不要太大。

res_c0_go <- plot_gsea_pathway_netplot(
  cluster_id = 0,
  database = "GO",
  top_n = 40,
  q_cutoff = 0.05,
  min_shared_gene = 2,
  min_jaccard = 0.05,
  min_overlap = 0.15,
  label_top_n = 15,
  remove_broad_terms = TRUE,
  width = 16,
  height = 12
)

# ----------------------------------------------------------------------------
# 8. 单个示例：Cluster 0 整合 GO + KEGG + Reactome netplot
# ----------------------------------------------------------------------------

res_c0_combined <- plot_combined_gsea_netplot(
  cluster_id = 0,
  databases = c("GO", "KEGG", "Reactome"),
  top_n_each_db = 12,
  q_cutoff = 0.05,
  min_shared_gene = 2,
  min_jaccard = 0.04,
  min_overlap = 0.12,
  label_top_n = 18,
  width = 16,
  height = 12
)

# ----------------------------------------------------------------------------
# 9. 批量绘制：所有cluster × GO/KEGG/Reactome
# ----------------------------------------------------------------------------

batch_single_results <- list()

for (cl in cluster_vec) {
  
  for (db in db_vec) {
    
    cat("\n----------------------------------------\n")
    cat("批量绘制:", "Cluster", cl, db, "\n")
    cat("----------------------------------------\n")
    
    tmp <- tryCatch({
      
      # 针对不同数据库设置略有不同
      if (db == "GO") {
        plot_gsea_pathway_netplot(
          cluster_id = cl,
          database = db,
          top_n = 40,
          q_cutoff = 0.05,
          min_shared_gene = 2,
          min_jaccard = 0.05,
          min_overlap = 0.15,
          label_top_n = 15,
          remove_broad_terms = TRUE,
          width = 16,
          height = 12
        )
      } else if (db == "KEGG") {
        plot_gsea_pathway_netplot(
          cluster_id = cl,
          database = db,
          top_n = 30,
          q_cutoff = 0.05,
          min_shared_gene = 2,
          min_jaccard = 0.04,
          min_overlap = 0.12,
          label_top_n = 12,
          remove_broad_terms = TRUE,
          width = 15,
          height = 11
        )
      } else {
        plot_gsea_pathway_netplot(
          cluster_id = cl,
          database = db,
          top_n = 30,
          q_cutoff = 0.05,
          min_shared_gene = 2,
          min_jaccard = 0.04,
          min_overlap = 0.12,
          label_top_n = 12,
          remove_broad_terms = TRUE,
          width = 15,
          height = 11
        )
      }
      
    }, error = function(e) {
      message("绘图失败: Cluster ", cl, " ", db, " : ", e$message)
      return(NULL)
    })
    
    batch_single_results[[paste("Cluster", cl, db, sep = "_")]] <- tmp
  }
}

saveRDS(
  batch_single_results,
  file.path(NETPLOT_DIR, "batch_single_database_GSEA_netplot_results.rds")
)

# ----------------------------------------------------------------------------
# 10. 批量绘制：每个cluster整合 GO + KEGG + Reactome
# ----------------------------------------------------------------------------

batch_combined_results <- list()

for (cl in cluster_vec) {
  
  cat("\n----------------------------------------\n")
  cat("批量绘制整合netplot:", "Cluster", cl, "\n")
  cat("----------------------------------------\n")
  
  tmp <- tryCatch({
    
    plot_combined_gsea_netplot(
      cluster_id = cl,
      databases = c("GO", "KEGG", "Reactome"),
      top_n_each_db = 12,
      q_cutoff = 0.05,
      min_shared_gene = 2,
      min_jaccard = 0.04,
      min_overlap = 0.12,
      label_top_n = 18,
      width = 16,
      height = 12
    )
    
  }, error = function(e) {
    message("整合netplot绘图失败: Cluster ", cl, " : ", e$message)
    return(NULL)
  })
  
  batch_combined_results[[paste0("Cluster_", cl, "_combined")]] <- tmp
}

saveRDS(
  batch_combined_results,
  file.path(NETPLOT_DIR, "batch_combined_GSEA_netplot_results.rds")
)

cat("\n========================================\n")
cat("所有人胶质瘤细胞系 GSEA netplot 绘制完成。\n")
cat("输出目录:\n")
cat("  ", NETPLOT_DIR, "\n")
cat("========================================\n")
