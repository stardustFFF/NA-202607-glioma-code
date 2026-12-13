# ============================================================================
# GSEA分析和通路火山图可视化脚本
# GO + Reactome + Aging pathway
# 目录整理版 + 容错版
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
})

# ----------------------------------------------------------------------------
# 1. 基础参数
# ----------------------------------------------------------------------------

INPUT_FILE <- "outputs/res0.6/All2510.6Marker.csv"

BASE_DIR <- "outputs/res0.6/cluster_enrichment20260507/GSEA"

DIR_RANKED <- file.path(BASE_DIR, "00_ranked_gene")

DIR_TABLE <- file.path(BASE_DIR, "01_tables")
DIR_TABLE_GO <- file.path(DIR_TABLE, "GO")
DIR_TABLE_REACTOME <- file.path(DIR_TABLE, "Reactome")
DIR_TABLE_AGING <- file.path(DIR_TABLE, "Aging")
DIR_TABLE_SUMMARY <- file.path(DIR_TABLE, "Summary")

DIR_PLOT <- file.path(BASE_DIR, "02_plots")
DIR_PLOT_GENE_VOLCANO <- file.path(DIR_PLOT, "gene_volcano")
DIR_PLOT_PATHWAY_VOLCANO <- file.path(DIR_PLOT, "pathway_volcano")
DIR_PLOT_GO_VOLCANO <- file.path(DIR_PLOT_PATHWAY_VOLCANO, "GO")
DIR_PLOT_REACTOME_VOLCANO <- file.path(DIR_PLOT_PATHWAY_VOLCANO, "Reactome")
DIR_PLOT_AGING_VOLCANO <- file.path(DIR_PLOT_PATHWAY_VOLCANO, "Aging")

DIR_PLOT_DOTPLOT <- file.path(DIR_PLOT, "dotplot")
DIR_PLOT_DOTPLOT_GO <- file.path(DIR_PLOT_DOTPLOT, "GO")
DIR_PLOT_DOTPLOT_REACTOME <- file.path(DIR_PLOT_DOTPLOT, "Reactome")

DIR_PLOT_RIDGEPLOT <- file.path(DIR_PLOT, "ridgeplot")
DIR_PLOT_RIDGEPLOT_GO <- file.path(DIR_PLOT_RIDGEPLOT, "GO")
DIR_PLOT_RIDGEPLOT_REACTOME <- file.path(DIR_PLOT_RIDGEPLOT, "Reactome")

DIR_PLOT_GSEA_CURVE <- file.path(DIR_PLOT, "gsea_curve")
DIR_PLOT_CROSS <- file.path(DIR_PLOT, "cross_cluster")
DIR_PLOT_HEATMAP <- file.path(DIR_PLOT, "heatmap")

DIR_RDS <- file.path(BASE_DIR, "03_rds")

dir_vec <- c(
  BASE_DIR,
  DIR_RANKED,
  DIR_TABLE,
  DIR_TABLE_GO,
  DIR_TABLE_REACTOME,
  DIR_TABLE_AGING,
  DIR_TABLE_SUMMARY,
  DIR_PLOT,
  DIR_PLOT_GENE_VOLCANO,
  DIR_PLOT_PATHWAY_VOLCANO,
  DIR_PLOT_GO_VOLCANO,
  DIR_PLOT_REACTOME_VOLCANO,
  DIR_PLOT_AGING_VOLCANO,
  DIR_PLOT_DOTPLOT,
  DIR_PLOT_DOTPLOT_GO,
  DIR_PLOT_DOTPLOT_REACTOME,
  DIR_PLOT_RIDGEPLOT,
  DIR_PLOT_RIDGEPLOT_GO,
  DIR_PLOT_RIDGEPLOT_REACTOME,
  DIR_PLOT_GSEA_CURVE,
  DIR_PLOT_CROSS,
  DIR_PLOT_HEATMAP,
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

# ----------------------------------------------------------------------------
# 2. 辅助函数
# ----------------------------------------------------------------------------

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
    message("保存图片失败: ", filename)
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
  
  # 如果同一个symbol重复，取均值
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
    message("SYMBOL转ENTREZ失败: ", e$message)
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

classify_aging_pathway <- function(description) {
  case_when(
    grepl("cell cycle|mitotic", description, ignore.case = TRUE) ~ "Cell cycle arrest",
    grepl("DNA damage|DNA repair|p53", description, ignore.case = TRUE) ~ "DNA damage response",
    grepl("senescence|SASP", description, ignore.case = TRUE) ~ "Senescence",
    grepl("apoptosis|cell death", description, ignore.case = TRUE) ~ "Apoptosis",
    grepl("inflammation|immune", description, ignore.case = TRUE) ~ "Inflammation",
    grepl("oxidative|mitochondria", description, ignore.case = TRUE) ~ "Oxidative stress",
    grepl("autophagy", description, ignore.case = TRUE) ~ "Autophagy",
    TRUE ~ "Other aging"
  )
}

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
      y = "-Log10(Adjusted P-value)",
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
    geom_point(aes(color = pathway_category, size = significance), alpha = 0.7) +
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
      x = "Normalized Enrichment Score (NES)",
      y = "-Log10(FDR q-value)",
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
  
  out_dir <- ifelse(database == "GO", DIR_PLOT_GO_VOLCANO, DIR_PLOT_REACTOME_VOLCANO)
  
  outfile <- file.path(
    out_dir,
    paste0("cluster_", cluster_id, "_", database, "_pathway_volcano.pdf")
  )
  
  safe_ggsave_pdf(p, outfile, width = 14, height = 10)
  
  return(plot_df)
}

plot_aging_volcano <- function(aging_pathways, cluster_id) {
  
  if (nrow(aging_pathways) == 0) return(NULL)
  
  aging_volcano_data <- aging_pathways %>%
    mutate(
      log10q = -log10(qvalue + 1e-300),
      significance = case_when(
        qvalue < 0.001 ~ "q < 0.001",
        qvalue < 0.01 ~ "q < 0.01",
        qvalue < 0.05 ~ "q < 0.05",
        TRUE ~ "NS"
      ),
      aging_category = classify_aging_pathway(Description)
    )
  
  top_aging_pathways <- aging_volcano_data %>%
    filter(qvalue < gsea_q_cutoff_report) %>%
    arrange(desc(abs(NES))) %>%
    slice_head(n = 15)
  
  p <- ggplot(aging_volcano_data, aes(x = NES, y = log10q)) +
    geom_point(
      aes(
        color = aging_category,
        size = significance,
        shape = Database
      ),
      alpha = 0.8
    ) +
    scale_color_manual(
      values = c(
        "Cell cycle arrest" = "#E64B35",
        "DNA damage response" = "#F39B7F",
        "Senescence" = "#DC0000",
        "Apoptosis" = "#00A087",
        "Inflammation" = "#4DBBD5",
        "Oxidative stress" = "#3C5488",
        "Autophagy" = "#8491B4",
        "Other aging" = "grey60"
      )
    ) +
    scale_size_manual(
      values = c(
        "q < 0.001" = 5,
        "q < 0.01" = 4,
        "q < 0.05" = 3,
        "NS" = 2
      )
    ) +
    scale_shape_manual(values = c("GO" = 16, "Reactome" = 17)) +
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
      data = top_aging_pathways,
      aes(label = Description),
      size = 2.5,
      max.overlaps = 15,
      box.padding = 0.4,
      segment.color = "grey50"
    ) +
    labs(
      title = paste0("Cluster ", cluster_id, " - Aging-Related Pathways GSEA"),
      subtitle = paste0(
        "Total: ",
        nrow(aging_pathways),
        " pathways | Significant: ",
        sum(aging_pathways$qvalue < 0.05, na.rm = TRUE)
      ),
      x = "Normalized Enrichment Score (NES)",
      y = "-Log10(FDR q-value)",
      color = "Aging Process",
      size = "Significance",
      shape = "Database"
    ) +
    theme_bw() +
    theme(
      legend.position = "right",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 10),
      axis.title = element_text(size = 12),
      legend.text = element_text(size = 8)
    )
  
  outfile <- file.path(
    DIR_PLOT_AGING_VOLCANO,
    paste0("cluster_", cluster_id, "_aging_pathway_volcano.pdf")
  )
  
  safe_ggsave_pdf(p, outfile, width = 14, height = 10)
  
  return(aging_volcano_data)
}

# ----------------------------------------------------------------------------
# 3. 读取输入数据
# ----------------------------------------------------------------------------

cat("========================================\n")
cat("GSEA GO + Reactome + Aging pathway analysis
")
cat("Input file:", INPUT_FILE, "\n")
cat("Output dir:", BASE_DIR, "\n")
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

# ----------------------------------------------------------------------------
# 4. 主循环：每个cluster单独做GSEA
# ----------------------------------------------------------------------------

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
  # 4.1 准备GSEA geneList
  # --------------------------------------------------------------------------
  
  gene_list_gsea_entrez <- prepare_gsea_gene_list_entrez(diff_genes)
  
  if (is.null(gene_list_gsea_entrez) || length(gene_list_gsea_entrez) < 10) {
    message("Cluster ", i, " 可用于GSEA的ENTREZ基因过少，跳过。")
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
  # 4.2 GSEA GO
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
  # 4.3 GSEA Reactome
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
  
  # --------------------------------------------------------------------------
  # 4.4 保存结果表
  # --------------------------------------------------------------------------
  
  gsea_go_df <- safe_df(gsea_go)
  gsea_reactome_df <- safe_df(gsea_reactome)
  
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
  # 4.5 基因火山图
  # --------------------------------------------------------------------------
  
  message("Creating gene volcano plot...")
  
  gene_volcano_data <- plot_gene_volcano(
    diff_genes = diff_genes,
    cluster_id = i
  )
  
  # --------------------------------------------------------------------------
  # 4.6 GO pathway volcano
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
  # 4.7 Reactome pathway volcano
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
  # 4.8 Aging-related pathways
  # --------------------------------------------------------------------------
  
  message("Analyzing aging-related pathways...")
  
  aging_keywords <- c(
    "senescence",
    "aging",
    "ageing",
    "cell cycle",
    "DNA damage",
    "DNA repair",
    "p53",
    "p21",
    "p16",
    "telomere",
    "oxidative stress",
    "mitochondria",
    "autophagy",
    "apoptosis",
    "inflammation",
    "SASP",
    "senescence-associated"
  )
  
  aging_pathways <- data.frame()
  
  if (nrow(gsea_go_df) > 0) {
    go_aging <- gsea_go_df %>%
      filter(
        grepl(
          paste(aging_keywords, collapse = "|"),
          Description,
          ignore.case = TRUE
        )
      ) %>%
      mutate(Database = "GO")
    
    if (nrow(go_aging) > 0) {
      aging_pathways <- bind_rows(
        aging_pathways,
        go_aging[, c("ID", "Description", "NES", "pvalue", "p.adjust", "qvalue", "Database")]
      )
    }
  }
  
  if (nrow(gsea_reactome_df) > 0) {
    reactome_aging <- gsea_reactome_df %>%
      filter(
        grepl(
          paste(aging_keywords, collapse = "|"),
          Description,
          ignore.case = TRUE
        )
      ) %>%
      mutate(Database = "Reactome")
    
    if (nrow(reactome_aging) > 0) {
      aging_pathways <- bind_rows(
        aging_pathways,
        reactome_aging[, c("ID", "Description", "NES", "pvalue", "p.adjust", "qvalue", "Database")]
      )
    }
  }
  
  if (nrow(aging_pathways) > 0) {
    
    write.csv(
      aging_pathways,
      file = file.path(
        DIR_TABLE_AGING,
        paste0("cluster_", i, "_aging_related_pathways.csv")
      ),
      row.names = FALSE
    )
    
    plot_aging_volcano(
      aging_pathways = aging_pathways,
      cluster_id = i
    )
    
    message("Found aging-related pathways: ", nrow(aging_pathways))
  } else {
    message("No aging-related pathways found.")
  }
  
  # --------------------------------------------------------------------------
  # 4.9 Dotplot和ridgeplot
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
  # 4.10 GSEA running plot，默认用Reactome top 5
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
  # 4.11 保存RDS
  # --------------------------------------------------------------------------
  
  saveRDS(
    list(
      gsea_go = gsea_go,
      gsea_reactome = gsea_reactome,
      aging_pathways = aging_pathways,
      gene_volcano_data = gene_volcano_data
    ),
    file = file.path(
      DIR_RDS,
      paste0("cluster_", i, "_GSEA_all.rds")
    )
  )
  
  # --------------------------------------------------------------------------
  # 4.12 Summary table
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
    ),
    Aging_Pathways = nrow(aging_pathways),
    Aging_Sig_Pathways = ifelse(
      nrow(aging_pathways) > 0,
      sum(aging_pathways$qvalue < 0.05, na.rm = TRUE),
      0
    )
  )
  
  summary_file <- file.path(DIR_TABLE_SUMMARY, "GSEA_summary.csv")
  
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

# ----------------------------------------------------------------------------
# 5. 跨cluster汇总分析
# ----------------------------------------------------------------------------

message("\n========== Starting Cross-Cluster Analysis ==========")

all_clusters_go <- list()
all_clusters_reactome <- list()
all_clusters_aging <- list()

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
  
  aging_file <- file.path(
    DIR_TABLE_AGING,
    paste0("cluster_", i, "_aging_related_pathways.csv")
  )
  
  if (file.exists(aging_file)) {
    all_clusters_aging[[paste0("Cluster_", i)]] <- read.csv(
      aging_file,
      stringsAsFactors = FALSE
    ) %>%
      mutate(Cluster = paste0("Cluster_", i))
  }
}

all_go_combined <- bind_rows(all_clusters_go)
all_reactome_combined <- bind_rows(all_clusters_reactome)
all_aging_combined <- bind_rows(all_clusters_aging)

safe_write_csv(
  all_go_combined,
  file.path(DIR_TABLE_SUMMARY, "all_clusters_GO_GSEA.csv")
)

safe_write_csv(
  all_reactome_combined,
  file.path(DIR_TABLE_SUMMARY, "all_clusters_Reactome_GSEA.csv")
)

safe_write_csv(
  all_aging_combined,
  file.path(DIR_TABLE_SUMMARY, "all_clusters_aging_pathways.csv")
)

# ----------------------------------------------------------------------------
# 6. 跨cluster Reactome volcano
# ----------------------------------------------------------------------------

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

# ----------------------------------------------------------------------------
# 7. 跨cluster aging volcano
# ----------------------------------------------------------------------------

aging_prevalence <- data.frame()

if (nrow(all_aging_combined) > 0) {
  
  message("Creating cross-cluster aging pathway volcano plot...")
  
  aging_prevalence <- all_aging_combined %>%
    filter(qvalue < 0.05) %>%
    group_by(Description) %>%
    summarise(
      n_clusters = n_distinct(Cluster),
      mean_NES = mean(NES, na.rm = TRUE),
      min_qvalue = min(qvalue, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    filter(n_clusters >= 2)
  
  if (nrow(aging_prevalence) > 0) {
    
    cross_aging_volcano_data <- all_aging_combined %>%
      filter(Description %in% aging_prevalence$Description) %>%
      group_by(Description, Database) %>%
      summarise(
        mean_NES = mean(NES, na.rm = TRUE),
        mean_qvalue = mean(qvalue, na.rm = TRUE),
        n_clusters = n_distinct(Cluster),
        .groups = "drop"
      ) %>%
      mutate(
        log10q = -log10(mean_qvalue + 1e-300),
        aging_category = classify_aging_pathway(Description)
      )
    
    top_cross_aging <- cross_aging_volcano_data %>%
      arrange(desc(abs(mean_NES))) %>%
      slice_head(n = 15)
    
    p_cross_aging_volcano <- ggplot(
      cross_aging_volcano_data,
      aes(x = mean_NES, y = log10q)
    ) +
      geom_point(
        aes(
          color = aging_category,
          size = n_clusters,
          shape = Database
        ),
        alpha = 0.8
      ) +
      scale_color_manual(
        values = c(
          "Cell cycle arrest" = "#E64B35",
          "DNA damage response" = "#F39B7F",
          "Senescence" = "#DC0000",
          "Apoptosis" = "#00A087",
          "Inflammation" = "#4DBBD5",
          "Oxidative stress" = "#3C5488",
          "Autophagy" = "#8491B4",
          "Other aging" = "grey60"
        )
      ) +
      scale_size_continuous(range = c(3, 8)) +
      scale_shape_manual(values = c("GO" = 16, "Reactome" = 17)) +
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
        data = top_cross_aging,
        aes(label = Description),
        size = 2.5,
        max.overlaps = 15,
        box.padding = 0.4,
        segment.color = "grey50"
      ) +
      labs(
        title = "Cross-Cluster Aging-Related Pathway Enrichment",
        subtitle = paste0(
          "Pathways significant in >= 2 clusters, total: ",
          nrow(cross_aging_volcano_data)
        ),
        x = "Mean Normalized Enrichment Score NES",
        y = "-Log10 Mean FDR q-value",
        color = "Aging Process",
        size = "Number of Clusters",
        shape = "Database"
      ) +
      theme_bw() +
      theme(
        legend.position = "right",
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        plot.subtitle = element_text(hjust = 0.5, size = 10),
        axis.title = element_text(size = 12)
      )
    
    safe_ggsave_pdf(
      p_cross_aging_volcano,
      file.path(DIR_PLOT_CROSS, "cross_cluster_aging_volcano.pdf"),
      width = 14,
      height = 10
    )
  }
}

# ----------------------------------------------------------------------------
# 8. Reactome NES heatmap
# ----------------------------------------------------------------------------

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

# ----------------------------------------------------------------------------
# 9. Aging summary
# ----------------------------------------------------------------------------

if (nrow(all_aging_combined) > 0) {
  
  message("Creating aging pathways cross-cluster summary...")
  
  aging_summary <- all_aging_combined %>%
    filter(qvalue < 0.05) %>%
    group_by(Cluster) %>%
    summarise(
      n_pathways = n(),
      mean_NES = mean(NES, na.rm = TRUE),
      n_activated = sum(NES > 0, na.rm = TRUE),
      n_suppressed = sum(NES < 0, na.rm = TRUE),
      .groups = "drop"
    )
  
  if (nrow(aging_summary) > 0) {
    
    p_aging_summary <- ggplot(
      aging_summary,
      aes(x = Cluster, y = n_pathways, fill = mean_NES)
    ) +
      geom_bar(stat = "identity") +
      scale_fill_gradient2(
        low = "#4DBBD5",
        mid = "white",
        high = "#E64B35",
        midpoint = 0
      ) +
      labs(
        title = "Aging-Related Pathways Across Clusters",
        x = "Cluster",
        y = "Number of Significant Pathways",
        fill = "Mean NES"
      ) +
      theme_bw() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5, face = "bold")
      )
    
    safe_ggsave_pdf(
      p_aging_summary,
      file.path(DIR_PLOT_CROSS, "aging_pathways_summary.pdf"),
      width = 10,
      height = 6
    )
    
    aging_summary_long <- aging_summary %>%
      select(Cluster, n_activated, n_suppressed) %>%
      pivot_longer(
        cols = c(n_activated, n_suppressed),
        names_to = "Direction",
        values_to = "Count"
      ) %>%
      mutate(
        Direction = ifelse(
          Direction == "n_activated",
          "Activated",
          "Suppressed"
        )
      )
    
    p_aging_direction <- ggplot(
      aging_summary_long,
      aes(x = Cluster, y = Count, fill = Direction)
    ) +
      geom_bar(stat = "identity", position = "stack") +
      scale_fill_manual(
        values = c(
          "Activated" = "#E64B35",
          "Suppressed" = "#4DBBD5"
        )
      ) +
      labs(
        title = "Aging Pathway Activation vs Suppression Across Clusters",
        x = "Cluster",
        y = "Number of Pathways",
        fill = "Direction"
      ) +
      theme_bw() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5, face = "bold")
      )
    
    safe_ggsave_pdf(
      p_aging_direction,
      file.path(DIR_PLOT_CROSS, "aging_pathways_direction.pdf"),
      width = 10,
      height = 6
    )
    
    write.csv(
      aging_summary,
      file = file.path(DIR_TABLE_SUMMARY, "aging_pathways_cluster_summary.csv"),
      row.names = FALSE
    )
  }
}

# ----------------------------------------------------------------------------
# 10. Overall summary plot
# ----------------------------------------------------------------------------

summary_file <- file.path(DIR_TABLE_SUMMARY, "GSEA_summary.csv")

if (file.exists(summary_file)) {
  
  summary_data <- read.csv(summary_file, stringsAsFactors = FALSE)
  
  p_summary <- summary_data %>%
    pivot_longer(
      cols = c(
        GO_GSEA_Pathways,
        Reactome_GSEA_Pathways,
        Aging_Sig_Pathways
      ),
      names_to = "Database",
      values_to = "Count"
    ) %>%
    mutate(
      Database = case_when(
        Database == "GO_GSEA_Pathways" ~ "GO",
        Database == "Reactome_GSEA_Pathways" ~ "Reactome",
        Database == "Aging_Sig_Pathways" ~ "Aging"
      )
    ) %>%
    ggplot(aes(x = factor(Cluster), y = Count, fill = Database)) +
    geom_bar(stat = "identity", position = "dodge") +
    scale_fill_manual(
      values = c(
        "GO" = "#E64B35",
        "Reactome" = "#4DBBD5",
        "Aging" = "#00A087"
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

# ----------------------------------------------------------------------------
# 11. Summary tables
# ----------------------------------------------------------------------------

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
    file = file.path(DIR_TABLE_SUMMARY, "top50_reactome_pathways_across_clusters.csv"),
    row.names = FALSE
  )
}

if (nrow(all_aging_combined) > 0) {
  
  aging_detailed <- all_aging_combined %>%
    filter(qvalue < 0.05) %>%
    group_by(Description, Database) %>%
    summarise(
      n_clusters = n_distinct(Cluster),
      mean_NES = mean(NES, na.rm = TRUE),
      min_qvalue = min(qvalue, na.rm = TRUE),
      clusters = paste(unique(Cluster), collapse = ", "),
      .groups = "drop"
    ) %>%
    arrange(desc(n_clusters), desc(abs(mean_NES)))
  
  write.csv(
    aging_detailed,
    file = file.path(DIR_TABLE_SUMMARY, "aging_pathways_detailed_summary.csv"),
    row.names = FALSE
  )
}

# ----------------------------------------------------------------------------
# 12. Markdown report
# ----------------------------------------------------------------------------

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
        paste0("- Aging significant pathways: ", cluster_summary$Aging_Sig_Pathways),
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
  report_lines <- c(report_lines, "No Reactome pathway significant in >= 3 clusters.")
}

report_lines <- c(
  report_lines,
  "",
  "## Cross-Cluster Aging Pathways",
  ""
)

if (nrow(aging_prevalence) > 0) {
  
  top_aging_cross <- aging_prevalence %>%
    arrange(desc(n_clusters)) %>%
    slice_head(n = 10)
  
  for (j in seq_len(nrow(top_aging_cross))) {
    report_lines <- c(
      report_lines,
      paste0(
        j,
        ". ",
        top_aging_cross$Description[j],
        " (",
        top_aging_cross$n_clusters[j],
        " clusters, mean NES = ",
        round(top_aging_cross$mean_NES[j], 2),
        ")"
      )
    )
  }
} else {
  report_lines <- c(report_lines, "No aging pathway significant in >= 2 clusters.")
}

report_lines <- c(
  report_lines,
  "",
  "## Main Output Files",
  "",
  "### Per-cluster tables",
  "- `01_tables/GO/cluster_X_GSEA_GO.csv`",
  "- `01_tables/Reactome/cluster_X_GSEA_Reactome.csv`",
  "- `01_tables/Aging/cluster_X_aging_related_pathways.csv`",
  "",
  "### Per-cluster plots",
  "- `02_plots/gene_volcano/`",
  "- `02_plots/pathway_volcano/GO/`",
  "- `02_plots/pathway_volcano/Reactome/`",
  "- `02_plots/pathway_volcano/Aging/`",
  "- `02_plots/dotplot/`",
  "- `02_plots/ridgeplot/`",
  "- `02_plots/gsea_curve/`",
  "",
  "### Cross-cluster plots",
  "- `02_plots/cross_cluster/cross_cluster_Reactome_volcano.pdf`",
  "- `02_plots/cross_cluster/cross_cluster_aging_volcano.pdf`",
  "- `02_plots/heatmap/cross_cluster_Reactome_heatmap.pdf`",
  "- `02_plots/cross_cluster/overall_summary.pdf`",
  "",
  "### Summary tables",
  "- `01_tables/Summary/GSEA_summary.csv`",
  "- `01_tables/Summary/top50_reactome_pathways_across_clusters.csv`",
  "- `01_tables/Summary/aging_pathways_detailed_summary.csv`"
)

writeLines(
  report_lines,
  file.path(DIR_TABLE_SUMMARY, "GSEA_Analysis_Report.md")
)

cat("\n========================================\n")
cat("All GSEA analyses completed successfully!\n")
cat("Results saved in:\n")
cat(BASE_DIR, "\n")
cat("Main report:\n")
cat(file.path(DIR_TABLE_SUMMARY, "GSEA_Analysis_Report.md"), "\n")
cat("========================================\n")
