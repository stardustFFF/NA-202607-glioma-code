# ============================================================================
# 人胶质瘤细胞系 - 每个cluster的GSEA分析
# 修正版：
#   1. KEGG连接失败不终止流程
#   2. GO / KEGG / Reactome 全部增加 tryCatch
#   3. KEGG失败时自动跳过KEGG相关图
#   4. 跨cluster汇总兼容无KEGG结果
# ============================================================================

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(ReactomePA)
  library(ggplot2)
  library(dplyr)
  library(ggrepel)
  library(tidyr)
})

# ----------------------------------------------------------------------------
# 1. 读取差异基因数据
# ----------------------------------------------------------------------------

Alldiff_genes <- read.csv(
  file = "outputs/res0.6/All2510.6Marker.csv",
  row.names = 1
)

# ----------------------------------------------------------------------------
# 2. 创建输出目录
# ----------------------------------------------------------------------------

dir.create(
  "outputs/res0.6/cluster_enrichment/GSEA",
  recursive = TRUE,
  showWarnings = FALSE
)

# ----------------------------------------------------------------------------
# 3. 辅助函数
# ----------------------------------------------------------------------------

safe_gsea_nrow <- function(x) {
  if (is.null(x)) return(0)
  df <- tryCatch({
    as.data.frame(x)
  }, error = function(e) {
    return(NULL)
  })
  if (is.null(df)) return(0)
  nrow(df)
}

safe_gsea_df <- function(x) {
  if (is.null(x)) return(data.frame())
  df <- tryCatch({
    as.data.frame(x)
  }, error = function(e) {
    return(data.frame())
  })
  df
}

prepare_entrez_gene_list <- function(diff_genes) {
  
  gene_list_gsea <- diff_genes$avg_log2FC
  names(gene_list_gsea) <- diff_genes$gene
  
  gene_list_gsea <- gene_list_gsea[
    !is.na(gene_list_gsea) &
      !is.na(names(gene_list_gsea)) &
      names(gene_list_gsea) != ""
  ]
  
  gene_list_gsea <- sort(gene_list_gsea, decreasing = TRUE)
  
  if (length(gene_list_gsea) < 10) {
    return(NULL)
  }
  
  gene_entrez_gsea <- tryCatch({
    bitr(
      names(gene_list_gsea),
      fromType = "SYMBOL",
      toType = "ENTREZID",
      OrgDb = org.Hs.eg.db
    )
  }, error = function(e) {
    message("  SYMBOL转ENTREZ失败: ", e$message)
    return(NULL)
  })
  
  if (is.null(gene_entrez_gsea) || nrow(gene_entrez_gsea) == 0) {
    return(NULL)
  }
  
  gene_entrez_gsea <- gene_entrez_gsea[!duplicated(gene_entrez_gsea$SYMBOL), ]
  
  common_symbols <- intersect(gene_entrez_gsea$SYMBOL, names(gene_list_gsea))
  
  if (length(common_symbols) < 10) {
    return(NULL)
  }
  
  gene_df <- data.frame(
    SYMBOL = common_symbols,
    score = as.numeric(gene_list_gsea[common_symbols]),
    stringsAsFactors = FALSE
  ) %>%
    inner_join(gene_entrez_gsea, by = "SYMBOL") %>%
    group_by(ENTREZID) %>%
    summarise(
      score = mean(score, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    filter(!is.na(score)) %>%
    arrange(desc(score))
  
  if (nrow(gene_df) < 10) {
    return(NULL)
  }
  
  gene_list_gsea_entrez <- as.numeric(gene_df$score)
  names(gene_list_gsea_entrez) <- gene_df$ENTREZID
  gene_list_gsea_entrez <- sort(gene_list_gsea_entrez, decreasing = TRUE)
  
  return(gene_list_gsea_entrez)
}

safe_write_gsea_csv <- function(gsea_obj, file) {
  if (!is.null(gsea_obj) && safe_gsea_nrow(gsea_obj) > 0) {
    write.csv(
      as.data.frame(gsea_obj),
      file = file,
      row.names = FALSE
    )
  }
}

safe_ggsave <- function(filename, plot, width = 8, height = 7) {
  tryCatch({
    ggsave(
      filename = filename,
      plot = plot,
      width = width,
      height = height
    )
  }, error = function(e) {
    message("  保存图片失败: ", filename, " : ", e$message)
  })
}

# ----------------------------------------------------------------------------
# 4. 开始循环
# ----------------------------------------------------------------------------

for (i in c(0:9)) {
  
  cat("\n========================================\n")
  cat("Processing cluster ", i, "\n")
  cat("========================================\n")
  
  diff_genes <- subset(x = Alldiff_genes, cluster == i)
  
  print(dim(diff_genes))
  
  if (nrow(diff_genes) < 10) {
    message("Cluster ", i, " 基因数过少，跳过。")
    next
  }
  
  # ==========================================================================
  # GSEA分析部分
  # ==========================================================================
  
  gene_list_gsea_entrez <- prepare_entrez_gene_list(diff_genes)
  
  if (is.null(gene_list_gsea_entrez) || length(gene_list_gsea_entrez) < 10) {
    message("Cluster ", i, " 可用于GSEA的ENTREZ geneList过少，跳过GSEA。")
    next
  }
  
  write.csv(
    data.frame(
      ENTREZID = names(gene_list_gsea_entrez),
      rank_score = as.numeric(gene_list_gsea_entrez)
    ),
    file = paste0(
      "outputs/res0.6/cluster_enrichment/GSEA/cluster_",
      i,
      "_GSEA_ranked_gene_entrez.csv"
    ),
    row.names = FALSE
  )
  
  # --------------------------------------------------------------------------
  # 运行GSEA - GO
  # --------------------------------------------------------------------------
  
  gsea_go <- tryCatch({
    
    cat("  Running GSEA GO...\n")
    
    gseGO(
      geneList = gene_list_gsea_entrez,
      OrgDb = org.Hs.eg.db,
      ont = "ALL",
      keyType = "ENTREZID",
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH",
      verbose = FALSE
    )
    
  }, error = function(e) {
    message("  GSEA GO failed for cluster ", i, ": ", e$message)
    return(NULL)
  })
  
  # --------------------------------------------------------------------------
  # 运行GSEA - KEGG
  # 重点：这里如果连接不上KEGG，会返回NULL，不会终止脚本
  # --------------------------------------------------------------------------
  
  gsea_kegg <- tryCatch({
    
    cat("  Running GSEA KEGG...\n")
    
    gseKEGG(
      geneList = gene_list_gsea_entrez,
      organism = "hsa",
      keyType = "ncbi-geneid",
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH",
      verbose = FALSE
    )
    
  }, error = function(e) {
    message("  GSEA KEGG failed for cluster ", i, ": ", e$message)
    message("  KEGG连接失败或KEGG服务不可用，跳过该cluster的KEGG GSEA。")
    return(NULL)
  })
  
  # --------------------------------------------------------------------------
  # 运行GSEA - Reactome
  # --------------------------------------------------------------------------
  
  gsea_reactome <- tryCatch({
    
    cat("  Running GSEA Reactome...\n")
    
    gsePathway(
      geneList = gene_list_gsea_entrez,
      organism = "human",
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH",
      verbose = FALSE
    )
    
  }, error = function(e) {
    message("  GSEA Reactome failed for cluster ", i, ": ", e$message)
    return(NULL)
  })
  
  # --------------------------------------------------------------------------
  # 保存GSEA结果
  # --------------------------------------------------------------------------
  
  safe_write_gsea_csv(
    gsea_go,
    paste0(
      "outputs/res0.6/cluster_enrichment/GSEA/cluster_",
      i,
      "_GSEA_GO.csv"
    )
  )
  
  safe_write_gsea_csv(
    gsea_kegg,
    paste0(
      "outputs/res0.6/cluster_enrichment/GSEA/cluster_",
      i,
      "_GSEA_KEGG.csv"
    )
  )
  
  safe_write_gsea_csv(
    gsea_reactome,
    paste0(
      "outputs/res0.6/cluster_enrichment/GSEA/cluster_",
      i,
      "_GSEA_Reactome.csv"
    )
  )
  
  # ==========================================================================
  # 绘图部分
  # ==========================================================================
  
  # --------------------------------------------------------------------------
  # 火山图
  # --------------------------------------------------------------------------
  
  sig_genes <- diff_genes %>%
    filter(p_val_adj < 0.05, abs(avg_log2FC) > 0.5)
  
  volcano_data <- diff_genes %>%
    mutate(
      log10p = -log10(p_val_adj + 1e-300),
      significance = case_when(
        p_val_adj < 0.05 & avg_log2FC > 0.5 ~ "Up",
        p_val_adj < 0.05 & avg_log2FC < -0.5 ~ "Down",
        TRUE ~ "NS"
      )
    )
  
  top_genes <- sig_genes %>%
    arrange(desc(abs(avg_log2FC))) %>%
    head(20)
  
  p_volcano <- ggplot(volcano_data, aes(x = avg_log2FC, y = log10p)) +
    geom_point(aes(color = significance), alpha = 0.6, size = 1.5) +
    scale_color_manual(
      values = c(
        "Up" = "#E64B35",
        "Down" = "#4DBBD5",
        "NS" = "grey70"
      )
    ) +
    geom_hline(
      yintercept = -log10(0.05),
      linetype = "dashed",
      color = "grey30"
    ) +
    geom_vline(
      xintercept = c(-0.5, 0.5),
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
      title = paste0("Cluster ", i, " - Differential Gene Expression"),
      x = "Slope (log2FC)",
      y = "-Log10(P value)",
      color = "Regulation"
    ) +
    theme_bw() +
    theme(
      legend.position = "top",
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
  
  safe_ggsave(
    paste0(
      "outputs/res0.6/cluster_enrichment/GSEA/cluster_",
      i,
      "_volcano.pdf"
    ),
    p_volcano,
    width = 8,
    height = 7
  )
  
  # --------------------------------------------------------------------------
  # KEGG NES散点图
  # 只有KEGG成功时才画
  # --------------------------------------------------------------------------
  
  if (!is.null(gsea_kegg) && safe_gsea_nrow(gsea_kegg) > 0) {
    
    gsea_kegg_df <- as.data.frame(gsea_kegg)
    
    if ("qvalue" %in% colnames(gsea_kegg_df)) {
      
      gsea_plot_data <- gsea_kegg_df %>%
        mutate(
          log10q = -log10(qvalue + 1e-300),
          pathway_group = case_when(
            grepl(
              "p53|Cell cycle|DNA repair|DNA replication",
              Description,
              ignore.case = TRUE
            ) ~ "Cell cycle/DDR",
            grepl(
              "Chemokine|Cytokine|Immune|Inflammation",
              Description,
              ignore.case = TRUE
            ) ~ "INF",
            grepl(
              "Interferon|IFN",
              Description,
              ignore.case = TRUE
            ) ~ "IFN",
            TRUE ~ "Other"
          ),
          FDRq = cut(
            qvalue,
            breaks = c(0, 0.001, 0.01, 0.05, 1),
            labels = c("< 0.001", "0.001-0.01", "0.01-0.05", "> 0.05"),
            include.lowest = TRUE
          )
        ) %>%
        arrange(desc(abs(NES))) %>%
        head(50)
      
      p_nes <- ggplot(gsea_plot_data, aes(x = NES, y = log10q)) +
        geom_point(aes(color = pathway_group, size = FDRq), alpha = 0.7) +
        scale_color_manual(
          values = c(
            "Cell cycle/DDR" = "#E64B35",
            "INF" = "#F39B7F",
            "IFN" = "#4DBBD5",
            "Other" = "grey70"
          )
        ) +
        scale_size_manual(
          values = c(
            "< 0.001" = 4,
            "0.001-0.01" = 3,
            "0.01-0.05" = 2,
            "> 0.05" = 1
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
          data = gsea_plot_data %>% filter(qvalue < 0.05),
          aes(label = Description),
          size = 2.5,
          max.overlaps = 15,
          box.padding = 0.3
        ) +
        labs(
          title = paste0("Cluster ", i, " - GSEA KEGG Pathways"),
          x = "NES",
          y = "-Log10(FDRq)",
          color = "Pathway group",
          size = "FDRq"
        ) +
        theme_bw() +
        theme(
          legend.position = "right",
          plot.title = element_text(hjust = 0.5, face = "bold")
        )
      
      safe_ggsave(
        paste0(
          "outputs/res0.6/cluster_enrichment/GSEA/cluster_",
          i,
          "_NES_scatter.pdf"
        ),
        p_nes,
        width = 10,
        height = 7
      )
    }
  } else {
    message("  Cluster ", i, " KEGG结果为空，跳过NES散点图。")
  }
  
  # --------------------------------------------------------------------------
  # GSEA GO dotplot
  # --------------------------------------------------------------------------
  
  if (!is.null(gsea_go) && safe_gsea_nrow(gsea_go) > 0) {
    tryCatch({
      
      p_gsea_go <- dotplot(gsea_go, showCategory = 15, split = ".sign") +
        facet_grid(~.sign) +
        ggtitle(paste0("Cluster ", i, " - GSEA GO"))
      
      safe_ggsave(
        paste0(
          "outputs/res0.6/cluster_enrichment/GSEA/cluster_",
          i,
          "_GSEA_GO_dotplot.pdf"
        ),
        p_gsea_go,
        width = 12,
        height = 7
      )
      
    }, error = function(e) {
      message("  GO dotplot failed for cluster ", i, ": ", e$message)
    })
  }
  
  # --------------------------------------------------------------------------
  # GSEA KEGG dotplot
  # --------------------------------------------------------------------------
  
  if (!is.null(gsea_kegg) && safe_gsea_nrow(gsea_kegg) > 0) {
    tryCatch({
      
      p_gsea_kegg <- dotplot(gsea_kegg, showCategory = 15, split = ".sign") +
        facet_grid(~.sign) +
        ggtitle(paste0("Cluster ", i, " - GSEA KEGG"))
      
      safe_ggsave(
        paste0(
          "outputs/res0.6/cluster_enrichment/GSEA/cluster_",
          i,
          "_GSEA_KEGG_dotplot.pdf"
        ),
        p_gsea_kegg,
        width = 12,
        height = 7
      )
      
    }, error = function(e) {
      message("  KEGG dotplot failed for cluster ", i, ": ", e$message)
    })
  }
  
  # --------------------------------------------------------------------------
  # GSEA经典曲线图，KEGG成功时才画
  # --------------------------------------------------------------------------
  
  if (!is.null(gsea_kegg) && safe_gsea_nrow(gsea_kegg) > 0) {
    
    gsea_kegg_df <- as.data.frame(gsea_kegg)
    
    top_pathways <- gsea_kegg_df %>%
      filter(qvalue < 0.05) %>%
      arrange(qvalue) %>%
      head(5)
    
    if (nrow(top_pathways) > 0) {
      
      tryCatch({
        
        pdf(
          paste0(
            "outputs/res0.6/cluster_enrichment/GSEA/cluster_",
            i,
            "_GSEA_enrichplot.pdf"
          ),
          width = 10,
          height = 12
        )
        
        for (j in 1:min(5, nrow(top_pathways))) {
          p <- gseaplot2(
            gsea_kegg,
            geneSetID = top_pathways$ID[j],
            title = top_pathways$Description[j],
            pvalue_table = TRUE,
            ES_geom = "line"
          )
          print(p)
        }
        
        dev.off()
        
      }, error = function(e) {
        message("  GSEA enrichplot failed for cluster ", i, ": ", e$message)
        try(dev.off(), silent = TRUE)
      })
    }
  }
  
  # --------------------------------------------------------------------------
  # 岭线图，KEGG成功时才画
  # --------------------------------------------------------------------------
  
  if (!is.null(gsea_kegg) && safe_gsea_nrow(gsea_kegg) > 0) {
    tryCatch({
      
      p_ridge <- ridgeplot(gsea_kegg, showCategory = 20) +
        ggtitle(paste0("Cluster ", i, " - GSEA KEGG Ridge Plot")) +
        theme_bw()
      
      safe_ggsave(
        paste0(
          "outputs/res0.6/cluster_enrichment/GSEA/cluster_",
          i,
          "_GSEA_ridgeplot.pdf"
        ),
        p_ridge,
        width = 10,
        height = 8
      )
      
    }, error = function(e) {
      message("  Ridge plot failed for cluster ", i, ": ", e$message)
    })
  }
  
  # --------------------------------------------------------------------------
  # 热图，KEGG成功时才画
  # --------------------------------------------------------------------------
  
  if (!is.null(gsea_kegg) && safe_gsea_nrow(gsea_kegg) > 0) {
    tryCatch({
      
      p_heatmap <- heatplot(gsea_kegg, showCategory = 10) +
        ggtitle(paste0("Cluster ", i, " - GSEA KEGG Heatmap")) +
        theme_bw()
      
      safe_ggsave(
        paste0(
          "outputs/res0.6/cluster_enrichment/GSEA/cluster_",
          i,
          "_GSEA_heatmap.pdf"
        ),
        p_heatmap,
        width = 12,
        height = 8
      )
      
    }, error = function(e) {
      message("  Heatmap failed for cluster ", i, ": ", e$message)
    })
  }
  
  # --------------------------------------------------------------------------
  # 综合比较图：GO + KEGG + Reactome
  # KEGG失败时只用GO和Reactome
  # --------------------------------------------------------------------------
  
  combined_results <- data.frame()
  
  if (!is.null(gsea_go) && safe_gsea_nrow(gsea_go) > 0) {
    go_top <- as.data.frame(gsea_go) %>%
      filter(qvalue < 0.05) %>%
      arrange(qvalue) %>%
      head(10) %>%
      mutate(Database = "GO")
    
    if (nrow(go_top) > 0) {
      combined_results <- bind_rows(
        combined_results,
        go_top[, c("Description", "NES", "qvalue", "Database")]
      )
    }
  }
  
  if (!is.null(gsea_kegg) && safe_gsea_nrow(gsea_kegg) > 0) {
    kegg_top <- as.data.frame(gsea_kegg) %>%
      filter(qvalue < 0.05) %>%
      arrange(qvalue) %>%
      head(10) %>%
      mutate(Database = "KEGG")
    
    if (nrow(kegg_top) > 0) {
      combined_results <- bind_rows(
        combined_results,
        kegg_top[, c("Description", "NES", "qvalue", "Database")]
      )
    }
  }
  
  if (!is.null(gsea_reactome) && safe_gsea_nrow(gsea_reactome) > 0) {
    reactome_top <- as.data.frame(gsea_reactome) %>%
      filter(qvalue < 0.05) %>%
      arrange(qvalue) %>%
      head(10) %>%
      mutate(Database = "Reactome")
    
    if (nrow(reactome_top) > 0) {
      combined_results <- bind_rows(
        combined_results,
        reactome_top[, c("Description", "NES", "qvalue", "Database")]
      )
    }
  }
  
  if (nrow(combined_results) > 0) {
    
    combined_results <- combined_results %>%
      mutate(
        log10q = -log10(qvalue + 1e-300),
        Direction = ifelse(NES > 0, "Activated", "Suppressed")
      )
    
    p_combined <- ggplot(
      combined_results,
      aes(x = NES, y = reorder(Description, NES))
    ) +
      geom_segment(
        aes(
          x = 0,
          xend = NES,
          y = Description,
          yend = Description,
          color = Database
        ),
        size = 1.5,
        alpha = 0.8
      ) +
      geom_point(
        aes(color = Database, size = log10q),
        alpha = 0.8
      ) +
      scale_color_manual(
        values = c(
          "GO" = "#E64B35",
          "KEGG" = "#4DBBD5",
          "Reactome" = "#00A087"
        )
      ) +
      geom_vline(
        xintercept = 0,
        linetype = "dashed",
        color = "grey50"
      ) +
      labs(
        title = paste0("Cluster ", i, " - Top GSEA Pathways Across Databases"),
        x = "Normalized Enrichment Score (NES)",
        y = "Pathway",
        size = "-Log10(q-value)"
      ) +
      theme_bw() +
      theme(
        axis.text.y = element_text(size = 8),
        legend.position = "right",
        plot.title = element_text(hjust = 0.5, face = "bold")
      )
    
    safe_ggsave(
      paste0(
        "outputs/res0.6/cluster_enrichment/GSEA/cluster_",
        i,
        "_combined_databases.pdf"
      ),
      p_combined,
      width = 12,
      height = 10
    )
  }
  
  # --------------------------------------------------------------------------
  # 衰老相关通路分析
  # --------------------------------------------------------------------------
  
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
  
  if (!is.null(gsea_kegg) && safe_gsea_nrow(gsea_kegg) > 0) {
    kegg_aging <- as.data.frame(gsea_kegg) %>%
      filter(
        grepl(
          paste(aging_keywords, collapse = "|"),
          Description,
          ignore.case = TRUE
        )
      ) %>%
      mutate(Database = "KEGG")
    
    if (nrow(kegg_aging) > 0) {
      aging_pathways <- bind_rows(
        aging_pathways,
        kegg_aging[, c("Description", "NES", "pvalue", "qvalue", "Database")]
      )
    }
  }
  
  if (!is.null(gsea_go) && safe_gsea_nrow(gsea_go) > 0) {
    go_aging <- as.data.frame(gsea_go) %>%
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
        go_aging[, c("Description", "NES", "pvalue", "qvalue", "Database")]
      )
    }
  }
  
  if (!is.null(gsea_reactome) && safe_gsea_nrow(gsea_reactome) > 0) {
    reactome_aging <- as.data.frame(gsea_reactome) %>%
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
        reactome_aging[, c("Description", "NES", "pvalue", "qvalue", "Database")]
      )
    }
  }
  
  if (nrow(aging_pathways) > 0) {
    
    write.csv(
      aging_pathways,
      file = paste0(
        "outputs/res0.6/cluster_enrichment/GSEA/cluster_",
        i,
        "_aging_related_pathways.csv"
      ),
      row.names = FALSE
    )
    
    aging_plot_data <- aging_pathways %>%
      mutate(
        log10q = -log10(qvalue + 1e-300),
        Significance = ifelse(qvalue < 0.05, "Significant", "Not Significant")
      ) %>%
      arrange(desc(abs(NES))) %>%
      head(30)
    
    p_aging <- ggplot(
      aging_plot_data,
      aes(x = NES, y = reorder(Description, NES))
    ) +
      geom_segment(
        aes(
          x = 0,
          xend = NES,
          y = Description,
          yend = Description,
          color = Significance
        ),
        size = 1.2,
        alpha = 0.7
      ) +
      geom_point(
        aes(color = Significance, size = log10q),
        alpha = 0.8
      ) +
      scale_color_manual(
        values = c(
          "Significant" = "#E64B35",
          "Not Significant" = "grey60"
        )
      ) +
      facet_wrap(~Database, scales = "free_y", ncol = 1) +
      geom_vline(
        xintercept = 0,
        linetype = "dashed",
        color = "grey50"
      ) +
      labs(
        title = paste0("Cluster ", i, " - Aging-Related Pathways (GSEA)"),
        x = "Normalized Enrichment Score (NES)",
        y = "Pathway",
        size = "-Log10(q-value)"
      ) +
      theme_bw() +
      theme(
        axis.text.y = element_text(size = 7),
        strip.text = element_text(face = "bold"),
        legend.position = "bottom",
        plot.title = element_text(hjust = 0.5, face = "bold")
      )
    
    safe_ggsave(
      paste0(
        "outputs/res0.6/cluster_enrichment/GSEA/cluster_",
        i,
        "_aging_pathways.pdf"
      ),
      p_aging,
      width = 12,
      height = 14
    )
  }
  
  # --------------------------------------------------------------------------
  # 通路网络图：KEGG emapplot
  # KEGG失败时跳过
  # --------------------------------------------------------------------------
  
  if (!is.null(gsea_kegg) && safe_gsea_nrow(gsea_kegg) > 0) {
    tryCatch({
      
      gsea_kegg_sim <- pairwise_termsim(gsea_kegg)
      
      p_network <- emapplot(
        gsea_kegg_sim,
        showCategory = 30,
        cex_label_category = 0.6
      ) +
        ggtitle(paste0("Cluster ", i, " - GSEA KEGG Pathway Network")) +
        theme(
          plot.title = element_text(hjust = 0.5, face = "bold")
        )
      
      safe_ggsave(
        paste0(
          "outputs/res0.6/cluster_enrichment/GSEA/cluster_",
          i,
          "_pathway_network.pdf"
        ),
        p_network,
        width = 14,
        height = 12
      )
      
    }, error = function(e) {
      message("  Network plot failed for cluster ", i, ": ", e$message)
    })
  }
  
  # --------------------------------------------------------------------------
  # GSEA结果摘要表
  # --------------------------------------------------------------------------
  
  summary_table <- data.frame(
    Cluster = i,
    Total_Genes = nrow(diff_genes),
    Sig_Genes = nrow(sig_genes),
    GO_Pathways = ifelse(
      !is.null(gsea_go) && safe_gsea_nrow(gsea_go) > 0,
      sum(as.data.frame(gsea_go)$qvalue < 0.05, na.rm = TRUE),
      0
    ),
    KEGG_Pathways = ifelse(
      !is.null(gsea_kegg) && safe_gsea_nrow(gsea_kegg) > 0,
      sum(as.data.frame(gsea_kegg)$qvalue < 0.05, na.rm = TRUE),
      0
    ),
    Reactome_Pathways = ifelse(
      !is.null(gsea_reactome) && safe_gsea_nrow(gsea_reactome) > 0,
      sum(as.data.frame(gsea_reactome)$qvalue < 0.05, na.rm = TRUE),
      0
    ),
    Aging_Pathways = nrow(aging_pathways)
  )
  
  if (i == 0) {
    write.csv(
      summary_table,
      file = "outputs/res0.6/cluster_enrichment/GSEA/GSEA_summary.csv",
      row.names = FALSE
    )
  } else {
    write.table(
      summary_table,
      file = "outputs/res0.6/cluster_enrichment/GSEA/GSEA_summary.csv",
      append = TRUE,
      sep = ",",
      row.names = FALSE,
      col.names = FALSE
    )
  }
  
  # --------------------------------------------------------------------------
  # 保存所有富集对象
  # 即使KEGG失败，也会保存NULL对象
  # --------------------------------------------------------------------------
  
  saveRDS(
    list(
      gsea_go = gsea_go,
      gsea_kegg = gsea_kegg,
      gsea_reactome = gsea_reactome
    ),
    file = paste0(
      "outputs/res0.6/cluster_enrichment/GSEA/cluster_",
      i,
      "_GSEA_all.rds"
    )
  )
  
  cat("Cluster ", i, " - All available GSEA analyses completed
")
  print(summary_table)
  
}

# ============================================================================
# 循环结束后的汇总分析
# ============================================================================

cat("\nAll clusters processed. Generating cross-cluster comparisons...\n")

all_clusters_kegg <- list()
all_clusters_aging <- list()

for (i in c(0:9)) {
  
  kegg_file <- paste0(
    "outputs/res0.6/cluster_enrichment/GSEA/cluster_",
    i,
    "_GSEA_KEGG.csv"
  )
  
  if (file.exists(kegg_file)) {
    kegg_data <- read.csv(kegg_file, stringsAsFactors = FALSE) %>%
      mutate(Cluster = paste0("Cluster_", i))
    
    all_clusters_kegg[[paste0("Cluster_", i)]] <- kegg_data
  }
  
  aging_file <- paste0(
    "outputs/res0.6/cluster_enrichment/GSEA/cluster_",
    i,
    "_aging_related_pathways.csv"
  )
  
  if (file.exists(aging_file)) {
    aging_data <- read.csv(aging_file, stringsAsFactors = FALSE) %>%
      mutate(Cluster = paste0("Cluster_", i))
    
    all_clusters_aging[[paste0("Cluster_", i)]] <- aging_data
  }
}

all_kegg_combined <- bind_rows(all_clusters_kegg)
all_aging_combined <- bind_rows(all_clusters_aging)

# ----------------------------------------------------------------------------
# 跨cluster KEGG热图
# 如果KEGG全部失败，这里会自动跳过
# ----------------------------------------------------------------------------

if (!is.null(all_kegg_combined) && nrow(all_kegg_combined) > 0) {
  
  if (all(c("qvalue", "Description", "Cluster", "NES") %in% colnames(all_kegg_combined))) {
    
    pathway_counts <- all_kegg_combined %>%
      filter(qvalue < 0.05) %>%
      group_by(Description) %>%
      summarise(
        n_clusters = n_distinct(Cluster),
        .groups = "drop"
      ) %>%
      filter(n_clusters >= 3) %>%
      arrange(desc(n_clusters))
    
    if (nrow(pathway_counts) > 0) {
      
      nes_matrix <- all_kegg_combined %>%
        filter(Description %in% pathway_counts$Description) %>%
        select(Description, Cluster, NES) %>%
        tidyr::pivot_wider(
          names_from = Cluster,
          values_from = NES,
          values_fill = 0
        )
      
      nes_mat <- as.matrix(nes_matrix[, -1])
      rownames(nes_mat) <- nes_matrix$Description
      
      if (requireNamespace("pheatmap", quietly = TRUE)) {
        
        pdf(
          "outputs/res0.6/cluster_enrichment/GSEA/cross_cluster_pathway_heatmap.pdf",
          width = 10,
          height = 12
        )
        
        pheatmap::pheatmap(
          nes_mat,
          color = colorRampPalette(c("#4DBBD5", "white", "#E64B35"))(100),
          breaks = seq(-3, 3, length.out = 101),
          cluster_rows = TRUE,
          cluster_cols = TRUE,
          show_rownames = TRUE,
          show_colnames = TRUE,
          fontsize_row = 8,
          main = "GSEA NES Across Clusters (Shared KEGG Pathways)"
        )
        
        dev.off()
        
      } else {
        message("pheatmap 未安装，跳过跨cluster KEGG热图。")
      }
    } else {
      message("没有在至少3个cluster中显著的KEGG通路，跳过KEGG热图。")
    }
    
  } else {
    message("KEGG汇总表缺少必要列，跳过KEGG热图。")
  }
  
} else {
  message("没有任何KEGG GSEA结果，跳过跨cluster KEGG热图。")
}

# ----------------------------------------------------------------------------
# 衰老通路跨cluster比较
# ----------------------------------------------------------------------------

if (!is.null(all_aging_combined) && nrow(all_aging_combined) > 0) {
  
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
    
    safe_ggsave(
      "outputs/res0.6/cluster_enrichment/GSEA/aging_pathways_summary.pdf",
      p_aging_summary,
      width = 10,
      height = 6
    )
    
    write.csv(
      aging_summary,
      file = "outputs/res0.6/cluster_enrichment/GSEA/aging_pathways_cluster_summary.csv",
      row.names = FALSE
    )
  } else {
    message("没有显著衰老相关通路，跳过衰老通路汇总图。")
  }
  
} else {
  message("没有衰老相关通路结果，跳过衰老通路跨cluster比较。")
}

cat("\nCross-cluster analysis completed!\n")
cat("All available GSEA analyses finished successfully!\n")
