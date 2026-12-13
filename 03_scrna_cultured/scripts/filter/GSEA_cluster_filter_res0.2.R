############################################################
## GSEA_cluster_filter_res0.2.R
## 
## Purpose:
##   Run GO / KEGG / Reactome GSEA for each cluster
##   based on FindAllMarkers output.
##
## Input:
##   outputs/filter/All251_Filter0.2Marker.csv
##
## Output:
##   outputs/filter/cluster_enrichment/GSEA
##
## Note:
##   This script is standalone.
##   No aging/senescence-specific analysis is included.
############################################################

rm(list = ls())
gc()

############################################################
## 1. Load packages
############################################################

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

set.seed(123)

############################################################
## 2. Set input and output paths
############################################################

marker_file <- "outputs/filter/All251_Filter0.2Marker.csv"

outdir <- "outputs/filter/cluster_enrichment/GSEA"

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "summary"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "cross_cluster"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "logs"), recursive = TRUE, showWarnings = FALSE)

############################################################
## 3. Read marker table
############################################################

if (!file.exists(marker_file)) {
  stop(paste0("Marker file not found: ", marker_file))
}

All_markers <- read.csv(
  file = marker_file,
  row.names = 1,
  check.names = FALSE
)

required_cols <- c(
  "gene",
  "cluster",
  "avg_log2FC",
  "p_val_adj"
)

missing_cols <- setdiff(required_cols, colnames(All_markers))

if (length(missing_cols) > 0) {
  stop(
    paste0(
      "The marker file is missing required columns: ",
      paste(missing_cols, collapse = ", ")
    )
  )
}

All_markers$cluster <- as.character(All_markers$cluster)

cluster_use <- sort(
  unique(All_markers$cluster),
  na.last = NA
)

cat("Detected clusters:\n")
print(cluster_use)

writeLines(
  paste0("Detected clusters: ", paste(cluster_use, collapse = ", ")),
  con = file.path(outdir, "logs", "cluster_list.txt")
)

############################################################
## 4. Colors
############################################################

sig_cols <- c(
  "Up" = "#E64B35",
  "Down" = "#4DBBD5",
  "NS" = "grey70"
)

database_cols <- c(
  "GO" = "#E64B35",
  "KEGG" = "#4DBBD5",
  "Reactome" = "#00A087"
)

pathway_group_cols <- c(
  "Cell cycle/DDR" = "#E64B35",
  "Immune/Inflammation" = "#F39B7F",
  "IFN/JAK/STAT" = "#4DBBD5",
  "Metabolism" = "#00A087",
  "Other" = "grey70"
)

############################################################
## 5. Helper functions
############################################################

prepare_gsea_gene_list <- function(marker_df) {
  
  marker_df <- marker_df %>%
    filter(
      !is.na(gene),
      gene != "",
      !is.na(avg_log2FC)
    )
  
  if (nrow(marker_df) < 10) {
    return(NULL)
  }
  
  gene_df <- marker_df %>%
    dplyr::select(SYMBOL = gene, avg_log2FC) %>%
    group_by(SYMBOL) %>%
    slice_max(
      order_by = abs(avg_log2FC),
      n = 1,
      with_ties = FALSE
    ) %>%
    ungroup()
  
  gene_entrez <- suppressMessages(
    bitr(
      gene_df$SYMBOL,
      fromType = "SYMBOL",
      toType = "ENTREZID",
      OrgDb = org.Hs.eg.db
    )
  )
  
  if (is.null(gene_entrez) || nrow(gene_entrez) == 0) {
    return(NULL)
  }
  
  gene_df2 <- gene_df %>%
    inner_join(gene_entrez, by = "SYMBOL") %>%
    group_by(ENTREZID) %>%
    slice_max(
      order_by = abs(avg_log2FC),
      n = 1,
      with_ties = FALSE
    ) %>%
    ungroup()
  
  if (nrow(gene_df2) < 10) {
    return(NULL)
  }
  
  gene_list <- gene_df2$avg_log2FC
  names(gene_list) <- gene_df2$ENTREZID
  
  gene_list <- sort(gene_list, decreasing = TRUE)
  
  return(gene_list)
}

safe_result_nrow <- function(x) {
  if (is.null(x)) {
    return(0)
  }
  if (!is.null(x@result)) {
    return(nrow(x@result))
  }
  return(0)
}

safe_sig_nrow <- function(x, q_cutoff = 0.05) {
  if (is.null(x)) {
    return(0)
  }
  if (!is.null(x@result)) {
    return(sum(x@result$qvalue < q_cutoff, na.rm = TRUE))
  }
  return(0)
}

save_plot_pdf_tif <- function(plot_obj, filename_prefix, width = 8, height = 6, dpi = 300) {
  
  ggsave(
    filename = paste0(filename_prefix, ".pdf"),
    plot = plot_obj,
    width = width,
    height = height
  )
  
  ggsave(
    filename = paste0(filename_prefix, ".tif"),
    plot = plot_obj,
    width = width,
    height = height,
    dpi = dpi
  )
}

############################################################
## 6. Initialize summary table
############################################################

gsea_summary_all <- data.frame()


############################################################
## 7. Loop over clusters
############################################################

for (i in cluster_use) {
  
  cat("\n========================================\n")
  cat("Processing cluster ", i, "\n")
  cat("========================================\n")
  
  cluster_dir <- file.path(outdir, paste0("cluster_", i))
  
  dir.create(cluster_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(cluster_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(cluster_dir, "plots"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(cluster_dir, "rds"), recursive = TRUE, showWarnings = FALSE)
  
  marker_i <- All_markers %>%
    filter(cluster == i)
  
  cat("Marker dimension:\n")
  print(dim(marker_i))
  
  write.csv(
    marker_i,
    file = file.path(cluster_dir, "tables", paste0("cluster_", i, "_marker_input.csv")),
    row.names = FALSE
  )
  
  ############################################################
  ## 7.1 Prepare ranked gene list
  ############################################################
  
  gene_list_entrez <- prepare_gsea_gene_list(marker_i)
  
  if (is.null(gene_list_entrez)) {
    
    message("Cluster ", i, ": insufficient valid genes for GSEA. Skipped.")
    
    summary_i <- data.frame(
      Cluster = i,
      Total_Markers = nrow(marker_i),
      Valid_GSEA_Genes = 0,
      Sig_Genes = sum(
        marker_i$p_val_adj < 0.05 &
          abs(marker_i$avg_log2FC) > 0.5,
        na.rm = TRUE
      ),
      GO_Total = 0,
      GO_Significant = 0,
      KEGG_Total = 0,
      KEGG_Significant = 0,
      Reactome_Total = 0,
      Reactome_Significant = 0
    )
    
    gsea_summary_all <- rbind(gsea_summary_all, summary_i)
    next
  }
  
  write.csv(
    data.frame(
      ENTREZID = names(gene_list_entrez),
      avg_log2FC = as.numeric(gene_list_entrez)
    ),
    file = file.path(cluster_dir, "tables", paste0("cluster_", i, "_GSEA_ranked_gene_list.csv")),
    row.names = FALSE
  )
  
  ############################################################
  ## 7.2 Run GSEA - GO
  ############################################################
  
  gsea_go <- tryCatch({
    gseGO(
      geneList = gene_list_entrez,
      OrgDb = org.Hs.eg.db,
      ont = "ALL",
      keyType = "ENTREZID",
      pvalueCutoff = 1,
      pAdjustMethod = "BH",
      minGSSize = 10,
      maxGSSize = 500,
      verbose = FALSE
    )
  }, error = function(e) {
    message("gseGO failed for cluster ", i, ": ", e$message)
    NULL
  })
  
  ############################################################
  ## 7.3 Run GSEA - KEGG
  ############################################################
  
  gsea_kegg <- tryCatch({
    gseKEGG(
      geneList = gene_list_entrez,
      organism = "hsa",
      pvalueCutoff = 1,
      pAdjustMethod = "BH",
      minGSSize = 10,
      maxGSSize = 500,
      verbose = FALSE
    )
  }, error = function(e) {
    message("gseKEGG failed for cluster ", i, ": ", e$message)
    NULL
  })
  
  ############################################################
  ## 7.4 Run GSEA - Reactome
  ############################################################
  
  gsea_reactome <- tryCatch({
    gsePathway(
      geneList = gene_list_entrez,
      organism = "human",
      pvalueCutoff = 1,
      pAdjustMethod = "BH",
      minGSSize = 10,
      maxGSSize = 500,
      verbose = FALSE
    )
  }, error = function(e) {
    message("gsePathway failed for cluster ", i, ": ", e$message)
    NULL
  })
  
  ############################################################
  ## 7.5 Save GSEA result tables
  ############################################################
  
  if (!is.null(gsea_go) && safe_result_nrow(gsea_go) > 0) {
    write.csv(
      gsea_go@result,
      file = file.path(cluster_dir, "tables", paste0("cluster_", i, "_GSEA_GO.csv")),
      row.names = FALSE
    )
  }
  
  if (!is.null(gsea_kegg) && safe_result_nrow(gsea_kegg) > 0) {
    write.csv(
      gsea_kegg@result,
      file = file.path(cluster_dir, "tables", paste0("cluster_", i, "_GSEA_KEGG.csv")),
      row.names = FALSE
    )
  }
  
  if (!is.null(gsea_reactome) && safe_result_nrow(gsea_reactome) > 0) {
    write.csv(
      gsea_reactome@result,
      file = file.path(cluster_dir, "tables", paste0("cluster_", i, "_GSEA_Reactome.csv")),
      row.names = FALSE
    )
  }
  
  saveRDS(
    list(
      gsea_go = gsea_go,
      gsea_kegg = gsea_kegg,
      gsea_reactome = gsea_reactome
    ),
    file = file.path(cluster_dir, "rds", paste0("cluster_", i, "_GSEA_all.rds"))
  )
  
  ############################################################
  ## 7.6 Volcano plot
  ############################################################
  
  volcano_data <- marker_i %>%
    mutate(
      log10p = -log10(p_val_adj + 1e-300),
      significance = case_when(
        p_val_adj < 0.05 & avg_log2FC > 0.5 ~ "Up",
        p_val_adj < 0.05 & avg_log2FC < -0.5 ~ "Down",
        TRUE ~ "NS"
      )
    )
  
  volcano_data$significance <- factor(
    volcano_data$significance,
    levels = c("Up", "Down", "NS")
  )
  
  sig_genes <- volcano_data %>%
    filter(
      p_val_adj < 0.05,
      abs(avg_log2FC) > 0.5
    )
  
  top_genes <- sig_genes %>%
    arrange(desc(abs(avg_log2FC))) %>%
    head(20)
  
  p_volcano <- ggplot(
    volcano_data,
    aes(x = avg_log2FC, y = log10p)
  ) +
    geom_point(
      aes(color = significance),
      alpha = 0.6,
      size = 1.5
    ) +
    scale_color_manual(values = sig_cols, drop = FALSE) +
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
      aes(x = avg_log2FC, y = log10p, label = gene),
      size = 3,
      max.overlaps = 20,
      box.padding = 0.5
    ) +
    labs(
      title = paste0("Cluster ", i, " - Differential Gene Expression"),
      x = "avg_log2FC",
      y = "-Log10(adjusted P value)",
      color = "Regulation"
    ) +
    theme_bw(base_size = 13) +
    theme(
      legend.position = "top",
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
  
  save_plot_pdf_tif(
    p_volcano,
    filename_prefix = file.path(cluster_dir, "plots", paste0("cluster_", i, "_volcano")),
    width = 8,
    height = 7
  )
  
  ############################################################
  ## 7.7 KEGG NES scatter plot
  ############################################################
  
  if (!is.null(gsea_kegg) && safe_result_nrow(gsea_kegg) > 0) {
    
    gsea_plot_data <- gsea_kegg@result %>%
      mutate(
        log10q = -log10(qvalue + 1e-300),
        pathway_group = case_when(
          grepl(
            "p53|Cell cycle|DNA repair|DNA replication|Mismatch repair|Homologous recombination",
            Description,
            ignore.case = TRUE
          ) ~ "Cell cycle/DDR",
          grepl(
            "Chemokine|Cytokine|Immune|Inflammation|T cell|B cell|NK cell|Antigen",
            Description,
            ignore.case = TRUE
          ) ~ "Immune/Inflammation",
          grepl(
            "Interferon|IFN|JAK|STAT",
            Description,
            ignore.case = TRUE
          ) ~ "IFN/JAK/STAT",
          grepl(
            "Metabolism|Glycolysis|Oxidative phosphorylation|TCA|Fatty acid|Amino acid",
            Description,
            ignore.case = TRUE
          ) ~ "Metabolism",
          TRUE ~ "Other"
        ),
        FDRq = cut(
          qvalue,
          breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
          labels = c("< 0.001", "0.001-0.01", "0.01-0.05", "> 0.05")
        )
      ) %>%
      arrange(desc(abs(NES))) %>%
      head(50)
    
    p_nes <- ggplot(
      gsea_plot_data,
      aes(x = NES, y = log10q)
    ) +
      geom_point(
        aes(color = pathway_group, size = FDRq),
        alpha = 0.75
      ) +
      scale_color_manual(values = pathway_group_cols, drop = FALSE) +
      scale_size_manual(
        values = c(
          "< 0.001" = 4,
          "0.001-0.01" = 3,
          "0.01-0.05" = 2,
          "> 0.05" = 1
        ),
        drop = FALSE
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
        y = "-Log10(FDR q-value)",
        color = "Pathway group",
        size = "FDR q-value"
      ) +
      theme_bw(base_size = 13) +
      theme(
        legend.position = "right",
        plot.title = element_text(hjust = 0.5, face = "bold")
      )
    
    save_plot_pdf_tif(
      p_nes,
      filename_prefix = file.path(cluster_dir, "plots", paste0("cluster_", i, "_KEGG_NES_scatter")),
      width = 10,
      height = 7
    )
  }
  
  ############################################################
  ## 7.8 Dotplots
  ############################################################
  
  if (!is.null(gsea_go) && safe_result_nrow(gsea_go) > 0) {
    
    p_go_dot <- dotplot(
      gsea_go,
      showCategory = 15,
      split = ".sign"
    ) +
      facet_grid(~.sign) +
      ggtitle(paste0("Cluster ", i, " - GSEA GO")) +
      theme_bw(base_size = 12)
    
    save_plot_pdf_tif(
      p_go_dot,
      filename_prefix = file.path(cluster_dir, "plots", paste0("cluster_", i, "_GSEA_GO_dotplot")),
      width = 12,
      height = 7
    )
  }
  
  if (!is.null(gsea_kegg) && safe_result_nrow(gsea_kegg) > 0) {
    
    p_kegg_dot <- dotplot(
      gsea_kegg,
      showCategory = 15,
      split = ".sign"
    ) +
      facet_grid(~.sign) +
      ggtitle(paste0("Cluster ", i, " - GSEA KEGG")) +
      theme_bw(base_size = 12)
    
    save_plot_pdf_tif(
      p_kegg_dot,
      filename_prefix = file.path(cluster_dir, "plots", paste0("cluster_", i, "_GSEA_KEGG_dotplot")),
      width = 12,
      height = 7
    )
  }
  
  if (!is.null(gsea_reactome) && safe_result_nrow(gsea_reactome) > 0) {
    
    p_reactome_dot <- dotplot(
      gsea_reactome,
      showCategory = 15,
      split = ".sign"
    ) +
      facet_grid(~.sign) +
      ggtitle(paste0("Cluster ", i, " - GSEA Reactome")) +
      theme_bw(base_size = 12)
    
    save_plot_pdf_tif(
      p_reactome_dot,
      filename_prefix = file.path(cluster_dir, "plots", paste0("cluster_", i, "_GSEA_Reactome_dotplot")),
      width = 12,
      height = 7
    )
  }
  
  ############################################################
  ## 7.9 GSEA enrichment curves for top KEGG pathways
  ############################################################
  
  if (!is.null(gsea_kegg) && safe_result_nrow(gsea_kegg) > 0) {
    
    top_kegg <- gsea_kegg@result %>%
      filter(qvalue < 0.05) %>%
      arrange(qvalue) %>%
      head(5)
    
    if (nrow(top_kegg) > 0) {
      
      pdf(
        file = file.path(cluster_dir, "plots", paste0("cluster_", i, "_GSEA_KEGG_enrichment_curves.pdf")),
        width = 10,
        height = 12
      )
      
      for (j in seq_len(nrow(top_kegg))) {
        
        pathway_id <- top_kegg$ID[j]
        
        p_curve <- tryCatch({
          gseaplot2(
            gsea_kegg,
            geneSetID = pathway_id,
            title = top_kegg$Description[j],
            pvalue_table = TRUE,
            ES_geom = "line"
          )
        }, error = function(e) {
          message("gseaplot2 failed for cluster ", i, ", pathway ", pathway_id, ": ", e$message)
          NULL
        })
        
        if (!is.null(p_curve)) {
          print(p_curve)
        }
      }
      
      dev.off()
    }
  }
  
  ############################################################
  ## 7.10 Ridgeplot
  ############################################################
  
  if (!is.null(gsea_kegg) && safe_result_nrow(gsea_kegg) > 0) {
    
    tryCatch({
      
      p_ridge <- ridgeplot(
        gsea_kegg,
        showCategory = 20
      ) +
        ggtitle(paste0("Cluster ", i, " - GSEA KEGG Ridge Plot")) +
        theme_bw(base_size = 12)
      
      save_plot_pdf_tif(
        p_ridge,
        filename_prefix = file.path(cluster_dir, "plots", paste0("cluster_", i, "_GSEA_KEGG_ridgeplot")),
        width = 10,
        height = 8
      )
      
    }, error = function(e) {
      message("Ridge plot failed for cluster ", i, ": ", e$message)
    })
  }
  
  ############################################################
  ## 7.11 Heatplot
  ############################################################
  
  if (!is.null(gsea_kegg) && safe_result_nrow(gsea_kegg) > 0) {
    
    tryCatch({
      
      p_heat <- heatplot(
        gsea_kegg,
        showCategory = 10
      ) +
        ggtitle(paste0("Cluster ", i, " - GSEA KEGG Heatmap")) +
        theme_bw(base_size = 12)
      
      save_plot_pdf_tif(
        p_heat,
        filename_prefix = file.path(cluster_dir, "plots", paste0("cluster_", i, "_GSEA_KEGG_heatplot")),
        width = 12,
        height = 8
      )
      
    }, error = function(e) {
      message("Heatplot failed for cluster ", i, ": ", e$message)
    })
  }
  
  ############################################################
  ## 7.12 KEGG pathway network
  ############################################################
  
  if (!is.null(gsea_kegg) && safe_result_nrow(gsea_kegg) > 0) {
    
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
      
      save_plot_pdf_tif(
        p_network,
        filename_prefix = file.path(cluster_dir, "plots", paste0("cluster_", i, "_GSEA_KEGG_pathway_network")),
        width = 14,
        height = 12
      )
      
    }, error = function(e) {
      message("Network plot failed for cluster ", i, ": ", e$message)
    })
  }
  
  ############################################################
  ## 7.13 Combined top pathways across GO / KEGG / Reactome
  ############################################################
  
  combined_results <- data.frame()
  
  if (!is.null(gsea_go) && safe_result_nrow(gsea_go) > 0) {
    
    go_top <- gsea_go@result %>%
      filter(qvalue < 0.05) %>%
      arrange(qvalue) %>%
      head(10) %>%
      mutate(Database = "GO") %>%
      dplyr::select(Description, NES, qvalue, Database)
    
    combined_results <- rbind(combined_results, go_top)
  }
  
  if (!is.null(gsea_kegg) && safe_result_nrow(gsea_kegg) > 0) {
    
    kegg_top <- gsea_kegg@result %>%
      filter(qvalue < 0.05) %>%
      arrange(qvalue) %>%
      head(10) %>%
      mutate(Database = "KEGG") %>%
      dplyr::select(Description, NES, qvalue, Database)
    
    combined_results <- rbind(combined_results, kegg_top)
  }
  
  if (!is.null(gsea_reactome) && safe_result_nrow(gsea_reactome) > 0) {
    
    reactome_top <- gsea_reactome@result %>%
      filter(qvalue < 0.05) %>%
      arrange(qvalue) %>%
      head(10) %>%
      mutate(Database = "Reactome") %>%
      dplyr::select(Description, NES, qvalue, Database)
    
    combined_results <- rbind(combined_results, reactome_top)
  }
  
  if (nrow(combined_results) > 0) {
    
    write.csv(
      combined_results,
      file = file.path(cluster_dir, "tables", paste0("cluster_", i, "_combined_top_pathways.csv")),
      row.names = FALSE
    )
    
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
        linewidth = 1.2,
        alpha = 0.8
      ) +
      geom_point(
        aes(color = Database, size = log10q),
        alpha = 0.85
      ) +
      scale_color_manual(values = database_cols) +
      geom_vline(
        xintercept = 0,
        linetype = "dashed",
        color = "grey50"
      ) +
      labs(
        title = paste0("Cluster ", i, " - Top GSEA Pathways Across Databases"),
        x = "Normalized Enrichment Score",
        y = "Pathway",
        size = "-Log10(q-value)",
        color = "Database"
      ) +
      theme_bw(base_size = 12) +
      theme(
        axis.text.y = element_text(size = 8),
        legend.position = "right",
        plot.title = element_text(hjust = 0.5, face = "bold")
      )
    
    save_plot_pdf_tif(
      p_combined,
      filename_prefix = file.path(cluster_dir, "plots", paste0("cluster_", i, "_combined_databases")),
      width = 12,
      height = 10
    )
  }
  
  ############################################################
  ## 7.14 Summary for this cluster
  ############################################################
  
  summary_i <- data.frame(
    Cluster = i,
    Total_Markers = nrow(marker_i),
    Valid_GSEA_Genes = length(gene_list_entrez),
    Sig_Genes = nrow(sig_genes),
    GO_Total = safe_result_nrow(gsea_go),
    GO_Significant = safe_sig_nrow(gsea_go),
    KEGG_Total = safe_result_nrow(gsea_kegg),
    KEGG_Significant = safe_sig_nrow(gsea_kegg),
    Reactome_Total = safe_result_nrow(gsea_reactome),
    Reactome_Significant = safe_sig_nrow(gsea_reactome)
  )
  
  write.csv(
    summary_i,
    file = file.path(cluster_dir, "tables", paste0("cluster_", i, "_GSEA_summary.csv")),
    row.names = FALSE
  )
  
  gsea_summary_all <- rbind(gsea_summary_all, summary_i)
  
  cat("Cluster ", i, " completed.\n")
  print(summary_i)
}

############################################################
## 8. Save overall summary
############################################################

write.csv(
  gsea_summary_all,
  file = file.path(outdir, "summary", "GSEA_summary_all_clusters.csv"),
  row.names = FALSE
)

############################################################
## 9. Cross-cluster KEGG comparison
############################################################

cat("\nGenerating cross-cluster KEGG comparison...\n")

all_kegg_list <- list()

for (i in cluster_use) {
  
  kegg_file <- file.path(
    outdir,
    paste0("cluster_", i),
    "tables",
    paste0("cluster_", i, "_GSEA_KEGG.csv")
  )
  
  if (file.exists(kegg_file)) {
    
    kegg_i <- read.csv(
      kegg_file,
      check.names = FALSE
    ) %>%
      mutate(
        Cluster = paste0("Cluster_", i)
      )
    
    all_kegg_list[[i]] <- kegg_i
  }
}

if (length(all_kegg_list) > 0) {
  
  all_kegg_combined <- bind_rows(all_kegg_list)
  
  write.csv(
    all_kegg_combined,
    file = file.path(outdir, "cross_cluster", "all_clusters_KEGG_GSEA_combined.csv"),
    row.names = FALSE
  )
  
  ############################################################
  ## 9.1 Select shared significant pathways
  ############################################################
  
  pathway_counts <- all_kegg_combined %>%
    filter(qvalue < 0.05) %>%
    group_by(Description) %>%
    summarise(
      n_clusters = n_distinct(Cluster),
      .groups = "drop"
    ) %>%
    filter(n_clusters >= 2) %>%
    arrange(desc(n_clusters))
  
  write.csv(
    pathway_counts,
    file = file.path(outdir, "cross_cluster", "shared_significant_KEGG_pathways.csv"),
    row.names = FALSE
  )
  
  ############################################################
  ## 9.2 KEGG NES heatmap
  ############################################################
  
  if (nrow(pathway_counts) > 0) {
    
    nes_matrix <- all_kegg_combined %>%
      filter(Description %in% pathway_counts$Description) %>%
      dplyr::select(Description, Cluster, NES) %>%
      distinct() %>%
      tidyr::pivot_wider(
        names_from = Cluster,
        values_from = NES,
        values_fill = 0
      )
    
    nes_mat <- as.matrix(nes_matrix[, -1])
    rownames(nes_mat) <- nes_matrix$Description
    
    pdf(
      file = file.path(outdir, "cross_cluster", "cross_cluster_KEGG_NES_heatmap.pdf"),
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
      main = "KEGG GSEA NES Across Clusters"
    )
    
    dev.off()
    
    tiff(
      filename = file.path(outdir, "cross_cluster", "cross_cluster_KEGG_NES_heatmap.tif"),
      width = 3000,
      height = 3600,
      res = 300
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
      main = "KEGG GSEA NES Across Clusters"
    )
    
    dev.off()
  }
  
  ############################################################
  ## 9.3 Number of significant KEGG pathways per cluster
  ############################################################
  
  kegg_summary_cluster <- all_kegg_combined %>%
    filter(qvalue < 0.05) %>%
    group_by(Cluster) %>%
    summarise(
      n_significant_pathways = n(),
      n_activated = sum(NES > 0, na.rm = TRUE),
      n_suppressed = sum(NES < 0, na.rm = TRUE),
      mean_NES = mean(NES, na.rm = TRUE),
      .groups = "drop"
    )
  
  write.csv(
    kegg_summary_cluster,
    file = file.path(outdir, "cross_cluster", "KEGG_significant_pathway_summary_by_cluster.csv"),
    row.names = FALSE
  )
  
  if (nrow(kegg_summary_cluster) > 0) {
    
    p_kegg_summary <- ggplot(
      kegg_summary_cluster,
      aes(x = Cluster, y = n_significant_pathways, fill = mean_NES)
    ) +
      geom_bar(
        stat = "identity",
        color = "black",
        linewidth = 0.2
      ) +
      scale_fill_gradient2(
        low = "#4DBBD5",
        mid = "white",
        high = "#E64B35",
        midpoint = 0
      ) +
      labs(
        title = "Significant KEGG GSEA Pathways Across Clusters",
        x = "Cluster",
        y = "Number of significant pathways",
        fill = "Mean NES"
      ) +
      theme_bw(base_size = 13) +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5, face = "bold")
      )
    
    save_plot_pdf_tif(
      p_kegg_summary,
      filename_prefix = file.path(outdir, "cross_cluster", "KEGG_significant_pathway_number_by_cluster"),
      width = 9,
      height = 6
    )
  }
  
} else {
  
  message("No KEGG GSEA results found for cross-cluster comparison.")
}

############################################################
## 10. Save session information
############################################################

capture.output(
  sessionInfo(),
  file = file.path(outdir, "logs", "sessionInfo.txt")
)

writeLines(
  c(
    "GSEA analysis finished.",
    paste0("Input marker file: ", marker_file),
    paste0("Output directory: ", outdir),
    "",
    "Databases used:",
    "1. GO by gseGO",
    "2. KEGG by gseKEGG",
    "3. Reactome by gsePathway",
    "",
    "No aging/senescence-specific analysis was included."
  ),
  con = file.path(outdir, "logs", "analysis_note.txt")
)

cat("\n========================================\n")
cat("All GSEA analyses finished successfully!\n")
cat("Results saved to:\n")
cat(outdir, "\n")
cat("========================================\n")
