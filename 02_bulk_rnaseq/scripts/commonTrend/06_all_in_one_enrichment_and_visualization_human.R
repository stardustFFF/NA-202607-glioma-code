############################################################
# 06_all_in_one_enrichment_and_visualization_human.R
# 人数据版：趋势分类富集 + 综合可视化 一体化脚本
############################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(clusterProfiler)
  library(enrichplot)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(msigdbr)
  library(stringr)
  library(tidyr)
  library(forcats)
})

############################################################
# 0. 输出目录
############################################################

dir.create("outputs/enrichment/common_trend", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/enrichment/common_trend/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/enrichment/common_trend/plots", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/enrichment/common_trend/summary_tables", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/enrichment/common_trend/summary_plots", showWarnings = FALSE, recursive = TRUE)

############################################################
# 1. 参数
############################################################

trend_file <- "outputs/tables/common_trend/05_all_gene_trends_enhanced.csv"

OrgDb <- org.Hs.eg.db::org.Hs.eg.db
kegg_org <- "hsa"
msig_species <- "Homo sapiens"

p_cutoff <- 0.05
q_cutoff <- 0.20
min_gs_size <- 5
max_gs_size <- 500
show_n <- 15
use_custom_universe <- TRUE

top_n_per_set <- 8
term_wrap_width <- 45

gene_sets_order <- c(
  "Common_Up",
  "Common_Down",
  "Rise_Fall",
  "CIN_Specific_Up",
  "Treat_Specific_Up",
  "Relapse_Specific_Up"
)

gene_set_colors <- c(
  "Common_Up" = "#D73027",
  "Common_Down" = "#4575B4",
  "Rise_Fall" = "#FDAE61",
  "CIN_Specific_Up" = "#66BD63",
  "Treat_Specific_Up" = "#1B9E77",
  "Relapse_Specific_Up" = "#984EA3"
)

############################################################
# 2. 检查输入
############################################################

cat("====================================\n")
cat("Step 1: Checking input file
")
cat("trend_file:", trend_file, "\n")
cat("exists:", file.exists(trend_file), "\n")

if (!file.exists(trend_file)) {
  stop("Input file not found: ", trend_file)
}

trend_df <- read_csv(trend_file, show_col_types = FALSE)
cat("trend_df dim:", nrow(trend_df), "x", ncol(trend_df), "\n")

required_cols <- c(
  "ensembl_gene_id",
  "is_common_up",
  "is_common_down",
  "is_rise_fall_common",
  "is_cin_specific_up_common",
  "is_treat_specific_up_common",
  "is_relapse_specific_up_common"
)

miss_cols <- setdiff(required_cols, colnames(trend_df))
if (length(miss_cols) > 0) {
  stop("Missing columns in trend file: ", paste(miss_cols, collapse = ", "))
}

############################################################
# 3. ID 映射
############################################################

cat("====================================\n")
cat("Step 2: Mapping ENSEMBL to ENTREZID
")

trend_df <- trend_df %>%
  mutate(ensembl_clean = sub("\\..*$", "", ensembl_gene_id))

id_map <- AnnotationDbi::select(
  OrgDb,
  keys = unique(trend_df$ensembl_clean),
  keytype = "ENSEMBL",
  columns = c("ENSEMBL", "ENTREZID", "SYMBOL")
) %>%
  as.data.frame() %>%
  filter(!is.na(ENSEMBL)) %>%
  distinct(ENSEMBL, ENTREZID, .keep_all = TRUE)

trend_df2 <- trend_df %>%
  left_join(id_map, by = c("ensembl_clean" = "ENSEMBL"))

cat("Mapped ENTREZID:", sum(!is.na(trend_df2$ENTREZID)), "\n")

write.csv(
  trend_df2,
  "outputs/enrichment/common_trend/tables/06_trend_with_ID_mapping.csv",
  row.names = FALSE
)

############################################################
# 4. Universe
############################################################

cat("====================================\n")
cat("Step 3: Building universe
")

if (use_custom_universe) {
  universe_entrez <- trend_df2 %>%
    filter(!is.na(ENTREZID)) %>%
    pull(ENTREZID) %>%
    unique()
} else {
  universe_entrez <- NULL
}

cat("Universe size:", ifelse(is.null(universe_entrez), NA, length(universe_entrez)), "\n")

############################################################
# 5. 定义 gene sets
############################################################

cat("====================================\n")
cat("Step 4: Extracting gene sets
")

get_ids <- function(flag_col) {
  trend_df2 %>%
    filter(.data[[flag_col]] %in% TRUE, !is.na(ENTREZID)) %>%
    pull(ENTREZID) %>%
    unique()
}

gene_sets <- list(
  Common_Up = get_ids("is_common_up"),
  Common_Down = get_ids("is_common_down"),
  Rise_Fall = get_ids("is_rise_fall_common"),
  CIN_Specific_Up = get_ids("is_cin_specific_up_common"),
  Treat_Specific_Up = get_ids("is_treat_specific_up_common"),
  Relapse_Specific_Up = get_ids("is_relapse_specific_up_common")
)

gene_set_summary <- data.frame(
  gene_set = names(gene_sets),
  n_entrez = sapply(gene_sets, length),
  stringsAsFactors = FALSE
)

print(gene_set_summary)

write.csv(
  gene_set_summary,
  "outputs/enrichment/common_trend/tables/06_gene_set_sizes.csv",
  row.names = FALSE
)

############################################################
# 6. Hallmark 准备（容错）
############################################################

cat("====================================\n")
cat("Step 5: Loading Hallmark gene sets
")

hallmark_available <- TRUE
hallmark_term2gene <- NULL

msig_hallmark <- tryCatch({
  msigdbr(
    species = msig_species,
    category = "H"
  )
}, error = function(e) {
  message("Hallmark download/load failed: ", e$message)
  NULL
})

if (is.null(msig_hallmark) || nrow(msig_hallmark) == 0) {
  hallmark_available <- FALSE
  cat("Hallmark unavailable. Will skip Hallmark enrichment.\n")
} else {
  hallmark_term2gene <- msig_hallmark %>%
    dplyr::select(gs_name, entrez_gene) %>%
    distinct() %>%
    filter(!is.na(entrez_gene))
  
  cat("Hallmark loaded. TERM2GENE rows:", nrow(hallmark_term2gene), "\n")
}

############################################################
# 7. 富集函数
############################################################

count_rows <- function(x) {
  if (is.null(x)) return(0)
  df <- tryCatch(as.data.frame(x), error = function(e) NULL)
  if (is.null(df)) return(0)
  nrow(df)
}

save_enrich_table <- function(obj, outfile) {
  if (is.null(obj)) return(FALSE)
  df <- tryCatch(as.data.frame(obj), error = function(e) NULL)
  if (is.null(df) || nrow(df) == 0) return(FALSE)
  write.csv(df, outfile, row.names = FALSE)
  TRUE
}

save_dotplot <- function(obj, title_txt, outfile_prefix, show_n = 15) {
  if (is.null(obj)) return(FALSE)
  df <- tryCatch(as.data.frame(obj), error = function(e) NULL)
  if (is.null(df) || nrow(df) == 0) return(FALSE)
  
  p <- dotplot(obj, showCategory = min(show_n, nrow(df))) +
    ggtitle(title_txt) +
    theme(plot.title = element_text(hjust = 0.5))
  
  ggsave(paste0(outfile_prefix, ".pdf"), p, width = 10, height = 7)
  ggsave(paste0(outfile_prefix, ".png"), p, width = 10, height = 7, dpi = 300)
  TRUE
}

run_go <- function(gene_ids, ont, universe = NULL) {
  if (length(gene_ids) < 5) return(NULL)
  tryCatch(
    enrichGO(
      gene = gene_ids,
      OrgDb = OrgDb,
      keyType = "ENTREZID",
      ont = ont,
      universe = universe,
      pAdjustMethod = "BH",
      pvalueCutoff = p_cutoff,
      qvalueCutoff = q_cutoff,
      minGSSize = min_gs_size,
      maxGSSize = max_gs_size,
      readable = TRUE
    ),
    error = function(e) {
      message("GO-", ont, " failed: ", e$message)
      NULL
    }
  )
}

run_kegg <- function(gene_ids, universe = NULL) {
  if (length(gene_ids) < 5) return(NULL)
  tryCatch({
    obj <- enrichKEGG(
      gene = gene_ids,
      organism = kegg_org,
      keyType = "ncbi-geneid",
      universe = universe,
      pAdjustMethod = "BH",
      pvalueCutoff = p_cutoff,
      qvalueCutoff = q_cutoff,
      minGSSize = min_gs_size,
      maxGSSize = max_gs_size
    )
    if (!is.null(obj) && count_rows(obj) > 0) {
      obj <- tryCatch(
        setReadable(obj, OrgDb = OrgDb, keyType = "ENTREZID"),
        error = function(e) obj
      )
    }
    obj
  }, error = function(e) {
    message("KEGG failed: ", e$message)
    NULL
  })
}

run_hallmark <- function(gene_ids, universe = NULL) {
  if (!hallmark_available) return(NULL)
  if (length(gene_ids) < 5) return(NULL)
  tryCatch(
    enricher(
      gene = gene_ids,
      universe = universe,
      TERM2GENE = hallmark_term2gene,
      pAdjustMethod = "BH",
      pvalueCutoff = p_cutoff,
      qvalueCutoff = q_cutoff,
      minGSSize = min_gs_size,
      maxGSSize = max_gs_size
    ),
    error = function(e) {
      message("Hallmark failed: ", e$message)
      NULL
    }
  )
}

############################################################
# 8. 跑富集
############################################################

cat("====================================\n")
cat("Step 6: Running enrichment
")

summary_list <- list()

for (set_name in names(gene_sets)) {
  gene_ids <- gene_sets[[set_name]]
  
  cat("\n------------------------------------\n")
  cat("Running gene set:", set_name, "\n")
  cat("Input ENTREZID:", length(gene_ids), "\n")
  
  ego_bp <- run_go(gene_ids, "BP", universe = universe_entrez)
  ego_cc <- run_go(gene_ids, "CC", universe = universe_entrez)
  ego_mf <- run_go(gene_ids, "MF", universe = universe_entrez)
  ekegg  <- run_kegg(gene_ids, universe = universe_entrez)
  ehall  <- run_hallmark(gene_ids, universe = universe_entrez)
  
  n_bp   <- count_rows(ego_bp)
  n_cc   <- count_rows(ego_cc)
  n_mf   <- count_rows(ego_mf)
  n_kegg <- count_rows(ekegg)
  n_hall <- count_rows(ehall)
  
  cat("GO_BP:", n_bp, "\n")
  cat("GO_CC:", n_cc, "\n")
  cat("GO_MF:", n_mf, "\n")
  cat("KEGG:", n_kegg, "\n")
  cat("Hallmark:", n_hall, "\n")
  
  save_enrich_table(ego_bp, file.path("outputs/enrichment/common_trend/tables", paste0("06_", set_name, "_GO_BP.csv")))
  save_enrich_table(ego_cc, file.path("outputs/enrichment/common_trend/tables", paste0("06_", set_name, "_GO_CC.csv")))
  save_enrich_table(ego_mf, file.path("outputs/enrichment/common_trend/tables", paste0("06_", set_name, "_GO_MF.csv")))
  save_enrich_table(ekegg,  file.path("outputs/enrichment/common_trend/tables", paste0("06_", set_name, "_KEGG.csv")))
  save_enrich_table(ehall,  file.path("outputs/enrichment/common_trend/tables", paste0("06_", set_name, "_Hallmark.csv")))
  
  save_dotplot(ego_bp, paste0(set_name, " - GO BP"), file.path("outputs/enrichment/common_trend/plots", paste0("06_", set_name, "_GO_BP_dotplot")), show_n)
  save_dotplot(ego_cc, paste0(set_name, " - GO CC"), file.path("outputs/enrichment/common_trend/plots", paste0("06_", set_name, "_GO_CC_dotplot")), show_n)
  save_dotplot(ego_mf, paste0(set_name, " - GO MF"), file.path("outputs/enrichment/common_trend/plots", paste0("06_", set_name, "_GO_MF_dotplot")), show_n)
  save_dotplot(ekegg,  paste0(set_name, " - KEGG"), file.path("outputs/enrichment/common_trend/plots", paste0("06_", set_name, "_KEGG_dotplot")), show_n)
  save_dotplot(ehall,  paste0(set_name, " - Hallmark"), file.path("outputs/enrichment/common_trend/plots", paste0("06_", set_name, "_Hallmark_dotplot")), show_n)
  
  summary_list[[set_name]] <- data.frame(
    gene_set = set_name,
    n_input = length(gene_ids),
    GO_BP = n_bp,
    GO_CC = n_cc,
    GO_MF = n_mf,
    KEGG = n_kegg,
    Hallmark = n_hall,
    stringsAsFactors = FALSE
  )
}

summary_df <- bind_rows(summary_list)

write.csv(
  summary_df,
  "outputs/enrichment/common_trend/tables/06_enrichment_summary.csv",
  row.names = FALSE
)

print(summary_df)

############################################################
# 9. 可视化辅助函数
############################################################

cat("====================================\n")
cat("Step 7: Preparing visualization
")

safe_read_enrich <- function(file, gene_set, analysis_type) {
  if (!file.exists(file)) return(NULL)
  
  df <- tryCatch(
    read_csv(file, show_col_types = FALSE),
    error = function(e) NULL
  )
  
  if (is.null(df) || nrow(df) == 0) return(NULL)
  
  needed_cols <- c("Description", "p.adjust", "Count", "GeneRatio")
  miss <- setdiff(needed_cols, colnames(df))
  if (length(miss) > 0) return(NULL)
  
  if (!("ID" %in% colnames(df))) {
    df$ID <- df$Description
  }
  if (!("qvalue" %in% colnames(df))) {
    df$qvalue <- NA_real_
  }
  if (!("geneID" %in% colnames(df))) {
    df$geneID <- NA_character_
  }
  
  df %>%
    mutate(
      gene_set = gene_set,
      analysis_type = analysis_type,
      neg_log10_padj = -log10(p.adjust)
    )
}

parse_gene_ratio <- function(x) {
  if (length(x) == 0) return(numeric(0))
  out <- suppressWarnings(sapply(strsplit(as.character(x), "/"), function(z) {
    if (length(z) != 2) return(NA_real_)
    as.numeric(z[1]) / as.numeric(z[2])
  }))
  as.numeric(out)
}

clean_term_label <- function(x) {
  x %>%
    str_replace_all("_", " ") %>%
    str_replace_all("GO:", "") %>%
    str_squish()
}

make_top_table <- function(df, top_n = 8) {
  if (is.null(df) || nrow(df) == 0) return(NULL)
  df %>%
    mutate(
      GeneRatio_num = parse_gene_ratio(GeneRatio),
      Description_clean = clean_term_label(Description),
      term_label = str_wrap(Description_clean, width = term_wrap_width)
    ) %>%
    arrange(p.adjust, desc(Count)) %>%
    group_by(gene_set, analysis_type) %>%
    slice_head(n = top_n) %>%
    ungroup()
}

save_plot <- function(p, file_stub, width = 10, height = 7) {
  ggsave(paste0(file_stub, ".pdf"), p, width = width, height = height)
  ggsave(paste0(file_stub, ".png"), p, width = width, height = height, dpi = 300)
}

############################################################
# 10. 读取实际存在的富集结果
############################################################

analysis_types <- c("GO_BP", "KEGG", "Hallmark")
all_list <- list()
missing_files <- c()
loaded_files <- c()

for (gs in gene_sets_order) {
  for (tp in analysis_types) {
    f <- file.path("outputs/enrichment/common_trend/tables", paste0("06_", gs, "_", tp, ".csv"))
    if (!file.exists(f)) {
      missing_files <- c(missing_files, f)
      next
    }
    tmp <- safe_read_enrich(f, gene_set = gs, analysis_type = tp)
    if (is.null(tmp) || nrow(tmp) == 0) next
    all_list[[paste(gs, tp, sep = "__")]] <- tmp
    loaded_files <- c(loaded_files, f)
  }
}

cat("Loaded result files:", length(loaded_files), "\n")
cat("Missing result files:", length(missing_files), "\n")

if (length(all_list) == 0) {
  cat("No valid enrichment result files for visualization. Skipping plotting.\n")
} else {
  
  enrich_all <- bind_rows(all_list) %>%
    mutate(
      GeneRatio_num = parse_gene_ratio(GeneRatio),
      Description_clean = clean_term_label(Description),
      term_label = str_wrap(Description_clean, width = term_wrap_width),
      gene_set = factor(gene_set, levels = gene_sets_order)
    )
  
  write_csv(
    enrich_all,
    "outputs/enrichment/common_trend/summary_tables/06_all_enrichment_results_merged.csv"
  )
  
  ##########################################################
  # 11. summary 统计
  ##########################################################
  
  summary_counts <- enrich_all %>%
    group_by(gene_set, analysis_type) %>%
    summarise(
      n_terms = n(),
      best_padj = min(p.adjust, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    complete(
      gene_set = gene_sets_order,
      analysis_type = analysis_types,
      fill = list(n_terms = 0, best_padj = NA_real_)
    )
  
  write_csv(
    summary_counts,
    "outputs/enrichment/common_trend/summary_tables/06_enrichment_term_counts_summary.csv"
  )
  
  ##########################################################
  # 12. 总览柱状图
  ##########################################################
  
  p_count <- ggplot(summary_counts, aes(x = gene_set, y = n_terms, fill = analysis_type)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.65) +
    theme_bw(base_size = 12) +
    scale_fill_manual(values = c(
      "GO_BP" = "#4DAF4A",
      "KEGG" = "#377EB8",
      "Hallmark" = "#E41A1C"
    )) +
    labs(
      title = "Number of enriched terms by gene set",
      x = NULL,
      y = "Number of enriched terms",
      fill = "Analysis"
    ) +
    theme(
      axis.text.x = element_text(angle = 35, hjust = 1),
      plot.title = element_text(hjust = 0.5)
    )
  
  save_plot(
    p_count,
    "outputs/enrichment/common_trend/summary_plots/06_enrichment_term_counts_by_gene_set",
    width = 10,
    height = 6
  )
  
  ##########################################################
  # 13. 总览气泡图
  ##########################################################
  
  summary_counts2 <- summary_counts %>%
    mutate(
      best_signal = -log10(best_padj),
      best_signal = ifelse(is.infinite(best_signal), NA, best_signal)
    )
  
  p_overview <- ggplot(summary_counts2, aes(x = analysis_type, y = gene_set)) +
    geom_point(aes(size = n_terms, color = best_signal)) +
    scale_color_gradient(low = "#BDBDBD", high = "#D73027", na.value = "grey85") +
    theme_bw(base_size = 12) +
    labs(
      title = "Enrichment overview across gene sets",
      x = NULL,
      y = NULL,
      size = "N terms",
      color = "-log10(adj.P)"
    ) +
    theme(plot.title = element_text(hjust = 0.5))
  
  save_plot(
    p_overview,
    "outputs/enrichment/common_trend/summary_plots/06_enrichment_overview_bubble",
    width = 8,
    height = 5
  )
  
  ##########################################################
  # 14. top term 表
  ##########################################################
  
  top_terms_all <- make_top_table(enrich_all, top_n = top_n_per_set)
  
  write_csv(
    top_terms_all,
    "outputs/enrichment/common_trend/summary_tables/06_top_terms_all_for_plotting.csv"
  )
  
  ##########################################################
  # 15. 综合气泡图
  ##########################################################
  
  plot_bubble_by_type <- function(df, analysis_name, outfile_stub, title_txt) {
    subdf <- df %>% filter(analysis_type == analysis_name)
    if (nrow(subdf) == 0) return(NULL)
    
    subdf$term_label <- factor(subdf$term_label, levels = rev(unique(subdf$term_label)))
    
    p <- ggplot(subdf, aes(x = gene_set, y = term_label)) +
      geom_point(aes(size = Count, color = neg_log10_padj)) +
      scale_color_gradient(low = "#74ADD1", high = "#D73027") +
      theme_bw(base_size = 12) +
      labs(
        title = title_txt,
        x = NULL,
        y = NULL,
        size = "Gene count",
        color = "-log10(adj.P)"
      ) +
      theme(
        axis.text.x = element_text(angle = 35, hjust = 1),
        plot.title = element_text(hjust = 0.5)
      )
    
    save_plot(p, outfile_stub, width = 10, height = 9)
  }
  
  if (any(top_terms_all$analysis_type == "GO_BP")) {
    plot_bubble_by_type(
      top_terms_all,
      "GO_BP",
      "outputs/enrichment/common_trend/summary_plots/06_GO_BP_combined_bubble",
      "Top GO Biological Process terms across gene sets"
    )
  }
  
  if (any(top_terms_all$analysis_type == "KEGG")) {
    plot_bubble_by_type(
      top_terms_all,
      "KEGG",
      "outputs/enrichment/common_trend/summary_plots/06_KEGG_combined_bubble",
      "Top KEGG pathways across gene sets"
    )
  }
  
  if (any(top_terms_all$analysis_type == "Hallmark")) {
    plot_bubble_by_type(
      top_terms_all,
      "Hallmark",
      "outputs/enrichment/common_trend/summary_plots/06_Hallmark_combined_bubble",
      "Top Hallmark terms across gene sets"
    )
  }
  
  ##########################################################
  # 16. 分面气泡图
  ##########################################################
  
  plot_faceted_bubble <- function(df, analysis_name, outfile_stub, title_txt) {
    subdf <- df %>% filter(analysis_type == analysis_name)
    if (nrow(subdf) == 0) return(NULL)
    
    p <- ggplot(subdf, aes(x = GeneRatio_num, y = forcats::fct_reorder(term_label, GeneRatio_num))) +
      geom_point(aes(size = Count, color = neg_log10_padj)) +
      facet_wrap(~ gene_set, scales = "free_y", ncol = 2) +
      scale_color_gradient(low = "#74ADD1", high = "#D73027") +
      theme_bw(base_size = 11) +
      labs(
        title = title_txt,
        x = "GeneRatio",
        y = NULL,
        size = "Gene count",
        color = "-log10(adj.P)"
      ) +
      theme(
        plot.title = element_text(hjust = 0.5),
        strip.background = element_rect(fill = "grey95"),
        strip.text = element_text(face = "bold")
      )
    
    save_plot(p, outfile_stub, width = 13, height = 10)
  }
  
  if (any(top_terms_all$analysis_type == "GO_BP")) {
    plot_faceted_bubble(
      top_terms_all,
      "GO_BP",
      "outputs/enrichment/common_trend/summary_plots/06_GO_BP_faceted_bubble",
      "Top GO BP terms by gene set"
    )
  }
  
  if (any(top_terms_all$analysis_type == "KEGG")) {
    plot_faceted_bubble(
      top_terms_all,
      "KEGG",
      "outputs/enrichment/common_trend/summary_plots/06_KEGG_faceted_bubble",
      "Top KEGG terms by gene set"
    )
  }
  
  if (any(top_terms_all$analysis_type == "Hallmark")) {
    plot_faceted_bubble(
      top_terms_all,
      "Hallmark",
      "outputs/enrichment/common_trend/summary_plots/06_Hallmark_faceted_bubble",
      "Top Hallmark terms by gene set"
    )
  }
  
  ##########################################################
  # 17. top1 摘要
  ##########################################################
  
  top1_summary <- enrich_all %>%
    arrange(gene_set, analysis_type, p.adjust, desc(Count)) %>%
    group_by(gene_set, analysis_type) %>%
    slice_head(n = 1) %>%
    ungroup() %>%
    dplyr::select(gene_set, analysis_type, Description, p.adjust, Count, GeneRatio, geneID)
  
  write_csv(
    top1_summary,
    "outputs/enrichment/common_trend/summary_tables/06_top1_term_summary.csv"
  )
  
  plot_top1_bar <- function(df, analysis_name, outfile_stub, title_txt) {
    subdf <- df %>% filter(analysis_type == analysis_name)
    if (nrow(subdf) == 0) return(NULL)
    
    subdf <- subdf %>%
      mutate(
        Description_clean = clean_term_label(Description),
        term_label = str_wrap(Description_clean, width = 35),
        gene_set = factor(gene_set, levels = gene_sets_order)
      )
    
    p <- ggplot(subdf, aes(x = gene_set, y = -log10(p.adjust), fill = gene_set)) +
      geom_col(width = 0.7) +
      geom_text(aes(label = term_label), angle = 90, hjust = -0.05, size = 3) +
      scale_fill_manual(values = gene_set_colors, drop = FALSE) +
      theme_bw(base_size = 12) +
      labs(
        title = title_txt,
        x = NULL,
        y = "-log10(adj.P)"
      ) +
      theme(
        axis.text.x = element_text(angle = 35, hjust = 1),
        legend.position = "none",
        plot.title = element_text(hjust = 0.5)
      )
    
    save_plot(p, outfile_stub, width = 10, height = 7)
  }
  
  if (any(top1_summary$analysis_type == "GO_BP")) {
    plot_top1_bar(
      top1_summary,
      "GO_BP",
      "outputs/enrichment/common_trend/summary_plots/06_top1_GO_BP_bar",
      "Top GO BP term for each gene set"
    )
  }
  
  if (any(top1_summary$analysis_type == "KEGG")) {
    plot_top1_bar(
      top1_summary,
      "KEGG",
      "outputs/enrichment/common_trend/summary_plots/06_top1_KEGG_bar",
      "Top KEGG pathway for each gene set"
    )
  }
  
  if (any(top1_summary$analysis_type == "Hallmark")) {
    plot_top1_bar(
      top1_summary,
      "Hallmark",
      "outputs/enrichment/common_trend/summary_plots/06_top1_Hallmark_bar",
      "Top Hallmark term for each gene set"
    )
  }
}

############################################################
# 18. sessionInfo
############################################################

writeLines(
  capture.output(sessionInfo()),
  "outputs/enrichment/common_trend/tables/06_sessionInfo.txt"
)

cat("====================================\n")
cat("All done.\n")
