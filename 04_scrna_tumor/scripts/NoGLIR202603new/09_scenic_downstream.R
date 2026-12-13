rm(list = ls())
gc()
options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(Seurat)
  library(SCENIC)
  library(AUCell)
  library(RcisTarget)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(data.table)
  library(pheatmap)
  library(Matrix)
  library(clusterProfiler)
  library(org.Mm.eg.db)
})

cat("\n========== SCENIC 下游增强分析（Mouse mm10） ==========\n")

# ------------------------------------------------------------------------------
# 0. 路径与参数
# ------------------------------------------------------------------------------
out_dir <- "outputs/NoGLIR/Glioma_Subtyping/SCENIC_results_mm10"

seurat_scenic_rds <- file.path(out_dir, "07_rds", "glioma_malignant_SCENIC_mm10.rds")
scenic_step4_rds  <- file.path(out_dir, "04_auc", "scenicOptions_after_step4.rds")
regulon_auc_rds   <- file.path(out_dir, "04_auc", "regulonAUC_matrix.rds")
regulons_rds      <- file.path(out_dir, "03_regulons", "regulons_list.rds")

downstream_dir <- file.path(out_dir, "08_downstream")
sub_dirs <- c(
  "01_diff_regulons",
  "02_rss",
  "03_binarized_activity",
  "04_target_enrichment",
  "05_visualization",
  "06_key_regulons"
)
for (x in sub_dirs) {
  dir.create(file.path(downstream_dir, x), recursive = TRUE, showWarnings = FALSE)
}

time_points <- c("Wildtype", "CIN", "Treat", "Relapse")

# 关键 regulon：可按你自己的结果再补充
key_regulons_input <- c(
  "Fos", "Fosb", "Jun", "Junb", "Jund",
  "Egr1", "Egr2", "Atf3",
  "Irf1", "Irf7",
  "Stat1", "Stat2", "Stat3",
  "Sox10", "Creb3", "Rad21","Nfia","Nfib","Foxp2"
)

# 至少多少个 target 才做富集
min_targets_for_enrich <- 10

# 差异分析要比较的组
group_pairs <- list(
  c("Treat", "Wildtype"),
  c("Relapse", "Treat"),
  c("CIN", "Wildtype"),
  c("Relapse", "Wildtype")
)

# ------------------------------------------------------------------------------
# 1. 工具函数
# ------------------------------------------------------------------------------
fix_regulon_names <- function(x) {
  gsub("_", "-", x)
}

strip_regulon_suffix <- function(x) {
  x <- gsub("\\s*\\(\\+\\)", "", x)
  x <- gsub("_extended", "", x, ignore.case = TRUE)
  x <- gsub("\\s*\\([0-9]+g\\)", "", x)
  x <- trimws(x)
  x
}



is_high_conf_regulon <- function(x) {
  !grepl("extended", x, ignore.case = TRUE)
}

safe_dir <- function(x) {
  dir.create(x, recursive = TRUE, showWarnings = FALSE)
}

safe_wilcox <- function(df, group_col = "group", value_col = "AUC", g1, g2) {
  sub <- df[df[[group_col]] %in% c(g1, g2), , drop = FALSE]
  sub[[group_col]] <- droplevels(factor(sub[[group_col]], levels = c(g1, g2)))
  
  # 强制转成数值向量
  x1 <- as.numeric(sub[sub[[group_col]] == g1, value_col, drop = TRUE])
  x2 <- as.numeric(sub[sub[[group_col]] == g2, value_col, drop = TRUE])
  
  # 去掉 NA
  x1 <- x1[!is.na(x1)]
  x2 <- x2[!is.na(x2)]
  
  if (length(unique(c(x1, x2))) <= 1) {
    return(list(
      p.value = 1,
      mean1 = mean(x1, na.rm = TRUE),
      mean2 = mean(x2, na.rm = TRUE),
      delta = mean(x1, na.rm = TRUE) - mean(x2, na.rm = TRUE),
      median1 = median(x1, na.rm = TRUE),
      median2 = median(x2, na.rm = TRUE)
    ))
  }
  
  wt <- tryCatch(
    wilcox.test(x1, x2),
    error = function(e) NULL
  )
  
  list(
    p.value = ifelse(is.null(wt), 1, wt$p.value),
    mean1 = mean(x1, na.rm = TRUE),
    mean2 = mean(x2, na.rm = TRUE),
    delta = mean(x1, na.rm = TRUE) - mean(x2, na.rm = TRUE),
    median1 = median(x1, na.rm = TRUE),
    median2 = median(x2, na.rm = TRUE)
  )
}
  
 

calc_rss_simple <- function(auc_mat, labels) {
  labels <- as.character(labels)
  groups <- unique(labels)
  auc_scaled <- t(scale(t(auc_mat)))
  auc_scaled[is.na(auc_scaled)] <- 0
  
  rss_mat <- sapply(groups, function(g) {
    idx_in <- which(labels == g)
    idx_out <- which(labels != g)
    
    in_score <- rowMeans(auc_scaled[, idx_in, drop = FALSE], na.rm = TRUE)
    out_score <- rowMeans(auc_scaled[, idx_out, drop = FALSE], na.rm = TRUE)
    
    in_score - out_score
  })
  
  rss_mat <- as.matrix(rss_mat)
  rownames(rss_mat) <- rownames(auc_mat)
  colnames(rss_mat) <- groups
  rss_mat
}

plot_top_rss_heatmap <- function(rss_mat, top_n = 5, title = "", outfile = NULL) {
  top_regs <- unique(unlist(apply(rss_mat, 2, function(x) {
    names(sort(x, decreasing = TRUE))[1:min(top_n, length(x))]
  })))
  
  mat <- rss_mat[top_regs, , drop = FALSE]
  
  if (!is.null(outfile)) {
    pdf(outfile, width = 8, height = max(6, 0.25 * nrow(mat)))
  }
  pheatmap(
    mat,
    scale = "row",
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    main = title
  )
  if (!is.null(outfile)) dev.off()
}

get_regulon_binary_matrix <- function(scenicOptions) {
  # 尝试不同名字，兼容不同版本 SCENIC
  possible_names <- c(
    "aucell_binaryRegulonActivity",
    "aucell_binary_nonDupl",
    "aucell_binary_full",
    "binaryRegulonActivity"
  )
  
  for (nm in possible_names) {
    obj <- tryCatch(loadInt(scenicOptions, nm), error = function(e) NULL)
    if (!is.null(obj)) {
      if (is.matrix(obj)) return(obj)
      if (is.data.frame(obj)) return(as.matrix(obj))
      if (inherits(obj, "dgCMatrix")) return(as.matrix(obj))
    }
  }
  return(NULL)
}

do_one_enrichGO <- function(genes, universe = NULL, ont = "BP") {
  if (length(genes) < min_targets_for_enrich) return(NULL)
  
  eg <- AnnotationDbi::select(
    org.Mm.eg.db,
    keys = unique(genes),
    keytype = "SYMBOL",
    columns = c("ENTREZID", "SYMBOL")
  )
  eg <- eg[!is.na(eg$ENTREZID), ]
  gene_ids <- unique(eg$ENTREZID)
  
  if (length(gene_ids) < min_targets_for_enrich) return(NULL)
  
  universe_ids <- NULL
  if (!is.null(universe)) {
    bg <- AnnotationDbi::select(
      org.Mm.eg.db,
      keys = unique(universe),
      keytype = "SYMBOL",
      columns = c("ENTREZID", "SYMBOL")
    )
    bg <- bg[!is.na(bg$ENTREZID), ]
    universe_ids <- unique(bg$ENTREZID)
  }
  
  enrichGO(
    gene = gene_ids,
    universe = universe_ids,
    OrgDb = org.Mm.eg.db,
    keyType = "ENTREZID",
    ont = ont,
    pAdjustMethod = "BH",
    readable = TRUE
  )
}

save_enrich_outputs <- function(ego, prefix, outdir) {
  if (is.null(ego) || nrow(as.data.frame(ego)) == 0) return(invisible(NULL))
  
  tb <- as.data.frame(ego)
  write.csv(tb, file.path(outdir, paste0(prefix, "_GO.csv")), row.names = FALSE)
  
  pdf(file.path(outdir, paste0(prefix, "_GO_dotplot.pdf")), width = 10, height = 6)
  print(dotplot(ego, showCategory = min(15, nrow(tb))) + ggtitle(prefix))
  dev.off()
}

# ------------------------------------------------------------------------------
# 2. 读取对象
# ------------------------------------------------------------------------------
cat("1. 读取 SCENIC 结果对象...\n")

if (!file.exists(seurat_scenic_rds)) stop("缺少文件: ", seurat_scenic_rds)
if (!file.exists(scenic_step4_rds)) stop("缺少文件: ", scenic_step4_rds)
if (!file.exists(regulon_auc_rds)) stop("缺少文件: ", regulon_auc_rds)
if (!file.exists(regulons_rds)) stop("缺少文件: ", regulons_rds)

seurat_malignant_auc <- readRDS(seurat_scenic_rds)
scenicOptions <- readRDS(scenic_step4_rds)
regulonAUC_mat <- readRDS(regulon_auc_rds)
regulons <- readRDS(regulons_rds)

DefaultAssay(seurat_malignant_auc) <- "SCENIC"

seurat_malignant_auc$group <- factor(as.character(seurat_malignant_auc$group), levels = time_points)
seurat_malignant_auc$seurat_clusters <- as.character(seurat_malignant_auc$seurat_clusters)

cat("  细胞数:", ncol(seurat_malignant_auc), "\n")
cat("  regulon数:", nrow(regulonAUC_mat), "\n
")

# 只保留高置信 regulon
high_conf_regs <- rownames(regulonAUC_mat)[is_high_conf_regulon(rownames(regulonAUC_mat))]
regulonAUC_hc <- regulonAUC_mat[high_conf_regs, , drop = FALSE]

# metadata
meta_df <- seurat_malignant_auc@meta.data
meta_df$cell_id <- rownames(meta_df)

# AUC长表
auc_long <- as.data.frame(t(regulonAUC_hc))
auc_long$cell_id <- rownames(auc_long)
auc_long <- auc_long %>%
  left_join(meta_df %>% dplyr::select(cell_id, group, seurat_clusters), by = "cell_id") %>%
  pivot_longer(cols = all_of(high_conf_regs), names_to = "regulon", values_to = "AUC")

write.csv(
  auc_long,
  file.path(downstream_dir, "01_diff_regulons", "regulonAUC_long_highconf.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------------------
# 3. group 间差异 regulon 分析
# ------------------------------------------------------------------------------
cat("2. group 间差异 regulon 分析...\n")

diff_dir <- file.path(downstream_dir, "01_diff_regulons")
safe_dir(diff_dir)

for (pair in group_pairs) {
  g1 <- pair[1]
  g2 <- pair[2]
  cat("  比较:", g1, "vs", g2, "\n")
  
  res_list <- lapply(high_conf_regs, function(reg) {
    df_sub <- auc_long[auc_long$regulon == reg, , drop = FALSE]
    st <- safe_wilcox(df_sub, group_col = "group", value_col = "AUC", g1 = g1, g2 = g2)
    data.frame(
      regulon = reg,
      group1 = g1,
      group2 = g2,
      mean_group1 = st$mean1,
      mean_group2 = st$mean2,
      median_group1 = st$median1,
      median_group2 = st$median2,
      delta_mean = st$delta,
      p_value = st$p.value,
      stringsAsFactors = FALSE
    )
  })
  
  res_df <- bind_rows(res_list)
  res_df$adj_p_value <- p.adjust(res_df$p_value, method = "BH")
  res_df$tf <- strip_regulon_suffix(res_df$regulon)
  res_df <- res_df[order(res_df$adj_p_value, -abs(res_df$delta_mean)), ]
  
  out_csv <- file.path(diff_dir, paste0("diff_regulons_", g1, "_vs_", g2, ".csv"))
  write.csv(res_df, out_csv, row.names = FALSE)
  
  # volcano
  volcano_df <- res_df
  volcano_df$signif <- with(volcano_df, ifelse(adj_p_value < 0.05 & abs(delta_mean) > 0.01, "sig", "ns"))
  volcano_df$label <- ifelse(volcano_df$adj_p_value < 0.01 & rank(-abs(volcano_df$delta_mean)) <= 20, volcano_df$tf, "")
  
  p <- ggplot(volcano_df, aes(x = delta_mean, y = -log10(adj_p_value + 1e-300))) +
    geom_point(aes(color = signif), alpha = 0.8, size = 1.8) +
    scale_color_manual(values = c("sig" = "#D73027", "ns" = "grey70")) +
    geom_vline(xintercept = 0, linetype = 2, color = "black") +
    theme_bw(base_size = 12) +
    labs(
      title = paste0("Differential regulon activity: ", g1, " vs ", g2),
      x = "Delta mean AUC",
      y = "-log10 adjusted P"
    )
  
  ggsave(
    file.path(diff_dir, paste0("volcano_", g1, "_vs_", g2, ".pdf")),
    p, width = 7, height = 5
  )
  
  # top up/down heatmap/table
  top_up <- res_df %>%
    filter(adj_p_value < 0.05) %>%
    arrange(desc(delta_mean)) %>%
    head(15)
  
  top_down <- res_df %>%
    filter(adj_p_value < 0.05) %>%
    arrange(delta_mean) %>%
    head(15)
  
  top_combined <- unique(c(top_up$regulon, top_down$regulon))
  
  if (length(top_combined) > 1) {
    avg_pair <- auc_long %>%
      filter(group %in% c(g1, g2), regulon %in% top_combined) %>%
      group_by(regulon, group) %>%
      summarise(mean_auc = mean(AUC, na.rm = TRUE), .groups = "drop") %>%
      pivot_wider(names_from = group, values_from = mean_auc)
    
    avg_mat <- as.matrix(avg_pair[, c(g1, g2), drop = FALSE])
    rownames(avg_mat) <- avg_pair$regulon
    
    pdf(file.path(diff_dir, paste0("heatmap_top_diff_", g1, "_vs_", g2, ".pdf")), width = 6, height = 8)
    pheatmap(avg_mat, scale = "row", cluster_rows = TRUE, cluster_cols = FALSE,
             main = paste0("Top differential regulons: ", g1, " vs ", g2))
    dev.off()
  }
}

# ------------------------------------------------------------------------------
# 4. RSS 特异性分析
# ------------------------------------------------------------------------------
cat("3. RSS 特异性分析...\n")

rss_dir <- file.path(downstream_dir, "02_rss")
safe_dir(rss_dir)

rss_group <- calc_rss_simple(regulonAUC_hc, seurat_malignant_auc$group)

rss_cluster <- calc_rss_simple(regulonAUC_hc, seurat_malignant_auc$seurat_clusters)

write.csv(rss_group, file.path(rss_dir, "RSS_by_group.csv"))
write.csv(rss_cluster, file.path(rss_dir, "RSS_by_cluster.csv"))

plot_top_rss_heatmap(
  rss_group,
  top_n = 8,
  title = "Top RSS regulons by group",
  outfile = file.path(rss_dir, "RSS_heatmap_by_group.pdf")
)

plot_top_rss_heatmap(
  rss_cluster,
  top_n = 5,
  title = "Top RSS regulons by cluster",
  outfile = file.path(rss_dir, "RSS_heatmap_by_cluster.pdf")
)

# 导出每个 group / cluster 的 top RSS regulons
rss_group_top <- bind_rows(lapply(colnames(rss_group), function(g) {
  x <- sort(rss_group[, g], decreasing = TRUE)
  data.frame(
    category = g,
    regulon = names(x),
    RSS = as.numeric(x),
    rank = seq_along(x),
    type = "group"
  )
}))
rss_cluster_top <- bind_rows(lapply(colnames(rss_cluster), function(g) {
  x <- sort(rss_cluster[, g], decreasing = TRUE)
  data.frame(
    category = g,
    regulon = names(x),
    RSS = as.numeric(x),
    rank = seq_along(x),
    type = "cluster"
  )
}))

write.csv(rss_group_top, file.path(rss_dir, "RSS_ranking_by_group.csv"), row.names = FALSE)
write.csv(rss_cluster_top, file.path(rss_dir, "RSS_ranking_by_cluster.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 5. 二值化活跃比例分析
# ------------------------------------------------------------------------------
cat("4. 二值化活跃比例分析...\n")

bin_dir <- file.path(downstream_dir, "03_binarized_activity")
safe_dir(bin_dir)

binary_mat <- get_regulon_binary_matrix(scenicOptions)

if (is.null(binary_mat)) {
  warning("未能从 scenicOptions 中读取二值化矩阵，跳过二值化活跃比例分析。")
} else {
  binary_mat <- binary_mat[rownames(binary_mat) %in% high_conf_regs, , drop = FALSE]
  
  common_cells <- intersect(colnames(binary_mat), rownames(meta_df))
  binary_mat <- binary_mat[, common_cells, drop = FALSE]
  meta_bin <- meta_df[common_cells, , drop = FALSE]
  
  # 确保行为 regulon，列为 cell
  if (nrow(binary_mat) < ncol(binary_mat)) {
    # 大多数情况已是 regulon x cell，这里不处理
  }
  
  # by group
  active_frac_group <- sapply(time_points[time_points %in% meta_bin$group], function(g) {
    idx <- rownames(meta_bin)[meta_bin$group == g]
    rowMeans(binary_mat[, idx, drop = FALSE] > 0, na.rm = TRUE)
  })
  active_frac_group <- as.matrix(active_frac_group)
  write.csv(active_frac_group, file.path(bin_dir, "active_fraction_by_group.csv"))
  
  # by cluster
  clusters_use <- sort(unique(meta_bin$seurat_clusters))
  active_frac_cluster <- sapply(clusters_use, function(cl) {
    idx <- rownames(meta_bin)[meta_bin$seurat_clusters == cl]
    rowMeans(binary_mat[, idx, drop = FALSE] > 0, na.rm = TRUE)
  })
  active_frac_cluster <- as.matrix(active_frac_cluster)
  write.csv(active_frac_cluster, file.path(bin_dir, "active_fraction_by_cluster.csv"))
  
  # 热图
  top_bin_regs <- unique(unlist(apply(active_frac_group, 2, function(x) {
    names(sort(x, decreasing = TRUE))[1:min(10, length(x))]
  })))
  
  if (length(top_bin_regs) > 1) {
    pdf(file.path(bin_dir, "active_fraction_heatmap_by_group.pdf"), width = 8, height = 8)
    pheatmap(
      active_frac_group[top_bin_regs, , drop = FALSE],
      scale = "row",
      cluster_rows = TRUE,
      cluster_cols = FALSE,
      main = "Active regulon fraction by group"
    )
    dev.off()
  }
  
  # pairwise Fisher for group comparisons
  fisher_all <- list()
  for (pair in group_pairs) {
    g1 <- pair[1]
    g2 <- pair[2]
    cells1 <- rownames(meta_bin)[meta_bin$group == g1]
    cells2 <- rownames(meta_bin)[meta_bin$group == g2]
    
    if (length(cells1) == 0 || length(cells2) == 0) next
    
    res_list <- lapply(rownames(binary_mat), function(reg) {
      a1 <- sum(binary_mat[reg, cells1] > 0, na.rm = TRUE)
      i1 <- length(cells1) - a1
      a2 <- sum(binary_mat[reg, cells2] > 0, na.rm = TRUE)
      i2 <- length(cells2) - a2
      
      mat2 <- matrix(c(a1, i1, a2, i2), nrow = 2, byrow = TRUE)
      ft <- tryCatch(fisher.test(mat2), error = function(e) NULL)
      
      data.frame(
        regulon = reg,
        group1 = g1,
        group2 = g2,
        active_n_group1 = a1,
        active_n_group2 = a2,
        active_frac_group1 = a1 / length(cells1),
        active_frac_group2 = a2 / length(cells2),
        delta_active_frac = a1 / length(cells1) - a2 / length(cells2),
        p_value = ifelse(is.null(ft), 1, ft$p.value),
        odds_ratio = ifelse(is.null(ft), NA, unname(ft$estimate))
      )
    })
    
    res_df <- bind_rows(res_list)
    res_df$adj_p_value <- p.adjust(res_df$p_value, method = "BH")
    res_df$tf <- strip_regulon_suffix(res_df$regulon)
    res_df <- res_df[order(res_df$adj_p_value, -abs(res_df$delta_active_frac)), ]
    
    write.csv(
      res_df,
      file.path(bin_dir, paste0("binary_activity_fisher_", g1, "_vs_", g2, ".csv")),
      row.names = FALSE
    )
    
    fisher_all[[paste0(g1, "_vs_", g2)]] <- res_df
  }
}

# ------------------------------------------------------------------------------
# 6. 关键 regulon 的 target enrichment
# ------------------------------------------------------------------------------
cat("5. 关键 regulon target enrichment...\n")

enrich_dir <- file.path(downstream_dir, "04_target_enrichment")
safe_dir(enrich_dir)

# universe：所有 regulon target 合并，或者过滤基因
all_regulon_targets <- unique(unlist(regulons))
all_regulon_targets <- all_regulon_targets[!is.na(all_regulon_targets)]

# 匹配现有 regulon 名称
regulon_names_all <- names(regulons)
regulon_names_hc <- regulon_names_all[is_high_conf_regulon(regulon_names_all)]

# 根据输入关键 TF，匹配真实 regulon 名
match_key_regulons <- function(keys, regs) {
  out <- c()
  tf_names <- strip_regulon_suffix(regs)
  for (k in keys) {
    idx <- which(tf_names == k)
    if (length(idx) > 0) out <- c(out, regs[idx[1]])
  }
  unique(out)
}

key_regulons_real <- match_key_regulons(key_regulons_input, regulon_names_hc)

write.table(
  key_regulons_real,
  file = file.path(downstream_dir, "06_key_regulons", "key_regulons_matched.txt"),
  row.names = FALSE, col.names = FALSE, quote = FALSE
)

regulon_target_summary <- data.frame()

for (reg in key_regulons_real) {
  targets <- unique(regulons[[reg]])
  targets <- targets[!is.na(targets)]
  
  tf_name <- strip_regulon_suffix(reg)
  prefix <- gsub("[^A-Za-z0-9_\\-]", "_", tf_name)
  
  write.table(
    targets,
    file = file.path(enrich_dir, paste0(prefix, "_targets.txt")),
    row.names = FALSE, col.names = FALSE, quote = FALSE
  )
  
  regulon_target_summary <- rbind(
    regulon_target_summary,
    data.frame(regulon = reg, tf = tf_name, n_targets = length(targets))
  )
  
  ego_bp <- tryCatch(
    do_one_enrichGO(targets, universe = all_regulon_targets, ont = "BP"),
    error = function(e) NULL
  )
  save_enrich_outputs(ego_bp, paste0(prefix, "_BP"), enrich_dir)
  
  ego_mf <- tryCatch(
    do_one_enrichGO(targets, universe = all_regulon_targets, ont = "MF"),
    error = function(e) NULL
  )
  save_enrich_outputs(ego_mf, paste0(prefix, "_MF"), enrich_dir)
}

write.csv(regulon_target_summary, file.path(enrich_dir, "key_regulon_target_summary.csv"), row.names = FALSE)

# target overlap
if (length(key_regulons_real) >= 2) {
  overlap_mat <- matrix(0, nrow = length(key_regulons_real), ncol = length(key_regulons_real))
  rownames(overlap_mat) <- key_regulons_real
  colnames(overlap_mat) <- key_regulons_real
  
  for (i in seq_along(key_regulons_real)) {
    for (j in seq_along(key_regulons_real)) {
      gi <- unique(regulons[[key_regulons_real[i]]])
      gj <- unique(regulons[[key_regulons_real[j]]])
      overlap_mat[i, j] <- length(intersect(gi, gj))
    }
  }
  
  write.csv(overlap_mat, file.path(enrich_dir, "key_regulon_target_overlap.csv"))
  
  pdf(file.path(enrich_dir, "key_regulon_target_overlap_heatmap.pdf"), width = 8, height = 7)
  pheatmap(overlap_mat, cluster_rows = TRUE, cluster_cols = TRUE,
           main = "Target overlap among key regulons")
  dev.off()
}

# ------------------------------------------------------------------------------
# 7. 关键 regulon 的 UMAP / violin 可视化
# ------------------------------------------------------------------------------
cat("6. 关键 regulon 的 UMAP / violin 可视化...\n")

vis_dir <- file.path(downstream_dir, "05_visualization")
safe_dir(vis_dir)

# 确保回到 SCENIC assay
DefaultAssay(seurat_malignant_auc) <- "SCENIC"

# 如果没有 UMAP，这里提示
has_umap <- "umap" %in% names(seurat_malignant_auc@reductions)

# 取存在于 SCENIC assay 的关键 regulon
key_regulons_plot <- intersect(key_regulons_real, rownames(seurat_malignant_auc[["SCENIC"]]))

write.table(
  key_regulons_plot,
  file = file.path(vis_dir, "key_regulons_for_plotting.txt"),
  row.names = FALSE, col.names = FALSE, quote = FALSE
)

for (reg in key_regulons_plot) {
  reg_safe <- gsub("[^A-Za-z0-9_\\-]", "_", reg)
  
  # violin by group
  p1 <- VlnPlot(
    seurat_malignant_auc,
    features = reg,
    group.by = "group",
    pt.size = 0,
    assay = "SCENIC"
  ) + ggtitle(paste0(reg, " regulon activity by group")) +
    theme_bw(base_size = 12)
  
  ggsave(
    file.path(vis_dir, paste0("VlnPlot_group_", reg_safe, ".pdf")),
    p1, width = 7, height = 5
  )
  
  # violin by cluster
  p2 <- VlnPlot(
    seurat_malignant_auc,
    features = reg,
    group.by = "seurat_clusters",
    pt.size = 0,
    assay = "SCENIC"
  ) + ggtitle(paste0(reg, " regulon activity by cluster")) +
    theme_bw(base_size = 12)
  
  ggsave(
    file.path(vis_dir, paste0("VlnPlot_cluster_", reg_safe, ".pdf")),
    p2, width = 8, height = 5
  )
  
  # FeaturePlot on UMAP
  if (has_umap) {
    p3 <- FeaturePlot(
      seurat_malignant_auc,
      features = reg,
      reduction = "umap",
      cols = c("lightgrey", "red"),
      order = TRUE,
      min.cutoff = "q05",
      max.cutoff = "q95"
    ) + ggtitle(paste0(reg, " regulon activity"))
    
    ggsave(
      file.path(vis_dir, paste0("FeaturePlot_UMAP_", reg_safe, ".pdf")),
      p3, width = 6, height = 5
    )
  }
}

# DotPlot 汇总
if (length(key_regulons_plot) > 0) {
  p_dot_group <- DotPlot(
    seurat_malignant_auc,
    features = key_regulons_plot,
    group.by = "group",
    assay = "SCENIC"
  ) + RotatedAxis() + ggtitle("Key regulon activity by group")
  
  ggsave(
    file.path(vis_dir, "DotPlot_key_regulons_by_group.pdf"),
    p_dot_group, width = max(8, 0.35 * length(key_regulons_plot)), height = 4.5
  )
  
  p_dot_cluster <- DotPlot(
    seurat_malignant_auc,
    features = key_regulons_plot,
    group.by = "seurat_clusters",
    assay = "SCENIC"
  ) + RotatedAxis() + ggtitle("Key regulon activity by cluster")
  
  ggsave(
    file.path(vis_dir, "DotPlot_key_regulons_by_cluster.pdf"),
    p_dot_cluster, width = max(8, 0.35 * length(key_regulons_plot)), height = 5
  )
}

# ------------------------------------------------------------------------------
# 8. 导出每个 group 的 top regulons
# ------------------------------------------------------------------------------
cat("7. 导出每个 group 的 top regulons...\n")

avg_group <- AverageExpression(
  seurat_malignant_auc,
  assays = "SCENIC",
  group.by = "group",
  layer = "data"
)[["SCENIC"]]

avg_group <- avg_group[rownames(avg_group) %in% high_conf_regs, , drop = FALSE]

top_group_regs <- bind_rows(lapply(colnames(avg_group), function(g) {
  x <- sort(avg_group[, g], decreasing = TRUE)
  data.frame(
    group = g,
    regulon = names(x),
    mean_auc = as.numeric(x),
    rank = seq_along(x)
  )
}))

write.csv(top_group_regs, file.path(downstream_dir, "06_key_regulons", "top_regulons_by_group.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 9. 生成简要总结
# ------------------------------------------------------------------------------
cat("8. 生成总结...\n")

sink(file.path(downstream_dir, "SCENIC_downstream_summary.txt"))

cat("SCENIC downstream enhanced analysis summary
")
cat("Time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n
")

cat("[1] Input files
")
cat("Seurat+SCENIC object:", seurat_scenic_rds, "\n")
cat("scenicOptions step4:", scenic_step4_rds, "\n")
cat("regulonAUC:", regulon_auc_rds, "\n")
cat("regulons list:", regulons_rds, "\n
")

cat("[2] Basic stats
")
cat("Cells:", ncol(seurat_malignant_auc), "\n")
cat("All regulons:", nrow(regulonAUC_mat), "\n")
cat("High-confidence regulons:", length(high_conf_regs), "\n
")

cat("[3] Key regulons matched
")
print(key_regulons_real)
cat("\n")

cat("[4] Group counts
")
print(table(seurat_malignant_auc$group, useNA = "ifany"))
cat("\n")

cat("[5] Output folders
")
for (x in sub_dirs) cat(" - ", file.path(downstream_dir, x), "\n", sep = "")

sink()

cat("\n========== 下游增强分析完成 ==========\n")
cat("结果目录:", downstream_dir, "\n")

