############################
## Mouse glioma CellChat
## refactored version
## 1) compute CellChat
## 2) plot selected figures
## fixed color mapping for each grouping
############################

rm(list = ls())
gc()

## =========================
## 0. Load packages
## =========================
library(Seurat)
library(CellChat)
library(patchwork)
library(ggplot2)
library(future)
library(circlize)

plan(sequential)

## =========================
## 1. User settings
## =========================
seurat_rds <- "outputs/NoGLIR/rds/seurat_harmony_NoGLIR_annotated_manual_new.rds"
base_out_dir <- "outputs/NoGLIR/NewAnno_Cellchat_mouse_full_colored"

assay_use <- "RNA"

## metadata列名
sample_col   <- "sample"
group_col    <- "group"
celltype_col <- "cell_type"
cluster_col  <- "seurat_clusters"

species_use <- "mouse"

## 过滤设置
remove_small_groups <- TRUE
min_group_size <- 50
min_cells_filter <- 10

## pathway绘图个数
top_n_pathways_plot <- 8

## 是否实际出图
do_plot_celltype   <- TRUE
do_plot_cluster    <- TRUE
do_plot_ct_cluster <- TRUE

## =========================
## 2. Fixed color settings
## =========================


sample_colors <- c(
  "GL_1"     = "#1F77B4",
  "GL_2"     = "#AEC7E8",
  "GL_3"     = "#2CA02C",
  "GL_4"     = "#98DF8A",
  "AZ_1"     = "#FF7F0E",
  "AZ_2"     = "#FFBB78",
  "AZ_3"     = "#D62728",
  "AZIR_1"   = "#9467BD",
  "AZIR_2"   = "#C5B0D5",
  "AZIR_3"   = "#8C564B",
  "AZIR_4"   = "#C49C94",
  "AZIRre_1" = "#E377C2",
  "AZIRre_2" = "#F7B6D2",
  "AZIRre_3" = "#7F7F7F"
)

group_colors <- c(
  "Wildtype" = "#3C5488",
  "CIN"      = "#E64B35",
  "Treat"    = "#00A087",
  "Relapse"  = "#F39B7F"
)
celltype_colors <- c(
  "Malignant_Cells"         = "#D73027",
  "Microglia_Macrophages"   = "#FDBF6F",
  "Endothelial_Cells"       = "#33A02C",
  "Pericytes"               = "#B2DF8A",
  "NKT_cells"               = "#1F78B4",
  "proliferative_NKT_cells" = "#6A3D9A",
  "T_cells"                 = "#A6CEE3",
  "NK_cells"                = "#984EA3",
  "B_cells"                 = "#FB9A99",
  "Neutrophils"             = "#F4A6C1",
  "Dendritic_cells"         = "#CAB2D6",
  "Astrocytes"              = "#FF7F00",
  "Radial_Glia_Cells"       = "#8DA0CB",
  "Ribo_high_state"         = "#FFD92F"
)


cluster_colors <- c(
  "0"  = "#F46D6B",  # Malignant_Cells_0
  "1"  = "#FEE08B",  # Microglia_Macrophages_1
  "2"  = "#FDC97A",  # Microglia_Macrophages_2
  "3"  = "#E34A42",  # Malignant_Cells_3
  "4"  = "#7BC87C",  # Endothelial_Cells_4
  "5"  = "#1F78B4",  # NKT_cells_5
  "6"  = "#FDBF6F",  # Microglia_Macrophages_6
  "7"  = "#D73027",  # Malignant_Cells_7
  "8"  = "#FFD92F",  # Ribo_high_state_8
  "9"  = "#F4A259",  # Microglia_Macrophages_9
  "10" = "#A6CEE3",  # T_cells_10
  "11" = "#984EA3",  # NK_cells_11
  "12" = "#CAB2D6",  # Dendritic_cells_12
  "13" = "#E08214",  # Microglia_Macrophages_13
  "14" = "#33A02C",  # Endothelial_Cells_14
  "15" = "#B2DF8A",  # Pericytes_15
  "16" = "#8DA0CB",  # Radial_Glia_Cells_16
  "17" = "#FB9A99",  # B_cells_17
  "18" = "#6A3D9A",  # proliferative_NKT_cells_18
  "19" = "#F4A6C1",  # Neutrophils_19
  "20" = "#FDAE61",  # Astrocytes_20
  "21" = "#E66101",  # Astrocytes_21
  "22" = "#B71C1C",  # Malignant_Cells_22
  "23" = "#1B7837",  # Endothelial_Cells_23
  "24" = "#8E1515",  # Malignant_Cells_24
  "25" = "#B35806"   # Microglia_Macrophages_25
)
cluster_colorsC <- c(
  "C0"  = "#F46D6B",  # Malignant_Cells_0
  "C1"  = "#FEE08B",  # Microglia_Macrophages_1
  "C2"  = "#FDC97A",  # Microglia_Macrophages_2
  "C3"  = "#E34A42",  # Malignant_Cells_3
  "C4"  = "#7BC87C",  # Endothelial_Cells_4
  "C5"  = "#1F78B4",  # NKT_cells_5
  "C6"  = "#FDBF6F",  # Microglia_Macrophages_6
  "C7"  = "#D73027",  # Malignant_Cells_7
  "C8"  = "#FFD92F",  # Ribo_high_state_8
  "C9"  = "#F4A259",  # Microglia_Macrophages_9
  "C10" = "#A6CEE3",  # T_cells_10
  "C11" = "#984EA3",  # NK_cells_11
  "C12" = "#CAB2D6",  # Dendritic_cells_12
  "C13" = "#E08214",  # Microglia_Macrophages_13
  "C14" = "#33A02C",  # Endothelial_Cells_14
  "C15" = "#B2DF8A",  # Pericytes_15
  "C16" = "#8DA0CB",  # Radial_Glia_Cells_16
  "C17" = "#FB9A99",  # B_cells_17
  "C18" = "#6A3D9A",  # proliferative_NKT_cells_18
  "C19" = "#F4A6C1",  # Neutrophils_19
  "C20" = "#FDAE61",  # Malignant_Cells_20
  "C21" = "#E66101",  # Astrocytes_21
  "C22" = "#B71C1C",  # Malignant_Cells_22
  "C23" = "#1B7837",  # Endothelial_Cells_23
  "C24" = "#8E1515",  # Malignant_Cells_24
  "C25" = "#B35806"   # Microglia_Macrophages_25
)
ct_cluster_colors_fixed <- c(
  "Malignant_Cells_0"             = "#F46D6B",
  "Microglia_Macrophages_1"       = "#FEE08B",
  "Microglia_Macrophages_2"       = "#FDC97A",
  "Malignant_Cells_3"             = "#E34A42",
  "Endothelial_Cells_4"           = "#7BC87C",
  "NKT_cells_5"                   = "#1F78B4",
  "Microglia_Macrophages_6"       = "#FDBF6F",
  "Malignant_Cells_7"             = "#D73027",
  "Ribo_high_state_8"             = "#FFD92F",
  "Microglia_Macrophages_9"       = "#F4A259",
  "T_cells_10"                    = "#A6CEE3",
  "NK_cells_11"                   = "#984EA3",
  "Dendritic_cells_12"            = "#CAB2D6",
  "Microglia_Macrophages_13"      = "#E08214",
  "Endothelial_Cells_14"          = "#33A02C",
  "Pericytes_15"                  = "#B2DF8A",
  "Radial_Glia_Cells_16"          = "#8DA0CB",
  "B_cells_17"                    = "#FB9A99",
  "proliferative_NKT_cells_18"    = "#6A3D9A",
  "Neutrophils_19"                = "#F4A6C1",
  "Malignant_Cells_20"            = "#FDAE61",
  "Astrocytes_21"                 = "#E66101",
  "Malignant_Cells_22"            = "#B71C1C",
  "Endothelial_Cells_23"          = "#1B7837",
  "Malignant_Cells_24"            = "#8E1515",
  "Microglia_Macrophages_25"      = "#B35806"
)



fallback_palette <- c(
  "#1F77B4", "#FF7F0E", "#2CA02C", "#D62728", "#9467BD",
  "#8C564B", "#E377C2", "#7F7F7F", "#BCBD22", "#17BECF",
  "#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3", "#A6D854",
  "#FFD92F", "#E5C494", "#B3B3B3"
)

## =========================
## 3. Helper functions
## =========================

safe_pdf_plot <- function(file, plot_fun, width = 10, height = 8) {
  tryCatch({
    pdf(file, width = width, height = height)
    plot_fun()
    dev.off()
    message("Saved: ", file)
  }, error = function(e) {
    if (!is.null(dev.list())) dev.off()
    message("Plot failed: ", file, " | ", e$message)
  })
}

fill_missing_colors <- function(groups, base_map, palette_use = fallback_palette) {
  groups <- unique(as.character(groups))
  base_map <- base_map[!is.na(names(base_map))]
  
  miss <- setdiff(groups, names(base_map))
  if (length(miss) > 0) {
    extra_cols <- grDevices::colorRampPalette(palette_use)(length(miss))
    names(extra_cols) <- miss
    base_map <- c(base_map, extra_cols)
  }
  base_map[groups]
}

adjust_color <- function(color, factor = 1) {
  rgb_mat <- grDevices::col2rgb(color) / 255
  hsv_col <- grDevices::rgb2hsv(rgb_mat[1], rgb_mat[2], rgb_mat[3])
  h <- hsv_col[1]
  s <- hsv_col[2]
  v <- hsv_col[3]
  v_new <- max(min(v * factor, 1), 0)
  grDevices::hsv(h = h, s = s, v = v_new)
}

make_ct_cluster_colors <- function(groups, celltype_colors) {
  groups <- unique(as.character(groups))
  
  split_info <- do.call(rbind, strsplit(groups, "_(?=[^_]+$)", perl = TRUE))
  df <- data.frame(
    group = groups,
    cell_type = split_info[, 1],
    cluster = split_info[, 2],
    stringsAsFactors = FALSE
  )
  
  ct_order <- c(
    intersect(names(celltype_colors), unique(df$cell_type)),
    setdiff(unique(df$cell_type), names(celltype_colors))
  )
  df$cell_type <- factor(df$cell_type, levels = ct_order)
  
  df$cluster_num <- suppressWarnings(as.numeric(df$cluster))
  df <- df[order(df$cell_type, is.na(df$cluster_num), df$cluster_num, df$cluster), , drop = FALSE]
  
  ct_unique <- unique(as.character(df$cell_type))
  ct_color_map <- fill_missing_colors(ct_unique, celltype_colors)
  
  color_map <- c()
  for (ct in ct_unique) {
    sub_df <- df[df$cell_type == ct, , drop = FALSE]
    n <- nrow(sub_df)
    base_col <- ct_color_map[ct]
    
    if (n == 1) {
      cols <- base_col
    } else {
      factors <- seq(0.70, 1.15, length.out = n)
      cols <- sapply(factors, function(f) adjust_color(base_col, f))
    }
    names(cols) <- sub_df$group
    color_map <- c(color_map, cols)
  }
  
  color_map
}

get_group_color_info <- function(groups, mode = c( "celltype", "cluster", "ct_cluster"),
                                 use_fixed_ct_cluster = TRUE) {
  mode <- match.arg(mode)
  groups <- unique(as.character(groups))
  
  if (mode == "sample") {
    order_use <- c(intersect(names(sample_colors), groups), setdiff(groups, names(sample_colors)))
    colors <- fill_missing_colors(order_use, sample_colors)
    return(list(colors = colors, order = order_use))
  }
  
  if (mode == "group") {
    order_use <- c(intersect(names(group_colors), groups), setdiff(groups, names(group_colors)))
    colors <- fill_missing_colors(order_use, group_colors)
    return(list(colors = colors, order = order_use))
  }
  
  if (mode == "celltype") {
    order_use <- c(intersect(names(celltype_colors), groups), setdiff(groups, names(celltype_colors)))
    colors <- fill_missing_colors(order_use, celltype_colors)
    return(list(colors = colors, order = order_use))
  }
  
  if (mode == "cluster") {
    order_use <- c(intersect(names(cluster_colors), groups), setdiff(groups, names(cluster_colors)))
    colors <- fill_missing_colors(order_use, cluster_colors)
    return(list(colors = colors, order = order_use))
  }
  
  if (mode == "ct_cluster") {
    if (use_fixed_ct_cluster) {
      order_use <- c(intersect(names(ct_cluster_colors_fixed), groups), setdiff(groups, names(ct_cluster_colors_fixed)))
      colors <- fill_missing_colors(order_use, ct_cluster_colors_fixed)
    } else {
      colors <- make_ct_cluster_colors(groups, celltype_colors)
      order_use <- names(colors)
    }
    return(list(colors = colors, order = order_use))
  }
}

export_interaction_summary <- function(cellchat, out_dir) {
  net_count <- cellchat@net$count
  net_weight <- cellchat@net$weight
  
  group_names <- rownames(net_count)
  
  summary_df <- data.frame(
    group = group_names,
    outgoing_count = rowSums(net_count, na.rm = TRUE),
    incoming_count = colSums(net_count, na.rm = TRUE),
    outgoing_weight = rowSums(net_weight, na.rm = TRUE),
    incoming_weight = colSums(net_weight, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
  summary_df$total_count <- summary_df$outgoing_count + summary_df$incoming_count
  summary_df$total_weight <- summary_df$outgoing_weight + summary_df$incoming_weight
  
  write.csv(summary_df,
            file = file.path(out_dir, "interaction_summary_by_group.csv"),
            row.names = FALSE)
  
  pair_count <- as.data.frame(as.table(net_count), stringsAsFactors = FALSE)
  colnames(pair_count) <- c("source", "target", "interaction_count")
  
  pair_weight <- as.data.frame(as.table(net_weight), stringsAsFactors = FALSE)
  colnames(pair_weight) <- c("source", "target", "interaction_weight")
  
  pair_df <- merge(pair_count, pair_weight, by = c("source", "target"), all = TRUE)
  pair_df$interaction_count[is.na(pair_df$interaction_count)] <- 0
  pair_df$interaction_weight[is.na(pair_df$interaction_weight)] <- 0
  
  write.csv(pair_df,
            file = file.path(out_dir, "interaction_pair_summary.csv"),
            row.names = FALSE)
}

## =========================
## 4. Output folders
## =========================
if (!dir.exists(base_out_dir)) dir.create(base_out_dir, recursive = TRUE)

out_dirs <- list(
  celltype   = file.path(base_out_dir, "01_by_cell_type"),
  cluster    = file.path(base_out_dir, "02_by_seurat_clusters"),
  ct_cluster = file.path(base_out_dir, "03_by_celltype_cluster")
)

for (d in out_dirs) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

## =========================
## 5. Read Seurat object
## =========================
cat("1. Loading Seurat object...\n")
seurat_obj <- readRDS(seurat_rds)

cat("2. Checking metadata columns...\n")
meta_cols <- colnames(seurat_obj@meta.data)
print(meta_cols)

need_cols <- c(sample_col, group_col, celltype_col, cluster_col)
for (cc in need_cols) {
  if (!(cc %in% meta_cols)) {
    stop(paste0("Column not found in metadata: ", cc))
  }
}

cat("3. Example gene symbols:\n")
print(head(rownames(seurat_obj)))

## =========================
## 6. Build grouping columns
## =========================
cat("4. Building grouping columns...\n")

seurat_obj$group_sample    <- as.character(seurat_obj@meta.data[[sample_col]])
seurat_obj$group_group     <- as.character(seurat_obj@meta.data[[group_col]])
seurat_obj$group_celltype  <- as.character(seurat_obj@meta.data[[celltype_col]])
seurat_obj$group_cluster   <- paste0("C", as.character(seurat_obj@meta.data[[cluster_col]]))
seurat_obj$group_ct_cluster <- paste0(
  as.character(seurat_obj@meta.data[[celltype_col]]), "_",
  as.character(seurat_obj@meta.data[[cluster_col]])
)

write.csv(as.data.frame(table(seurat_obj$group_celltype)),
          file = file.path(out_dirs$celltype, "group_counts_raw.csv"),
          row.names = FALSE)

write.csv(as.data.frame(table(seurat_obj$group_cluster)),
          file = file.path(out_dirs$cluster, "group_counts_raw.csv"),
          row.names = FALSE)

write.csv(as.data.frame(table(seurat_obj$group_ct_cluster)),
          file = file.path(out_dirs$ct_cluster, "group_counts_raw.csv"),
          row.names = FALSE)

write.csv(unique(seurat_obj@meta.data[, c(sample_col, group_col), drop = FALSE]),
          file = file.path(base_out_dir, "sample_group_mapping.csv"),
          row.names = FALSE)

write.csv(unique(seurat_obj@meta.data[, c(cluster_col, celltype_col), drop = FALSE]),
          file = file.path(base_out_dir, "cluster_celltype_mapping.csv"),
          row.names = FALSE)

## =========================
## 7. Compute function
## =========================
compute_cellchat <- function(
    seu,
    group_col_use,
    out_dir,
    mode = c("sample", "group", "celltype", "cluster", "ct_cluster"),
    assay_use = "RNA",
    species_use = "mouse",
    remove_small_groups = TRUE,
    min_group_size = 50,
    min_cells_filter = 10,
    use_fixed_ct_cluster = TRUE
) {
  mode <- match.arg(mode)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  cat("\n============================\n")
  cat("Computing CellChat for:", group_col_use, "\n")
  cat("============================\n")
  
  if (!group_col_use %in% colnames(seu@meta.data)) {
    stop("Column not found in seu@meta.data: ", group_col_use)
  }
  
  meta_use <- seu@meta.data
  meta_use$group <- as.character(meta_use[[group_col_use]])
  meta_use <- meta_use[!is.na(meta_use$group) & meta_use$group != "", , drop = FALSE]
  
  if (nrow(meta_use) == 0) {
    stop("No valid cells left after removing NA/empty groups in: ", group_col_use)
  }
  
  seu <- subset(seu, cells = rownames(meta_use))
  meta_use <- seu@meta.data
  meta_use$group <- as.character(meta_use[[group_col_use]])
  
  ## 初始颜色和顺序
  color_info <- get_group_color_info(unique(meta_use$group), mode = mode,
                                     use_fixed_ct_cluster = use_fixed_ct_cluster)
  group_order <- color_info$order
  group_colors_use <- color_info$colors
  
  meta_use$group <- factor(meta_use$group, levels = group_order)
  seu@meta.data[[group_col_use]] <- meta_use$group
  
  raw_counts <- as.data.frame(table(meta_use$group), stringsAsFactors = FALSE)
  colnames(raw_counts) <- c("group", "n_cells")
  raw_counts$group <- as.character(raw_counts$group)
  raw_counts <- raw_counts[match(group_order, raw_counts$group), , drop = FALSE]
  raw_counts <- raw_counts[!is.na(raw_counts$group), , drop = FALSE]
  write.csv(raw_counts,
            file = file.path(out_dir, "group_counts_before_filter.csv"),
            row.names = FALSE)
  
  ## 小群体过滤
  if (remove_small_groups) {
    group_sizes <- table(meta_use$group)
    keep_groups <- names(group_sizes[group_sizes >= min_group_size])
    
    if (length(keep_groups) == 0) {
      stop("After filtering, no groups remain. Please lower min_group_size.")
    }
    
    keep_cells <- rownames(meta_use)[meta_use$group %in% keep_groups]
    seu <- subset(seu, cells = keep_cells)
    meta_use <- seu@meta.data
    meta_use$group <- as.character(meta_use[[group_col_use]])
  }
  
  if (nrow(meta_use) == 0) {
    stop("No cells remain after filtering.")
  }
  
  ## 过滤后重新生成颜色与顺序
  color_info <- get_group_color_info(unique(meta_use$group), mode = mode,
                                     use_fixed_ct_cluster = use_fixed_ct_cluster)
  group_order <- color_info$order
  group_colors_use <- color_info$colors
  
  meta_use$group <- factor(meta_use$group, levels = group_order)
  seu@meta.data[[group_col_use]] <- meta_use$group
  
  filt_counts <- as.data.frame(table(meta_use$group), stringsAsFactors = FALSE)
  colnames(filt_counts) <- c("group", "n_cells")
  filt_counts$group <- as.character(filt_counts$group)
  filt_counts <- filt_counts[match(group_order, filt_counts$group), , drop = FALSE]
  filt_counts <- filt_counts[!is.na(filt_counts$group), , drop = FALSE]
  write.csv(filt_counts,
            file = file.path(out_dir, "group_counts_after_filter.csv"),
            row.names = FALSE)
  
  write.csv(data.frame(group = names(group_colors_use),
                       color = unname(group_colors_use),
                       stringsAsFactors = FALSE),
            file = file.path(out_dir, "group_colors_used.csv"),
            row.names = FALSE)
  
  ## 表达矩阵
  data.input <- GetAssayData(seu, assay = assay_use, layer = "data")
  
  meta_df <- data.frame(
    group = factor(as.character(meta_use$group), levels = group_order),
    row.names = rownames(meta_use)
  )
  
  ## 创建 CellChat 对象
  cellchat <- createCellChat(
    object = data.input,
    meta = meta_df,
    group.by = "group"
  )
  
  if (species_use != "mouse") {
    stop("This script is for mouse data. Please set species_use = 'mouse'.")
  }
  cellchat@DB <- CellChatDB.mouse
  cellchat@idents <- factor(cellchat@idents, levels = group_order)
  
  ## preprocess
  cat("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] subsetData
", sep = "")
  cellchat <- subsetData(cellchat)
  
  cat("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] identifyOverExpressedGenes
", sep = "")
  cellchat <- identifyOverExpressedGenes(cellchat)
  
  cat("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] identifyOverExpressedInteractions
", sep = "")
  cellchat <- identifyOverExpressedInteractions(cellchat)
  
  ## inference
  cat("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] computeCommunProb
", sep = "")
  cellchat <- computeCommunProb(cellchat)
  
  cat("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] filterCommunication
", sep = "")
  cellchat <- filterCommunication(cellchat, min.cells = min_cells_filter)
  
  cat("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] computeCommunProbPathway
", sep = "")
  cellchat <- computeCommunProbPathway(cellchat)
  
  cat("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] aggregateNet
", sep = "")
  cellchat <- aggregateNet(cellchat)
  
  cellchat@idents <- factor(cellchat@idents, levels = group_order)
  
  ## 保存对象
  saveRDS(cellchat, file = file.path(out_dir, paste0("cellchat_", group_col_use, ".rds")))
  
  ## 导出通信表
  df.net <- subsetCommunication(cellchat)
  write.csv(df.net,
            file = file.path(out_dir, paste0("communication_table_", group_col_use, ".csv")),
            row.names = FALSE)
  
  df.pathway <- subsetCommunication(cellchat, slot.name = "netP")
  write.csv(df.pathway,
            file = file.path(out_dir, paste0("communication_pathway_table_", group_col_use, ".csv")),
            row.names = FALSE)
  
  pathways.show <- cellchat@netP$pathways
  if (is.null(pathways.show)) pathways.show <- character(0)
  
  write.csv(data.frame(pathway = pathways.show),
            file = file.path(out_dir, paste0("pathways_detected_", group_col_use, ".csv")),
            row.names = FALSE)
  
  export_interaction_summary(cellchat, out_dir)
  
  cat("Finished compute:", group_col_use, "\n")
  
  return(list(
    cellchat = cellchat,
    group_order = group_order,
    group_colors = group_colors_use,
    pathways = pathways.show
  ))
}

## =========================
## 8. Plot function
## =========================
plot_cellchat_all <- function(
    cellchat,
    out_dir,
    group_col_use,
    mode = c( "celltype", "cluster", "ct_cluster"),
    top_n_pathways_plot = 8,
    use_fixed_ct_cluster = TRUE,
    plot_network_count = TRUE,
    plot_network_weight = TRUE,
    plot_heatmap_count = TRUE,
    plot_heatmap_weight = TRUE,
    plot_summary_bar = TRUE,
    plot_ranknet = TRUE,
    plot_top_pathways = TRUE
) {
  mode <- match.arg(mode)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  idents_levels <- levels(cellchat@idents)
  color_info <- get_group_color_info(idents_levels, mode = mode,
                                     use_fixed_ct_cluster = use_fixed_ct_cluster)
  
  color.use <- color_info$colors[idents_levels]
  color.use <- unname(color.use)
  names(color.use) <- idents_levels
  
  groupSize <- as.numeric(table(cellchat@idents))
  pathways.show <- cellchat@netP$pathways
  if (is.null(pathways.show)) pathways.show <- character(0)
  
  ## 1. network count
  if (plot_network_count) {
    safe_pdf_plot(
      file = file.path(out_dir, paste0("network_number_", group_col_use, ".pdf")),
      plot_fun = function() {
        netVisual_circle(
          cellchat@net$count,
          vertex.weight = groupSize,
          weight.scale = TRUE,
          label.edge = FALSE,
          color.use = color.use,
          title.name = paste("Number of interactions -", group_col_use)
        )
      },
      width = 10, height = 10
    )
  }
  
  ## 2. network weight
  if (plot_network_weight) {
    safe_pdf_plot(
      file = file.path(out_dir, paste0("network_weight_", group_col_use, ".pdf")),
      plot_fun = function() {
        netVisual_circle(
          cellchat@net$weight,
          vertex.weight = groupSize,
          weight.scale = TRUE,
          label.edge = FALSE,
          color.use = color.use,
          title.name = paste("Interaction weights -", group_col_use)
        )
      },
      width = 10, height = 10
    )
  }
  
  ## 3. heatmaps
  if (plot_heatmap_count) {
    safe_pdf_plot(
      file = file.path(out_dir, paste0("netVisual_heatmap_count_", group_col_use, ".pdf")),
      plot_fun = function() {
        print(netVisual_heatmap(
          cellchat,
          measure = "count",
          color.heatmap = c("white", "#9ECAE1", "#08519C")
        ))
      },
      width = 10, height = 8
    )
  }
  
  if (plot_heatmap_weight) {
    safe_pdf_plot(
      file = file.path(out_dir, paste0("netVisual_heatmap_weight_", group_col_use, ".pdf")),
      plot_fun = function() {
        print(netVisual_heatmap(
          cellchat,
          measure = "weight",
          color.heatmap = c("white", "#FDB863", "#B2182B")
        ))
      },
      width = 10, height = 8
    )
  }
  
  ## 4. interaction summary barplot
  if (plot_summary_bar) {
    summary_file <- file.path(out_dir, "interaction_summary_by_group.csv")
    if (file.exists(summary_file)) {
      summary_df <- read.csv(summary_file, stringsAsFactors = FALSE)
      summary_df$group <- factor(summary_df$group, levels = idents_levels)
      
      p1 <- ggplot(summary_df, aes(x = group, y = total_count, fill = group)) +
        geom_col() +
        scale_fill_manual(values = color.use, breaks = idents_levels) +
        theme_bw() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
        labs(
          title = paste0("Total interaction count - ", group_col_use),
          x = NULL, y = "Total count"
        )
      
      p2 <- ggplot(summary_df, aes(x = group, y = total_weight, fill = group)) +
        geom_col() +
        scale_fill_manual(values = color.use, breaks = idents_levels) +
        theme_bw() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
        labs(
          title = paste0("Total interaction weight - ", group_col_use),
          x = NULL, y = "Total weight"
        )
      
      safe_pdf_plot(
        file = file.path(out_dir, paste0("interaction_summary_barplot_", group_col_use, ".pdf")),
        plot_fun = function() print(p1 / p2),
        width = 12, height = 10
      )
    }
  }
  
  ## 5. rankNet
  if (plot_ranknet) {
    safe_pdf_plot(
      file = file.path(out_dir, paste0("rankNet_", group_col_use, ".pdf")),
      plot_fun = function() {
        print(rankNet(cellchat, mode = "single", stacked = FALSE, do.stat = FALSE))
      },
      width = 12, height = 8
    )
  }
  
  ## 6. top pathways
  if (plot_top_pathways && length(pathways.show) > 0) {
    pathways.top <- head(pathways.show, top_n_pathways_plot)
    
    for (pw_i in pathways.top) {
      local({
        pw <- pw_i
        safe_pdf_plot(
          file = file.path(out_dir, paste0("pathway_", pw, "_circle_", group_col_use, ".pdf")),
          plot_fun = function() {
            print(netVisual_aggregate(
              cellchat,
              signaling = pw,
              layout = "circle",
              color.use = color.use
            ))
          },
          width = 10, height = 10
        )
      })
    }
  }
  
  invisible(TRUE)
}

## =========================
## 9. Run compute first
## =========================
plan(multisession, workers = 4)
options(future.globals.maxSize = 20 * 1024^3)

cat("5. Computing CellChat by cell_type...\n")
res_celltype <- compute_cellchat(
  seu = seurat_obj,
  group_col_use = "group_celltype",
  out_dir = out_dirs$celltype,
  mode = "celltype",
  assay_use = assay_use,
  species_use = species_use,
  remove_small_groups = remove_small_groups,
  min_group_size = min_group_size,
  min_cells_filter = min_cells_filter,
  use_fixed_ct_cluster = TRUE
)

cat("6. Computing CellChat by cluster...\n")
res_cluster <- compute_cellchat(
  seu = seurat_obj,
  group_col_use = "group_cluster",
  out_dir = out_dirs$cluster,
  mode = "cluster",
  assay_use = assay_use,
  species_use = species_use,
  remove_small_groups = remove_small_groups,
  min_group_size = min_group_size,
  min_cells_filter = min_cells_filter,
  use_fixed_ct_cluster = TRUE
)

cat("7. Computing CellChat by cell_type + cluster...\n")
res_ct_cluster <- compute_cellchat(
  seu = seurat_obj,
  group_col_use = "group_ct_cluster",
  out_dir = out_dirs$ct_cluster,
  mode = "ct_cluster",
  assay_use = assay_use,
  species_use = species_use,
  remove_small_groups = remove_small_groups,
  min_group_size = min_group_size,
  min_cells_filter = min_cells_filter,
  use_fixed_ct_cluster = TRUE
)

## =========================
## 10. Plot separately
## =========================
if (do_plot_celltype) {
  cat("8. Plotting CellChat by cell_type...\n")
  plot_cellchat_all(
    cellchat = res_celltype$cellchat,
    out_dir = out_dirs$celltype,
    group_col_use = "group_celltype",
    mode = "celltype",
    top_n_pathways_plot = top_n_pathways_plot,
    use_fixed_ct_cluster = TRUE
  )
}

if (do_plot_cluster) {
  cat("9. Plotting CellChat by cluster...\n")
  plot_cellchat_all(
    cellchat = res_cluster$cellchat,
    out_dir = out_dirs$cluster,
    group_col_use = "group_cluster",
    mode = "cluster",
    top_n_pathways_plot = top_n_pathways_plot,
    use_fixed_ct_cluster = TRUE
  )
}

if (do_plot_ct_cluster) {
  cat("10. Plotting CellChat by cell_type + cluster...\n")
  plot_cellchat_all(
    cellchat = res_ct_cluster$cellchat,
    out_dir = out_dirs$ct_cluster,
    group_col_use = "group_ct_cluster",
    mode = "ct_cluster",
    top_n_pathways_plot = top_n_pathways_plot,
    use_fixed_ct_cluster = TRUE
  )
}


## =========================
## 11.Function colored heatmap 
## =========================
library(ComplexHeatmap)
library(circlize)
library(grid)

plot_fixed_heatmap_in_out <- function(
    mat,
    group_order = NULL,
    group_colors,
    file = NULL,
    title = "Interaction heatmap",
    legend_title = "Value",
    heat_colors = c("white", "#FDB863", "#B2182B"),
    incoming_values = NULL,
    outgoing_values = NULL,
    incoming_name = "Incoming",
    outgoing_name = "Outgoing",
    row_names_fontsize = 10,
    column_names_fontsize = 10,
    column_names_rot = 90,
    left_color_block_width = grid::unit(3.5, "mm"),
    bottom_color_block_height = grid::unit(3.5, "mm"),
    top_bar_height = grid::unit(2.2, "cm"),
    right_bar_width = grid::unit(2.2, "cm"),
    width = 11,
    height = 9
) {
  suppressPackageStartupMessages({
    library(ComplexHeatmap)
    library(circlize)
    library(grid)
  })
  
  if (is.null(rownames(mat)) || is.null(colnames(mat))) {
    stop("mat must have both rownames and colnames.")
  }
  
  if (is.null(group_order)) {
    group_order <- intersect(rownames(mat), colnames(mat))
  } else {
    group_order <- as.character(group_order)
    group_order <- group_order[group_order %in% rownames(mat) & group_order %in% colnames(mat)]
  }
  
  if (length(group_order) == 0) {
    stop("No valid groups found in matrix.")
  }
  
  mat_plot <- mat[group_order, group_order, drop = FALSE]
  mat_plot[is.na(mat_plot)] <- 0
  
  ## strict color mapping
  if (missing(group_colors) || is.null(group_colors)) {
    stop("group_colors must be provided.")
  }
  
  if (is.list(group_colors)) {
    group_colors <- unlist(group_colors, use.names = TRUE)
  }
  
  if (is.null(names(group_colors))) {
    stop("group_colors must be a named color vector.")
  }
  
  gc_names <- trimws(names(group_colors))
  gc_vals <- as.character(unname(group_colors))
  group_colors <- stats::setNames(gc_vals, gc_names)
  
  group_order <- trimws(as.character(group_order))
  
  idx <- match(group_order, names(group_colors))
  if (any(is.na(idx))) {
    stop(
      "These groups have no matched colors: ",
      paste(group_order[is.na(idx)], collapse = ", ")
    )
  }
  
  label_cols <- unname(group_colors[idx])
  names(label_cols) <- group_order
  
  ## heatmap colors
  mat_max <- max(mat_plot, na.rm = TRUE)
  if (!is.finite(mat_max) || mat_max <= 0) mat_max <- 1
  
  col_fun <- circlize::colorRamp2(
    c(0, mat_max / 2, mat_max),
    heat_colors
  )
  
  ## incoming / outgoing
  if (is.null(incoming_values)) {
    incoming_values <- colSums(mat_plot, na.rm = TRUE)
  }
  if (is.null(names(incoming_values))) {
    names(incoming_values) <- colnames(mat_plot)
  }
  incoming_values <- as.numeric(incoming_values[group_order])
  names(incoming_values) <- group_order
  incoming_values[is.na(incoming_values)] <- 0
  
  if (is.null(outgoing_values)) {
    outgoing_values <- rowSums(mat_plot, na.rm = TRUE)
  }
  if (is.null(names(outgoing_values))) {
    names(outgoing_values) <- rownames(mat_plot)
  }
  outgoing_values <- as.numeric(outgoing_values[group_order])
  names(outgoing_values) <- group_order
  outgoing_values[is.na(outgoing_values)] <- 0
  
  ## annotations
  left_anno <- ComplexHeatmap::rowAnnotation(
    Group = ComplexHeatmap::anno_simple(
      x = group_order,
      col = stats::setNames(label_cols, group_order),
      border = FALSE,
      width = left_color_block_width
    ),
    show_annotation_name = FALSE
  )
  
  bottom_anno <- ComplexHeatmap::HeatmapAnnotation(
    Group = ComplexHeatmap::anno_simple(
      x = group_order,
      col = stats::setNames(label_cols, group_order),
      border = FALSE,
      height = bottom_color_block_height
    ),
    show_annotation_name = FALSE,
    which = "column"
  )
  
  top_list <- list()
  top_list[[incoming_name]] <- ComplexHeatmap::anno_barplot(
    incoming_values,
    which = "column",
    gp = grid::gpar(fill = label_cols, col = NA),
    border = FALSE,
    axis = TRUE,
    axis_param = list(side = "left", gp = grid::gpar(fontsize = 8)),
    height = top_bar_height
  )
  top_anno <- do.call(
    ComplexHeatmap::HeatmapAnnotation,
    c(top_list, list(annotation_name_side = "left",
                     annotation_name_gp = grid::gpar(fontsize = 10, fontface = "bold")))
  )
  
  right_list <- list()
  right_list[[outgoing_name]] <- ComplexHeatmap::anno_barplot(
    outgoing_values,
    which = "row",
    gp = grid::gpar(fill = label_cols, col = NA),
    border = FALSE,
    axis = TRUE,
    axis_param = list(side = "bottom", gp = grid::gpar(fontsize = 8)),
    width = right_bar_width
  )
  right_anno <- do.call(
    ComplexHeatmap::rowAnnotation,
    c(right_list, list(annotation_name_side = "top",
                       annotation_name_gp = grid::gpar(fontsize = 10, fontface = "bold")))
  )
  
  
  ht <- ComplexHeatmap::Heatmap(
    mat_plot,
    name = legend_title,
    col = col_fun,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    top_annotation = top_anno,
    bottom_annotation = bottom_anno,
    left_annotation = left_anno,
    right_annotation = right_anno,
    row_names_side = "left",
    column_names_side = "bottom",
    row_names_gp = grid::gpar(fontsize = row_names_fontsize, col = "black"),
    column_names_gp = grid::gpar(fontsize = column_names_fontsize, col = "black"),
    column_names_rot = column_names_rot,
    rect_gp = grid::gpar(col = NA),
    column_title = title
  )
  
  if (is.null(file)) {
    ComplexHeatmap::draw(
      ht,
      heatmap_legend_side = "right",
      annotation_legend_side = "right"
    )
  } else {
    grDevices::pdf(file, width = width, height = height)
    ComplexHeatmap::draw(
      ht,
      heatmap_legend_side = "right",
      annotation_legend_side = "right"
    )
    grDevices::dev.off()
    message("Saved: ", file)
  }
  
  invisible(ht)
}

## =========================
## 12.Plot colored heatmap 
## =========================


### weight
plot_fixed_heatmap_in_out(
  mat = res_ct_cluster$cellchat@net$weight,
  group_order = levels(res_ct_cluster$cellchat@idents),
  group_colors = ct_cluster_colors_fixed,
  file = file.path(out_dirs$ct_cluster, "heatmap_weight_incoming_top_outgoing_right.pdf"),
  title = "Interaction weight",
  legend_title = "Weight",
  heat_colors = c("white", "#FDB863", "#B2182B"),
  incoming_name = "Incoming",
  outgoing_name = "Outgoing",
  width = 11,
  height = 9
)

plot_fixed_heatmap_in_out(
  mat = res_cluster$cellchat@net$weight,
  group_order = levels(res_cluster$cellchat@idents),
  group_colors = cluster_colorsC,
  file = file.path(out_dirs$cluster, "heatmap_weight_incoming_top_outgoing_right.pdf"),
  title = "Interaction weight",
  legend_title = "Weight",
  heat_colors = c("white", "#FDB863", "#B2182B"),
  incoming_name = "Incoming",
  outgoing_name = "Outgoing",
  width = 11,
  height = 9
)

plot_fixed_heatmap_in_out(
  mat = res_celltype$cellchat@net$weight,
  group_order = levels(res_celltype$cellchat@idents),
  group_colors = celltype_colors,
  file = file.path(out_dirs$celltype, "heatmap_weight_incoming_top_outgoing_right.pdf"),
  title = "Interaction weight",
  legend_title = "Weight",
  heat_colors = c("white", "#FDB863", "#B2182B"),
  incoming_name = "Incoming",
  outgoing_name = "Outgoing",
  width = 11,
  height = 9
)
##   count
plot_fixed_heatmap_in_out(
  mat = res_ct_cluster$cellchat@net$weight,
  group_order = levels(res_ct_cluster$cellchat@idents),
  group_colors = ct_cluster_colors_fixed,
  file = file.path(out_dirs$ct_cluster, "heatmap_count_incoming_top_outgoing_right.pdf"),
  title = "Interaction weight",
  legend_title = "count",
  heat_colors = c("white", "#92C5DE", "#0571B0"),
  incoming_name = "Incoming",
  outgoing_name = "Outgoing",
  width = 11,
  height = 9
)

plot_fixed_heatmap_in_out(
  mat = res_cluster$cellchat@net$weight,
  group_order = levels(res_cluster$cellchat@idents),
  group_colors = cluster_colorsC,
  file = file.path(out_dirs$cluster, "heatmap_count_incoming_top_outgoing_right.pdf"),
  title = "Interaction weight",
  legend_title = "count",
  heat_colors = c("white", "#92C5DE", "#0571B0"),
  incoming_name = "Incoming",
  outgoing_name = "Outgoing",
  width = 11,
  height = 9
)

plot_fixed_heatmap_in_out(
  mat = res_celltype$cellchat@net$weight,
  group_order = levels(res_celltype$cellchat@idents),
  group_colors = celltype_colors,
  file = file.path(out_dirs$celltype, "heatmap_count_incoming_top_outgoing_right.pdf"),
  title = "Interaction weight",
  legend_title = "count",
  heat_colors = c("white", "#92C5DE", "#0571B0"),
  incoming_name = "Incoming",
  outgoing_name = "Outgoing",
  width = 11,
  height = 9
)



cat("\nAll CellChat analyses finished successfully.\n")
plan(sequential)
