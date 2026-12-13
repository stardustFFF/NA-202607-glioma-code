# ============================================================
# theme_project.R — 项目统一配色与主题（wisp-science 规范）
#
# 用法：
#   source("R:/SY_IDHwtScRNA/00_scripts/theme_project.R")
#   DimPlot(obj, group.by="final_clusters", cols = wisp_pal("cluster"))
#   ggplot(...) + scale_fill_manual(values = wisp_pal("celltype")) + theme_wisp()
#
# 说明：
#   - 语义色（copykat / doublet / Low-High / OS-PFS）与既有脚本保持一致，
#     新图一律调用本文件，禁止在脚本中另写色值。
#   - 连续色用于 FeaturePlot / DotPlot 渐变。
# ============================================================

# ------------------------------------------------------------
# 1. 命名调色板
# ------------------------------------------------------------
wisp_palettes <- list(

  # --- 生物学语义色（与 02C/02D 脚本一致）---
  ck = c(
    "aneuploid"               = "#D73027",   # 非整倍体（肿瘤）
    "diploid"                 = "#4575B4",   # 二倍体（非肿瘤）
    "not.defined"             = "grey70",
    "not_run_small_sample"    = "#FDAE61",
    "copykat_failed"          = "#984EA3",
    "prediction_missing"      = "#A6D854",
    "prediction_no_cellnames" = "#FFD92F",
    "prediction_no_label"     = "#E5C494",
    "prediction_unmatched"    = "#B3B3B3"
  ),

  # --- 双细胞（与 02A 脚本一致）---
  doublet = c(
    "singlet"  = "#1F78B4",
    "doublet"  = "#E31A1C"
  ),

  # --- 恶性肿瘤状态（约定：与 copykat 红/蓝呼应）---
  malignancy = c(
    "malignant"     = "#D73027",
    "non_malignant" = "#4575B4"
  ),

  # --- 生存分组 Low/High（与 03C2/03D 脚本一致）---
  km = c(
    "Low"  = "#377EB8",
    "High" = "#E41A1C"
  ),

  # --- OS / PFS（与 03D 脚本一致）---
  survival = c(
    "OS"  = "#E41A1C",
    "PFS" = "#377EB8"
  ),

  # --- 7 大细胞谱系（统一用此套，新注释图禁止再依赖默认 hue）---
  celltype = c(
    "Tumor_Glioma"      = "#E64B35",
    "Myeloid"           = "#00A087",
    "T_NK"              = "#3C5488",
    "Oligodendrocyte"   = "#F39B7F",
    "Endothelial"       = "#4DBBD5",
    "Pericyte"          = "#8491B4",
    "B_Plasma"          = "#B09C85"
  ),

  # --- 23 clusters 定性配色（按 cluster 编号 0..22 顺序赋值）---
  cluster = c(
    "0"  = "#E64B35", "1"  = "#4DBBD5", "2"  = "#00A087", "3"  = "#3C5488",
    "4"  = "#F39B7F", "5"  = "#8491B4", "6"  = "#91D1C2", "7"  = "#DC0000",
    "8"  = "#7E6148", "9"  = "#B09C85", "10" = "#F0E685", "11" = "#466983",
    "12" = "#BA6338", "13" = "#5DB1DD", "14" = "#802268", "15" = "#6BD76B",
    "16" = "#D595A7", "17" = "#924822", "18" = "#837B8D", "19" = "#C75127",
    "20" = "#D58F5C", "21" = "#7A65A5", "22" = "#E4C680"
  ),

  # --- 18 样本定性配色（按样本表顺序）---
  sample = c(
    "0616_A" = "#E64B35", "0616_B" = "#4DBBD5", "G0507" = "#00A087",
    "G210830A" = "#3C5488", "G210909" = "#F39B7F", "G210924" = "#8491B4",
    "G211115A" = "#91D1C2", "G211203_T" = "#DC0000", "G220110A" = "#7E6148",
    "G220110B_T" = "#B09C85", "G220216" = "#F0E685", "G220223B" = "#466983",
    "G220407" = "#BA6338", "G220509" = "#5DB1DD", "G220518" = "#802268",
    "G220601T" = "#6BD76B", "G220622_T" = "#D595A7", "G220624" = "#924822"
  ),

  # --- 7 套衰老基因集（条形图/森林图按此统一）---
  geneset = c(
    "GS_REACTOME_CELLULAR_SENESCENCE_mean"                                  = "#4DBBD5",
    "GS_SAUL_SEN_MAYO_mean"                                                 = "#3C5488",
    "GS_FRIDMAN_SENESCENCE_UP_mean"                                         = "#E64B35",
    "GS_FRIDMAN_SENESCENCE_DN_mean"                                         = "#00A087",
    "GS_REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE_RE11_mean"   = "#8491B4",
    "GS_REACTOME_ONCOGENE_INDUCED_SENESCENCE_mean"                          = "#F39B7F",
    "GS_WP_NAD_METABOLISM_IN_ONCOGENEINDUCED_SENESCENCE_AND_MITOCHONDRIAL_DYSFUNCTIONASSOCIATED_SENESCENCE_mean" = "#7E6148"
  ),

  # --- 连续色（FeaturePlot / DotPlot 渐变）---
  grad_blues = c("#F7FBFF", "#6BAED6", "#08306B"),          # 与 03A 脚本一致
  grad_rdbu  = c("#2166AC", "#67A9CF", "#F7F7F7", "#EF8A62", "#B2182B")  # 以 0 为中心的双向渐变
)

# 取色函数：wisp_pal("cluster") / wisp_pal("ck")
wisp_pal <- function(name) {
  if (!name %in% names(wisp_palettes)) {
    stop("未知调色板: ", name, "。可选: ", paste(names(wisp_palettes), collapse = ", "))
  }
  wisp_palettes[[name]]
}

# ------------------------------------------------------------
# 2. 统一 ggplot 主题（所有新图默认）
# ------------------------------------------------------------
theme_wisp <- function(base_size = 14, base_family = "") {
  ggplot2::theme_bw(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(linewidth = 0.3, colour = "grey92"),
      panel.border     = ggplot2::element_rect(linewidth = 0.6, colour = "grey40"),
      axis.ticks       = ggplot2::element_line(linewidth = 0.4, colour = "grey40"),
      legend.key.size  = ggplot2::unit(0.45, "cm"),
      legend.title     = ggplot2::element_text(size = rel(0.9), face = "bold"),
      legend.text      = ggplot2::element_text(size = rel(0.85)),
      legend.position  = "right",
      plot.title       = ggplot2::element_text(face = "bold", hjust = 0, size = rel(1.05)),
      plot.subtitle    = ggplot2::element_text(colour = "grey30", size = rel(0.9)),
      strip.background = ggplot2::element_rect(fill = "grey95", colour = "grey60"),
      strip.text       = ggplot2::element_text(face = "bold", size = rel(0.9))
    )
}

# ------------------------------------------------------------
# 3. 便捷 scale（ggplot2 用户）
# ------------------------------------------------------------
scale_color_celltype  <- function(...) ggplot2::scale_color_manual(values = wisp_pal("celltype"), ...)
scale_fill_celltype   <- function(...) ggplot2::scale_fill_manual(values = wisp_pal("celltype"), ...)
scale_color_cluster   <- function(...) ggplot2::scale_color_manual(values = wisp_pal("cluster"), ...)
scale_fill_cluster    <- function(...) ggplot2::scale_fill_manual(values = wisp_pal("cluster"), ...)
scale_color_km        <- function(...) ggplot2::scale_color_manual(values = wisp_pal("km"), ...)
scale_fill_km         <- function(...) ggplot2::scale_fill_manual(values = wisp_pal("km"), ...)

# ------------------------------------------------------------
# 4. 输出工具：保存规范说明（可选）
# ------------------------------------------------------------
wisp_print_palette <- function(name) {
  p <- wisp_pal(name)
  cat("palette:", name, " (n =", length(p), ")\n")
  for (nm in names(p)) cat(sprintf("  %-45s %s\n", nm, p[[nm]]))
}
