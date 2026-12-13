#!/usr/bin/env python3
"""
plot_umap_cluster_celltype_v3.py
=================================
01_umap_by_cluster_celltype: UMAP by Leiden cluster, with per-cluster
cell-type annotations visible (legend grouped by cell type + centroid labels).

AI 兼容要求:
  - PDF 文字为可编辑文本框 (非轮廓): matplotlib PDF 后端默认文本对象,
    pdf.fonttype=42 (TrueType 嵌入, Adobe Illustrator 可编辑)
  - 文字样式 Arial, 大小 7pt
  - 整图高度 60-80 mm (figsize 高 76.2 mm = 3.0 in)

Data:  newAnno/stage01_qc_integration/outputs/rds/scvi_gpu_final.h5ad
       (151,363 cells, 18 Leiden clusters, cell_type_refined updated:
        C13 -> Astrocyte)
Output:
  newAnno/stage02_cell_annotation/outputs/figures/01_umap_by_cluster_celltype.{png,pdf}
  newAnno/figures/01_umap_by_cluster_celltype.png
"""
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import to_rgba, to_hex
import numpy as np
import os

PROJECT = r"D:\wisp-sci\ScMice\newAnno"
exec(open(os.path.join(PROJECT, "analysis", "scripts", "unified_palette.py"),
          encoding="utf-8").read())

# ── AI 兼容排版设置 ──────────────────────────────────────────
plt.rcParams["font.family"] = "Arial"          # 文字样式 Arial
plt.rcParams["font.sans-serif"] = ["Arial"]    # 强制 sans-serif 走 Arial
plt.rcParams["font.size"] = 7                  # 全局字号 7 pt
plt.rcParams["pdf.fonttype"] = 42              # TrueType 嵌入 → AI 可编辑文本框
plt.rcParams["pdf.use14corefonts"] = False
plt.rcParams["savefig.bbox"] = None            # 覆盖 figure-style 的全局 tight → PDF 页面 = figsize

STAGE02_DIR = os.path.join(PROJECT, "stage02_cell_annotation", "outputs", "figures")
FIG_DIR = os.path.join(PROJECT, "figures")
os.makedirs(STAGE02_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)

H5AD = os.path.join(PROJECT, "stage01_qc_integration", "outputs", "rds",
                    "scvi_gpu_final.h5ad")

# ── Cell-type display names ──
CT_DISPLAY = {
    "Malignant": "Malignant",
    "Macrophage": "Macrophage",
    "Microglia": "Microglia",
    "T_cell": "T cell",
    "Endothelial": "Endothelial",
    "Pericyte": "Pericyte",
    "Astrocyte": "Astrocyte",
    "B_cell": "B cell",
    "Neutrophil": "Neutrophil",
    "Dendritic": "Dendritic",
}


def build_cluster_meta(adata):
    """Per-cluster dominant cell type + size."""
    leiden_ct = adata.obs.groupby("leiden", observed=True)["cell_type_refined"].agg(
        lambda x: x.mode().iloc[0] if len(x.mode()) > 0 else "unknown").to_dict()
    leiden_sizes = {k: int((adata.obs["leiden"] == k).sum()) for k in leiden_ct}
    return leiden_ct, leiden_sizes


def cluster_color(ct, idx_in_group, n_in_group, base):
    """Shade clusters of the same cell type."""
    def _blend(h, factor):
        r, g, b, _ = to_rgba(h)
        if factor >= 1:
            r += (1 - r) * (factor - 1) * 0.6
            g += (1 - g) * (factor - 1) * 0.6
            b += (1 - b) * (factor - 1) * 0.6
        else:
            r *= factor; g *= factor; b *= factor
        return to_hex((r, g, b))
    if n_in_group == 1:
        return base
    factors = {2: [1.0, 1.35], 3: [0.75, 1.0, 1.35], 4: [0.65, 0.85, 1.0, 1.30]}
    fs = factors.get(n_in_group, [1.0] * n_in_group)
    return _blend(base, fs[idx_in_group])


def main():
    print(f"Loading {H5AD} ...")
    adata = sc.read_h5ad(H5AD)
    umap = adata.obsm["X_umap"]
    print(f"  {adata.shape[0]:,} cells, {adata.obs['leiden'].nunique()} clusters")

    leiden_ct, leiden_sizes = build_cluster_meta(adata)

    # group clusters by cell type, sort by size desc within group
    ct_groups = {}
    for k in sorted(leiden_ct, key=int):
        ct_groups.setdefault(leiden_ct[k], []).append(k)
    for ct in ct_groups:
        ct_groups[ct].sort(key=lambda k: leiden_sizes[k], reverse=True)

    # colors
    cluster_colors = {}
    for ct, clusters in ct_groups.items():
        base = CELLTYPE_COLORS.get(ct, "#888888")
        for i, cl in enumerate(clusters):
            cluster_colors[cl] = cluster_color(ct, i, len(clusters), base)

    # Legend order: celltype groups in fixed order, clusters within group
    ct_order = ["Malignant", "Macrophage", "Microglia", "T_cell", "Endothelial",
                "Pericyte", "Astrocyte", "B_cell", "Neutrophil", "Dendritic"]

    # 整图高度 76.2 mm (3.0 in), 落在 60-80 mm 要求内
    FIG_W_IN, FIG_H_IN = 4.0, 3.0
    fig, ax = plt.subplots(figsize=(FIG_W_IN, FIG_H_IN), dpi=300)
    ax.set_facecolor("white")

    plot_order = sorted(cluster_colors, key=lambda k: leiden_sizes[k], reverse=True)
    for cl in plot_order:
        mask = adata.obs["leiden"] == cl
        col = cluster_colors[cl]
        ax.scatter(umap[mask.values, 0], umap[mask.values, 1],
                   s=4, c=col, alpha=0.60, rasterized=True,
                   linewidths=0.05, edgecolors=to_rgba(col, 0.15))

    # centroid labels: C# (7 pt, Arial, 可编辑文本)
    # celltype 信息已由右侧分组图例给出 → 质心仅短标签, 避免小图截断/重叠
    for cl in sorted(cluster_colors, key=int):
        mask = adata.obs["leiden"] == cl
        label = f"C{cl}"
        ax.text(umap[mask.values, 0].mean(), umap[mask.values, 1].mean(),
                label, fontsize=7, fontweight="bold", ha="center", va="center",
                bbox=dict(boxstyle="round,pad=0.12", facecolor="white",
                          edgecolor=cluster_colors[cl], linewidth=0.6, alpha=0.92))

    # Grouped legend with cell-type headers (双列, 适配小图高度)
    handles = []
    for ct in ct_order:
        if ct not in ct_groups:
            continue
        handles.append(mpatches.Patch(color="none",
                                      label=f"— {CT_DISPLAY.get(ct, ct)} —",
                                      linewidth=0))
        for cl in sorted(ct_groups[ct], key=int):
            handles.append(mpatches.Patch(color=cluster_colors[cl],
                                          label=f"C{cl} ({leiden_sizes[cl]:,})"))
    ax.legend(handles=handles, title="Clusters by Cell Type",
              loc="center left", bbox_to_anchor=(1.02, 0.5),
              fontsize=7, title_fontsize=7, markerscale=2.5,
              frameon=False, ncols=2, handlelength=1.2, handleheight=0.8,
              columnspacing=0.6, labelspacing=0.25, borderaxespad=0.2)

    ax.set_title(f"UMAP by Leiden Cluster + Cell Type (18 clusters, n={adata.shape[0]:,})",
                 fontsize=7, fontweight="bold", pad=6)
    ax.set_xlabel("UMAP1", fontsize=7); ax.set_ylabel("UMAP2", fontsize=7)
    ax.set_xticks([]); ax.set_yticks([])
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.margins(0.02)
    # 右侧留出图例空间 (轴占 62% 宽)
    fig.subplots_adjust(left=0.05, right=0.60, top=0.93, bottom=0.08)

    # PDF: 不裁剪 (rcParams savefig.bbox 已重置为 None) → MediaBox = figsize = 76.2 mm 高
    pdf_path = os.path.join(STAGE02_DIR, "01_umap_by_cluster_celltype.pdf")
    fig.savefig(pdf_path, dpi=300, facecolor="white", edgecolor="none")
    print(f"  {pdf_path} ({os.path.getsize(pdf_path):,} bytes)")

    # PNG: 预览用 tight
    png_path = os.path.join(STAGE02_DIR, "01_umap_by_cluster_celltype.png")
    fig.savefig(png_path, dpi=300, bbox_inches="tight", facecolor="white")
    print(f"  {png_path} ({os.path.getsize(png_path):,} bytes)")
    plt.close(fig)

    import shutil
    shutil.copy(png_path, os.path.join(FIG_DIR, "01_umap_by_cluster_celltype.png"))
    print("  → figures/01_umap_by_cluster_celltype.png")

    # Print the cluster -> celltype map for verification
    print("\nCluster -> cell type:")
    for cl in sorted(leiden_ct, key=int):
        print(f"  C{cl:>2s}: {leiden_ct[cl]:20s} {cluster_colors[cl]}  (n={leiden_sizes[cl]:,})")


if __name__ == "__main__":
    main()
    print("Done.")
