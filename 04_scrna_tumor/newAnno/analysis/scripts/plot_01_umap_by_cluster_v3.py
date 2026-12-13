#!/usr/bin/env python3
"""
Regenerate 01_umap_by_cluster + 01_umap_by_group_panels
from malignant_subset_v3.h5ad with larger dot sizes.

Input:  newAnno/stage01_qc_integration/outputs/rds/malignant_subset_v3.h5ad
Output: figures/01_umap_by_cluster.png
        figures/01_umap_by_group_panels.png
Palette: analysis/scripts/unified_palette.py
"""

import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import to_rgba
import numpy as np
import os

PROJECT = r"D:\wisp-sci\ScMice\newAnno"
exec(open(os.path.join(PROJECT, "analysis", "scripts", "unified_palette.py"),
         encoding="utf-8").read())

# ── Load V3 malignant subset ──────────────────────────────────
h5ad = os.path.join(PROJECT, "stage01_qc_integration",
                    "outputs", "rds", "malignant_subset_v3.h5ad")
malig = sc.read_h5ad(h5ad)
print(f"Loaded: {malig.shape[0]:,} cells × {malig.shape[1]:,} genes")

umap = malig.obsm["X_umap"]


# ═══════════════════════════════════════════════════════════════
# 1. UMAP by Leiden Cluster  (C0, C6, C7, C13)
# ═══════════════════════════════════════════════════════════════

def plot_cluster_umap():
    malig.obs["cluster_label"] = "C" + malig.obs["leiden"].astype(str)
    cluster_order = ["C0", "C6", "C7", "C13"]
    sizes = malig.obs["cluster_label"].value_counts()

    S_VAL = 30      # large dots
    A_VAL = 0.55

    fig, ax = plt.subplots(figsize=(16, 12))
    ax.set_facecolor("white")

    for cl in reversed(cluster_order):  # draw large clusters first
        mask = malig.obs["cluster_label"] == cl
        x = umap[mask.values, 0]
        y = umap[mask.values, 1]
        col = PARENT_CLUSTER_COLORS[cl]
        edge = to_rgba(col, 0.15)
        ax.scatter(x, y, s=S_VAL, c=col, alpha=A_VAL,
                   rasterized=True, linewidths=0.06, edgecolors=edge)

    # Centroid labels with cell counts
    for cl in cluster_order:
        mask = malig.obs["cluster_label"] == cl
        cx = umap[mask.values, 0].mean()
        cy = umap[mask.values, 1].mean()
        ax.text(cx, cy, f"{cl}\n({mask.sum():,})",
                fontsize=12, fontweight="bold", ha="center", va="center",
                bbox=dict(boxstyle="round,pad=0.35", facecolor="white",
                          edgecolor=PARENT_CLUSTER_COLORS[cl], linewidth=2.0, alpha=0.92))

    handles = [mpatches.Patch(color=PARENT_CLUSTER_COLORS[cl],
                               label=f"{cl} ({sizes.get(cl,0):,} cells)")
               for cl in cluster_order]
    ax.legend(handles=handles, title="Malignant Clusters",
              loc="center left", bbox_to_anchor=(1.02, 0.5),
              fontsize=10, title_fontsize=11, markerscale=4, frameon=False)

    ax.set_title(f"Malignant Cells by Leiden Cluster — UMAP (V3, n={malig.shape[0]:,})",
                 fontsize=15, fontweight="bold", pad=12)
    ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
    ax.set_xticks([]); ax.set_yticks([])
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.margins(0.02)

    out = os.path.join(PROJECT, "figures", "01_umap_by_cluster.png")
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"✓ {out}  ({os.path.getsize(out):,} bytes)")


# ═══════════════════════════════════════════════════════════════
# 2. UMAP Group Panels  (1×4: Wildtype, CIN, Treat, Relapse)
# ═══════════════════════════════════════════════════════════════

def plot_group_panels():
    GROUP_ORDER = ["Wildtype", "CIN", "Treat", "Relapse"]
    group_counts = malig.obs["group"].value_counts()
    total = malig.shape[0]

    # Per-group dot sizes — larger for small groups
    DOT_SIZES  = {"Wildtype": 2.0, "CIN": 4.5, "Treat": 55, "Relapse": 2.5}
    DOT_ALPHAS = {"Wildtype": 0.65, "CIN": 0.65, "Treat": 0.75, "Relapse": 0.65}
    BG_ALPHA   = 0.35

    fig, axes = plt.subplots(1, 4, figsize=(28, 7), dpi=300)
    fig.patch.set_facecolor("white")

    for i, (group, ax) in enumerate(zip(GROUP_ORDER, axes)):
        ax.set_facecolor("white")

        # Background: all cells in light gray
        ax.scatter(umap[:, 0], umap[:, 1], s=0.8, c="#e8e8e8",
                   rasterized=True, linewidths=0, alpha=BG_ALPHA)

        # Foreground: this group
        mask = malig.obs["group"] == group
        x = umap[mask.values, 0]
        y = umap[mask.values, 1]
        col = GROUP_COLORS[group]
        edge = to_rgba(col, 0.25)
        ax.scatter(x, y, s=DOT_SIZES[group], c=col,
                   rasterized=True, linewidths=0.04, edgecolors=edge,
                   alpha=DOT_ALPHAS[group])

        n = group_counts.get(group, 0)
        ax.set_title(f"{group}\n(n={n:,}, {n/total*100:.1f}%)",
                     fontsize=13, fontweight="bold", pad=8)
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ["top", "right"]:
            ax.spines[sp].set_visible(False)

    fig.suptitle("Malignant Cells by Experimental Group — UMAP (V3)",
                 fontsize=16, fontweight="bold", y=1.02)

    out = os.path.join(PROJECT, "figures", "01_umap_by_group_panels.png")
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white", edgecolor="none")
    plt.close(fig)
    print(f"✓ {out}  ({os.path.getsize(out):,} bytes)")


# ═══════════════════════════════════════════════════════════════
if __name__ == "__main__":
    plot_cluster_umap()
    plot_group_panels()
    print("Done.")



