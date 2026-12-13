#!/usr/bin/env python3
"""
Regenerate stage02 01_umap_by_cluster + umap_by_group_panels
from scvi_gpu_final.h5ad (full 151K-cell dataset) with larger dots.

Input:  newAnno/stage01_qc_integration/outputs/rds/scvi_gpu_final.h5ad
Output: stage02 outputs/figures/01_umap_by_cluster.{png,pdf}
        stage02 outputs/figures/umap_by_group_panels.{png,pdf}
        figures/01_umap_by_cluster.png
        figures/01_umap_by_group_panels.png

Also regenerates stage06 malignant V3 figures:
        stage06 outputs/figures/01_malig_subcluster_umap_v3.{png,pdf}
        stage06 outputs/figures/02_malig_cluster_umap_v3.{png,pdf}
        stage06 outputs/figures/02b_malig_group_umap_panels_v3.{png,pdf}
        figures/02_malig_subcluster_umap_v3.png
        figures/02_malig_cluster_umap_v3.png
        figures/02b_malig_group_umap_panels_v3.png

Palette: analysis/scripts/unified_palette.py
"""

import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import to_rgba, to_hex
import numpy as np
import os
import shutil

PROJECT = r"D:\wisp-sci\ScMice\newAnno"
exec(open(os.path.join(PROJECT, "analysis", "scripts", "unified_palette.py"),
         encoding="utf-8").read())

STAGE02_DIR = os.path.join(PROJECT, "stage02_cell_annotation",
                           "outputs", "figures")
STAGE06_DIR = os.path.join(PROJECT, "stage06_malignant_subcluster",
                           "outputs", "figures")
FIG_DIR = os.path.join(PROJECT, "figures")
os.makedirs(STAGE02_DIR, exist_ok=True)
os.makedirs(STAGE06_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)


# ═══════════════════════════════════════════════════════════════
# Part A: Stage02 — Full dataset (151K cells)
# ═══════════════════════════════════════════════════════════════

def _hierarchical_cluster_colors(adata):
    """Build an 18-color palette for Leiden clusters, grouped by cell type.
    Clusters of the same cell type share a base hue; shades differentiate them.
    Returns (cluster_colors, leiden_ct_map, ct_order, leiden_sizes)."""
    leiden_ct = adata.obs.groupby('leiden', observed=True)['cell_type_refined'].agg(
        lambda x: x.mode().iloc[0] if len(x.mode()) > 0 else 'unknown').to_dict()
    leiden_sizes = {k: (adata.obs['leiden'] == k).sum() for k in leiden_ct}

    def _blend(h, factor):
        r, g, b, _ = to_rgba(h)
        if factor >= 1:
            r += (1 - r) * (factor - 1) * 0.6
            g += (1 - g) * (factor - 1) * 0.6
            b += (1 - b) * (factor - 1) * 0.6
        else:
            r *= factor; g *= factor; b *= factor
        return to_hex((r, g, b))

    ct_groups = {}
    for k in sorted(leiden_ct, key=int):
        ct_groups.setdefault(leiden_ct[k], []).append(k)
    for ct in ct_groups:
        ct_groups[ct].sort(key=lambda k: leiden_sizes[k], reverse=True)

    cluster_colors = {}
    for ct, clusters in ct_groups.items():
        base = CELLTYPE_COLORS.get(ct, '#888888')
        if ct == 'Astrocyte':
            base = CELLTYPE_COLORS['Astrocyte']
        n = len(clusters)
        if n == 1:
            cluster_colors[clusters[0]] = base
        elif n == 2:
            cluster_colors[clusters[0]] = _blend(base, 1.0)
            cluster_colors[clusters[1]] = _blend(base, 1.35)
        elif n == 3:
            cluster_colors[clusters[0]] = _blend(base, 0.75)
            cluster_colors[clusters[1]] = _blend(base, 1.0)
            cluster_colors[clusters[2]] = _blend(base, 1.35)
        elif n == 4:
            cluster_colors[clusters[0]] = _blend(base, 0.65)
            cluster_colors[clusters[1]] = _blend(base, 0.85)
            cluster_colors[clusters[2]] = _blend(base, 1.0)
            cluster_colors[clusters[3]] = _blend(base, 1.30)

    ct_order = ['Malignant', 'Macrophage', 'Microglia', 'T_cell', 'Endothelial',
                'Pericyte', 'Astrocyte', 'Reactive_Astrocyte', 'B_cell', 'Neutrophil', 'Dendritic']
    return cluster_colors, leiden_ct, ct_order, leiden_sizes


def plot_stage02_cluster_umap():
    """01_umap_by_cluster: 18 Leiden clusters, hierarchical palette per cell type"""
    h5ad = os.path.join(PROJECT, "stage01_qc_integration",
                        "outputs", "rds", "scvi_gpu_final.h5ad")
    adata = sc.read_h5ad(h5ad)
    umap = adata.obsm["X_umap"]
    print(f"[Stage02] Loaded: {adata.shape[0]:,} cells, "
          f"{adata.obs['leiden'].nunique()} clusters")

    cluster_colors, leiden_ct, ct_order, leiden_sizes = \
        _hierarchical_cluster_colors(adata)

    plot_order = sorted(cluster_colors, key=lambda k: leiden_sizes[k], reverse=True)

    fig, ax = plt.subplots(figsize=(18, 14))
    ax.set_facecolor("white")

    for cl in plot_order:
        mask = adata.obs["leiden"] == cl
        col = cluster_colors[cl]
        ax.scatter(umap[mask.values, 0], umap[mask.values, 1],
                   s=6, c=col, alpha=0.60, rasterized=True,
                   linewidths=0.05, edgecolors=to_rgba(col, 0.15))

    for cl in sorted(cluster_colors, key=int):
        mask = adata.obs["leiden"] == cl
        ax.text(umap[mask.values, 0].mean(), umap[mask.values, 1].mean(),
                f"C{cl}", fontsize=9, fontweight="bold", ha="center", va="center",
                bbox=dict(boxstyle="round,pad=0.2", facecolor="white",
                          edgecolor=cluster_colors[cl], linewidth=1.2, alpha=0.90))

    # Grouped legend
    handles = []
    for ct in ct_order:
        cl_list = [k for k, v in leiden_ct.items() if v == ct
                   or (ct == 'Astrocyte' and v == 'Astrocyte')]
        if not cl_list:
            continue
        cl_list.sort(key=int)
        for cl in cl_list:
            handles.append(mpatches.Patch(color=cluster_colors[cl],
                                           label=f"C{cl} ({leiden_sizes[cl]:,})"))
        handles.append(mpatches.Patch(color='none', label=''))

    ax.legend(handles=handles[:-1], title="Clusters by Cell Type",
              loc="center left", bbox_to_anchor=(1.02, 0.5),
              fontsize=7.5, title_fontsize=9, markerscale=3.5,
              frameon=False, ncols=1, handlelength=1.5, handleheight=1.2)

    ax.set_title(f"UMAP by Leiden Cluster (18 clusters, n={adata.shape[0]:,})",
                 fontsize=15, fontweight="bold", pad=12)
    ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
    ax.set_xticks([]); ax.set_yticks([])
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.margins(0.02)

    for fmt in ["png", "pdf"]:
        path = os.path.join(STAGE02_DIR, f"01_umap_by_cluster.{fmt}")
        fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white")
        print(f"  {path} ({os.path.getsize(path):,} bytes)")
    plt.close(fig)

    shutil.copy(os.path.join(STAGE02_DIR, "01_umap_by_cluster.png"),
                os.path.join(FIG_DIR, "01_umap_by_cluster.png"))
    print("  → figures/01_umap_by_cluster.png")


def plot_stage02_group_panels():
    """umap_by_group_panels: 1×4 group UMAP on full dataset"""
    h5ad = os.path.join(PROJECT, "stage01_qc_integration",
                        "outputs", "rds", "scvi_gpu_final.h5ad")
    adata = sc.read_h5ad(h5ad)
    umap = adata.obsm["X_umap"]

    GROUP_ORDER = ["Wildtype", "CIN", "Treat", "Relapse"]
    group_counts = adata.obs["group"].value_counts()
    total = adata.shape[0]

    DOT_SIZES  = {"Wildtype": 1.5, "CIN": 2.0, "Treat": 1.2, "Relapse": 1.5}
    DOT_ALPHAS = {"Wildtype": 0.60, "CIN": 0.60, "Treat": 0.55, "Relapse": 0.60}

    fig, axes = plt.subplots(1, 4, figsize=(28, 7), dpi=300)
    fig.patch.set_facecolor("white")

    for i, (group, ax) in enumerate(zip(GROUP_ORDER, axes)):
        ax.set_facecolor("white")
        ax.scatter(umap[:, 0], umap[:, 1], s=0.3, c="#e8e8e8",
                   rasterized=True, linewidths=0, alpha=0.30)

        mask = adata.obs["group"] == group
        col = GROUP_COLORS[group]
        ax.scatter(umap[mask.values, 0], umap[mask.values, 1],
                   s=DOT_SIZES[group], c=col, alpha=DOT_ALPHAS[group],
                   rasterized=True, linewidths=0.03,
                   edgecolors=to_rgba(col, 0.20))

        n = group_counts.get(group, 0)
        ax.set_title(f"{group}\n(n={n:,}, {n/total*100:.1f}%)",
                     fontsize=13, fontweight="bold", pad=8)
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ["top", "right"]:
            ax.spines[sp].set_visible(False)

    fig.suptitle("All Cells by Experimental Group — UMAP",
                 fontsize=16, fontweight="bold", y=1.02)

    for fmt in ["png", "pdf"]:
        path = os.path.join(STAGE02_DIR, f"umap_by_group_panels.{fmt}")
        fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white",
                    edgecolor="none")
        print(f"  {path} ({os.path.getsize(path):,} bytes)")
    plt.close(fig)

    shutil.copy(os.path.join(STAGE02_DIR, "umap_by_group_panels.png"),
                os.path.join(FIG_DIR, "01_umap_by_group_panels.png"))
    print("  → figures/01_umap_by_group_panels.png")


# ═══════════════════════════════════════════════════════════════
# Part B: Stage06 — Malignant V3 subset (54K cells)
# ═══════════════════════════════════════════════════════════════

def plot_stage06_subcluster_umap():
    """01_malig_subcluster_umap_v3: SC0–SC15 on V3 malignant subset"""
    h5ad = os.path.join(PROJECT, "stage01_qc_integration",
                        "outputs", "rds", "malignant_subset_v3.h5ad")
    malig = sc.read_h5ad(h5ad)
    umap = malig.obsm["X_umap"]

    sc_order = sorted(malig.obs["malig_subcluster"].unique(),
                       key=lambda x: int(x.replace("SC", "")))
    sizes = malig.obs["malig_subcluster"].value_counts()
    plot_order = list(sizes.index)

    S_VAL = 30; A_VAL = 0.60

    fig, ax = plt.subplots(figsize=(18, 13))
    ax.set_facecolor("white")

    for sc_id in plot_order:
        mask = malig.obs["malig_subcluster"] == sc_id
        col = SUB_CLUSTER_COLORS[sc_id]
        ax.scatter(umap[mask.values, 0], umap[mask.values, 1],
                   s=S_VAL, c=col, alpha=A_VAL, rasterized=True,
                   linewidths=0.06, edgecolors=to_rgba(col, 0.18))

    for sc_id in sc_order:
        mask = malig.obs["malig_subcluster"] == sc_id
        ax.text(umap[mask.values, 0].mean(), umap[mask.values, 1].mean(),
                sc_id.replace("SC", ""), fontsize=11, fontweight="bold",
                ha="center", va="center",
                bbox=dict(boxstyle="round,pad=0.3", facecolor="white",
                          edgecolor=SUB_CLUSTER_COLORS[sc_id],
                          linewidth=1.6, alpha=0.90))

    handles = [mpatches.Patch(color=SUB_CLUSTER_COLORS[s], label=s)
               for s in sc_order]
    ax.legend(handles=handles, title="Malignant Subcluster (V3)",
              loc="center left", bbox_to_anchor=(1.02, 0.5),
              fontsize=9, title_fontsize=10, markerscale=4, frameon=False, ncols=1)
    ax.set_title(f"Malignant Subclusters — UMAP (V3, n={malig.shape[0]:,})",
                 fontsize=15, fontweight="bold", pad=12)
    ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
    ax.set_xticks([]); ax.set_yticks([])
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.margins(0.02)

    for fmt in ["png", "pdf"]:
        path = os.path.join(STAGE06_DIR, f"01_malig_subcluster_umap_v3.{fmt}")
        fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white")
        print(f"  {path} ({os.path.getsize(path):,} bytes)")
    plt.close(fig)

    shutil.copy(os.path.join(STAGE06_DIR, "01_malig_subcluster_umap_v3.png"),
                os.path.join(FIG_DIR, "02_malig_subcluster_umap_v3.png"))
    print("  → figures/02_malig_subcluster_umap_v3.png")


def plot_stage06_cluster_umap():
    """02_malig_cluster_umap_v3: C0/C6/C7 on V3 malignant subset (C13 removed)"""
    h5ad = os.path.join(PROJECT, "stage01_qc_integration",
                        "outputs", "rds", "malignant_subset_v3.h5ad")
    malig = sc.read_h5ad(h5ad)
    umap = malig.obsm["X_umap"]

    malig.obs["cluster_label"] = "C" + malig.obs["leiden"].astype(str)
    # cluster_order derived from actual data (C13 excluded from V3 subset)
    cluster_order = sorted(malig.obs["cluster_label"].unique(), key=lambda x: int(x[1:]))
    c_sizes = malig.obs["cluster_label"].value_counts()

    fig, ax = plt.subplots(figsize=(16, 12))
    ax.set_facecolor("white")

    for cl in reversed(cluster_order):
        mask = malig.obs["cluster_label"] == cl
        col = PARENT_CLUSTER_COLORS[cl]
        ax.scatter(umap[mask.values, 0], umap[mask.values, 1],
                   s=30, c=col, alpha=0.55, rasterized=True,
                   linewidths=0.06, edgecolors=to_rgba(col, 0.15))

    for cl in cluster_order:
        mask = malig.obs["cluster_label"] == cl
        ax.text(umap[mask.values, 0].mean(), umap[mask.values, 1].mean(),
                f"{cl}\n({mask.sum():,})", fontsize=12, fontweight="bold",
                ha="center", va="center",
                bbox=dict(boxstyle="round,pad=0.35", facecolor="white",
                          edgecolor=PARENT_CLUSTER_COLORS[cl],
                          linewidth=2.0, alpha=0.92))

    handles = [mpatches.Patch(color=PARENT_CLUSTER_COLORS[cl],
                               label=f"{cl} ({c_sizes.get(cl, 0):,} cells)")
               for cl in cluster_order]
    ax.legend(handles=handles, title="Malignant Clusters",
              loc="center left", bbox_to_anchor=(1.02, 0.5),
              fontsize=10, title_fontsize=11, markerscale=4, frameon=False)
    ax.set_title(f"Malignant Cells by Leiden Cluster — UMAP "
                 f"(V3, n={malig.shape[0]:,})",
                 fontsize=15, fontweight="bold", pad=12)
    ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
    ax.set_xticks([]); ax.set_yticks([])
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.margins(0.02)

    for fmt in ["png", "pdf"]:
        path = os.path.join(STAGE06_DIR, f"02_malig_cluster_umap_v3.{fmt}")
        fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white")
        print(f"  {path} ({os.path.getsize(path):,} bytes)")
    plt.close(fig)

    shutil.copy(os.path.join(STAGE06_DIR, "02_malig_cluster_umap_v3.png"),
                os.path.join(FIG_DIR, "02_malig_cluster_umap_v3.png"))
    print("  → figures/02_malig_cluster_umap_v3.png")


def plot_stage06_group_panels():
    """02b_malig_group_umap_panels_v3: 1×4 group UMAP on V3 malignant subset"""
    h5ad = os.path.join(PROJECT, "stage01_qc_integration",
                        "outputs", "rds", "malignant_subset_v3.h5ad")
    malig = sc.read_h5ad(h5ad)
    umap = malig.obsm["X_umap"]

    GROUP_ORDER = ["Wildtype", "CIN", "Treat", "Relapse"]
    DOT_SIZES  = {"Wildtype": 2.0, "CIN": 4.5, "Treat": 55, "Relapse": 2.5}
    DOT_ALPHAS = {"Wildtype": 0.65, "CIN": 0.65, "Treat": 0.75, "Relapse": 0.65}
    group_counts = malig.obs["group"].value_counts()
    total = malig.shape[0]

    fig, axes = plt.subplots(1, 4, figsize=(28, 7), dpi=300)
    fig.patch.set_facecolor("white")

    for i, (group, ax) in enumerate(zip(GROUP_ORDER, axes)):
        ax.set_facecolor("white")
        ax.scatter(umap[:, 0], umap[:, 1], s=0.8, c="#e8e8e8",
                   rasterized=True, linewidths=0, alpha=0.35)

        mask = malig.obs["group"] == group
        col = GROUP_COLORS[group]
        ax.scatter(umap[mask.values, 0], umap[mask.values, 1],
                   s=DOT_SIZES[group], c=col, alpha=DOT_ALPHAS[group],
                   rasterized=True, linewidths=0.04,
                   edgecolors=to_rgba(col, 0.25))

        n = group_counts.get(group, 0)
        ax.set_title(f"{group}\n(n={n:,}, {n/total*100:.1f}%)",
                     fontsize=13, fontweight="bold", pad=8)
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ["top", "right"]:
            ax.spines[sp].set_visible(False)

    fig.suptitle("Malignant Cells by Experimental Group — UMAP (V3)",
                 fontsize=16, fontweight="bold", y=1.02)

    for fmt in ["png", "pdf"]:
        path = os.path.join(STAGE06_DIR,
                            f"02b_malig_group_umap_panels_v3.{fmt}")
        fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white",
                    edgecolor="none")
        print(f"  {path} ({os.path.getsize(path):,} bytes)")
    plt.close(fig)

    shutil.copy(os.path.join(STAGE06_DIR,
                             "02b_malig_group_umap_panels_v3.png"),
                os.path.join(FIG_DIR, "02b_malig_group_umap_panels_v3.png"))
    print("  → figures/02b_malig_group_umap_panels_v3.png")


# ═══════════════════════════════════════════════════════════════
if __name__ == "__main__":
    print("=" * 60)
    print("Stage02: Full dataset figures")
    print("=" * 60)
    plot_stage02_cluster_umap()
    plot_stage02_group_panels()

    print("\n" + "=" * 60)
    print("Stage06: Malignant V3 subset figures")
    print("=" * 60)
    plot_stage06_subcluster_umap()
    plot_stage06_cluster_umap()
    plot_stage06_group_panels()

    print("\nDone — 5 figures generated × 2 formats × 2 locations.")




