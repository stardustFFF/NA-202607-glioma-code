"""
analyze_cellchat_hub_cross_v3.py
=================================
通讯 hub × 衰老 hub 交叉分析 (V3, 修正版)

通讯度来源: CellChat ctcl 18 组 per-cluster net_count_matrix
  - Malignant_0/6/7 的通讯度按 orig_cluster 映射到其所属 SC:
    SC 的通讯度 = sum(Malignant_<orig> 与所有组的互作) × SC 在 orig 中的占比
衰老来源: subcluster_senescence_hub_analysis_v3.csv

输出:
  - 表格: sc_communication_senescence_cross_v3.csv
  - 图 24a: 通讯 out-degree vs 衰老分数 (hub 标注)
"""
import pandas as pd
import numpy as np
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
import warnings
warnings.filterwarnings("ignore")

PROJECT = r"D:\wisp-sci\ScMice\newAnno"
CC = os.path.join(PROJECT, "stage04_cell_communication", "outputs", "cellchat")
TBL = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "tables")
FIG = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "figures")
FIG_TOP = os.path.join(PROJECT, "figures")
os.makedirs(TBL, exist_ok=True); os.makedirs(FIG, exist_ok=True); os.makedirs(FIG_TOP, exist_ok=True)

exec(open(os.path.join(PROJECT, "analysis", "scripts", "unified_palette.py"),
          encoding="utf-8").read())

HUB_COLORS = {"SC12": "#E64B35", "SC8": "#8E44AD", "SC1": "#FFD92F"}

def save_fig(fig, name):
    for ext in ["png", "pdf"]:
        fig.savefig(os.path.join(FIG, f"{name}.{ext}"), dpi=300,
                    bbox_inches="tight", facecolor="white", edgecolor="none")
    fig.savefig(os.path.join(FIG_TOP, f"{name}.png"), dpi=300,
                bbox_inches="tight", facecolor="white", edgecolor="none")
    plt.close(fig)
    print(f"  saved {name}")

# ── 1. Load net_count_matrix (18 per-cluster groups) ──
net_path = os.path.join(CC, "cellchat_v3_ctcl_extract", "net_count_matrix.csv")
if not os.path.exists(net_path):
    net_path = os.path.join(CC, "cellchat_v3_ctcl_extract", "net_count_matrix.csv")
nc = pd.read_csv(net_path, index_col=0)
print(f"Net count matrix: {nc.shape} ({nc.index.tolist()})")

# ── 2. SC -> orig_cluster mapping (from malignant subset obs) ──
import scanpy as sc
malig = sc.read_h5ad(os.path.join(PROJECT, "stage01_qc_integration",
                                  "outputs", "rds", "malignant_subset_v3.h5ad"))
obs = malig.obs
sc_order = sorted(obs['malig_subcluster'].unique(), key=lambda x: int(x.replace('SC', '')))
sc_orig_frac = pd.crosstab(obs['malig_subcluster'], obs['orig_cluster'], normalize='index')
sc_orig_frac = sc_orig_frac.reindex(sc_order)
print(f"\nSC → orig cluster fraction (head):")
print(sc_orig_frac.head(3).round(3).to_string())

# ── 3. Per-cluster communication degrees from net matrix ──
# out-degree = row sum (source), in-degree = col sum (target)
out_deg = nc.sum(axis=1)
in_deg = nc.sum(axis=0)
mal_groups = [g for g in nc.index if g.startswith("Malignant")]
print(f"\nMalignant groups: {mal_groups}")

# ── 4. Map Malignant_<orig> communication to SCs (proportional by orig fraction) ──
sc_comm = pd.DataFrame(index=sc_order)
sc_comm['out_degree'] = 0.0
sc_comm['in_degree'] = 0.0
for g in mal_groups:
    orig = g.split('_')[-1]  # '0','6','7'
    if orig not in sc_orig_frac.columns:
        continue
    frac = sc_orig_frac[orig].fillna(0)
    sc_comm['out_degree'] += frac * out_deg.get(g, 0)
    sc_comm['in_degree'] += frac * in_deg.get(g, 0)
sc_comm['total_comm'] = sc_comm['out_degree'] + sc_comm['in_degree']

# ── 5. Merge with senescence ──
sen = pd.read_csv(os.path.join(TBL, "subcluster_senescence_hub_analysis_v3.csv"), index_col=0)
sen.index = [f"SC{int(str(s).replace('SC', ''))}" if 'SC' in str(s) else str(s) for s in sen.index]
cross = sen.join(sc_comm, how='left')
cross = cross.dropna(subset=['SenMayo_score'])
cross['SC'] = cross.index
cross = cross.sort_values('total_comm', ascending=False)

print("\n=== Communication × Senescence cross table ===")
show_cols = ['n_cells', 'SenMayo_score_z', 'SASP_score_z', 'Senescence_composite_z',
             'out_degree', 'in_degree', 'total_comm']
show_cols = [c for c in show_cols if c in cross.columns]
print(cross[show_cols].round(3).to_string())
cross.to_csv(os.path.join(TBL, "sc_communication_senescence_cross_v3.csv"))

# ── 6. Figure: communication vs senescence ──
fig, axes = plt.subplots(1, 2, figsize=(13, 6))
for ax, xcol, xlab in [
    (axes[0], 'SenMayo_score_z', 'SenMayo score (z)'),
    (axes[1], 'Senescence_composite_z', 'Senescence composite (z)'),
]:
    for _, r in cross.iterrows():
        s = r['SC']
        if s in HUB_COLORS:
            ax.scatter(r[xcol], r['total_comm'], s=130, color=HUB_COLORS[s],
                       edgecolor='black', linewidth=0.8, zorder=4)
            ax.annotate(s, (r[xcol], r['total_comm']), textcoords='offset points',
                        xytext=(7, 5), fontsize=9, fontweight='bold', color=HUB_COLORS[s])
        else:
            ax.scatter(r[xcol], r['total_comm'], s=60, color='#B0B0B0',
                       edgecolor='white', linewidth=0.4, alpha=0.85, zorder=3)
            ax.annotate(s, (r[xcol], r['total_comm']), textcoords='offset points',
                        xytext=(5, 4), fontsize=7, color='#666666')
    m, b = np.polyfit(cross[xcol], cross['total_comm'], 1)
    xs = np.linspace(cross[xcol].min(), cross[xcol].max(), 50)
    r_val = np.corrcoef(cross[xcol], cross['total_comm'])[0, 1]
    ax.plot(xs, m * xs + b, color='#555555', lw=1.8, ls='--', alpha=0.7,
            label=f'trend (r={r_val:.2f})')
    ax.set_xlabel(xlab, fontsize=10)
    ax.set_ylabel('CellChat communication involving SC', fontsize=10)
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(frameon=False, fontsize=8.5)
fig.suptitle('Communication activity vs senescence in malignant subclusters (V3)', fontsize=12, fontweight='bold')
fig.tight_layout(rect=[0, 0, 1, 0.94])
save_fig(fig, '24a_communication_vs_senescence_v3')

print("\nDONE")
