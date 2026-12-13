"""
figure_trajectory_v3.py
=========================
Trajectory 核心图 (V3, C0+C6+C7, 53,265 cells) — 对应旧 v2 缺失图

  12_trajectory_gene_dynamics_v3   — 轨迹基因动态 (Mki67/Cdkn1a/SenMayo along pt)
  13_paga_stage_transition_v3      — PAGA 阶段转换 (stage overlay)
  19_subcluster_pseudotime_v3      — 子簇伪时间箱线/小提琴
  19b_slingshot_trajectory_v3      — Slingshot 轨迹 (SC8 高亮)
  21a_monocle3_subcluster_v3       — Monocle3 UMAP 按 SC
  21b_monocle3_stage_v3            — Monocle3 UMAP 按阶段
  21c_monocle3_senmayo_v3          — Monocle3 UMAP 按 SenMayo
  21d_monocle3_pt_v3               — Monocle3 UMAP 按伪时间
  21e_monocle3_neftel_v3           — Monocle3 UMAP 按 Neftel state
  23_cluster_monocle3_ridge_v3     — cluster monocle3 伪时间 ridge
  26_slingshot_lineages_ridge_v3   — slingshot lineages ridge
  31_paga_connectivity_heatmaps_v3 — PAGA 连接热图
  32_paga_umap_overlay_v3          — PAGA overlay on UMAP

配色: unified_palette + SC 色 (SUB_CLUSTER_COLORS) + stage 色 (GROUP_COLORS)
输出: PNG -> newAnno/figures + stage06; PDF -> stage06
"""
import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import to_rgba
import os
import warnings
warnings.filterwarnings("ignore")

PROJECT = r"D:\wisp-sci\ScMice\newAnno"
exec(open(os.path.join(PROJECT, "analysis", "scripts", "unified_palette.py"),
          encoding="utf-8").read())

H5AD = os.path.join(PROJECT, "stage01_qc_integration", "outputs", "rds", "malignant_subset_v3.h5ad")
FIG = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "figures")
FIG_TOP = os.path.join(PROJECT, "figures")
os.makedirs(FIG, exist_ok=True); os.makedirs(FIG_TOP, exist_ok=True)

try:
    # --- figure style (portable) ---
    # The published style module is resolved at run time instead of being
    # pinned to one machine: $FIGURE_STYLE_RUNTIME, then a runtime.py or
    # kernel.py shipped inside this repository, then the Wisp skills
    # toolchain if installed. When none is found the script still runs,
    # with a warning and matplotlib defaults, exactly as the original
    # try/except fallback did.
    def _load_figure_style():
        import os
        from pathlib import Path

        cands = []
        env = os.environ.get("FIGURE_STYLE_RUNTIME")
        if env:
            cands.append(Path(env))
        here = Path(__file__).resolve()
        for up in here.parents:
            cands.append(up / "figure-style" / "runtime.py")
            cands.append(up / "figure-style" / "kernel.py")
            if up.name == "NA202607_code":
                break
        cands.append(Path.home() / "wisp-science" / "skills"
                     / "figure-style" / "runtime.py")
        for c in cands:
            if c.is_file():
                g = {"__name__": "_figure_style"}
                exec(compile(c.read_text(encoding="utf-8"), str(c), "exec"), g)
                if "apply_figure_style" in g:
                    return g["apply_figure_style"]
        return None


    _style = _load_figure_style()
    if _style is None:
        import sys as _sys
        print("[figure-style] style module not found; matplotlib defaults. "
              "Set FIGURE_STYLE_RUNTIME to reproduce the published look.",
              file=_sys.stderr)

        def apply_figure_style(*a, **k):
            return None
    else:
        apply_figure_style = _style
    apply_figure_style()
except Exception:
    pass

STAGE_ORDER = ['WT', 'CIN', 'Treat', 'Relapse']
STAGE_COLORS = {
    'WT': GROUP_COLORS['Wildtype'], 'CIN': GROUP_COLORS['CIN'],
    'Treat': GROUP_COLORS['Treat'], 'Relapse': GROUP_COLORS['Relapse'],
}
SC8_COLOR = '#F39B7F'

def save_fig(fig, name):
    for ext in ["png", "pdf"]:
        fig.savefig(os.path.join(FIG, f"{name}.{ext}"), dpi=300,
                    bbox_inches="tight", facecolor="white", edgecolor="none")
    fig.savefig(os.path.join(FIG_TOP, f"{name}.png"), dpi=300,
                bbox_inches="tight", facecolor="white", edgecolor="none")
    plt.close(fig)
    print(f"  saved {name}")

print("Loading ...")
malig = sc.read_h5ad(H5AD)
obs = malig.obs
umap = malig.obsm['X_umap']
sc_order = sorted(obs['malig_subcluster'].unique(), key=lambda x: int(x.replace('SC', '')))

# SC colors from palette (fallback tab20)
if 'SUB_CLUSTER_COLORS' in dir():
    SC_COLORS = {s: SUB_CLUSTER_COLORS.get(s, '#888888') for s in sc_order}
else:
    tab20 = plt.get_cmap('tab20').colors
    SC_COLORS = {s: to_rgba(tab20[i % 20]) for i, s in enumerate(sc_order)}

# ═══════════ 12: trajectory gene dynamics ═══════════
print("12 trajectory gene dynamics ...")
fig, axes = plt.subplots(1, 3, figsize=(16, 5))
pt = obs['monocle3_pseudotime'].values
valid_pt12 = ~np.isnan(pt)
for ax, gene, color, title in [
    (axes[0], 'Mki67', '#00A087', 'Proliferation (Mki67)'),
    (axes[1], 'Cdkn1a', '#E64B35', 'Senescence (Cdkn1a)'),
    (axes[2], 'SenMayo_score', '#F39B7F', 'SenMayo module'),
]:
    if gene in malig.var_names:
        expr = malig[:, gene].X.toarray().flatten()
    else:
        expr = obs[gene].values
    # binned means along pseudotime (drop NaN pt)
    pt_v = pt[valid_pt12]
    expr_v = expr[valid_pt12]
    bins = np.quantile(pt_v, np.linspace(0, 1, 21))
    idx = np.digitize(pt_v, bins[1:-1])
    means = [expr_v[idx == i].mean() if (idx == i).any() else np.nan for i in range(20)]
    xs = (bins[:-1] + bins[1:]) / 2
    ax.plot(xs, means, color=color, lw=2.2, marker='o', ms=4)
    # SC8 overlay
    sc8m = obs['malig_subcluster'] == 'SC8'
    ax.scatter(pt[sc8m & valid_pt12], expr[sc8m & valid_pt12], s=1, alpha=0.05, color=SC8_COLOR)
    ax.set_xlabel('Monocle3 pseudotime', fontsize=9)
    ax.set_ylabel('Expression / score', fontsize=9)
    ax.set_title(title, fontsize=11, fontweight='bold')
    ax.spines[['top', 'right']].set_visible(False)
fig.suptitle('Trajectory gene dynamics along Monocle3 pseudotime (V3)', fontsize=12, fontweight='bold')
fig.tight_layout(rect=[0, 0, 1, 0.92])
save_fig(fig, '12_trajectory_gene_dynamics_v3')

# ═══════════ 13: PAGA stage transition ═══════════
print("13 paga stage transition ...")
fig, ax = plt.subplots(figsize=(9, 8))
sc.tl.draw_graph(malig, init_pos='paga', random_state=42) if False else None
if 'paga' in malig.uns:
    conn = malig.uns['paga']['connectivities'].toarray()
    import networkx as nx
    G = nx.from_numpy_array(conn)
    G = nx.relabel_nodes(G, {i: s for i, s in enumerate(sc_order)})
    pos = nx.spring_layout(G, seed=42, k=0.55, iterations=200)
    dom_stage = obs.groupby('malig_subcluster')['progression_stage_v4'].agg(
        lambda x: x.mode().iloc[0])
    node_colors = [STAGE_COLORS[dom_stage[s]] for s in sc_order]
    node_sizes = [150 + int((obs['malig_subcluster'] == s).sum()) * 0.015 for s in sc_order]
    for u, v in G.edges():
        w = G[u][v]['weight']
        if w > 0.25:
            nx.draw_networkx_edges(G, pos, edgelist=[(u, v)], width=w * 2.5,
                                   alpha=0.4, edge_color='#888888', ax=ax)
    nx.draw_networkx_nodes(G, pos, node_size=node_sizes, node_color=node_colors,
                           edgecolors='white', linewidths=1.2, ax=ax)
    for s in sc_order:
        ax.text(pos[s][0], pos[s][1] + 0.05, s, ha='center', fontsize=8, fontweight='bold',
                bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='#CCCCCC', lw=0.5, alpha=0.9))
    ax.set_xticks([]); ax.set_yticks([])
    handles = [mpatches.Patch(color=STAGE_COLORS[s], label=s) for s in STAGE_ORDER]
    ax.legend(handles=handles, loc='lower left', fontsize=8.5, frameon=False,
              title='Dominant stage')
    ax.set_title('PAGA network by dominant stage (V3)', fontsize=12, fontweight='bold')
    for sp in ax.spines.values():
        sp.set_visible(False)
save_fig(fig, '13_paga_stage_transition_v3')

# ═══════════ 19: subcluster pseudotime violin ═══════════
print("19 subcluster pseudotime ...")
fig, ax = plt.subplots(figsize=(13, 6))
data = [obs.loc[obs['malig_subcluster'] == s, 'monocle3_pseudotime'].values for s in sc_order]
parts = ax.violinplot(data, positions=range(len(sc_order)), showmedians=True, widths=0.8)
for i, body in enumerate(parts['bodies']):
    body.set_facecolor(SC_COLORS[sc_order[i]])
    body.set_alpha(0.75)
parts['cmedians'].set_color('black')
ax.set_xticks(range(len(sc_order)))
ax.set_xticklabels(sc_order, rotation=90, fontsize=8)
ax.set_ylabel('Monocle3 pseudotime', fontsize=10)
ax.set_title('Subcluster pseudotime distribution (V3)', fontsize=12, fontweight='bold')
ax.spines[['top', 'right']].set_visible(False)
save_fig(fig, '19_subcluster_pseudotime_v3')

# ═══════════ 19b: slingshot trajectory (SC8 highlight) ═══════════
print("19b slingshot trajectory ...")
fig, ax = plt.subplots(figsize=(9, 8))
# base UMAP
for s in sc_order:
    m = obs['malig_subcluster'] == s
    alpha = 0.5 if s == 'SC8' else 0.25
    size = 3.0 if s == 'SC8' else 1.2
    ax.scatter(umap[m.values, 0], umap[m.values, 1], s=size, c=SC_COLORS[s],
               alpha=alpha, rasterized=True)
# slingshot lineages (if stored)
for i in range(1, 8):
    col = f'slingshot_pt_{i}'
    if col in obs.columns:
        m = obs[col].notna()
        # colour by lineage pseudotime
        sc_pts = ax.scatter(umap[m.values, 0], umap[m.values, 1], c=obs.loc[m, col],
                            cmap='viridis', s=0.5, alpha=0.1, rasterized=True)
ax.set_xlabel('UMAP1'); ax.set_ylabel('UMAP2')
ax.set_xticks([]); ax.set_yticks([])
ax.set_title('Slingshot trajectories on UMAP (V3, SC8 highlighted pink)', fontsize=12, fontweight='bold')
for sp in ax.spines.values():
    sp.set_visible(False)
save_fig(fig, '19b_slingshot_trajectory_v3')

# ═══════════ 21 series: monocle3 UMAP ═══════════
def monocle3_umap(color_col, cmap_name, title, filename, vmin=None, vmax=None):
    fig, ax = plt.subplots(figsize=(10, 8))
    if color_col in obs.columns and obs[color_col].dtype.name in ('category', 'object', 'bool'):
        cats = obs[color_col].cat.categories if hasattr(obs[color_col], 'cat') else obs[color_col].unique()
        if color_col == 'malig_subcluster':
            for s in sc_order:
                m = obs[color_col] == s
                ax.scatter(umap[m.values, 0], umap[m.values, 1], s=1.5,
                           c=SC_COLORS[s], alpha=0.6, rasterized=True, label=s)
            ax.legend(fontsize=6, markerscale=4, ncol=4, loc='center left',
                      bbox_to_anchor=(1.01, 0.5), frameon=False)
        elif color_col == 'progression_stage_v4':
            for s in STAGE_ORDER:
                m = obs[color_col] == s
                ax.scatter(umap[m.values, 0], umap[m.values, 1], s=1.5,
                           c=STAGE_COLORS[s], alpha=0.6, rasterized=True,
                           label=f'{s} (n={m.sum():,})')
            ax.legend(fontsize=8, markerscale=4, loc='center left',
                      bbox_to_anchor=(1.01, 0.5), frameon=False)
        elif color_col == 'Neftel_state':
            neftel_colors = {'AC': '#E64B35', 'MES': '#4DBBD5', 'NPC': '#4DAF4A', 'OPC': '#FFD92F'}
            for st in obs[color_col].unique():
                m = obs[color_col] == st
                ax.scatter(umap[m.values, 0], umap[m.values, 1], s=1.5,
                           c=neftel_colors.get(st, '#888888'), alpha=0.6,
                           rasterized=True, label=f'{st} (n={m.sum():,})')
            ax.legend(fontsize=8, markerscale=4, loc='center left',
                      bbox_to_anchor=(1.01, 0.5), frameon=False)
        else:
            for ct in obs[color_col].unique():
                m = obs[color_col] == ct
                ax.scatter(umap[m.values, 0], umap[m.values, 1], s=1.5,
                           c=SC_COLORS.get(str(ct), '#888888'), alpha=0.6, rasterized=True)
    else:
        sc_pts = ax.scatter(umap[:, 0], umap[:, 1], c=obs[color_col], cmap=cmap_name,
                            s=1.2, alpha=0.7, vmin=vmin, vmax=vmax, rasterized=True)
        fig.colorbar(sc_pts, ax=ax, fraction=0.035, pad=0.02, label=color_col)
    ax.set_xlabel('UMAP1'); ax.set_ylabel('UMAP2')
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(title, fontsize=12, fontweight='bold')
    for sp in ax.spines.values():
        sp.set_visible(False)
    save_fig(fig, filename)

print("21a monocle3 subcluster ...")
monocle3_umap('malig_subcluster', None, 'Monocle3 UMAP by subcluster (V3)', '21a_monocle3_subcluster_v3')
print("21b monocle3 stage ...")
monocle3_umap('progression_stage_v4', None, 'Monocle3 UMAP by stage (V3)', '21b_monocle3_stage_v3')
print("21c monocle3 senmayo ...")
monocle3_umap('SenMayo_score', 'YlOrRd', 'Monocle3 UMAP by SenMayo (V3)', '21c_monocle3_senmayo_v3')
print("21d monocle3 pt ...")
monocle3_umap('monocle3_pseudotime', 'viridis', 'Monocle3 pseudotime (V3)', '21d_monocle3_pt_v3')
print("21e monocle3 neftel ...")
monocle3_umap('Neftel_state', None, 'Neftel subtype state (V3)', '21e_monocle3_neftel_v3')

# ═══════════ 23: cluster monocle3 ridge ═══════════
print("23 cluster monocle3 ridge ...")
fig, ax = plt.subplots(figsize=(10, 10))
from scipy.stats import gaussian_kde
for i, s in enumerate(sc_order):
    m = obs['malig_subcluster'] == s
    vals = obs.loc[m, 'monocle3_pseudotime'].dropna().values
    if len(vals) < 10:
        continue
    try:
        kde = gaussian_kde(vals, bw_method=0.15)
        xs = np.linspace(vals.min(), vals.max(), 100)
        ys = kde(xs)
        ys = ys / ys.max() * 0.8
        ax.fill_between(xs, i, i + ys, color=SC_COLORS[s], alpha=0.7)
    except Exception:
        continue
ax.set_yticks(range(len(sc_order)))
ax.set_yticklabels(sc_order, fontsize=8)
ax.set_xlabel('Monocle3 pseudotime', fontsize=10)
ax.set_ylabel('Subcluster', fontsize=10)
ax.set_title('Subcluster pseudotime ridges (V3)', fontsize=12, fontweight='bold')
ax.spines[['top', 'right']].set_visible(False)
save_fig(fig, '23_cluster_monocle3_ridge_v3')

# ═══════════ 31: PAGA connectivity heatmap ═══════════
print("31 paga connectivity heatmap ...")
if 'paga' in malig.uns:
    conn = malig.uns['paga']['connectivities'].toarray()
    fig, ax = plt.subplots(figsize=(11, 9))
    im = ax.imshow(conn, cmap='YlOrRd', vmin=0)
    ax.set_xticks(range(len(sc_order))); ax.set_xticklabels(sc_order, rotation=90, fontsize=7)
    ax.set_yticks(range(len(sc_order))); ax.set_yticklabels(sc_order, fontsize=7)
    cbar = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.01)
    cbar.set_label('PAGA connectivity', fontsize=8)
    ax.set_title('PAGA connectivity between subclusters (V3)', fontsize=12, fontweight='bold')
    save_fig(fig, '31_paga_connectivity_heatmaps_v3')

# ═══════════ 32: PAGA overlay on UMAP ═══════════
print("32 paga umap overlay ...")
if 'paga' in malig.uns:
    fig, ax = plt.subplots(figsize=(10, 8))
    # draw PAGA on UMAP positions
    import networkx as nx
    conn = malig.uns['paga']['connectivities'].toarray()
    G = nx.from_numpy_array(conn)
    G = nx.relabel_nodes(G, {i: s for i, s in enumerate(sc_order)})
    # UMAP centroid positions
    centroids = {s: umap[obs['malig_subcluster'] == s].mean(axis=0) for s in sc_order}
    for u, v in G.edges():
        w = G[u][v]['weight']
        if w > 0.2:
            ax.plot([centroids[u][0], centroids[v][0]],
                    [centroids[u][1], centroids[v][1]],
                    color='#666666', lw=w * 3, alpha=0.5, zorder=2)
    # background cells (faint)
    ax.scatter(umap[:, 0], umap[:, 1], c='#EEEEEE', s=0.3, alpha=0.5, rasterized=True)
    # nodes
    for s in sc_order:
        ax.scatter(*centroids[s], s=250, c=SC_COLORS[s], edgecolors='white',
                   linewidths=1.0, zorder=3)
        ax.text(centroids[s][0], centroids[s][1] + 0.8, s, ha='center', fontsize=8,
                fontweight='bold', zorder=4)
    ax.set_xlabel('UMAP1'); ax.set_ylabel('UMAP2')
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_title('PAGA graph overlaid on UMAP (V3)', fontsize=12, fontweight='bold')
    for sp in ax.spines.values():
        sp.set_visible(False)
    save_fig(fig, '32_paga_umap_overlay_v3')

print("\nDONE")
