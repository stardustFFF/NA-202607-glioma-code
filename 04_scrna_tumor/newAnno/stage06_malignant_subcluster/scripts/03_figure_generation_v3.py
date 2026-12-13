"""
Stage06 V3 · Step 3 — Figure generation (Q1–Q3 + summary)
==========================================================
Produces:
  figures/22a_q1_senmayo_trajectory.png        — Q1: SenMayo + trajectories C0/C6/C7
  figures/22b_q2_subcluster_trajectory.png     — Q2: Subcluster trajectories
  figures/22c_q3_senescence_hub.png            — Q3: SC8 senescence hub
  figures/22_stage06_trajectory_senescence_summary.png — 9-panel summary
  + PDF equivalents in outputs/figures/

Dependencies: scanpy, pandas, numpy, matplotlib, seaborn, scipy, networkx
"""
import scanpy as sc
import pandas as pd
import numpy as np
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import kruskal
import networkx as nx

SEED = 42
OUT_DIR = "newAnno/stage06_malignant_subcluster/outputs"
FIG_DIR = "newAnno/figures"
PDF_DIR = f"{OUT_DIR}/figures"
os.makedirs(FIG_DIR, exist_ok=True)
os.makedirs(PDF_DIR, exist_ok=True)

def save_fig(fig, name):
    """Save PNG to newAnno/figures/ AND stage/outputs/figures/, PDF to stage."""
    for ext in ["png", "pdf"]:
        fig.savefig(f"{PDF_DIR}/{name}.{ext}", dpi=300, bbox_inches='tight',
                    facecolor='white', edgecolor='none')
    fig.savefig(f"{FIG_DIR}/{name}.png", dpi=300, bbox_inches='tight',
                facecolor='white', edgecolor='none')
    plt.close(fig)
    print(f"  Saved: {FIG_DIR}/{name}.png")

# ═══════════════════════════════════════════════════════════
# Load figure-style helpers
# ═══════════════════════════════════════════════════════════
try:
    exec(compile(
        open(r"\\?\S:\wisp-science\skills\figure-style\kernel.py", encoding="utf-8").read(),
        "kernel.py", "exec"))
except Exception:
    print("figure-style kernel not loaded; proceeding with defaults.")
    def apply_figure_style(): pass
    def panel_letter(ax, letter, case='lower'): pass

apply_figure_style()

# ═══════════════════════════════════════════════════════════
# Load data
# ═══════════════════════════════════════════════════════════
print("Loading malignant_subset_v3.h5ad ...")
malig = sc.read_h5ad("newAnno/stage01_qc_integration/outputs/rds/malignant_subset_v3.h5ad")
print(f"  {malig.shape[0]} cells × {malig.shape[1]} genes")
print(f"  Subclusters: {malig.obs['malig_subcluster'].nunique()}")

umap_coords = malig.obsm['X_umap']

# ── Colour palettes (imported from unified_palette.py — single source of truth) ──
exec(open('analysis/scripts/unified_palette.py', encoding='utf-8').read())

cl_order   = ['0', '6', '7']
cl_names   = ['C0', 'C6', 'C7']
cl_colors  = {k: PARENT_CLUSTER_COLORS[f'C{k}'] for k in cl_order}

stage_colors = {
    'WT': GROUP_COLORS['Wildtype'], 'CIN': GROUP_COLORS['CIN'],
    'Treat': GROUP_COLORS['Treat'], 'Relapse': GROUP_COLORS['Relapse'],
}

# sc_colors keyed by 'SC0'..'SC15' to match renamed obs column
sc_order = sorted(malig.obs['malig_subcluster'].unique(), key=lambda x: int(x.replace('SC','')))
sc_colors = {s: SUB_CLUSTER_COLORS[s] for s in sc_order}

# ═══════════════════════════════════════════════════════════
# Pre-compute shared data
# ═══════════════════════════════════════════════════════════
# Q1: Kruskal-Wallis
groups = [malig.obs.loc[malig.obs['orig_cluster']==cl, 'SenMayo_score'].values for cl in cl_order]
h_stat, p_val = kruskal(*groups)
print(f"Q1 Kruskal-Wallis: H={h_stat:.2f}, p={p_val:.2e}")

# Subcluster metrics — reindex to numeric order SC0..SC15 (groupby yields string order otherwise)
sc_metrics = pd.DataFrame({
    'SenMayo': malig.obs.groupby('malig_subcluster')['SenMayo_score'].median(),
    'SASP':    malig.obs.groupby('malig_subcluster')['SASP_score'].median(),
    'CIN70':   malig.obs.groupby('malig_subcluster')['CIN70_score'].median(),
    'DPT':     malig.obs.groupby('malig_subcluster')['dpt_wt_root'].median(),
    'n_cells': malig.obs['malig_subcluster'].value_counts(),
})
sc_metrics = sc_metrics.reindex(sc_order)
for s in ['WT','CIN','Treat','Relapse']:
    sc_metrics[f'pct_{s}'] = malig.obs.groupby('malig_subcluster')['progression_stage_v4'].apply(
        lambda x: (x == s).mean() * 100)

sc_metrics['dominant_orig'] = malig.obs.groupby('malig_subcluster')['orig_cluster'].apply(
    lambda x: x.value_counts().index[0])

# SC12 mask (true secretory-senescence hub identified in subcluster analysis)
sc12_mask = malig.obs['malig_subcluster'] == 'SC12'
HUB_IDX = 12  # numeric position in sc_metrics (SC0..SC15)

# ═══════════════════════════════════════════════════════════
# Helper
# ═══════════════════════════════════════════════════════════
def _panel_letters(fig, axes_flat, letters):
    """Apply panel letters; degrade gracefully if panel_letter missing."""
    try:
        for ax, letter in zip(axes_flat, letters):
            panel_letter(ax, letter, case='lower')
    except NameError:
        for ax, letter in zip(axes_flat, letters):
            ax.text(-0.02, 1.02, letter, transform=ax.transAxes,
                    fontsize=12, fontweight='bold', va='bottom', ha='right')

# ═══════════════════════════════════════════════════════════
# FIGURE 22a — Q1: SenMayo + Trajectories C0/C6/C7
# ═══════════════════════════════════════════════════════════
print("Figure 22a: Q1 ...")
fig, axes = plt.subplots(2, 3, figsize=(18, 12))

# A: SenMayo violin
ax = axes[0, 0]
parts = ax.violinplot(groups, positions=range(3), showmeans=False, showmedians=True, widths=0.7)
for i, cl in enumerate(cl_order):
    parts['bodies'][i].set_facecolor(cl_colors[cl]); parts['bodies'][i].set_alpha(0.7)
parts['cmedians'].set_color('black'); parts['cmedians'].set_linewidth(1.5)
ax.set_xticks(range(3)); ax.set_xticklabels(cl_names, fontsize=10)
ax.set_ylabel('SenMayo Score', fontsize=10)
ax.set_title(f'C0/C6/C7 SenMayo\nK-W p={p_val:.1e}', fontsize=10, fontweight='normal')
ax.spines[['top','right']].set_visible(False)

# B: DPT boxplots
ax = axes[0, 1]
dpt_data = [malig.obs.loc[malig.obs['orig_cluster']==cl, 'dpt_wt_root'].values for cl in cl_order]
bp = ax.boxplot(dpt_data, positions=range(3), widths=0.6, patch_artist=True,
                medianprops={'color':'black','linewidth':1.5},
                flierprops={'markersize':1,'alpha':0.3})
for i, cl in enumerate(cl_order):
    bp['boxes'][i].set_facecolor(cl_colors[cl]); bp['boxes'][i].set_alpha(0.7)
ax.set_xticks(range(3)); ax.set_xticklabels(cl_names, fontsize=10)
ax.set_ylabel('DPT Pseudotime (WT-rooted)', fontsize=10)
ax.set_title('DPT by Original Cluster', fontsize=10, fontweight='normal')
ax.spines[['top','right']].set_visible(False)

# C: PAGA heatmap
ax = axes[0, 2]
sc.tl.paga(malig, groups='orig_cluster')
conn = malig.uns['paga']['connectivities'].toarray()
cl_labels = list(malig.obs['orig_cluster'].cat.categories)
idx_order = [cl_labels.index(cl) for cl in cl_order]
conn_sub = conn[np.ix_(idx_order, idx_order)]
sns.heatmap(conn_sub, annot=True, fmt='.3f', cmap='YlOrRd',
            xticklabels=cl_names, yticklabels=cl_names,
            ax=ax, cbar_kws={'shrink':0.8, 'label':'Connectivity'})
ax.set_title('PAGA Connectivity', fontsize=10, fontweight='normal')

# D: UMAP by orig cluster
ax = axes[1, 0]
for i, cl in enumerate(cl_order):
    mask = malig.obs['orig_cluster'] == cl
    ax.scatter(umap_coords[mask,0], umap_coords[mask,1], c=[cl_colors[cl]],
               s=1, alpha=0.5, label=cl, rasterized=True)
ax.set_xlabel('UMAP1'); ax.set_ylabel('UMAP2')
ax.set_title('Cluster Origin on UMAP', fontsize=10, fontweight='normal')
ax.legend(markerscale=8, fontsize=8, loc='lower right')
ax.set_xticks([]); ax.set_yticks([])

# E: Monocle3 pseudotime on UMAP
ax = axes[1, 1]
pt_vals = malig.obs['monocle3_pseudotime'].values
fin = np.isfinite(pt_vals)
scat = ax.scatter(umap_coords[fin,0], umap_coords[fin,1], c=pt_vals[fin],
                  s=1, alpha=0.5, cmap='viridis', rasterized=True)
if (~fin).sum():
    ax.scatter(umap_coords[~fin,0], umap_coords[~fin,1], c='lightgrey', s=1, alpha=0.3)
plt.colorbar(scat, ax=ax, label='Monocle3 PT', shrink=0.8)
ax.set_xlabel('UMAP1'); ax.set_ylabel('UMAP2')
ax.set_title('Monocle3 Pseudotime (WT-rooted)', fontsize=10, fontweight='normal')
ax.set_xticks([]); ax.set_yticks([])

# F: DPT on UMAP
ax = axes[1, 2]
scat2 = ax.scatter(umap_coords[:,0], umap_coords[:,1], c=malig.obs['dpt_wt_root'].values,
                   s=1, alpha=0.5, cmap='plasma', rasterized=True)
plt.colorbar(scat2, ax=ax, label='DPT', shrink=0.8)
ax.set_xlabel('UMAP1'); ax.set_ylabel('UMAP2')
ax.set_title('DPT Pseudotime (WT-rooted)', fontsize=10, fontweight='normal')
ax.set_xticks([]); ax.set_yticks([])

_panel_letters(fig, axes.flat, 'abcdef')
plt.tight_layout(pad=2)

save_fig(fig, '22a_q1_senmayo_trajectory')

# ═══════════════════════════════════════════════════════════
# FIGURE 22b — Q2: Subcluster trajectories
# ═══════════════════════════════════════════════════════════
print("Figure 22b: Q2 ...")
fig, axes = plt.subplots(2, 3, figsize=(18, 12))

# A: PAGA graph
ax = axes[0, 0]
sc.tl.paga(malig, groups='malig_subcluster')
conn_mat = malig.uns['paga']['connectivities'].toarray()
G = nx.from_numpy_array(conn_mat)
pos = nx.spring_layout(G, seed=42, k=0.5)
weights = [G[u][v]['weight'] * 3 for u, v in G.edges()]
nx.draw_networkx_edges(G, pos, width=weights, alpha=0.5, ax=ax, edge_color='grey')
nx.draw_networkx_nodes(G, pos, node_size=800,
                       node_color=[sc_colors[sc_order[i]] for i in range(16)],
                       ax=ax, edgecolors='white', linewidths=1.5)
nx.draw_networkx_labels(G, pos, {i: f'SC{i}' for i in range(16)},
                        font_size=7, font_weight='bold', ax=ax)
ax.set_title('PAGA Graph: Subclusters', fontsize=10, fontweight='normal')
for sp in ax.spines.values(): sp.set_visible(False)
ax.set_xticks([]); ax.set_yticks([])

# B: DPT by subcluster
ax = axes[0, 1]
dpt_sc = [malig.obs.loc[malig.obs['malig_subcluster']==scid, 'dpt_wt_root'].values for scid in sc_order]
bp = ax.boxplot(dpt_sc, positions=range(16), widths=0.6, patch_artist=True,
                medianprops={'color':'black','linewidth':1.0},
                flierprops={'markersize':1,'alpha':0.3})
for i in range(16):
    bp['boxes'][i].set_facecolor(sc_colors[f'SC{i}']); bp['boxes'][i].set_alpha(0.7)
ax.set_xticks(range(0,16,2))
ax.set_xticklabels([f'SC{i}' for i in range(0,16,2)], fontsize=8)
ax.set_ylabel('DPT Pseudotime', fontsize=10)
ax.set_title('DPT by Subcluster (WT-rooted)', fontsize=10, fontweight='normal')
ax.spines[['top','right']].set_visible(False)

# C: SenMayo by subcluster
ax = axes[0, 2]
senmayo_sc = [malig.obs.loc[malig.obs['malig_subcluster']==scid, 'SenMayo_score'].values for scid in sc_order]
bp2 = ax.boxplot(senmayo_sc, positions=range(16), widths=0.6, patch_artist=True,
                 medianprops={'color':'black','linewidth':1.0},
                 flierprops={'markersize':1,'alpha':0.3})
for i in range(16):
    bp2['boxes'][i].set_facecolor(sc_colors[f'SC{i}']); bp2['boxes'][i].set_alpha(0.7)
top_idx = np.argmax([np.median(v) for v in senmayo_sc])
ax.annotate(f'{sc_order[top_idx]}', xy=(top_idx, np.median(senmayo_sc[top_idx])),
            fontsize=8, fontweight='bold', ha='center', va='bottom', color='red')
ax.set_xticks(range(0,16,2))
ax.set_xticklabels([f'SC{i}' for i in range(0,16,2)], fontsize=8)
ax.set_ylabel('SenMayo Score', fontsize=10)
ax.set_title('SenMayo by Subcluster', fontsize=10, fontweight='normal')
ax.spines[['top','right']].set_visible(False)

# D: UMAP by subcluster
ax = axes[1, 0]
for scid in sc_order:
    mask = malig.obs['malig_subcluster'] == scid
    ax.scatter(umap_coords[mask,0], umap_coords[mask,1], c=[sc_colors[scid]],
               s=0.5, alpha=0.6, rasterized=True)
ax.set_xlabel('UMAP1'); ax.set_ylabel('UMAP2')
ax.set_title('Subclusters on UMAP', fontsize=10, fontweight='normal')
ax.legend(markerscale=6, fontsize=5, ncol=4, loc='lower left')
ax.set_xticks([]); ax.set_yticks([])

# E: Stage composition
ax = axes[1, 1]
stage_pct = pd.crosstab(malig.obs['malig_subcluster'], malig.obs['progression_stage_v4'])
stage_pct = stage_pct.div(stage_pct.sum(axis=1), axis=0).reindex(sc_order)
stage_pct.plot(kind='bar', stacked=True, ax=ax,
               color=[stage_colors[s] for s in stage_pct.columns], width=0.8)
ax.set_xlabel('Subcluster', fontsize=9); ax.set_ylabel('Fraction', fontsize=9)
ax.set_title('Stage Composition per Subcluster', fontsize=10, fontweight='normal')
ax.set_xticklabels(sc_order, rotation=45, ha='right', fontsize=7)
ax.legend(fontsize=7, loc='upper right', ncol=4)
ax.spines[['top','right']].set_visible(False)

# F: SenMayo vs DPT
ax = axes[1, 2]
for scid in sc_order:
    mask = malig.obs['malig_subcluster'] == scid
    ax.scatter(malig.obs.loc[mask,'dpt_wt_root'], malig.obs.loc[mask,'SenMayo_score'],
               c=[sc_colors[scid]], s=0.5, alpha=0.3, rasterized=True)
ax.set_xlabel('DPT Pseudotime', fontsize=10)
ax.set_ylabel('SenMayo Score', fontsize=10)
ax.set_title('SenMayo vs DPT', fontsize=10, fontweight='normal')
ax.spines[['top','right']].set_visible(False)

_panel_letters(fig, axes.flat, 'abcdef')
plt.tight_layout(pad=2)

save_fig(fig, '22b_q2_subcluster_trajectory')

# ═══════════════════════════════════════════════════════════
# FIGURE 22c — Q3: Senescence hub (SC12)
# ═══════════════════════════════════════════════════════════
print("Figure 22c: Q3 ...")
fig, axes = plt.subplots(2, 2, figsize=(12, 10))

# A: SenMayo & SASP dual bars
ax = axes[0, 0]
x = np.arange(16)
width = 0.35
ax.bar(x - width/2, sc_metrics['SenMayo'].values, width,
       color=['#E64B35' if i==HUB_IDX else '#AAAAAA' for i in range(16)], alpha=0.85, label='SenMayo')
ax.bar(x + width/2, sc_metrics['SASP'].values, width,
       color=['#4DBBD5' if i==HUB_IDX else '#CCCCCC' for i in range(16)], alpha=0.85, label='SASP')
ax.set_xticks(x)
ax.set_xticklabels([f'SC{i}' for i in range(16)], rotation=45, ha='right', fontsize=8)
ax.set_ylabel('Score'); ax.legend(fontsize=8)
ax.set_title('SenMayo & SASP by Subcluster', fontsize=10, fontweight='normal')
ax.spines[['top','right']].set_visible(False)
ax.annotate('SC12\nSenMayo=0.062\nSASP=0.161', xy=(12, 0.16),
            fontsize=8, ha='center', va='bottom', color='#E64B35', fontweight='bold')

# B: SC12 stage pie
ax = axes[0, 1]
sc12_stage = malig.obs.loc[sc12_mask, 'progression_stage_v4'].value_counts()
stage_order = ['WT','CIN','Treat','Relapse']
sc12_pct = sc12_stage.reindex(stage_order) / sc12_stage.sum() * 100
ax.pie(sc12_pct.values, labels=[f'{s}\n({v:.1f}%)' for s,v in zip(stage_order, sc12_pct.values)],
       colors=[stage_colors[s] for s in stage_order], startangle=90, textprops={'fontsize':9})
ax.set_title(f'SC12 Stage Composition\nn={sc12_stage.sum()}', fontsize=10, fontweight='normal')

# C: SC12 highlighted on UMAP
ax = axes[1, 0]
ax.scatter(umap_coords[:,0], umap_coords[:,1], c='lightgrey', s=0.3, alpha=0.5, rasterized=True)
ax.scatter(umap_coords[sc12_mask,0], umap_coords[sc12_mask,1], c='#E64B35', s=2, alpha=0.8, rasterized=True)
ax.set_xlabel('UMAP1'); ax.set_ylabel('UMAP2')
ax.set_title('SC12 Highlighted on UMAP', fontsize=10, fontweight='normal')
ax.set_xticks([]); ax.set_yticks([])

# D: SenMayo vs DPT, SC12 highlighted
ax = axes[1, 1]
ax.scatter(malig.obs['dpt_wt_root'], malig.obs['SenMayo_score'],
           c='lightgrey', s=0.3, alpha=0.4, rasterized=True)
ax.scatter(malig.obs.loc[sc12_mask,'dpt_wt_root'], malig.obs.loc[sc12_mask,'SenMayo_score'],
           c='#E64B35', s=2, alpha=0.7, label='SC12', rasterized=True)
ax.set_xlabel('DPT Pseudotime', fontsize=10)
ax.set_ylabel('SenMayo Score', fontsize=10)
ax.set_title('SenMayo vs DPT: SC12', fontsize=10, fontweight='normal')
ax.legend(fontsize=9, markerscale=5)
ax.spines[['top','right']].set_visible(False)

_panel_letters(fig, axes.flat, 'abcd')
plt.tight_layout(pad=2)

save_fig(fig, '22c_q3_senescence_hub')

# ═══════════════════════════════════════════════════════════
# FIGURE 22 — 9-panel comprehensive summary
# ═══════════════════════════════════════════════════════════
print("Figure 22: 9-panel summary ...")
fig = plt.figure(figsize=(20, 18))
gs = fig.add_gridspec(3, 3, hspace=0.35, wspace=0.3)

ax1  = fig.add_subplot(gs[0, 0])
ax2  = fig.add_subplot(gs[0, 1])
ax3  = fig.add_subplot(gs[0, 2])
ax4  = fig.add_subplot(gs[1, 0])
ax5  = fig.add_subplot(gs[1, 1])
ax6  = fig.add_subplot(gs[1, 2])
ax7  = fig.add_subplot(gs[2, 0])
ax8  = fig.add_subplot(gs[2, 1])
ax9  = fig.add_subplot(gs[2, 2])

# [1,1] SenMayo violin
parts = ax1.violinplot(groups, positions=range(3), showmeans=False, showmedians=True, widths=0.7)
for i, cl in enumerate(cl_order):
    parts['bodies'][i].set_facecolor(cl_colors[cl]); parts['bodies'][i].set_alpha(0.7)
parts['cmedians'].set_color('black'); parts['cmedians'].set_linewidth(1.5)
ax1.set_xticks(range(3)); ax1.set_xticklabels(cl_names, fontsize=9)
ax1.set_ylabel('SenMayo', fontsize=9)
ax1.set_title(f'SenMayo: C0/C6/C7\nK-W p={p_val:.1e}', fontsize=9, fontweight='normal')
ax1.spines[['top','right']].set_visible(False)

# [1,2] DPT boxplots
bp = ax2.boxplot(dpt_data, positions=range(3), widths=0.6, patch_artist=True,
                 medianprops={'color':'black','linewidth':1.5},
                 flierprops={'markersize':1,'alpha':0.3})
for i, cl in enumerate(cl_order):
    bp['boxes'][i].set_facecolor(cl_colors[cl]); bp['boxes'][i].set_alpha(0.7)
ax2.set_xticks(range(3)); ax2.set_xticklabels(cl_names, fontsize=9)
ax2.set_ylabel('DPT', fontsize=9)
ax2.set_title('DPT by Cluster (WT-root)', fontsize=9, fontweight='normal')
ax2.spines[['top','right']].set_visible(False)

# [1,3] UMAP by orig cluster
for i, cl in enumerate(cl_order):
    mask = malig.obs['orig_cluster'] == cl
    ax3.scatter(umap_coords[mask,0], umap_coords[mask,1], c=[cl_colors[cl]],
                s=0.5, alpha=0.5, rasterized=True)
ax3.set_xlabel('UMAP1'); ax3.set_ylabel('UMAP2')
ax3.set_title('Cluster Origin on UMAP', fontsize=9, fontweight='normal')
ax3.legend(cl_names, markerscale=6, fontsize=7, loc='lower right')
ax3.set_xticks([]); ax3.set_yticks([])

# [2,1] PAGA graph
import scanpy as scanpy_mod  # re-import: 'sc' may be shadowed by earlier code
scanpy_mod.tl.paga(malig, groups='malig_subcluster')
G = nx.from_numpy_array(malig.uns['paga']['connectivities'].toarray())
pos = nx.spring_layout(G, seed=42, k=0.5)
weights = [G[u][v]['weight']*3 for u,v in G.edges()]
nx.draw_networkx_edges(G, pos, width=weights, alpha=0.4, ax=ax4, edge_color='grey')
nx.draw_networkx_nodes(G, pos, node_size=600,
                       node_color=[sc_colors[sc_order[i]] for i in range(16)],
                       ax=ax4, edgecolors='white', linewidths=1)
nx.draw_networkx_labels(G, pos, {i:f'{i}' for i in range(16)}, font_size=7, font_weight='bold', ax=ax4)
ax4.set_title('PAGA: Subclusters', fontsize=9, fontweight='normal')
for sp in ax4.spines.values(): sp.set_visible(False)
ax4.set_xticks([]); ax4.set_yticks([])

# [2,2] DPT by subcluster
bp5 = ax5.boxplot(dpt_sc, positions=range(16), widths=0.6, patch_artist=True,
                  medianprops={'color':'black','linewidth':0.8},
                  flierprops={'markersize':0.5,'alpha':0.2})
for i in range(16):
    bp5['boxes'][i].set_facecolor(sc_colors[f'SC{i}']); bp5['boxes'][i].set_alpha(0.7)
ax5.set_xticks(range(0,16,2))
ax5.set_xticklabels([f'SC{i}' for i in range(0,16,2)], fontsize=8)
ax5.set_ylabel('DPT', fontsize=9)
ax5.set_title('DPT by Subcluster', fontsize=9, fontweight='normal')
ax5.spines[['top','right']].set_visible(False)

# [2,3] Stage composition
stage_pct.plot(kind='bar', stacked=True, ax=ax6,
               color=[stage_colors[s] for s in stage_pct.columns], width=0.8)
ax6.set_xlabel('Subcluster', fontsize=9); ax6.set_ylabel('Fraction', fontsize=9)
ax6.set_title('Stage per Subcluster', fontsize=9, fontweight='normal')
ax6.set_xticklabels(sc_order, rotation=45, ha='right', fontsize=7)
ax6.legend(fontsize=7, ncol=4, loc='upper right')
ax6.spines[['top','right']].set_visible(False)

# [3,1] SenMayo & SASP bars
ax7.bar(x - width/2, sc_metrics['SenMayo'].values, width,
        color=['#E64B35' if i==HUB_IDX else '#AAAAAA' for i in range(16)], alpha=0.85, label='SenMayo')
ax7.bar(x + width/2, sc_metrics['SASP'].values, width,
        color=['#4DBBD5' if i==HUB_IDX else '#CCCCCC' for i in range(16)], alpha=0.85, label='SASP')
ax7.set_xticks(x)
ax7.set_xticklabels([f'{i}' for i in range(16)], rotation=0, fontsize=7)
ax7.set_ylabel('Score', fontsize=9)
ax7.set_title('SenMayo & SASP by Subcluster', fontsize=9, fontweight='normal')
ax7.legend(fontsize=7)
ax7.spines[['top','right']].set_visible(False)
ax7.annotate('SC12', xy=(12, 0.14), fontsize=9, ha='center', va='bottom', color='#E64B35', fontweight='bold')

# [3,2] SC12 UMAP
ax8.scatter(umap_coords[:,0], umap_coords[:,1], c='lightgrey', s=0.3, alpha=0.4, rasterized=True)
ax8.scatter(umap_coords[sc12_mask,0], umap_coords[sc12_mask,1], c='#E64B35', s=2, alpha=0.8, rasterized=True)
ax8.set_xlabel('UMAP1'); ax8.set_ylabel('UMAP2')
ax8.set_title('SC12: Senescence Hub', fontsize=9, fontweight='normal')
ax8.set_xticks([]); ax8.set_yticks([])

# [3,3] SC12 pie
ax9.pie(sc12_pct.values, labels=[f'{s}\n({v:.1f}%)' for s,v in zip(stage_order, sc12_pct.values)],
        colors=[stage_colors[s] for s in stage_order], startangle=90, textprops={'fontsize':8})
ax9.set_title(f'SC12: n={sc12_stage.sum()}', fontsize=9, fontweight='normal')

_panel_letters(fig, [ax1,ax2,ax3,ax4,ax5,ax6,ax7,ax8,ax9], 'abcdefghi')
fig.suptitle('Stage06: Malignant Subcluster Trajectory & Senescence Analysis (V3: C0+C6+C7)',
             fontsize=13, fontweight='bold', y=0.99)

save_fig(fig, '22_stage06_trajectory_senescence_summary')

# ═══════════════════════════════════════════════════════════
# Export tables
# ═══════════════════════════════════════════════════════════
sc_metrics.to_csv("results/tables/stage06_subcluster_metrics_v3.csv")

cluster_senmayo = pd.DataFrame({
    'cluster': cl_order,
    'n_cells': [int(malig.obs['orig_cluster'].value_counts().get(cl,0)) for cl in cl_order],
    'SenMayo_median': [np.median(malig.obs.loc[malig.obs['orig_cluster']==cl, 'SenMayo_score']) for cl in cl_order],
    'SASP_median': [np.median(malig.obs.loc[malig.obs['orig_cluster']==cl, 'SASP_score']) for cl in cl_order],
    'DPT_median': [np.median(malig.obs.loc[malig.obs['orig_cluster']==cl, 'dpt_wt_root']) for cl in cl_order],
})
cluster_senmayo.to_csv("results/tables/stage06_cluster_senmayo_v3.csv", index=False)

print("\nAll figures & tables saved.")
print("Done.")





