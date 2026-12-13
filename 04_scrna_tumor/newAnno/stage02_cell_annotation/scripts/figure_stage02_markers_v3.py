"""
figure_stage02_markers_v3.py
==============================
Stage02 marker 图 (V3, 18-cluster, C13=Astrocyte) — 对应旧版 B1 缺失图

图:
  01b_marker_dotplot_by_cluster  — 每 cluster top5 marker dotplot
  01c_cluster_marker_heatmap     — top10 marker 表达热图 (cluster x gene)
  01_marker_dotplot_celltype     — celltype-level marker dotplot
  02_group_cluster_stacked       — group x cluster 细胞数堆叠条
  02_group_cluster_stacked_pct   — group x cluster 比例堆叠条
  02_celltype_by_group_cnv       — group x celltype CNV 状态 (堆叠)
  umap_cell_type                 — UMAP 按 cell_type_refined 着色

数据: newAnno/stage01_qc_integration/outputs/rds/scvi_gpu_final.h5ad
      newAnno/stage02_cell_annotation/outputs/markers/top10_markers_per_cluster.csv
配色: unified_palette (CELLTYPE_COLORS + GROUP_COLORS)
输出: PNG -> newAnno/figures + stage02; PDF -> stage02
"""
import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import to_rgba, to_hex
import os
import warnings
warnings.filterwarnings("ignore")

PROJECT = r"D:\wisp-sci\ScMice\newAnno"
exec(open(os.path.join(PROJECT, "analysis", "scripts", "unified_palette.py"),
          encoding="utf-8").read())

H5AD = os.path.join(PROJECT, "stage01_qc_integration", "outputs", "rds", "scvi_gpu_final.h5ad")
TOP10 = os.path.join(PROJECT, "stage02_cell_annotation", "outputs", "markers",
                     "top10_markers_per_cluster.csv")
FIG = os.path.join(PROJECT, "stage02_cell_annotation", "outputs", "figures")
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

STAGE_GROUPS = {
    'WT': GROUP_COLORS['Wildtype'], 'CIN': GROUP_COLORS['CIN'],
    'Treat': GROUP_COLORS['Treat'], 'Relapse': GROUP_COLORS['Relapse'],
}
CT_DISPLAY = {
    'Malignant': 'Malignant', 'Macrophage': 'Macrophage', 'Microglia': 'Microglia',
    'T_cell': 'T cell', 'Endothelial': 'Endothelial', 'Pericyte': 'Pericyte',
    'Astrocyte': 'Astrocyte', 'B_cell': 'B cell', 'Neutrophil': 'Neutrophil',
    'Dendritic': 'Dendritic',
}

def save_fig(fig, name):
    for ext in ["png", "pdf"]:
        fig.savefig(os.path.join(FIG, f"{name}.{ext}"), dpi=300,
                    bbox_inches="tight", facecolor="white", edgecolor="none")
    fig.savefig(os.path.join(FIG_TOP, f"{name}.png"), dpi=300,
                bbox_inches="tight", facecolor="white", edgecolor="none")
    plt.close(fig)
    print(f"  saved {name}")

print("Loading h5ad ...")
adata = sc.read_h5ad(H5AD)
print(f"  {adata.shape[0]} cells")
obs = adata.obs

# normalize + log1p for expression plots
adata_l = adata.copy()
sc.pp.normalize_total(adata_l, target_sum=1e4)
sc.pp.log1p(adata_l)

top10 = pd.read_csv(TOP10)
leiden_order = sorted(obs['leiden'].astype(str).unique(), key=int)
ct_of = obs.groupby('leiden', observed=True)['cell_type_refined'].agg(
    lambda x: x.mode().iloc[0]).to_dict()

# ============ 01b: marker dotplot by cluster (top5 per cluster) ============
print("\n01b marker dotplot by cluster ...")
top5 = top10.groupby('cluster').head(5)
genes_by_cl = {cl: top5.loc[top5['cluster'] == cl, 'names'].tolist() for cl in leiden_order}
# canonical marker genes per cell type (curated)
CANONICAL = {
    'Malignant': ['Sox2', 'Olig2', 'Pdgfra', 'Nes', 'Mki67', 'Prom1'],
    'Macrophage': ['Adgre1', 'C1qa', 'C1qb', 'C1qc', 'Lyz2', 'Cd68'],
    'Microglia': ['Tmem119', 'Cx3cr1', 'P2ry12', 'Hexb', 'Siglech', 'Tgfbr1'],
    'T_cell': ['Cd3d', 'Cd3e', 'Cd3g', 'Lck', 'Trbc2'],
    'Endothelial': ['Pecam1', 'Cdh5', 'Vwf', 'Kdr', 'Flt1', 'Egfl7'],
    'Pericyte': ['Pdgfrb', 'Rgs5', 'Acta2', 'Vtn', 'Notch3'],
    'Astrocyte': ['Gfap', 'S100b', 'Aqp4', 'Aldh1l1', 'Slc1a3', 'Glul', 'Clu', 'Apoe'],
    'B_cell': ['Cd79a', 'Cd79b', 'Ms4a1', 'Bank1'],
    'Neutrophil': ['S100a8', 'S100a9', 'Retnlg', 'Ltf', 'Ngp'],
    'Dendritic': ['Flt3', 'Itgax', 'Ccr7', 'Batf3', 'Zbtb46'],
}
# per cluster: use canonical for its dominant type + top markers
plot_genes = []
plot_cl = []
for cl in leiden_order:
    ct = ct_of[cl]
    canon = [g for g in CANONICAL.get(ct, []) if g in adata.var_names]
    topm = [g for g in genes_by_cl[cl] if g not in canon][:3]
    sel = (canon + topm)[:8]
    for g in sel:
        plot_genes.append(g)
        plot_cl.append(cl)

valid = pd.DataFrame({'gene': plot_genes, 'cluster': plot_cl}).drop_duplicates()
uniq_genes = list(dict.fromkeys(valid['gene'].tolist()))
X = adata_l[:, uniq_genes].X
if hasattr(X, 'toarray'):
    X = X.toarray()
expr_df = pd.DataFrame(X, index=adata.obs_names, columns=uniq_genes)
expr_df['cluster'] = obs['leiden'].astype(str).values
expr_df['celltype'] = obs['cell_type_refined'].values

# mean & pct per cluster per gene
mean_df = expr_df.groupby('cluster')[uniq_genes].mean()
pct_df = expr_df.groupby('cluster')[uniq_genes].apply(
    lambda d: (d > 0).mean() * 100)

# dotplot: rows = clusters (by numeric order), cols = genes (grouped by cluster origin)
fig, ax = plt.subplots(figsize=(max(14, len(valid['gene'].unique()) * 0.35), 7.5))
# order columns: genes grouped by their source cluster
col_order = list(valid.drop_duplicates('gene')['gene'])  # preserve per-cluster grouping
col_order = [g for g in dict.fromkeys(col_order)]  # unique, order = cluster-major
cmap = plt.cm.Reds
for gi, g in enumerate(col_order):
    means = mean_df[g].reindex(leiden_order).values
    pcts = pct_df[g].reindex(leiden_order).values
    sizes = 6 + pcts * 0.3
    colors = [cmap(m / max(means.max(), 1e-6)) for m in means]
    ax.scatter([gi] * len(leiden_order), np.arange(len(leiden_order)),
               s=sizes, c=colors, edgecolors='none')
# cluster celltype labels on y
y_labels = [f'C{cl}\n{CT_DISPLAY.get(ct_of[cl], ct_of[cl])}' for cl in leiden_order]
ax.set_yticks(np.arange(len(leiden_order)))
ax.set_yticklabels(y_labels, fontsize=8)
ax.set_xticks(np.arange(len(col_order)))
ax.set_xticklabels(col_order, rotation=90, fontsize=6.5)
ax.set_xlabel('Marker genes (grouped by source cluster)', fontsize=9)
ax.set_title('Marker dotplot by Leiden cluster (V3, C13=Astrocyte)', fontsize=12, fontweight='bold')
# colorbar
sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, mean_df.values.max()))
cbar = fig.colorbar(sm, ax=ax, fraction=0.025, pad=0.01)
cbar.set_label('mean expression', fontsize=8)
ax.spines[['top', 'right']].set_visible(False)
save_fig(fig, '01b_marker_dotplot_by_cluster')

# ============ 01c: cluster marker heatmap (top10) ============
print("01c cluster marker heatmap ...")
genes_all = list(dict.fromkeys(top10['names'].tolist()))
X = adata_l[:, genes_all].X
if hasattr(X, 'toarray'):
    X = X.toarray()
heat_df = pd.DataFrame(X, index=adata.obs_names, columns=genes_all)
heat_df['cluster'] = obs['leiden'].astype(str).values
heat_df['celltype'] = obs['cell_type_refined'].values
mean_hm = heat_df.groupby('cluster')[genes_all].mean().reindex(leiden_order)
# z-score per gene for visualization
z = mean_hm.apply(lambda x: (x - x.mean()) / (x.std() + 1e-9), axis=0)

# cluster-celltype color bar (inset axis, reliable layout)
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
fig, ax = plt.subplots(figsize=(max(16, len(genes_all) * 0.16), 8))
im = ax.imshow(z.values, aspect='auto', cmap='RdBu_r', vmin=-2, vmax=2)
ax.set_yticks(np.arange(len(leiden_order)))
ax.set_yticklabels([f'C{cl}' for cl in leiden_order], fontsize=8)
ax.set_xticks(np.arange(len(genes_all)))
ax.set_xticklabels(genes_all, rotation=90, fontsize=6)
cax = inset_axes(ax, width="1.5%", height="100%", loc="right", borderpad=-3.2)
for i, cl in enumerate(leiden_order):
    cax.add_patch(plt.Rectangle((0, i - 0.5), 1, 1,
                                color=CELLTYPE_COLORS.get(ct_of[cl], '#888888'),
                                clip_on=False))
cax.set_xlim(0, 1); cax.set_ylim(-0.5, len(leiden_order) - 0.5)
cax.set_xticks([]); cax.set_yticks([])
cax.set_title('CT', fontsize=6)
# legend patches
handles = [mpatches.Patch(color=CELLTYPE_COLORS.get(ct, '#888888'), label=CT_DISPLAY.get(ct, ct))
           for ct in CELLTYPE_ORDER if ct in set(ct_of.values())]
ax.legend(handles=handles, bbox_to_anchor=(1.02, 1.0), loc='upper left',
          fontsize=7, frameon=False, title='Cell type')
cbar = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.08)
cbar.set_label('row z-score', fontsize=8)
ax.set_title('Top-10 marker genes per Leiden cluster (V3)', fontsize=12, fontweight='bold')
ax.set_xlabel('Genes'); ax.set_ylabel('Cluster')
save_fig(fig, '01c_cluster_marker_heatmap')

# ============ 01_marker_dotplot_celltype ============
print("01 marker dotplot by celltype ...")
# aggregate clusters to celltype: mean per celltype
expr_df_ct = expr_df.copy()
expr_df_ct['celltype'] = obs['cell_type_refined'].values
ct_list = [c for c in CELLTYPE_ORDER if c in expr_df_ct['celltype'].unique()]
mean_ct = expr_df_ct.groupby('celltype')[uniq_genes].mean().reindex(ct_list)
pct_ct = expr_df_ct.groupby('celltype')[uniq_genes].apply(
    lambda d: (d > 0).mean() * 100).reindex(ct_list)

fig, ax = plt.subplots(figsize=(max(14, len(col_order) * 0.35), 5.5))
for gi, g in enumerate(col_order):
    means = mean_ct[g].values
    pcts = pct_ct[g].values
    sizes = 6 + pcts * 0.3
    colors = [cmap(m / max(means.max(), 1e-6)) for m in means]
    ax.scatter([gi] * len(ct_list), np.arange(len(ct_list)), s=sizes, c=colors)
ax.set_yticks(np.arange(len(ct_list)))
ax.set_yticklabels([CT_DISPLAY.get(c, c) for c in ct_list], fontsize=8)
ax.set_xticks(np.arange(len(col_order)))
ax.set_xticklabels(col_order, rotation=90, fontsize=6.5)
sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, mean_ct.values.max()))
cbar = fig.colorbar(sm, ax=ax, fraction=0.025, pad=0.01)
cbar.set_label('mean expression', fontsize=8)
ax.set_title('Marker dotplot by cell type (V3, 10 types)', fontsize=12, fontweight='bold')
ax.spines[['top', 'right']].set_visible(False)
save_fig(fig, '01_marker_dotplot_celltype')

# ============ 02_group_cluster_stacked ============
print("02 group_cluster_stacked ...")
group_col = 'group'  # Wildtype/CIN/Treat/Relapse in scvi_gpu_final.h5ad
GROUP_LABELS = ['Wildtype', 'CIN', 'Treat', 'Relapse']
cross = pd.crosstab(obs[group_col], obs['leiden'].astype(str)).reindex(
    columns=leiden_order, index=GROUP_LABELS).fillna(0)
# cluster colors by celltype shading
cl_colors = {}
for cl in leiden_order:
    base = CELLTYPE_COLORS.get(ct_of[cl], '#888888')
    cl_colors[cl] = base

fig, ax = plt.subplots(figsize=(10, 5.5))
bottom = np.zeros(len(cross.index))
for cl in leiden_order:
    vals = cross[cl].values
    ax.bar(np.arange(len(cross.index)), vals, bottom=bottom, color=cl_colors[cl],
           width=0.65, edgecolor='white', linewidth=0.4, label=f'C{cl}')
    bottom += vals
ax.set_xticks(np.arange(len(cross.index)))
ax.set_xticklabels(cross.index, fontsize=10)
ax.set_ylabel('Number of cells', fontsize=10)
ax.set_title('Group × Cluster composition (V3, 18 clusters)', fontsize=12, fontweight='bold')
ax.legend(fontsize=6.5, ncol=6, loc='upper right', frameon=False, title='Cluster')
ax.spines[['top', 'right']].set_visible(False)
save_fig(fig, '02_group_cluster_stacked')

# ============ 02_group_cluster_stacked_pct ============
print("02 group_cluster_stacked_pct ...")
cross_pct = cross.div(cross.sum(axis=1), axis=0) * 100
fig, ax = plt.subplots(figsize=(10, 5.5))
bottom = np.zeros(len(cross_pct.index))
for cl in leiden_order:
    vals = cross_pct[cl].values
    ax.bar(np.arange(len(cross_pct.index)), vals, bottom=bottom, color=cl_colors[cl],
           width=0.65, edgecolor='white', linewidth=0.4)
    bottom += vals
ax.set_xticks(np.arange(len(cross_pct.index)))
ax.set_xticklabels(cross_pct.index, fontsize=10)
ax.set_ylabel('Fraction of cells (%)', fontsize=10)
ax.set_title('Group × Cluster composition, normalized (V3)', fontsize=12, fontweight='bold')
ax.legend(handles=[mpatches.Patch(color=cl_colors[cl], label=f'C{cl}') for cl in leiden_order],
          fontsize=6.5, ncol=6, loc='upper right', frameon=False)
ax.spines[['top', 'right']].set_visible(False)
save_fig(fig, '02_group_cluster_stacked_pct')

# ============ 02_celltype_by_group_cnv ============
print("02 celltype_by_group_cnv ...")
if 'cnv_signal' in obs.columns:
    cnv_grp = pd.crosstab(
        [obs[group_col], obs['cell_type_refined']], obs['cnv_signal'])
    cnv_grp.columns = ['CNV-', 'CNV+']
    cnv_grp = cnv_grp.reindex(
        pd.MultiIndex.from_product([GROUP_LABELS,
                                    [c for c in CELLTYPE_ORDER if c in obs['cell_type_refined'].unique()]]),
        fill_value=0)
    fig, ax = plt.subplots(figsize=(12, 6))
    x_pos = np.arange(len(cnv_grp.index))
    width = 0.35
    ax.bar(x_pos - width/2, cnv_grp['CNV-'].values, width, color='#9ECAE1', label='CNV-')
    ax.bar(x_pos + width/2, cnv_grp['CNV+'].values, width, color='#E64B35', label='CNV+')
    ax.set_xticks(x_pos)
    labels = [f'{g}\n{CT_DISPLAY.get(ct, ct)}' for g, ct in cnv_grp.index]
    ax.set_xticklabels(labels, rotation=90, fontsize=6.5)
    ax.set_ylabel('Number of cells', fontsize=10)
    ax.set_title('Cell type × group × CNV status (V3)', fontsize=12, fontweight='bold')
    ax.legend(fontsize=9, frameon=False)
    ax.spines[['top', 'right']].set_visible(False)
    save_fig(fig, '02_celltype_by_group_cnv')

# ============ umap_cell_type ============
print("umap_cell_type ...")
umap = adata.obsm['X_umap']
fig, ax = plt.subplots(figsize=(11, 9))
ct_order_plot = [c for c in CELLTYPE_ORDER if c in obs['cell_type_refined'].unique()]
for ct in ct_order_plot:
    mask = obs['cell_type_refined'] == ct
    ax.scatter(umap[mask.values, 0], umap[mask.values, 1], s=4,
               c=CELLTYPE_COLORS[ct], alpha=0.55, rasterized=True,
               label=f'{CT_DISPLAY.get(ct, ct)} (n={mask.sum():,})')
ax.set_xlabel('UMAP1'); ax.set_ylabel('UMAP2')
ax.set_xticks([]); ax.set_yticks([])
ax.set_title('UMAP colored by cell type (V3, C13=Astrocyte)', fontsize=12, fontweight='bold')
ax.legend(fontsize=8, markerscale=3, loc='center left', bbox_to_anchor=(1.01, 0.5), frameon=False)
ax.spines[['top', 'right']].set_visible(False)
save_fig(fig, 'umap_cell_type')

print("\nDONE")
