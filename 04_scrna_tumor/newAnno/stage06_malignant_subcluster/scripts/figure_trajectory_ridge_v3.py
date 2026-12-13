"""
figure_trajectory_ridge_v3.py
===============================
Slingshot/Monocle3 ridge + trajectory overview 图 (V3)

  24_cluster_slingshot_lineages_ridge_v3  — 每 SC 的 slingshot lineage 分布 ridge
  25_cluster_slingshot_pseudotime_ridge_v3 — 每 SC 的 slingshot pt ridge
  26_slingshot_lineages_ridge_v3          — 全体 slingshot lineage 比例
  27_slingshot_pseudotime_ridge_v3        — 全体 slingshot pt 分布
  28_monocle3_pseudotime_ridge_v3         — 全体 monocle3 pt ridge (按SC)
  29_monocle3_pseudotime_ridge_by_pt_v3   — 按 pt 分箱的 SC 组成
  14_stage06_comprehensive_summary_v3     — stage06 综合摘要 (大图)
  03_trajectory_overview_v3               — 轨迹总览 (monocle3+slingshot+SC8)

配色: unified_palette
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
from scipy.stats import gaussian_kde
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

SC_COLORS = {s: SUB_CLUSTER_COLORS[s] for s in sc_order}  # unified palette (SC8 = #9467bd, matches 02_umap)
tab20 = plt.get_cmap('tab20').colors  # for lineage colours below
SC8_idx = sc_order.index('SC8')

def ridge_plot(data_by_row, row_labels, xlabel, title, filename,
               highlight=None, highlight_label=None):
    """Generic ridge plot. data_by_row: list of arrays."""
    fig, ax = plt.subplots(figsize=(10, 10))
    for i, (vals, lab) in enumerate(zip(data_by_row, row_labels)):
        vals = np.asarray(vals, dtype=float)
        vals = vals[~np.isnan(vals)]
        if len(vals) < 10:
            continue
        try:
            kde = gaussian_kde(vals, bw_method=0.15)
            xs = np.linspace(vals.min(), vals.max(), 100)
            ys = kde(xs)
            ys = ys / ys.max() * 0.8
            color = SC_COLORS.get(lab, '#888888')
            ax.fill_between(xs, i, i + ys, color=color, alpha=0.7)
            ax.plot(xs, i + ys, color=to_rgba(color, 0.9), lw=0.6)
        except Exception:
            continue
    ax.set_yticks(range(len(row_labels)))
    ax.set_yticklabels(row_labels, fontsize=8)
    ax.set_xlabel(xlabel, fontsize=10)
    ax.set_title(title, fontsize=12, fontweight='bold')
    ax.spines[['top', 'right']].set_visible(False)
    save_fig(fig, filename)

# ═══════════ 24: slingshot lineage ridge per SC ═══════════
print("24 slingshot lineages ridge ...")
# dominant lineage per cell (which slingshot_pt_i is non-null)
lin_cols = [f'slingshot_pt_{i}' for i in range(1, 8) if f'slingshot_pt_{i}' in obs.columns]
if lin_cols:
    lin_mat = obs[lin_cols].notna().values
    dom_lin = np.argmax(lin_mat, axis=1) + 1
    dom_lin[~lin_mat.any(axis=1)] = 0
    data_by_sc = [dom_lin[obs['malig_subcluster'] == s] for s in sc_order]
    ridge_plot(data_by_sc, sc_order, 'Dominant Slingshot lineage (1-7)',
               'Dominant slingshot lineage per subcluster (V3)',
               '24_cluster_slingshot_lineages_ridge_v3')

# ═══════════ 25: slingshot pt ridge per SC ═══════════
print("25 slingshot pseudotime ridge ...")
data_by_sc = [obs.loc[obs['malig_subcluster'] == s, 'slingshot_pt'].values for s in sc_order]
ridge_plot(data_by_sc, sc_order, 'Slingshot pseudotime',
           'Slingshot pseudotime per subcluster (V3)',
           '25_cluster_slingshot_pseudotime_ridge_v3')

# ═══════════ 26: overall lineage distribution ═══════════
print("26 slingshot lineages overall ...")
if lin_cols:
    fig, ax = plt.subplots(figsize=(9, 5))
    counts = np.bincount(dom_lin, minlength=8)
    labels = ['none'] + [f'L{i}' for i in range(1, 8)]
    colors = ['#CCCCCC'] + [to_rgba(tab20[i]) for i in range(1, 8)]
    bars = ax.bar(range(8), counts, color=colors, edgecolor='white')
    for i, c in enumerate(counts):
        ax.text(i, c + 50, f'{c:,}', ha='center', fontsize=8)
    ax.set_xticks(range(8)); ax.set_xticklabels(labels, fontsize=9)
    ax.set_ylabel('Number of cells', fontsize=10)
    ax.set_title('Slingshot lineage assignment (V3)', fontsize=12, fontweight='bold')
    ax.spines[['top', 'right']].set_visible(False)
    save_fig(fig, '26_slingshot_lineages_ridge_v3')

# ═══════════ 27: overall slingshot pt distribution by stage ═══════════
print("27 slingshot pt distribution ...")
fig, ax = plt.subplots(figsize=(9, 6))
for st in STAGE_ORDER:
    m = obs['progression_stage_v4'] == st
    vals = obs.loc[m, 'slingshot_pt'].dropna().values
    ax.hist(vals, bins=40, density=True, alpha=0.45, color=STAGE_COLORS[st],
            label=f'{st} (n={len(vals):,})')
ax.axvline(obs.loc[obs['malig_subcluster'] == 'SC8', 'slingshot_pt'].median(),
           color='#E64B35', ls='--', lw=1.5, label='SC8 median')
ax.set_xlabel('Slingshot pseudotime', fontsize=10)
ax.set_ylabel('Density', fontsize=10)
ax.set_title('Slingshot pseudotime by stage (V3)', fontsize=12, fontweight='bold')
ax.legend(fontsize=8, frameon=False)
ax.spines[['top', 'right']].set_visible(False)
save_fig(fig, '27_slingshot_pseudotime_ridge_v3')

# ═══════════ 28: monocle3 pt ridge (all SC, but ordered) ═══════════
print("28 monocle3 pt ridge ...")
data_by_sc = [obs.loc[obs['malig_subcluster'] == s, 'monocle3_pseudotime'].values for s in sc_order]
ridge_plot(data_by_sc, sc_order, 'Monocle3 pseudotime',
           'Monocle3 pseudotime per subcluster (V3)',
           '28_monocle3_pseudotime_ridge_v3')

# ═══════════ 29: SC composition along pt bins ═══════════
print("29 monocle3 pt composition by bin ...")
pt_raw = obs['monocle3_pseudotime'].values
# drop NaN cells before binning
valid_pt = ~np.isnan(pt_raw)
pt = pt_raw[valid_pt]
n_bins = 20
bins = np.quantile(pt, np.linspace(0, 1, n_bins + 1))
idx_all = np.full(len(obs), -1)
idx_all[valid_pt] = np.digitize(pt, bins[1:-1])
obs_b = obs.copy()
obs_b['_bin'] = idx_all
fig, ax = plt.subplots(figsize=(13, 6))
comp = np.zeros((n_bins, len(sc_order)))
for b in range(n_bins):
    m = obs_b['_bin'] == b
    if m.sum() == 0:
        continue
    for si, s in enumerate(sc_order):
        comp[b, si] = (obs_b.loc[m, 'malig_subcluster'] == s).sum()
comp = comp / comp.sum(axis=1, keepdims=True) * 100
bottom = np.zeros(n_bins)
for si, s in enumerate(sc_order):
    ax.bar(range(n_bins), comp[:, si], bottom=bottom, color=SC_COLORS[s],
           width=1.0, edgecolor='none')
    bottom += comp[:, si]
ax.set_xlabel('Monocle3 pseudotime bin (0-19, early→late)', fontsize=10)
ax.set_ylabel('Fraction of cells (%)', fontsize=10)
ax.set_title('Subcluster composition along monocle3 pseudotime (V3)', fontsize=12, fontweight='bold')
# legend: top 6 SC
top_sc = [s for s, _ in sorted(
    [(s, obs['malig_subcluster'].value_counts().get(s, 0)) for s in sc_order],
    key=lambda x: -x[1])[:6]]
handles = [mpatches.Patch(color=SC_COLORS[s], label=s) for s in top_sc]
ax.legend(handles=handles, fontsize=8, frameon=False, loc='upper left', title='SC')
ax.spines[['top', 'right']].set_visible(False)
save_fig(fig, '29_monocle3_pseudotime_ridge_by_pt_v3')

# ═══════════ 14: comprehensive summary ═══════════
print("14 comprehensive summary ...")
fig = plt.figure(figsize=(18, 12))
gs = fig.add_gridspec(2, 4, hspace=0.4, wspace=0.3)

# A: UMAP by SC
axa = fig.add_subplot(gs[0, 0])
for s in sc_order:
    m = obs['malig_subcluster'] == s
    axa.scatter(umap[m.values, 0], umap[m.values, 1], s=1.2, c=SC_COLORS[s],
                alpha=0.6, rasterized=True)
axa.set_xticks([]); axa.set_yticks([])
axa.set_title('A. Subclusters (V3)', fontsize=10, fontweight='bold')
for sp in axa.spines.values():
    sp.set_visible(False)

# B: UMAP by stage
axb = fig.add_subplot(gs[0, 1])
for st in STAGE_ORDER:
    m = obs['progression_stage_v4'] == st
    axb.scatter(umap[m.values, 0], umap[m.values, 1], s=1.2, c=STAGE_COLORS[st],
                alpha=0.5, rasterized=True, label=f'{st}')
axb.set_xticks([]); axb.set_yticks([])
axb.set_title('B. Stages', fontsize=10, fontweight='bold')
axb.legend(fontsize=7, markerscale=4)
for sp in axb.spines.values():
    sp.set_visible(False)

# C: SenMayo UMAP
axc = fig.add_subplot(gs[0, 2])
sc_pts = axc.scatter(umap[:, 0], umap[:, 1], c=obs['SenMayo_score'], cmap='YlOrRd',
                     s=1.0, alpha=0.7, rasterized=True)
axc.set_xticks([]); axc.set_yticks([])
axc.set_title('C. SenMayo', fontsize=10, fontweight='bold')
fig.colorbar(sc_pts, ax=axc, fraction=0.04, pad=0.02)
for sp in axc.spines.values():
    sp.set_visible(False)

# D: SC8 highlighted
axd = fig.add_subplot(gs[0, 3])
axd.scatter(umap[:, 0], umap[:, 1], c='#EEEEEE', s=0.4, alpha=0.6, rasterized=True)
m = obs['malig_subcluster'] == 'SC8'
axd.scatter(umap[m.values, 0], umap[m.values, 1], c=SC8_COLOR, s=2, alpha=0.85, rasterized=True)
axd.set_xticks([]); axd.set_yticks([])
axd.set_title('D. SC8 (quiescent)', fontsize=10, fontweight='bold')
for sp in axd.spines.values():
    sp.set_visible(False)

# E: stage fraction per SC
axe = fig.add_subplot(gs[1, 0])
cross = pd.crosstab(obs['malig_subcluster'], obs['progression_stage_v4']).reindex(sc_order)
cross_pct = cross.div(cross.sum(axis=1), axis=0) * 100
bottom = np.zeros(len(sc_order))
for st in STAGE_ORDER:
    axe.bar(np.arange(len(sc_order)), cross_pct[st].values, bottom=bottom,
            color=STAGE_COLORS[st], width=0.8, edgecolor='none')
    bottom += cross_pct[st].values
axe.set_xticks(np.arange(len(sc_order)))
axe.set_xticklabels(sc_order, rotation=90, fontsize=7)
axe.set_ylabel('% cells', fontsize=9)
axe.set_title('E. Stage composition', fontsize=10, fontweight='bold')
axe.spines[['top', 'right']].set_visible(False)

# F: senescence z per SC
axf = fig.add_subplot(gs[1, 1])
sen = obs.groupby('malig_subcluster')['SenMayo_score'].median().reindex(sc_order)
sen_z = (sen - sen.mean()) / sen.std()
colors = [SC8_COLOR if s == 'SC8' else '#AAAAAA' for s in sc_order]
axf.bar(np.arange(len(sc_order)), sen_z.values, color=colors, width=0.7)
axf.set_xticks(np.arange(len(sc_order)))
axf.set_xticklabels(sc_order, rotation=90, fontsize=7)
axf.set_ylabel('SenMayo z', fontsize=9)
axf.set_title('F. SenMayo z-score', fontsize=10, fontweight='bold')
axf.spines[['top', 'right']].set_visible(False)

# G: monocle3 pt boxplot per SC
axg = fig.add_subplot(gs[1, 2])
data = [obs.loc[obs['malig_subcluster'] == s, 'monocle3_pseudotime'].values for s in sc_order]
bp = axg.boxplot(data, patch_artist=True, medianprops={'color': 'black'},
                 flierprops={'markersize': 1, 'alpha': 0.2})
for i, patch in enumerate(bp['boxes']):
    patch.set_facecolor(SC_COLORS[sc_order[i]])
    patch.set_alpha(0.75)
axg.set_xticks(np.arange(len(sc_order)))
axg.set_xticklabels(sc_order, rotation=90, fontsize=7)
axg.set_ylabel('Monocle3 pt', fontsize=9)
axg.set_title('G. Pseudotime', fontsize=10, fontweight='bold')
axg.spines[['top', 'right']].set_visible(False)

# H: CNV score per SC
axh = fig.add_subplot(gs[1, 3])
if 'cnv_score' in obs.columns:
    cnv = obs.groupby('malig_subcluster')['cnv_score'].median().reindex(sc_order)
    axh.bar(np.arange(len(sc_order)), cnv.values, color='#984EA3', width=0.7)
    axh.set_xticks(np.arange(len(sc_order)))
    axh.set_xticklabels(sc_order, rotation=90, fontsize=7)
    axh.set_ylabel('CNV score', fontsize=9)
    axh.set_title('H. CNV burden', fontsize=10, fontweight='bold')
    axh.spines[['top', 'right']].set_visible(False)

fig.suptitle('Stage06 comprehensive summary (V3, C0+C6+C7, 53,265 cells)', fontsize=14, fontweight='bold')
fig.tight_layout(rect=[0, 0, 1, 0.96])
save_fig(fig, '14_stage06_comprehensive_summary_v3')

# ═══════════ 03: trajectory overview ═══════════
print("03 trajectory overview ...")
fig = plt.figure(figsize=(16, 10))
gs = fig.add_gridspec(2, 3, hspace=0.3, wspace=0.25)

# A: monocle3 pt UMAP
axa = fig.add_subplot(gs[0, :2])
sc_pts = axa.scatter(umap[:, 0], umap[:, 1], c=obs['monocle3_pseudotime'],
                     cmap='viridis', s=1.2, alpha=0.7, rasterized=True)
axa.set_xticks([]); axa.set_yticks([])
axa.set_title('A. Monocle3 pseudotime', fontsize=11, fontweight='bold')
fig.colorbar(sc_pts, ax=axa, fraction=0.03, pad=0.01)
for sp in axa.spines.values():
    sp.set_visible(False)

# B: slingshot pt UMAP
axb = fig.add_subplot(gs[0, 2])
if 'slingshot_pt' in obs.columns:
    sc_pts = axb.scatter(umap[:, 0], umap[:, 1], c=obs['slingshot_pt'],
                         cmap='plasma', s=1.2, alpha=0.7, rasterized=True)
    axb.set_xticks([]); axb.set_yticks([])
    axb.set_title('B. Slingshot pseudotime', fontsize=11, fontweight='bold')
    fig.colorbar(sc_pts, ax=axb, fraction=0.04, pad=0.02)
    for sp in axb.spines.values():
        sp.set_visible(False)

# C: SC8 + pseudotime overlay
axc = fig.add_subplot(gs[1, :2])
for s in sc_order:
    m = obs['malig_subcluster'] == s
    alpha = 0.6 if s == 'SC8' else 0.3
    sz = 2.5 if s == 'SC8' else 1.0
    axc.scatter(umap[m.values, 0], umap[m.values, 1], s=sz, c=SC_COLORS[s],
                alpha=alpha, rasterized=True)
axc.set_xticks([]); axc.set_yticks([])
axc.set_title('C. SC8 highlighted (pink) on trajectory', fontsize=11, fontweight='bold')
for sp in axc.spines.values():
    sp.set_visible(False)

# D: SenMayo vs pseudotime scatter
axd = fig.add_subplot(gs[1, 2])
pt = obs['monocle3_pseudotime'].values
sen = obs['SenMayo_score'].values
v = ~np.isnan(pt)
axd.scatter(pt[v], sen[v], s=0.5, c='#B0B0B0', alpha=0.3, rasterized=True)
m = (obs['malig_subcluster'] == 'SC8').values & v
axd.scatter(pt[m], sen[m], s=2, c=SC8_COLOR, alpha=0.7, label='SC8', rasterized=True)
# trend (drop NaN)
bins = np.quantile(pt[v], np.linspace(0, 1, 21))
idx = np.digitize(pt[v], bins[1:-1])
means = [sen[v][idx == i].mean() if (idx == i).any() else np.nan for i in range(20)]
xs = (bins[:-1] + bins[1:]) / 2
axd.plot(xs, means, color='#E64B35', lw=2, label='trend')
axd.set_xlabel('Monocle3 pseudotime', fontsize=10)
axd.set_ylabel('SenMayo score', fontsize=10)
axd.set_title('D. Senescence along trajectory', fontsize=11, fontweight='bold')
axd.legend(fontsize=8)
axd.spines[['top', 'right']].set_visible(False)

fig.suptitle('Trajectory overview (V3): SC8 as quiescent waypoint', fontsize=14, fontweight='bold')
fig.tight_layout(rect=[0, 0, 1, 0.95])
save_fig(fig, '03_trajectory_overview_v3')

print("\nDONE")
