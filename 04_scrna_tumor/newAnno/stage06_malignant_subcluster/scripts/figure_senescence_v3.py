"""
figure_senescence_v3.py
=========================
衰老专项图 (V3, C0+C6+C7) — 对应旧 v2 缺失图

  15_cin_senescence_association_v3  — CIN 阶段衰老分数 vs 非CIN (SC8 高亮)
  16_senescence_modules_subcluster_v3 — SenMayo/SASP/CIN70 模块 per SC 热图
  17_senescence_umap_grid_v3        — 衰老分数 UMAP 网格 (SenMayo/SASP/Classic/CIN70)
  33_SC8_multi_panel_characterization_v3 — SC8 综合表征 (比例/特征/基因/UMAP)

配色: unified_palette + SC8=#F39B7F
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
from scipy.stats import mannwhitneyu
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
SC8_DARK = '#E64B35'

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
sc8_mask = obs['malig_subcluster'] == 'SC8'

SEN_MODULES = {
    'SenMayo': 'SenMayo_score',
    'SASP': 'SASP_score',
    'Classic': 'Senescence_Classic_score',
    'CIN70': 'CIN70_score',
    'AntiApopt': 'Anti_Apoptotic_score',
}
available = {k: v for k, v in SEN_MODULES.items() if v in obs.columns}

# ═══════════ 15: CIN-senescence association ═══════════
print("15 cin senescence association ...")
fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
for ax, module, col in [
    (axes[0], 'SenMayo', 'SenMayo_score'),
    (axes[1], 'SASP', 'SASP_score'),
]:
    cin_m = obs['progression_stage_v4'] == 'CIN'
    noncin_m = obs['progression_stage_v4'] != 'CIN'
    # boxplot SC8 vs others within CIN
    groups = [
        obs.loc[sc8_mask & cin_m, col].values,
        obs.loc[(~sc8_mask) & cin_m, col].values,
        obs.loc[sc8_mask & noncin_m, col].values,
        obs.loc[(~sc8_mask) & noncin_m, col].values,
    ]
    labels = ['SC8\nCIN', 'other\nCIN', 'SC8\nnon-CIN', 'other\nnon-CIN']
    bp = ax.boxplot(groups, patch_artist=True, medianprops={'color': 'black'},
                    flierprops={'markersize': 2, 'alpha': 0.3})
    for i, patch in enumerate(bp['boxes']):
        patch.set_facecolor(SC8_COLOR if i in [0, 2] else '#B0B0B0')
        patch.set_alpha(0.8)
    # significance SC8-CIN vs other-CIN
    try:
        _, p = mannwhitneyu(groups[0], groups[1])
        ymax = max([g.max() for g in groups])
        ax.plot([1, 2], [ymax * 1.02, ymax * 1.02], color='black', lw=1)
        ax.text(1.5, ymax * 1.05, f'p={p:.1e}', ha='center', fontsize=8, fontweight='bold')
    except Exception:
        pass
    ax.set_xticklabels(labels, fontsize=8.5)
    ax.set_ylabel(f'{module} score', fontsize=10)
    ax.set_title(f'CIN-induced {module}: SC8 vs others', fontsize=11, fontweight='bold')
    ax.spines[['top', 'right']].set_visible(False)
fig.suptitle('SC8 senescence induction at CIN stage (V3)', fontsize=12, fontweight='bold')
fig.tight_layout(rect=[0, 0, 1, 0.93])
save_fig(fig, '15_cin_senescence_association_v3')

# ═══════════ 16: senescence modules per SC heatmap ═══════════
print("16 senescence modules subcluster ...")
mod_med = obs.groupby('malig_subcluster')[list(available.values())].median().reindex(sc_order)
z = mod_med.apply(lambda x: (x - x.mean()) / (x.std() + 1e-9), axis=0)
fig, ax = plt.subplots(figsize=(9, 7))
im = ax.imshow(z.values.T, aspect='auto', cmap='RdBu_r', vmin=-2, vmax=2)
ax.set_yticks(np.arange(len(available)))
ax.set_yticklabels(list(available.keys()), fontsize=10)
ax.set_xticks(np.arange(len(sc_order)))
ax.set_xticklabels(sc_order, rotation=90, fontsize=8)
# SC8 highlight column border
sc8_i = sc_order.index('SC8')
ax.axvline(sc8_i - 0.5, color=SC8_DARK, lw=2)
ax.axvline(sc8_i + 0.5, color=SC8_DARK, lw=2)
ax.set_title('Senescence module scores by subcluster (V3, SC8 boxed)', fontsize=12, fontweight='bold')
cbar = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
cbar.set_label('row z-score', fontsize=8)
save_fig(fig, '16_senescence_modules_subcluster_v3')

# ═══════════ 17: senescence UMAP grid ═══════════
print("17 senescence umap grid ...")
n = len(available)
fig, axes = plt.subplots(2, (n + 1) // 2, figsize=(5 * ((n + 1) // 2), 10))
axes = np.atleast_1d(axes).flatten()
for i, (modname, col) in enumerate(available.items()):
    ax = axes[i]
    sc_pts = ax.scatter(umap[:, 0], umap[:, 1], c=obs[col], cmap='YlOrRd',
                        s=1.2, alpha=0.7, rasterized=True)
    # SC8 contour (density outline)
    m = sc8_mask.values
    sc8_pts = umap[m]
    from scipy.stats import gaussian_kde
    try:
        if len(sc8_pts) > 50:
            kde = gaussian_kde(sc8_pts.T, bw_method=0.1)
            xs = np.linspace(umap[:, 0].min(), umap[:, 0].max(), 60)
            ys = np.linspace(umap[:, 1].min(), umap[:, 1].max(), 60)
            xx, yy = np.meshgrid(xs, ys)
            grid = np.vstack([xx.ravel(), yy.ravel()])
            zz = kde(grid).reshape(xx.shape)
            ax.contour(xx, yy, zz, levels=[zz.max() * 0.25], colors=SC8_DARK,
                       linewidths=1.2, alpha=0.8)
    except Exception:
        pass
    ax.set_title(f'{modname} (V3)', fontsize=11, fontweight='bold')
    ax.set_xticks([]); ax.set_yticks([])
    fig.colorbar(sc_pts, ax=ax, fraction=0.04, pad=0.02)
    for sp in ax.spines.values():
        sp.set_visible(False)
for j in range(n, len(axes)):
    axes[j].axis('off')
fig.suptitle('Senescence module scores on UMAP (V3, SC8 outline)', fontsize=13, fontweight='bold')
fig.tight_layout(rect=[0, 0, 1, 0.94])
save_fig(fig, '17_senescence_umap_grid_v3')

# ═══════════ 33: SC8 multi-panel characterization ═══════════
print("33 SC8 multi-panel ...")
fig = plt.figure(figsize=(16, 12))
gs = fig.add_gridspec(2, 3, hspace=0.35, wspace=0.25)

# A: SC8 fraction per stage
axa = fig.add_subplot(gs[0, 0])
stage_tot = obs['progression_stage_v4'].value_counts()
sc8_by_stage = obs.loc[sc8_mask, 'progression_stage_v4'].value_counts()
fracs = [sc8_by_stage.get(s, 0) / stage_tot.get(s, 1) * 100 for s in STAGE_ORDER]
axa.bar(STAGE_ORDER, fracs, color=[SC8_COLOR if s == 'Treat' else '#D0D0D0' for s in STAGE_ORDER],
        width=0.6, edgecolor='white')
for i, f in enumerate(fracs):
    axa.text(i, f + 0.8, f'{f:.1f}%', ha='center', fontsize=9, fontweight='bold')
axa.set_ylabel('SC8 / malignant (%)', fontsize=9)
axa.set_title('A. SC8 stage presence', fontsize=10, fontweight='bold')
axa.spines[['top', 'right']].set_visible(False)

# B: SenMayo & SASP median per SC (SC8 highlight)
axb = fig.add_subplot(gs[0, 1])
x = np.arange(len(sc_order))
width = 0.35
sen_med = obs.groupby('malig_subcluster')['SenMayo_score'].median().reindex(sc_order)
sasp_med = obs.groupby('malig_subcluster')['SASP_score'].median().reindex(sc_order)
colors_sen = [SC8_COLOR if s == 'SC8' else '#AAAAAA' for s in sc_order]
colors_sasp = [SC8_DARK if s == 'SC8' else '#CCCCCC' for s in sc_order]
axb.bar(x - width/2, sen_med.values, width, color=colors_sen, label='SenMayo')
axb.bar(x + width/2, sasp_med.values, width, color=colors_sasp, label='SASP')
axb.set_xticks(x); axb.set_xticklabels(sc_order, rotation=90, fontsize=6.5)
axb.set_ylabel('Median score', fontsize=9)
axb.set_title('B. Senescence scores (SC8 colored)', fontsize=10, fontweight='bold')
axb.legend(fontsize=8)
axb.spines[['top', 'right']].set_visible(False)

# C: key genes SC8 vs others
axc = fig.add_subplot(gs[0, 2])
genes = ['Cdkn1a', 'Cdkn2a', 'Mki67', 'Glb1', 'Serpine1', 'Gadd45b']
valid_genes = [g for g in genes if g in malig.var_names]
sc8_expr = [malig[sc8_mask.values, g].X.toarray().flatten().mean() for g in valid_genes]
other_expr = [malig[(~sc8_mask).values, g].X.toarray().flatten().mean() for g in valid_genes]
xpos = np.arange(len(valid_genes))
axc.bar(xpos - 0.2, sc8_expr, 0.4, color=SC8_COLOR, label='SC8')
axc.bar(xpos + 0.2, other_expr, 0.4, color='#B0B0B0', label='other')
axc.set_xticks(xpos); axc.set_xticklabels(valid_genes, rotation=45, fontsize=8)
axc.set_ylabel('Mean expression', fontsize=9)
axc.set_title('C. Key genes: SC8 vs other', fontsize=10, fontweight='bold')
axc.legend(fontsize=8)
axc.spines[['top', 'right']].set_visible(False)

# D: SC8 UMAP highlight
axd = fig.add_subplot(gs[1, :2])
axd.scatter(umap[:, 0], umap[:, 1], c='#EEEEEE', s=0.3, alpha=0.6, rasterized=True)
axd.scatter(umap[sc8_mask.values, 0], umap[sc8_mask.values, 1], c=SC8_COLOR,
            s=2, alpha=0.8, rasterized=True)
axd.set_xlabel('UMAP1'); axd.set_ylabel('UMAP2')
axd.set_xticks([]); axd.set_yticks([])
axd.set_title('D. SC8 on UMAP (n=2,798)', fontsize=10, fontweight='bold')
for sp in axd.spines.values():
    sp.set_visible(False)

# E: SC8 pseudotime distribution
axe = fig.add_subplot(gs[1, 2])
pt_all = obs['monocle3_pseudotime'].dropna()
pt_sc8 = obs.loc[sc8_mask, 'monocle3_pseudotime'].dropna()
axe.hist(pt_all, bins=40, density=True, alpha=0.3, color='#AAAAAA', label='all')
axe.hist(pt_sc8, bins=30, density=True, alpha=0.8, color=SC8_COLOR, label='SC8')
axe.axvline(pt_sc8.median(), color=SC8_DARK, ls='--', lw=1.5)
axe.set_xlabel('Monocle3 pseudotime', fontsize=9)
axe.set_ylabel('Density', fontsize=9)
axe.set_title('E. SC8 pseudotime', fontsize=10, fontweight='bold')
axe.legend(fontsize=8)
axe.spines[['top', 'right']].set_visible(False)

fig.suptitle('SC8 quiescent subcluster characterization (V3)', fontsize=13, fontweight='bold')
fig.tight_layout(rect=[0, 0, 1, 0.95])
save_fig(fig, '33_SC8_multi_panel_characterization_v3')

print("\nDONE")
