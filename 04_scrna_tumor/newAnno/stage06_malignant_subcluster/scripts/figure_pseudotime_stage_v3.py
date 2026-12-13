"""
figure_pseudotime_stage_v3.py
===============================
修复版 pseudotime 阶段图 — 诚实反映 WT-root 轨迹

27_pseudotime_stage_comparison_v3  — 三种轨迹方法 (Monocle3/DPT/Slingshot-diffmap)
                                     的阶段分布对比 + WT root 标注 + Wilcoxon 显著性
29_subcluster_composition_pt_v3    — 沿 monocle3 pt 的 SC 组成 heatmap (16 SC 全可见,
                                     按 pt 排序: 早期 WT-dominant 在上, 晚期 Relapse 在下)

配色: unified_palette + SC 色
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
sc_order = sorted(obs['malig_subcluster'].unique(), key=lambda x: int(x.replace('SC', '')))
SC_COLORS = {s: SUB_CLUSTER_COLORS[s] for s in sc_order}  # unified palette (SC8 = #9467bd, matches 02_umap)

# ═══════════════════════════════════════════════════════════
# 27: pseudotime by stage — three methods comparison
# ═══════════════════════════════════════════════════════════
print("27 pseudotime stage comparison ...")
methods = [
    ('Monocle3 (PCA graph)', 'monocle3_pseudotime', 'viridis',
     'primary trajectory: WT → CIN → Relapse'),
    ('DPT (diffusion, WT-rooted)', 'dpt_wt_root', 'viridis',
     'root = WT centroid (iroot=5954)'),
    ('Slingshot (diffmap, root=WT cell)', 'slingshot_pt_diffmap', 'plasma',
     'root = GL_4_TCATTTGGTGCTGTCG (WT, SC4)'),
]

fig, axes = plt.subplots(1, 3, figsize=(18, 6))
for ax, (label, col, cmap, note) in zip(axes, methods):
    # density per stage
    for st in STAGE_ORDER:
        m = obs['progression_stage_v4'] == st
        v = obs.loc[m, col].dropna().values
        if len(v) == 0:
            continue
        ax.hist(v, bins=50, density=True, alpha=0.4, color=STAGE_COLORS[st],
                label=f'{st} (n={len(v):,})')
    # medians
    medians = {}
    for st in STAGE_ORDER:
        m = obs['progression_stage_v4'] == st
        medians[st] = obs.loc[m, col].median()
    # significance WT vs Relapse
    wt_v = obs.loc[obs['progression_stage_v4'] == 'WT', col].dropna().values
    rel_v = obs.loc[obs['progression_stage_v4'] == 'Relapse', col].dropna().values
    try:
        _, p = mannwhitneyu(wt_v, rel_v)
        sig = '***' if p < 1e-3 else '**' if p < 1e-2 else '*' if p < 0.05 else 'ns'
    except Exception:
        sig = '?'
    # text box with medians + p
    txt = (f'median: WT={medians["WT"]:.3f}  CIN={medians["CIN"]:.3f}\n'
           f'Relapse={medians["Relapse"]:.3f}  Treat={medians["Treat"]:.3f}\n'
           f'WT vs Relapse: {sig} (p={p:.1e})')
    ax.text(0.98, 0.97, txt, transform=ax.transAxes, ha='right', va='top',
            fontsize=7.5, bbox=dict(boxstyle='round,pad=0.3', fc='white',
                                    ec='#CCCCCC', lw=0.6))
    ax.set_xlabel(f'Pseudotime — {label}', fontsize=9)
    ax.set_ylabel('Density', fontsize=9)
    ax.set_title(label, fontsize=10.5, fontweight='bold')
    ax.legend(fontsize=7, frameon=False, loc='upper right', ncol=2)
    ax.spines[['top', 'right']].set_visible(False)

fig.suptitle('Pseudotime by stage: three WT-rooted methods (V3, C0+C6+C7, 53,265 cells)\n'
             'Only Monocle3 clearly resolves the WT → Relapse progression in this continuous tumour manifold',
             fontsize=12, fontweight='bold')
fig.tight_layout(rect=[0, 0, 1, 0.9])
save_fig(fig, '27_pseudotime_stage_comparison_v3')

# ═══════════════════════════════════════════════════════════
# 29: subcluster composition along monocle3 pt — HEATMAP
# ═══════════════════════════════════════════════════════════
print("29 subcluster composition heatmap ...")
pt = obs['monocle3_pseudotime'].values
v = ~np.isnan(pt)
pt_v = pt[v]
n_bins = 20
bins = np.quantile(pt_v, np.linspace(0, 1, n_bins + 1))
idx_all = np.full(len(obs), -1)
idx_all[v] = np.digitize(pt_v, bins[1:-1])

# composition matrix: SC x bin
comp = np.zeros((len(sc_order), n_bins))
for si, s in enumerate(sc_order):
    m = obs['malig_subcluster'] == s
    for b in range(n_bins):
        comp[si, b] = ((m & (idx_all == b)) & v).sum()
# normalize per bin (fraction of SC in each bin)
comp_pct = comp / comp.sum(axis=0, keepdims=True) * 100
# order SCs by median monocle3 pt (early at top for readability)
sc_pt = obs.groupby('malig_subcluster')['monocle3_pseudotime'].median()
sc_sorted = list(sc_pt.sort_values().index)   # early -> late
comp_df = pd.DataFrame(comp, index=sc_order, columns=[f'b{i}' for i in range(n_bins)])
comp_pct_df = comp_df.div(comp_df.sum(axis=0), axis=1) * 100
comp_pct_df = comp_pct_df.reindex(sc_sorted)  # early at top

# stage fraction per SC (for left annotation)
stage_frac = pd.crosstab(obs['malig_subcluster'], obs['progression_stage_v4'],
                         normalize='index').reindex(sc_sorted)

fig = plt.figure(figsize=(14, 9))
gs = fig.add_gridspec(1, 3, width_ratios=[0.06, 1, 0.14], wspace=0.05)

# left: SC labels + WT/Relapse fraction bar
axl = fig.add_subplot(gs[0])
wt_frac = stage_frac['WT'].values
rel_frac = stage_frac['Relapse'].values
ypos = np.arange(len(sc_sorted))
axl.barh(ypos, wt_frac * 100, color=STAGE_COLORS['WT'], height=0.8, label='WT')
axl.barh(ypos, -rel_frac * 100, color=STAGE_COLORS['Relapse'], height=0.8, label='Relapse')
axl.set_ylim(-0.5, len(sc_sorted) - 0.5)
axl.set_xlim(-60, 100)
axl.set_yticks(ypos)
axl.set_yticklabels([s for s in sc_sorted], fontsize=9, fontweight='bold')
axl.invert_yaxis()  # top = early SC (matches heatmap)
axl.set_xticks([-50, 0, 50, 100])
axl.set_xticklabels(['50', '0', '50', '100'], fontsize=7)
axl.set_xlabel('WT←  % →Rel', fontsize=8)
axl.legend(fontsize=6, loc='upper right', frameon=False)
axl.spines[['top', 'right']].set_visible(False)

# center: heatmap (rows = SC sorted early->late, top row = earliest)
axm = fig.add_subplot(gs[1])
im = axm.imshow(comp_pct_df.values, aspect='auto', cmap='YlOrRd',
                vmin=0, vmax=min(40, comp_pct_df.values.max()))
axm.set_xticks(range(n_bins))
axm.set_xticklabels([str(i) for i in range(n_bins)], fontsize=8)
axm.set_xlabel('Monocle3 pseudotime bin (0 = WT root → 19 = late)', fontsize=9)
axm.set_yticks([])
cbar = fig.colorbar(im, ax=axm, fraction=0.04, pad=0.02)
cbar.set_label('% of cells in bin', fontsize=8)
axm.set_title('Subcluster composition along pseudotime', fontsize=11, fontweight='bold')

# right: SC monocle3 pt median (sorted, aligned)
axr = fig.add_subplot(gs[2])
pt_med = sc_pt.reindex(sc_sorted).values
axr.barh(ypos, pt_med, color='#4DBBD5', height=0.8)
axr.set_ylim(-0.5, len(sc_sorted) - 0.5)
axr.invert_yaxis()
axr.set_yticks([])
axr.set_xlabel('med pt', fontsize=8)
axr.spines[['top', 'right']].set_visible(False)
for sp in ['left', 'bottom']:
    axr.spines[sp].set_visible(False)

fig.suptitle('Subcluster composition along Monocle3 pseudotime (V3, WT-rooted)\n'
             'Early bins enriched for WT-dominant SC (SC12/8/9/5), late bins for Relapse-dominant SC (SC13/7/0)',
             fontsize=12, fontweight='bold')
fig.tight_layout(rect=[0, 0, 1, 0.9])
save_fig(fig, '29_subcluster_composition_pt_v3')

print("\nDONE")
