"""
figure_SC8_CIN_Treat_v3.py
============================
SC8 (quiescent) 在 CIN→Treat→Relapse 中的作用 — 新图集 (不覆盖旧 22 系列)

Panel a: SC8 占各阶段恶性细胞比例 (100% stacked 或 bar) — 治疗抵抗静止池
Panel b: SC8 vs 非SC8 恶性细胞功能特征对比 (SenMayo/SASP/CNV/Mki67) — CIN & Treat
Panel c: SC8 关键基因时序 (Cdkn1a/Serpine1/Gadd45b/Mki67) WT→CIN→Treat→Relapse
Panel d: SC8 各阶段 UMAP 分布 (WT/CIN/Treat/Relapse 4 panels)

配色: 延续 GROUP_COLORS (WT/CIN/Treat/Relapse) + SC8=粉 (#F39B7F)
输出: 22g_sc8_cin_treat_*.png/pdf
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
TBL = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "tables")
FIG = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "figures")
FIG_TOP = os.path.join(PROJECT, "figures")
os.makedirs(FIG, exist_ok=True); os.makedirs(FIG_TOP, exist_ok=True)

# figure-style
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
SC8_COLOR = '#F39B7F'  # quiescent hub (consistent)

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
if 'Mki67' in malig.var_names:
    obs['Mki67_expr'] = malig[:, 'Mki67'].X.toarray().flatten()

sc8_mask = obs['malig_subcluster'] == 'SC8'
umap = malig.obsm['X_umap']

# ═══════════════════════════════════════════════════════════
# a) SC8 fraction of stage (bar + %, highlight Treat)
# ═══════════════════════════════════════════════════════════
fig, ax = plt.subplots(figsize=(8, 5))
stage_tot = obs['progression_stage_v4'].value_counts()
sc8_by_stage = obs.loc[sc8_mask, 'progression_stage_v4'].value_counts()
fracs = [sc8_by_stage.get(s, 0) / stage_tot.get(s, 1) * 100 for s in STAGE_ORDER]
ns = [sc8_by_stage.get(s, 0) for s in STAGE_ORDER]
bars = ax.bar(STAGE_ORDER, fracs, color=[SC8_COLOR if s == 'Treat' else '#C8C8C8' for s in STAGE_ORDER],
              width=0.6, edgecolor='white', linewidth=0.8)
for i, (f, n) in enumerate(zip(fracs, ns)):
    ax.text(i, f + 0.8, f'{f:.1f}%', ha='center', fontsize=10, fontweight='bold',
            color='#E64B35' if STAGE_ORDER[i] == 'Treat' else '#333333')
    ax.text(i, f / 2, f'n={n:,}', ha='center', va='center', fontsize=8.5,
            color='white', fontweight='bold')
ax.set_ylabel('SC8 / malignant cells of stage (%)', fontsize=10)
ax.set_title('SC8 is the only malignant subcluster surviving treatment (50%)', fontsize=11, fontweight='bold')
ax.spines[['top', 'right']].set_visible(False)
ax.set_ylim(0, max(fracs) * 1.25)
ax.annotate('treatment resistance\nquiescent pool', xy=(2, fracs[2]), xytext=(2.5, fracs[2] * 0.75),
            fontsize=9, color='#E64B35', fontweight='bold',
            arrowprops=dict(arrowstyle='->', color='#E64B35', lw=1.2))
save_fig(fig, '22g_sc8_stage_fraction_v3')

# ═══════════════════════════════════════════════════════════
# b) SC8 vs non-SC8 feature comparison (CIN & Treat)
# ═══════════════════════════════════════════════════════════
feats = [('SenMayo_score', 'SenMayo'), ('SASP_score', 'SASP'),
         ('cnv_score', 'CNV score'), ('Mki67_expr', 'Mki67 expr')]
fig, axes = plt.subplots(2, 2, figsize=(10, 8))
for idx, (col, label) in enumerate(feats):
    ax = axes[idx // 2, idx % 2]
    positions, labels_plot, data_sc8, data_rest, sigs = [], [], [], [], []
    for i, st in enumerate(['CIN', 'Treat']):
        m_stage = obs['progression_stage_v4'] == st
        a = obs.loc[(obs['malig_subcluster'] == 'SC8') & m_stage, col].values
        b = obs.loc[(obs['malig_subcluster'] != 'SC8') & m_stage, col].values
        positions += [i * 3, i * 3 + 1]
        labels_plot += [f'SC8\n(n={len(a)})', f'other\n(n={len(b)})']
        data_sc8.append(a); data_rest.append(b)
        if len(a) >= 5 and len(b) >= 5:
            try:
                _, p = mannwhitneyu(a, b)
                sigs.append('*' if p < 0.05 else '')
            except Exception:
                sigs.append('')
        else:
            sigs.append('')
    # box plots
    bp1 = ax.boxplot([data_sc8[0], data_rest[0], data_sc8[1], data_rest[1]],
                     positions=positions, widths=0.7, patch_artist=True,
                     medianprops={'color': 'black', 'linewidth': 1.2},
                     flierprops={'markersize': 2, 'alpha': 0.3})
    for i, patch in enumerate(bp1['boxes']):
        patch.set_facecolor(SC8_COLOR if i % 2 == 0 else '#B0B0B0')
        patch.set_alpha(0.8)
    # significance
    for i, (s, label_s) in enumerate(zip(sigs, ['CIN', 'Treat'])):
        if s:
            ax.text(i * 3 + 0.5, ax.get_ylim()[1] * 0.95, s, ha='center', fontsize=14, color='#E64B35')
    # stage separators
    for i in [1]:
        ax.axvline(i * 3 + 1.5, color='#DDDDDD', lw=1, ls='--')
    ax.text(0.5, ax.get_ylim()[0] + (ax.get_ylim()[1] - ax.get_ylim()[0]) * 0.04, 'CIN', ha='center', fontsize=9, fontweight='bold')
    ax.text(3.5, ax.get_ylim()[0] + (ax.get_ylim()[1] - ax.get_ylim()[0]) * 0.04, 'Treat', ha='center', fontsize=9, fontweight='bold')
    ax.set_xticks(positions); ax.set_xticklabels(labels_plot, fontsize=7.5)
    ax.set_ylabel(label, fontsize=9)
    ax.spines[['top', 'right']].set_visible(False)
fig.suptitle('SC8 vs other malignant cells — CIN & Treat (quiescent vs cycling)', fontsize=12, fontweight='bold')
fig.tight_layout(rect=[0, 0, 1, 0.95])
save_fig(fig, '22h_sc8_vs_others_cin_treat_v3')

# ═══════════════════════════════════════════════════════════
# c) SC8 key genes across stages (WT→CIN→Treat→Relapse)
# ═══════════════════════════════════════════════════════════
genes = ['Cdkn1a', 'Serpine1', 'Gadd45b', 'Glb1', 'Mki67']
valid_genes = [g for g in genes if g in malig.var_names]
fig, ax = plt.subplots(figsize=(9, 5.5))
x_pos = np.arange(len(STAGE_ORDER))
gene_colors = ['#E64B35', '#F39B7F', '#FFD92F', '#4DBBD5', '#00A087']
for gi, g in enumerate(valid_genes):
    vals = []
    for st in STAGE_ORDER:
        m = sc8_mask & (obs['progression_stage_v4'] == st)
        vals.append(malig[m.values, g].X.toarray().flatten().mean() if m.sum() > 0 else np.nan)
    ax.plot(x_pos, vals, marker='o', ms=6, lw=2, color=gene_colors[gi], label=g)
ax.set_xticks(x_pos); ax.set_xticklabels(STAGE_ORDER, fontsize=10)
ax.set_xlabel('Stage', fontsize=10)
ax.set_ylabel('Mean expression (log-normalized)', fontsize=10)
ax.set_title('SC8 quiescence/senescence genes across stages', fontsize=11, fontweight='bold')
ax.legend(fontsize=8.5, frameon=False, ncol=2)
ax.spines[['top', 'right']].set_visible(False)
# annotate p21 rise
ax.annotate('p21 (Cdkn1a) induced at CIN,\nmaintained in Treat', xy=(1, 1.29), xytext=(1.6, 1.5),
            fontsize=8.5, color='#E64B35', fontweight='bold',
            arrowprops=dict(arrowstyle='->', color='#E64B35', lw=1.1))
save_fig(fig, '22i_sc8_genes_across_stages_v3')

# ═══════════════════════════════════════════════════════════
# d) SC8 on UMAP by stage (4 panels)
# ═══════════════════════════════════════════════════════════
fig, axes = plt.subplots(1, 4, figsize=(20, 5))
for i, st in enumerate(STAGE_ORDER):
    ax = axes[i]
    m_stage = obs['progression_stage_v4'] == st
    m_sc8_stage = sc8_mask & m_stage
    ax.scatter(umap[:, 0], umap[:, 1], c='#EEEEEE', s=0.3, alpha=0.6, rasterized=True)
    ax.scatter(umap[m_sc8_stage.values, 0], umap[m_sc8_stage.values, 1],
               c=SC8_COLOR, s=2.5, alpha=0.85, rasterized=True)
    n = int(m_sc8_stage.sum())
    ax.set_title(f'{st}\nSC8 n={n:,} ({n / max(stage_tot.get(st, 1), 1) * 100:.1f}%)',
                 fontsize=11, fontweight='bold')
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ['top', 'right']:
        ax.spines[sp].set_visible(False)
fig.suptitle('SC8 (quiescent) distribution across stages — enriched after treatment', fontsize=13, fontweight='bold')
fig.tight_layout(rect=[0, 0, 1, 0.92])
save_fig(fig, '22j_sc8_umap_by_stage_v3')

print("DONE")
