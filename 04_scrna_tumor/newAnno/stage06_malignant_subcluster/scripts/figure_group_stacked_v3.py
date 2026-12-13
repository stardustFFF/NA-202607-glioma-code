"""
figure_group_stacked_v3.py
===========================
以 group (WT/CIN/Treat/Relapse) 为横轴的堆积比例图 (V3, malignant C0+C6+C7)

Panel a: 各阶段内 subcluster (SC0-SC15) 比例堆积图 (100% stacked)
Panel b: 各阶段内 orig cluster (C0/C6/C7) 比例堆积图 (100% stacked)

数据: malignant_subset_v3.h5ad (53,265 cells, 16 SC)
配色: SUB_CLUSTER_COLORS / PARENT_CLUSTER_COLORS (unified_palette 一致)
输出: 25a_group_sc_stacked_v3, 25b_group_cluster_stacked_v3 (PNG+PDF)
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
TBL = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "tables")
FIG = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "figures")
FIG_TOP = os.path.join(PROJECT, "figures")
os.makedirs(TBL, exist_ok=True); os.makedirs(FIG, exist_ok=True); os.makedirs(FIG_TOP, exist_ok=True)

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
STAGE_LABELS = {'WT': 'Wildtype', 'CIN': 'CIN', 'Treat': 'Treat', 'Relapse': 'Relapse'}
STAGE_COLORS = {
    'WT': GROUP_COLORS['Wildtype'], 'CIN': GROUP_COLORS['CIN'],
    'Treat': GROUP_COLORS['Treat'], 'Relapse': GROUP_COLORS['Relapse'],
}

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
print(f"  {malig.shape[0]} cells, stages: {dict(obs['progression_stage_v4'].value_counts())}")

sc_order = sorted(obs['malig_subcluster'].unique(), key=lambda x: int(x.replace('SC', '')))

# ═══════════════════════════════════════════════════════════
# a) Group x subcluster stacked proportion
# ═══════════════════════════════════════════════════════════
fig, ax = plt.subplots(figsize=(11, 6.5))
cross_sc = pd.crosstab(obs['progression_stage_v4'], obs['malig_subcluster'])
cross_sc = cross_sc.reindex(index=STAGE_ORDER, columns=sc_order)
pct_sc = cross_sc.div(cross_sc.sum(axis=1), axis=0) * 100

x = np.arange(len(STAGE_ORDER))
bottom = np.zeros(len(STAGE_ORDER))
for s in sc_order:
    ax.bar(x, pct_sc[s].values, bottom=bottom, width=0.62,
           color=SUB_CLUSTER_COLORS[s], edgecolor='white', linewidth=0.3,
           label=s)
    bottom += pct_sc[s].values

# total n labels
for i, st in enumerate(STAGE_ORDER):
    n = int(cross_sc.loc[st].sum())
    ax.text(i, 102, f'n={n:,}', ha='center', fontsize=9.5, fontweight='bold', color='#333333')

ax.set_xticks(x)
ax.set_xticklabels([STAGE_LABELS[s] for s in STAGE_ORDER], fontsize=11)
ax.set_xlabel('Experimental group', fontsize=11)
ax.set_ylabel('Fraction of malignant cells (%)', fontsize=11)
ax.set_ylim(0, 110)
ax.set_title('Subcluster composition per group (V3, C0+C6+C7)', fontsize=12, fontweight='bold')
# legend: 2 columns to save space
ax.legend(title='Subcluster', loc='upper left', bbox_to_anchor=(1.01, 1.0),
          fontsize=7, title_fontsize=8.5, frameon=False, ncol=2)
ax.spines[['top', 'right']].set_visible(False)
# annotate SC8 and SC12 (key hubs) presence
sc8_pct = pct_sc['SC8'].values
sc12_pct = pct_sc['SC12'].values
for i, st in enumerate(STAGE_ORDER):
    if sc8_pct[i] > 0.5:
        ax.annotate(f'SC8 {sc8_pct[i]:.1f}%', xy=(i, sc8_pct[i]/2), xytext=(i, sc8_pct[i] + 3),
                    fontsize=7.5, color='#8E44AD', fontweight='bold', ha='center',
                    arrowprops=dict(arrowstyle='->', color='#8E44AD', lw=0.8))
save_fig(fig, '25a_group_sc_stacked_v3')

# ═══════════════════════════════════════════════════════════
# b) Group x orig cluster stacked proportion
# ═══════════════════════════════════════════════════════════
fig, ax = plt.subplots(figsize=(9, 6))
cross_cl = pd.crosstab(obs['progression_stage_v4'], obs['orig_cluster'])
cross_cl = cross_cl.reindex(index=STAGE_ORDER)
pct_cl = cross_cl.div(cross_cl.sum(axis=1), axis=0) * 100

bottom = np.zeros(len(STAGE_ORDER))
for cl in ['0', '6', '7']:
    ax.bar(x, pct_cl[cl].values, bottom=bottom, width=0.55,
           color=PARENT_CLUSTER_COLORS[f'C{cl}'], edgecolor='white', linewidth=0.6,
           label=f'C{cl}')
    bottom += pct_cl[cl].values

for i, st in enumerate(STAGE_ORDER):
    n = int(cross_cl.loc[st].sum())
    ax.text(i, 102, f'n={n:,}', ha='center', fontsize=10, fontweight='bold', color='#333333')

ax.set_xticks(x)
ax.set_xticklabels([STAGE_LABELS[s] for s in STAGE_ORDER], fontsize=11)
ax.set_xlabel('Experimental group', fontsize=11)
ax.set_ylabel('Fraction of malignant cells (%)', fontsize=11)
ax.set_ylim(0, 110)
ax.set_title('Parent clone composition per group (C0 / C6 / C7)', fontsize=12, fontweight='bold')
ax.legend(title='Parent cluster', loc='upper left', fontsize=9, title_fontsize=9.5, frameon=False)
ax.spines[['top', 'right']].set_visible(False)
save_fig(fig, '25b_group_cluster_stacked_v3')

# ── save tables ──
pct_sc.to_csv(os.path.join(TBL, "group_sc_composition_pct_v3.csv"))
pct_cl.to_csv(os.path.join(TBL, "group_cluster_composition_pct_v3.csv"))
print("  tables saved")

print("\n=== Group x SC composition (top rows) ===")
print(pct_sc.round(1).to_string())
print("\n=== Group x Cluster composition ===")
print(pct_cl.round(1).to_string())
print("DONE")
