"""
figure_neftel_progression_v3.py
=================================
Neftel 表型证明复发时细胞状态改变 (V3)

证据基础 (check_neftel_pt.py):
  - MES 沿 monocle3 pt 单调上升: bin0 40% -> bin9 59% (score 0.227 -> 0.399)
  - OPC 沿 pt 下降: bin0 25% -> bin9 13%
  - 复发 outflow: SC11=77% MES, SC13=55% MES (复发终端), SC8=41%, SC14=20%

图 (45a-d):
  45a: Neftel state 沿 pseudotime 的堆叠比例 (MES 上升 / OPC 下降)
  45b: Neftel scores 沿 pseudotime 折线 (4 状态, MES 上升清晰)
  45c: Neftel state × 阶段 (WT/CIN/Treat/Relapse) 堆叠 + 时间线
  45d: 复发 outflow SC (SC8/SC3/SC14/SC11/SC13) 的 Neftel state 组成

配色: NEFTEL_COLORS (NPC红/OPC蓝/AC绿/MES橙) + STAGE_COLORS + SC_FILL
输出: PNG -> newAnno/figures/enrichment? NO — stage06 figures + figures/
      45 系列属于轨迹/表型分析, 存 figures/ 根 + stage06 figures/
"""
import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D as _L2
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
NEFTEL_ORDER = ['AC', 'MES', 'NPC', 'OPC']
NEFTEL_COLORS = {k: NEFTEL_COLORS.get(k, '#888888') for k in NEFTEL_ORDER}
SC_FILL = {s: SUB_CLUSTER_COLORS[s] for s in SUB_CLUSTER_ORDER}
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
pt = obs['monocle3_pseudotime']
v = ~pt.isna()
pt_v = pt[v].values

# ═══════════════════════════════════════════════════════════
# 45a: Neftel state stacked along pseudotime
# ═══════════════════════════════════════════════════════════
print("45a Neftel along pseudotime (stacked) ...")
n_bins = 10
bins = np.quantile(pt_v, np.linspace(0, 1, n_bins + 1))
idx = np.full(len(obs), -1)
idx[v.values] = np.digitize(pt_v, bins[1:-1])

frac = np.zeros((n_bins, 4))
for b in range(n_bins):
    m = idx == b
    if m.sum() == 0:
        continue
    comp = obs.loc[m, 'Neftel_state'].value_counts(normalize=True)
    for si, st in enumerate(NEFTEL_ORDER):
        frac[b, si] = comp.get(st, 0) * 100

fig, ax = plt.subplots(figsize=(12, 6.5))
bottom = np.zeros(n_bins)
for si, st in enumerate(NEFTEL_ORDER):
    ax.bar(range(n_bins), frac[:, si], bottom=bottom, color=NEFTEL_COLORS[st],
           width=0.9, edgecolor='white', linewidth=0.4, label=st)
    bottom += frac[:, si]
# MES/OPC annotate
ax.annotate('MES ↑ 40%→59%', xy=(9, 55), xytext=(6.2, 68),
            fontsize=9, color=NEFTEL_COLORS['MES'], fontweight='bold',
            arrowprops=dict(arrowstyle='->', color=NEFTEL_COLORS['MES'], lw=1.5))
ax.annotate('OPC ↓ 25%→13%', xy=(9, 88), xytext=(6.8, 96),
            fontsize=9, color=NEFTEL_COLORS['OPC'], fontweight='bold',
            arrowprops=dict(arrowstyle='->', color=NEFTEL_COLORS['OPC'], lw=1.5))
ax.set_xticks(range(n_bins))
ax.set_xticklabels([str(i) for i in range(n_bins)], fontsize=9)
ax.set_xlabel('Monocle3 pseudotime bin (0 = WT root → 9 = late relapse)', fontsize=10)
ax.set_ylabel('Fraction of cells (%)', fontsize=10)
ax.set_title('Neftel state shifts along pseudotime — MES gain, OPC loss at relapse (V3)', fontsize=12, fontweight='bold')
ax.legend(fontsize=9, frameon=False, ncol=4, loc='upper left')
ax.spines[['top', 'right']].set_visible(False)
save_fig(fig, '45a_neftel_pseudotime_v3')

# ═══════════════════════════════════════════════════════════
# 45b: Neftel scores line plot along pseudotime
# ═══════════════════════════════════════════════════════════
print("45b Neftel scores line ...")
score_cols = ['Neftel_AC_score', 'Neftel_MES_score', 'Neftel_NPC_score', 'Neftel_OPC_score']
fig, ax = plt.subplots(figsize=(11, 6))
xs = (bins[:-1] + bins[1:]) / 2
for si, (st, col) in enumerate(zip(NEFTEL_ORDER, score_cols)):
    means = [obs.loc[idx == b, col].mean() if (idx == b).sum() else np.nan for b in range(n_bins)]
    ax.plot(xs, means, marker='o', ms=5, lw=2.2, color=NEFTEL_COLORS[st], label=st)
    # highlight MES
    if st == 'MES':
        ax.annotate(f'MES {means[0]:.2f}→{means[-1]:.2f}', xy=(xs[-1], means[-1]),
                    xytext=(xs[-1] - 2.2, means[-1] + 0.05), fontsize=9,
                    color=NEFTEL_COLORS['MES'], fontweight='bold',
                    arrowprops=dict(arrowstyle='->', color=NEFTEL_COLORS['MES'], lw=1.2))
ax.set_xlabel('Monocle3 pseudotime', fontsize=10)
ax.set_ylabel('Neftel score (mean)', fontsize=10)
ax.set_title('Neftel subtype scores along pseudotime — mesenchymal gain at relapse (V3)', fontsize=12, fontweight='bold')
ax.legend(fontsize=9, frameon=False, ncol=2)
ax.spines[['top', 'right']].set_visible(False)
save_fig(fig, '45b_neftel_scores_pt_v3')

# ═══════════════════════════════════════════════════════════
# 45c: Neftel state × stage stacked + timeline
# ═══════════════════════════════════════════════════════════
print("45c Neftel × stage ...")
stage_frac = np.zeros((4, 4))
for si2, st in enumerate(STAGE_ORDER):
    m = obs['progression_stage_v4'] == st
    if m.sum() == 0:
        continue
    comp = obs.loc[m, 'Neftel_state'].value_counts(normalize=True)
    for ni, nst in enumerate(NEFTEL_ORDER):
        stage_frac[si2, ni] = comp.get(nst, 0) * 100

fig = plt.figure(figsize=(15, 6))
gs = fig.add_gridspec(1, 2, width_ratios=[2.2, 1], wspace=0.25)

axa = fig.add_subplot(gs[0])
bottom = np.zeros(4)
for ni, nst in enumerate(NEFTEL_ORDER):
    axa.bar(range(4), stage_frac[:, ni], bottom=bottom, color=NEFTEL_COLORS[nst],
            width=0.6, edgecolor='white', linewidth=0.4, label=nst)
    bottom += stage_frac[:, ni]
# annotate MES
for i, st in enumerate(STAGE_ORDER):
    axa.text(i, stage_frac[i, 1] / 2, f'{stage_frac[i,1]:.0f}%', ha='center',
             fontsize=8, color='white', fontweight='bold')
axa.set_xticks(range(4))
axa.set_xticklabels([f'{s}\n(n={int((obs["progression_stage_v4"]==s).sum()):,})' for s in STAGE_ORDER], fontsize=9)
axa.set_ylabel('Fraction of cells (%)', fontsize=10)
axa.set_title('Neftel state by experimental stage (V3)', fontsize=12, fontweight='bold')
axa.legend(fontsize=8, frameon=False, ncol=4, loc='upper right')
axa.spines[['top', 'right']].set_visible(False)

axb = fig.add_subplot(gs[1])
# timeline boxes
for i, st in enumerate(STAGE_ORDER):
    n = int((obs['progression_stage_v4'] == st).sum())
    w = 0.7 + 0.12 * np.log10(max(n, 1))
    rect = plt.Rectangle((i - w / 2, 0.3), w, 0.8, facecolor=STAGE_COLORS[st],
                         edgecolor='black', linewidth=1.0, alpha=0.9)
    axb.add_patch(rect)
    axb.text(i, 0.7, f'{st}\nn={n:,}', ha='center', va='center', fontsize=8,
             fontweight='bold', color='white')
    events = ['tumour\ninitiation', 'chromosomal\ninstability', 'therapy\n(quiescence)', 'relapse\n(MES gain)']
    axb.text(i, -0.2, events[i], ha='center', va='top', fontsize=7.5, color='#555555')
axb.annotate('', xy=(3.4, 1.45), xytext=(-0.4, 1.45),
             arrowprops=dict(arrowstyle='-|>', color='#555555', lw=2))
axb.text(1.5, 1.6, 'experimental timeline →', ha='center', fontsize=9, color='#555555', fontweight='bold')
axb.set_xlim(-0.6, 4.4)
axb.set_ylim(-1.4, 2.0)
axb.set_xticks([]); axb.set_yticks([])
axb.set_title('Timeline', fontsize=11, fontweight='bold')
for sp in axb.spines.values():
    sp.set_visible(False)
save_fig(fig, '45c_neftel_stage_timeline_v3')

# ═══════════════════════════════════════════════════════════
# 45d: Neftel state × outflow SCs (SC8/SC3/SC14/SC11/SC13)
# ═══════════════════════════════════════════════════════════
print("45d Neftel × outflow SC ...")
SCS = ['SC8', 'SC3', 'SC14', 'SC11', 'SC13']
sc_frac = np.zeros((len(SCS), 4))
for i, s in enumerate(SCS):
    m = obs['malig_subcluster'] == s
    comp = obs.loc[m, 'Neftel_state'].value_counts(normalize=True)
    for ni, nst in enumerate(NEFTEL_ORDER):
        sc_frac[i, ni] = comp.get(nst, 0) * 100

fig, ax = plt.subplots(figsize=(11, 6.5))
x = np.arange(len(SCS))
bottom = np.zeros(len(SCS))
for ni, nst in enumerate(NEFTEL_ORDER):
    ax.bar(x, sc_frac[:, ni], bottom=bottom, color=NEFTEL_COLORS[nst],
           width=0.6, edgecolor='white', linewidth=0.4, label=nst)
    bottom += sc_frac[:, ni]
# MES % label
for i, s in enumerate(SCS):
    ax.text(i, sc_frac[i, 1] / 2, f'{sc_frac[i,1]:.0f}%', ha='center',
            fontsize=9, color='white', fontweight='bold')
ax.set_xticks(x)
ax.set_xticklabels([f'{s}\n(n={int((obs["malig_subcluster"]==s).sum()):,})' for s in SCS], fontsize=9)
# SC colors for labels
for i, s in enumerate(SCS):
    ax.get_xticklabels()[i].set_color(SC_FILL[s] if s != 'SC8' else SC8_COLOR)
    ax.get_xticklabels()[i].set_fontweight('bold')
ax.set_ylabel('Fraction of cells (%)', fontsize=10)
ax.set_title('Neftel state of SC8 relapse-outflow subclusters — MES enrichment at terminal SC11/SC13 (V3)',
             fontsize=12, fontweight='bold')
ax.legend(fontsize=8, frameon=False, ncol=4, loc='upper right')
ax.spines[['top', 'right']].set_visible(False)
# arrow annotate MES rise
ax.annotate('MES 41%→77%→55%', xy=(3.5, 72), xytext=(1.5, 88),
            fontsize=9, color=NEFTEL_COLORS['MES'], fontweight='bold',
            arrowprops=dict(arrowstyle='->', color=NEFTEL_COLORS['MES'], lw=1.5))
save_fig(fig, '45d_neftel_outflow_sc_v3')

print("\nDONE")
