"""
figure_sc8_flow_and_progression_v3.py
=======================================
1) SC8 流入流出图 (35) — PAGA 有向流, 中心 SC8, 左侧流入/右侧流出
2) SC 整体进程整合图 (36) — 16 SC 沿 pseudotime 整合成主进程(2条主干道)

配色规范 (统一):
  节点填充 = SC 标识色, 外环 = 主导阶段, ★ = hub
  箭头 = 深灰, 粗细 ∝ PAGA 连接度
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
HUB_MARK = {'SC12': ('★', '#E64B35'), 'SC8': ('★', '#F39B7F'), 'SC1': ('★', '#FFD92F')}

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

conn = malig.uns['paga']['connectivities'].toarray()
conn_df = pd.DataFrame(conn, index=sc_order, columns=sc_order)
pt_med = obs.groupby('malig_subcluster')['monocle3_pseudotime'].median().reindex(sc_order)
n_cells = obs['malig_subcluster'].value_counts().reindex(sc_order)
dom_stage = obs.groupby('malig_subcluster')['progression_stage_v4'].agg(
    lambda x: x.mode().iloc[0]).reindex(sc_order)

SC_FILL = {s: SUB_CLUSTER_COLORS[s] for s in sc_order}  # unified palette (matches 02_malig_subcluster_umap_v3)

# ═══════════════════════════════════════════════════════════
# 35: SC8 inflow/outflow diagram
# ═══════════════════════════════════════════════════════════
print("35 SC8 inflow/outflow ...")
pt8 = pt_med['SC8']
inflow = [(s, conn_df.loc[s, 'SC8']) for s in sc_order
          if s != 'SC8' and pt_med[s] < pt8 and conn_df.loc[s, 'SC8'] > 0.05]
# Main outflows only: keep the 3 dominant branches (>= 0.5 connectivity)
# SC3 (1.00, main axis -> SC11 -> SC13), SC14 (0.98, relapse branch),
# SC15 (0.74, early branch) — SC11 (0.58) is downstream of SC3, not a direct branch
MAIN_OUT_THRESH = 0.5
EXCLUDE_DIRECT = {'SC11'}  # SC11 is downstream of SC3 in the main axis
outflow = [(s, conn_df.loc['SC8', s]) for s in sc_order
           if s != 'SC8' and pt_med[s] > pt8 and conn_df.loc['SC8', s] >= MAIN_OUT_THRESH
           and s not in EXCLUDE_DIRECT]
inflow.sort(key=lambda x: -x[1])
outflow.sort(key=lambda x: -x[1])

# downstream terminal annotation per main branch (from PAGA next-hops)
BRANCH_NOTE = {
    'SC3':  '→ SC11 → SC13 (main axis)',
    'SC14': '→ SC11 / SC7 / SC13 (relapse)',
    'SC15': '→ SC10 / SC14 (early branch)',
}
# minor outflows listed in caption (excluding SC11 which is SC3's downstream)
MINOR_OUT = [(s, w) for s, w in
             [(s, conn_df.loc['SC8', s]) for s in sc_order
              if s != 'SC8' and pt_med[s] > pt8 and 0.05 < conn_df.loc['SC8', s] < MAIN_OUT_THRESH
              and s not in EXCLUDE_DIRECT]]
MINOR_OUT.sort(key=lambda x: -x[1])

fig, ax = plt.subplots(figsize=(17, 9))

# layout: SC8 center; inflow left, outflow right (x = pt offset)
def node_xy(s, side):
    """side: -1 (inflow), +1 (outflow)"""
    if side < 0:
        # spread inflow vertically by rank
        idx = [x[0] for x in inflow].index(s)
        return -3.2, (idx - (len(inflow) - 1) / 2) * 1.15
    idx = [x[0] for x in outflow].index(s)
    return 3.2, (idx - (len(outflow) - 1) / 2) * 1.15

# draw arrows first (under nodes)
for s, w in inflow:
    x, y = node_xy(s, -1)
    ax.annotate('', xy=(0, 0), xytext=(x + 0.28, y),
                arrowprops=dict(arrowstyle='-|>', color='#4DBBD5',
                                lw=1.2 + w * 3.2, alpha=0.45 + w * 0.5,
                                mutation_scale=16))
    ax.text((x + 0.28) / 2, y + 0.22, f'{w:.2f}', ha='center', fontsize=7,
            color='#4DBBD5', fontweight='bold')
for s, w in outflow:
    x, y = node_xy(s, +1)
    ax.annotate('', xy=(x - 0.28, y), xytext=(0, 0),
                arrowprops=dict(arrowstyle='-|>', color='#E64B35',
                                lw=1.2 + w * 3.2, alpha=0.45 + w * 0.5,
                                mutation_scale=16))
    ax.text((x - 0.28) / 2, y + 0.22, f'{w:.2f}', ha='center', fontsize=7,
            color='#E64B35', fontweight='bold')

# nodes
def draw_node(s, x, y, size_scale=1.0):
    ax.scatter(x, y, s=(260 + n_cells[s] * 0.025) * size_scale,
               facecolors=SC_FILL[s], edgecolors=STAGE_COLORS[dom_stage[s]],
               linewidths=2.2, zorder=6, alpha=0.95)
    ax.text(x, y, s, ha='center', va='center', fontsize=8.5, fontweight='bold',
            color='white', zorder=7)
    if s in HUB_MARK:
        mark, mcol = HUB_MARK[s]
        ax.text(x, y + 0.55, mark, ha='center', va='center', fontsize=17,
                color=mcol, zorder=8, fontweight='bold')
    ax.text(x, y - 0.62, f'n={n_cells[s]:,}', ha='center', fontsize=6.5,
            color='#666666')

# inflow nodes (left)
for s, w in inflow:
    x, y = node_xy(s, -1)
    draw_node(s, x, y)
# outflow nodes (right)
for s, w in outflow:
    x, y = node_xy(s, +1)
    draw_node(s, x, y)
# SC8 center (large)
draw_node('SC8', 0, 0, size_scale=2.2)

# region labels
ax.text(-3.2, max(node_xy(s, -1)[1] for s, _ in inflow) + 1.0, 'INFLOW (earlier SC → SC8)',
        ha='center', fontsize=11, fontweight='bold', color='#4DBBD5')
ax.text(3.2, max(node_xy(s, +1)[1] for s, _ in outflow) + 1.0, 'MAIN OUTFLOW (SC8 → later SC)',
        ha='center', fontsize=11, fontweight='bold', color='#E64B35')
ax.text(0, -max(len(inflow), len(outflow)) * 0.62, 'SC8: quiescent therapeutic-resistance hub (pt=0.34)',
        ha='center', fontsize=9, color='#555555', style='italic')
# downstream branch notes (under each main outflow node)
for s, w in outflow:
    x, y = node_xy(s, +1)
    note = BRANCH_NOTE.get(s, '')
    ax.text(x, y - 1.15, note, ha='center', fontsize=7, color='#666666',
            style='italic',
            bbox=dict(boxstyle='round,pad=0.2', fc='#FFF5F5', ec='#E64B35', lw=0.5))
# minor outflows summary (top 4)
minor_txt = 'minor outflows (folded): ' + ', '.join(f'{s}={w:.2f}' for s, w in MINOR_OUT[:5])
ax.text(3.2, -max(len(inflow), len(outflow)) * 0.75 - 0.8, minor_txt,
        ha='center', fontsize=7, color='#999999')

ax.set_xlim(-5.5, 5.5)
ax.set_ylim(-max(len(inflow), len(outflow)) * 1.0 - 1.5, max(len(inflow), len(outflow)) * 0.9)
ax.set_xticks([]); ax.set_yticks([])
ax.set_title('SC8 PAGA flow: single inflow (SC12 senescence hub) → 3 main outflow branches (V3)\n'
             'SC8→SC3→SC11→SC13 (main axis) · SC8→SC14 (relapse) · SC8→SC15 (early) · '
             'arrow width ∝ PAGA connectivity, minor outflows folded',
             fontsize=12, fontweight='bold')
# legend
stage_handles = [_L2([0], [0], marker='o', ls='', ms=11, mfc='white',
                     mec=STAGE_COLORS[s], mew=2.5, label=f'ring = {s}')
                 for s in STAGE_ORDER]
flow_handles = [
    _L2([0], [0], color='#4DBBD5', lw=3, label='inflow (earlier → SC8)'),
    _L2([0], [0], color='#E64B35', lw=3, label='outflow (SC8 → later)'),
    _L2([0], [0], marker='*', ls='', ms=14, color=HUB_MARK['SC8'][1], label='SC8 quiescent'),
]
ax.legend(handles=stage_handles + flow_handles, loc='lower right', fontsize=8,
          frameon=False, ncol=2, title='Legend', title_fontsize=9)
for sp in ax.spines.values():
    sp.set_visible(False)
save_fig(fig, '35_sc8_inflow_outflow_v3')

# ═══════════════════════════════════════════════════════════
# 36: global SC progression integration
# ═══════════════════════════════════════════════════════════
print("36 global SC progression ...")
sc_sorted = list(pt_med.sort_values().index)

# strongest outgoing transition per SC (to later SC)
strong_out = {}
for s in sc_sorted:
    later = [v for v in sc_sorted if pt_med[v] > pt_med[s] + 0.05]
    if not later:
        continue
    nxt = max(later, key=lambda v: conn_df.loc[s, v])
    w = conn_df.loc[s, nxt]
    if w > 0.15:
        strong_out[s] = (nxt, w)

# stage bands: x ranges for WT / CIN / Relapse background
# use pt quantiles: WT < 1.0 (80th of WT ~ 0.64), CIN 1-3, Relapse > 3
wt_q90 = np.quantile(obs.loc[obs['progression_stage_v4'] == 'WT', 'monocle3_pseudotime'].dropna(), 0.9)
cin_q90 = np.quantile(obs.loc[obs['progression_stage_v4'] == 'CIN', 'monocle3_pseudotime'].dropna(), 0.9)
pt_max = pt_med.max()

fig, ax = plt.subplots(figsize=(18, 11))

# stage background bands
band_alpha = 0.10
ax.axvspan(-0.5, wt_q90, color=STAGE_COLORS['WT'], alpha=band_alpha)
ax.axvspan(wt_q90, cin_q90, color=STAGE_COLORS['CIN'], alpha=band_alpha)
ax.axvspan(cin_q90, pt_max + 1, color=STAGE_COLORS['Relapse'], alpha=band_alpha)
# stage band labels (data coordinates, placed at top of each band)
ax.text((wt_q90 - 0.5) / 2, 2.55, 'WT', fontsize=13, fontweight='bold',
        color=STAGE_COLORS['WT'], ha='center', va='center')
ax.text((wt_q90 + cin_q90) / 2, 2.55, 'CIN', fontsize=13, fontweight='bold',
        color=STAGE_COLORS['CIN'], ha='center', va='center')
ax.text((cin_q90 + pt_max + 1) / 2, 2.55, 'Relapse', fontsize=13, fontweight='bold',
        color=STAGE_COLORS['Relapse'], ha='center', va='center')

# y positions: group by stage band (WT bottom, Relapse top) — use stage order rank + jitter
stage_rank = {'WT': 0, 'CIN': 1, 'Treat': 1.5, 'Relapse': 2}
rng = np.random.default_rng(3)
y_of = {s: stage_rank[dom_stage[s]] + rng.uniform(-0.28, 0.28) for s in sc_order}

# draw strong transitions (arrows)
for s in sc_order:
    if s not in strong_out:
        continue
    nxt, w = strong_out[s]
    xu, xv = pt_med[s], pt_med[nxt]
    yu, yv = y_of[s], y_of[nxt]
    ax.annotate('', xy=(xv, yv), xytext=(xu, yu),
                arrowprops=dict(arrowstyle='-|>', color='#555555',
                                lw=1.0 + w * 3.0, alpha=0.5 + w * 0.4,
                                mutation_scale=17, shrinkA=1, shrinkB=1))

# nodes
for s in sc_order:
    ax.scatter(pt_med[s], y_of[s], s=340 + n_cells[s] * 0.03,
               facecolors=SC_FILL[s], edgecolors=STAGE_COLORS[dom_stage[s]],
               linewidths=2.0, zorder=6)
    ax.text(pt_med[s], y_of[s], s, ha='center', va='center', fontsize=8,
            fontweight='bold', color='white', zorder=7)
    if s in HUB_MARK:
        mark, mcol = HUB_MARK[s]
        ax.text(pt_med[s], y_of[s] + 0.30, mark, ha='center', fontsize=15,
                color=mcol, zorder=8, fontweight='bold')

# terminal nodes annotation (SC13, SC7)
ax.annotate('terminal:\nSC13 (relapse)', xy=(pt_med['SC13'], y_of['SC13']),
            xytext=(pt_med['SC13'] + 1.2, y_of['SC13'] + 0.4),
            fontsize=8.5, fontweight='bold', color='#333333',
            arrowprops=dict(arrowstyle='->', color='#333333', lw=1))
ax.annotate('terminal:\nSC7 (relapse)', xy=(pt_med['SC7'], y_of['SC7']),
            xytext=(pt_med['SC7'] + 1.2, y_of['SC7'] + 0.2),
            fontsize=8.5, fontweight='bold', color='#333333',
            arrowprops=dict(arrowstyle='->', color='#333333', lw=1))

ax.set_xlim(-0.5, pt_max + 2.5)
ax.set_ylim(-0.6, 2.6)
ax.set_xlabel('Monocle3 pseudotime', fontsize=11)
ax.set_yticks([0, 1, 2])
ax.set_yticklabels(['WT-dominant', 'CIN/transition', 'Relapse-dominant'], fontsize=9)
ax.set_title('Global malignant progression: 16 SC integrated along pseudotime (V3)\n'
             'arrow = strongest PAGA transition per SC · width ∝ connectivity · '
             'converges to terminal SC13 & SC7',
             fontsize=12, fontweight='bold')
stage_handles = [_L2([0], [0], marker='o', ls='', ms=11, mfc='white',
                     mec=STAGE_COLORS[s], mew=2.5, label=f'ring = {s}')
                 for s in STAGE_ORDER]
star_handles = [
    _L2([0], [0], marker='*', ls='', ms=14, color=HUB_MARK['SC12'][1], label='SC12 senescence hub'),
    _L2([0], [0], marker='*', ls='', ms=14, color=HUB_MARK['SC8'][1], label='SC8 quiescent'),
    _L2([0], [0], marker='*', ls='', ms=14, color=HUB_MARK['SC1'][1], label='SC1 proliferative'),
]
ax.legend(handles=stage_handles + star_handles, loc='upper left', fontsize=8,
          frameon=False, ncol=2, title='Node ring (stage) / ★', title_fontsize=9)
ax.spines[['top', 'right']].set_visible(False)
save_fig(fig, '36_global_sc_progression_v3')

print("\nDONE")
