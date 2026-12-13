"""
figure_sc8_inflow_outflow_tree_v3.py
======================================
SC8 完整 Inflow + Outflow 树 (基于 35a 结构, 新增 inflow 侧)

Structure:
  INFLOW (左侧)                    SC8 (中心)                 OUTFLOW (右侧)
  ─────────                       ──────                    ──────────────
  SC12 (衰老hub) ──0.59──▶        [SC8]                     SC3 (1.00) ─▶ SC11(0.70) ─▶ SC13(终)
   (pt=0.336, 最早)              (静止池)                    SC14 (0.98) ─▶ SC11/SC7 ─▶ 终
   no upstream                                               SC15 (0.74) ─▶ SC10 ─▶ 汇入主网
   (轨迹起点附近)                                              次要流出 (虚线): SC11/SC5/SC2/SC13...

图号: 45e_sc8_inflow_outflow_tree_v3
配色: SC身份色 + 阶段环 + ★hub (SC12红★ 衰老, SC8粉★ 静止, SC1黄★ 增殖)
输出: PNG -> figures/ + stage06; PDF -> stage06
"""
import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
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
SC_FILL = {s: SUB_CLUSTER_COLORS[s] for s in SUB_CLUSTER_ORDER}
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

# ── ring colour: stage where this SC has the HIGHEST share of that stage's malignant cells ──
# e.g. SC8 = 50% of Treat malignant cells → ring = Treat (user request)
STAGES4 = ['WT', 'CIN', 'Treat', 'Relapse']
stage_tot = obs['progression_stage_v4'].value_counts()
ring_stage = {}
for s in sc_order:
    shares = {}
    for st in STAGES4:
        n_in = ((obs['malig_subcluster'] == s) & (obs['progression_stage_v4'] == st)).sum()
        shares[st] = n_in / stage_tot.get(st, 1)
    ring_stage[s] = max(shares, key=shares.get)
print('Ring colour (SC share within stage):')
for s in sc_order:
    print(f'  {s}: {ring_stage[s]}')

# ── tree structure (verified from data) ──
# inflow
INFLOW = [('SC12', 'SC8', 0.590)]
# outflow (from 35a)
OUT_MAIN = [('SC8', 'SC3', 1.00), ('SC8', 'SC14', 0.98), ('SC8', 'SC15', 0.74)]
OUT_L2 = [('SC3', 'SC11', 0.70), ('SC14', 'SC11', 0.74), ('SC14', 'SC7', 0.40),
          ('SC15', 'SC10', 1.00)]
OUT_TERM = [('SC11', 'SC13', 0.44), ('SC3', 'SC13', 0.30)]
MERGE = [('SC15', 'SC3', 0.50), ('SC10', 'SC14', 0.47), ('SC10', 'SC3', 0.46)]
MINOR = [('SC11', 0.58), ('SC5', 0.39), ('SC2', 0.38), ('SC13', 0.34), ('SC4', 0.31),
         ('SC1', 0.23), ('SC6', 0.15), ('SC7', 0.11), ('SC10', 0.09), ('SC0', 0.07)]

# ── layout ──
# x: inflow=-4, SC8=0, L1=2.2, L2=4.2, term=6.2
# y: main branches at 0, -2, -4 (SC3/SC14/SC15); inflow SC12 at 0
pos = {
    'SC12': (-4.0, 0.0),
    'SC8': (0.0, -2.0),
    'SC3': (2.2, 0.0),
    'SC14': (2.2, -2.2),
    'SC15': (2.2, -4.4),
    'SC11': (4.2, 0.3),
    'SC7': (4.2, -2.2),
    'SC10': (4.2, -4.4),
    'SC13': (6.2, 0.6),
}
# terminals duplicate SC7
SC7_TERM = (6.2, -2.4)

EDGE_COLOR = {'in': '#4DBBD5', 'main': '#C0392B', 'l2': '#5D6D7E',
              'term': '#27AE60', 'merge': '#B2BABB'}
EDGE_LS = {'in': '-', 'main': '-', 'l2': '-', 'term': (0, (4, 2)), 'merge': (0, (2, 2))}
EDGE_LW = {'in': 3.2, 'main': 3.5, 'l2': 2.2, 'term': 2.2, 'merge': 1.2}

def draw_arrow(a, b, w, kind):
    xa, ya = pos[a]
    xb, yb = pos[b]
    dx, dy = xb - xa, yb - ya
    dist = np.hypot(dx, dy)
    if dist < 1e-6:
        return
    sh = min(0.6, dist * 0.12)
    sx, sy = xa + dx / dist * sh, ya + dy / dist * sh
    ex, ey = xb - dx / dist * sh, yb - dy / dist * sh
    ax.annotate('', xy=(ex, ey), xytext=(sx, sy),
                arrowprops=dict(arrowstyle='-|>', color=EDGE_COLOR[kind],
                                lw=EDGE_LW[kind], alpha=0.85,
                                linestyle=EDGE_LS[kind], mutation_scale=16,
                                shrinkA=0, shrinkB=0))
    mx, my = (sx + ex) / 2, (sy + ey) / 2
    ax.text(mx, my + 0.18, f'{w:.2f}', ha='center', fontsize=7.5,
            color=EDGE_COLOR[kind], fontweight='bold',
            bbox=dict(boxstyle='round,pad=0.12', fc='white', ec='none', alpha=0.85))

fig, ax = plt.subplots(figsize=(20, 11))

# ── arrows ──
for a, b, w in INFLOW:
    draw_arrow(a, b, w, 'in')
for a, b, w in OUT_MAIN:
    draw_arrow(a, b, w, 'main')
for a, b, w in OUT_L2:
    draw_arrow(a, b, w, 'l2')
for a, b, w in OUT_TERM:
    draw_arrow(a, b, w, 'term')
for a, b, w in MERGE:
    draw_arrow(a, b, w, 'merge')
# terminal SC7 arrow (from SC14's L2)
draw_arrow('SC14', 'SC7', 0.40, 'l2')
# SC7 shown as terminal (dup)
ax.annotate('', xy=(SC7_TERM[0] - 0.55, SC7_TERM[1]), xytext=(pos['SC7'][0] + 0.55, pos['SC7'][1]),
            arrowprops=dict(arrowstyle='-|>', color='#27AE60', lw=2.2,
                            ls=(0, (4, 2)), mutation_scale=16))

# ── nodes ──
def draw_node(s, x, y, size_scale=1.0, terminal=False, label_suffix=''):
    sz = (300 + n_cells[s] * 0.03) * size_scale
    ax.scatter(x, y, s=sz, facecolors=SC_FILL[s],
               edgecolors=STAGE_COLORS[ring_stage[s]],
               linewidths=3.0 if terminal else 2.0, zorder=6)
    # choose white/black text by fill luminance (light fills need dark text)
    r, g, b = to_rgba(SC_FILL[s])[:3]
    lum = 0.299 * r + 0.587 * g + 0.114 * b
    txt_color = 'black' if lum > 0.6 else 'white'
    fs = 10 if terminal else 8.5
    ax.text(x, y, s + label_suffix, ha='center', va='center', fontsize=fs,
            fontweight='bold', color=txt_color, zorder=7)
    if s in HUB_MARK:
        mark, mcol = HUB_MARK[s]
        ax.text(x, y + 0.5, mark, ha='center', fontsize=16, color=mcol,
                zorder=8, fontweight='bold')
    ax.text(x, y - 0.62, f'n={n_cells[s]:,}', ha='center', fontsize=6.5,
            color='#666666')
    if terminal:
        ax.text(x, y + 1.05, 'TERMINAL\n(relapse)', ha='center', fontsize=7,
                color='#27AE60', fontweight='bold')

# SC8 center (biggest)
draw_node('SC8', *pos['SC8'], size_scale=2.2)
# inflow SC12
draw_node('SC12', *pos['SC12'], size_scale=1.3)
# outflow L1
for s in ['SC3', 'SC14', 'SC15']:
    draw_node(s, *pos[s], size_scale=1.15)
# L2
draw_node('SC11', *pos['SC11'])
draw_node('SC7', *pos['SC7'])
draw_node('SC10', *pos['SC10'])
# terminals
draw_node('SC13', *pos['SC13'], size_scale=1.3, terminal=True)
draw_node('SC7', *SC7_TERM, size_scale=1.3, terminal=True, label_suffix='*')

# ── annotations ──
# region headers
ax.text(-4.0, 2.2, 'INFLOW', ha='center', fontsize=13, fontweight='bold', color='#4DBBD5')
ax.text(0.0, 1.6, 'SC8\nquiescent hub', ha='center', fontsize=10, fontweight='bold', color='#F39B7F')
ax.text(2.2, 1.6, 'Level 1\n(main outflows)', ha='center', fontsize=9.5, fontweight='bold', color='#C0392B')
ax.text(4.2, 1.6, 'Level 2\n(next hops)', ha='center', fontsize=9.5, fontweight='bold', color='#5D6D7E')
ax.text(6.2, 1.6, 'Terminals\n(relapse)', ha='center', fontsize=9.5, fontweight='bold', color='#27AE60')

# inflow note
ax.text(-4.0, -2.8, 'SC12 = senescence hub\n(pt=0.336, earliest)\nWT37%·CIN30%·Relapse33%\nno upstream — trajectory root',
        ha='center', fontsize=7.5, color='#4DBBD5',
        bbox=dict(boxstyle='round,pad=0.4', fc='#EBF5FB', ec='#4DBBD5', lw=0.8))
# SC12 also connects to relapse (note)
ax.text(-4.0, -4.6, 'SC12 also → SC13(0.87)\n→ SC3(0.75) · SC1(0.72)\nsenescence source',
        ha='center', fontsize=7, color='#888888', style='italic')

# branch labels
ax.text(2.2, 0.85, 'main axis', ha='center', fontsize=8, color='#C0392B', fontweight='bold', style='italic')
ax.text(2.2, -1.35, 'relapse branch', ha='center', fontsize=8, color='#C0392B', fontweight='bold', style='italic')
ax.text(2.2, -3.55, 'early branch', ha='center', fontsize=8, color='#C0392B', fontweight='bold', style='italic')

# minor outflows
minor_txt = ('minor outflows (dashed, merge into main network): ' +
             ', '.join(f'{s}={w:.2f}' for s, w in MINOR))
ax.text(3.0, -6.3, minor_txt, ha='center', fontsize=7.5, color='#888888', style='italic',
        bbox=dict(boxstyle='round,pad=0.3', fc='#F7F7F7', ec='#CCCCCC', lw=0.5))

# SC7* note
ax.text(6.2, -3.8, '* SC7 shown again as terminal\n(no strong later PAGA edge)', ha='center',
        fontsize=6.5, color='#666666', style='italic')

ax.set_xlim(-5.8, 7.2)
ax.set_ylim(-7.2, 3.0)
ax.set_xticks([]); ax.set_yticks([])
ax.set_title('SC8 complete network — inflow (SC12 senescence hub) + outflow branches to relapse terminals (V3)\n'
             'blue = inflow · solid red = main outflows · grey = next hops · green dashed = to terminal · '
             'grey dashed = merging · width ∝ PAGA connectivity',
             fontsize=12, fontweight='bold')

# legend
stage_handles = [_L2([0], [0], marker='o', ls='', ms=11, mfc='white',
                     mec=STAGE_COLORS[s], mew=2.5, label=f'ring = {s}')
                 for s in STAGE_ORDER]
edge_handles = [
    _L2([0], [0], color='#4DBBD5', lw=3, label='inflow'),
    _L2([0], [0], color='#C0392B', lw=3, label='main outflow'),
    _L2([0], [0], color='#5D6D7E', lw=2.2, label='level-2 hop'),
    _L2([0], [0], color='#27AE60', lw=2.2, ls=(0, (4, 2)), label='to terminal'),
    _L2([0], [0], color='#B2BABB', lw=1.2, ls=(0, (2, 2)), label='merging branch'),
]
star_handles = [
    _L2([0], [0], marker='*', ls='', ms=14, color=HUB_MARK['SC12'][1], label='SC12 senescence (inflow source)'),
    _L2([0], [0], marker='*', ls='', ms=14, color=HUB_MARK['SC8'][1], label='SC8 quiescent'),
]
ax.legend(handles=stage_handles + edge_handles + star_handles, loc='lower left',
          fontsize=7.5, frameon=False, ncol=2,
          title='Node fill = SC identity · ring = stage of max SC share\n(SC8=50% Treat → pink ring) · ★ = hub',
          title_fontsize=8)
for sp in ax.spines.values():
    sp.set_visible(False)
save_fig(fig, '45e_sc8_inflow_outflow_tree_v3')

print("\nDONE")
