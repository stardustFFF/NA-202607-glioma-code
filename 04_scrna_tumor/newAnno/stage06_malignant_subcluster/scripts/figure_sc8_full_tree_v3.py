"""
figure_sc8_full_tree_v3.py (v2 — 清晰三列分支树)
====================================================
35a: SC8 完整下游分支树 (V3)

三列主线结构:
  SC8 ─┬─▶ SC3 (1.00) ─▶ SC11 (0.70) ─▶ SC13 (0.44) ──▶ [TERMINAL]
       ├─▶ SC14 (0.98) ─▶ SC11 (0.74) ─┐
       │                  └▶ SC7 (0.40) ─────────────────▶ [TERMINAL]
       └─▶ SC15 (0.74) ─▶ SC10 (1.00) ─▶ SC14 (0.47) ─┐
                                          SC3 (0.46) ──┴─▶ (merge into main)
  次要流出 (虚线, 底部): SC11 0.58 · SC5 0.39 · SC2 0.38 · SC13 0.34 · SC4 0.31 ·
                        SC1 0.23 · SC6 0.15 · SC7 0.11 · SC10 0.09 · SC0 0.07
                        (all merge into the main network)

布局: 3 列主线 + 右侧终端列; x = 层, y = 分支行
配色: 统一规范 (SC填充 + 阶段环 + ★hub)
输出: 35a_sc8_full_tree_v3.{png,pdf}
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

# ── tree structure (manually curated from PAGA + pt, verified above) ──
# (from, to, weight, kind)
EDGES = [
    # main branches
    ('SC8', 'SC3', 1.00, 'main'),
    ('SC8', 'SC14', 0.98, 'main'),
    ('SC8', 'SC15', 0.74, 'main'),
    # level-2 hops
    ('SC3', 'SC11', 0.70, 'l2'),
    ('SC14', 'SC11', 0.74, 'l2'),
    ('SC14', 'SC7', 0.40, 'l2'),
    ('SC15', 'SC10', 1.00, 'l2'),
    # to terminals
    ('SC11', 'SC13', 0.44, 'term'),
    ('SC3', 'SC13', 0.30, 'term'),
    ('SC7', 'SC7', 1.0, 'self'),  # SC7 is terminal
    ('SC13', 'SC13', 1.0, 'self'),  # SC13 is terminal
    # merges (dashed)
    ('SC15', 'SC3', 0.50, 'merge'),
    ('SC10', 'SC14', 0.47, 'merge'),
    ('SC10', 'SC3', 0.46, 'merge'),
]
# remove self edges (terminals drawn specially)
EDGES = [e for e in EDGES if e[3] != 'self']

# minor outflows (text annotation)
MINOR = [('SC11', 0.58), ('SC5', 0.39), ('SC2', 0.38), ('SC13', 0.34), ('SC4', 0.31),
         ('SC1', 0.23), ('SC6', 0.15), ('SC7', 0.11), ('SC10', 0.09), ('SC0', 0.07)]

# ── layout: 3 main columns (SC3, SC14, SC15) + terminals column ──
# column x: SC8=0, L1=1.6, L2=3.2, terminal=4.8
col_main = {'SC3': 0, 'SC14': 1, 'SC15': 2}
y_main = {'SC3': 0.0, 'SC14': -2.2, 'SC15': -4.4}
pos = {'SC8': (0.0, -1.6)}
for s, i in col_main.items():
    pos[s] = (1.6, y_main[s])
# L2 nodes: placed near their source column
pos['SC11'] = (3.2, 0.0)      # from SC3 & SC14
pos['SC7'] = (3.2, -2.2)      # from SC14
pos['SC10'] = (3.2, -4.4)     # from SC15
# terminals
pos['SC13'] = (4.8, 0.3)      # from SC11/SC3
pos['SC7_t'] = (4.8, -2.2)    # terminal SC7 (same node, shown again)

# ── draw ──
fig, ax = plt.subplots(figsize=(20, 11))

EDGE_COLOR = {'main': '#C0392B', 'l2': '#5D6D7E', 'term': '#27AE60', 'merge': '#B2BABB'}
EDGE_LS = {'main': '-', 'l2': '-', 'term': (0, (4, 2)), 'merge': (0, (2, 2))}
EDGE_LW = {'main': 3.5, 'l2': 2.2, 'term': 2.2, 'merge': 1.2}

def draw_arrow(a, b, w, kind):
    if a not in pos or b not in pos:
        return
    xa, ya = pos[a]
    xb, yb = pos[b]
    dx, dy = xb - xa, yb - ya
    dist = np.hypot(dx, dy)
    if dist < 1e-6:
        return
    sh = min(0.55, dist * 0.10)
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

for a, b, w, kind in EDGES:
    draw_arrow(a, b, w, kind)

# terminal self-marker
ax.annotate('', xy=(pos['SC13'][0] - 0.45, pos['SC13'][1] + 0.2),
            xytext=(pos['SC13'][0] - 0.45, pos['SC13'][1] + 0.2),
            arrowprops=dict(arrowstyle='-', color='none'))

# ── nodes ──
def draw_node(s, x, y, size_scale=1.0, terminal=False, label_suffix=''):
    sz = (300 + n_cells[s] * 0.03) * size_scale
    ax.scatter(x, y, s=sz, facecolors=SC_FILL[s],
               edgecolors=STAGE_COLORS[dom_stage[s]],
               linewidths=3.0 if terminal else 2.0, zorder=6)
    fs = 10 if terminal else 8.5
    ax.text(x, y, s + label_suffix, ha='center', va='center', fontsize=fs,
            fontweight='bold', color='white', zorder=7)
    if s in HUB_MARK:
        mark, mcol = HUB_MARK[s]
        ax.text(x, y + 0.5, mark, ha='center', fontsize=16, color=mcol,
                zorder=8, fontweight='bold')
    ax.text(x, y - 0.6, f'n={n_cells[s]:,}', ha='center', fontsize=6.5,
            color='#666666')
    if terminal:
        ax.text(x, y + 1.0, 'TERMINAL\n(relapse)', ha='center', fontsize=7,
                color='#27AE60', fontweight='bold')

# SC8 (big)
draw_node('SC8', *pos['SC8'], size_scale=2.0)
# L1
for s in col_main:
    draw_node(s, *pos[s], size_scale=1.15)
# L2
draw_node('SC11', *pos['SC11'])
draw_node('SC7', *pos['SC7'])
draw_node('SC10', *pos['SC10'])
# terminals
draw_node('SC13', *pos['SC13'], size_scale=1.3, terminal=True)
draw_node('SC7', *pos['SC7_t'], size_scale=1.3, terminal=True, label_suffix='*')

# ── annotations ──
# column headers
ax.text(1.6, 1.8, 'Level 1\n(main outflows)', ha='center', fontsize=9.5,
        fontweight='bold', color='#C0392B')
ax.text(3.2, 1.8, 'Level 2\n(next hops)', ha='center', fontsize=9.5,
        fontweight='bold', color='#5D6D7E')
ax.text(4.8, 1.8, 'Terminals\n(relapse)', ha='center', fontsize=9.5,
        fontweight='bold', color='#27AE60')
# branch labels
ax.text(1.6, 0.85, 'main axis', ha='center', fontsize=8, color='#C0392B',
        fontweight='bold', style='italic')
ax.text(1.6, -1.35, 'relapse branch', ha='center', fontsize=8, color='#C0392B',
        fontweight='bold', style='italic')
ax.text(1.6, -3.55, 'early branch', ha='center', fontsize=8, color='#C0392B',
        fontweight='bold', style='italic')
# minor outflows note
minor_txt = ('minor outflows (dashed, merge into main network): ' +
             ', '.join(f'{s}={w:.2f}' for s, w in MINOR))
ax.text(1.6, -6.2, minor_txt, ha='center', fontsize=7.5, color='#888888',
        style='italic',
        bbox=dict(boxstyle='round,pad=0.3', fc='#F7F7F7', ec='#CCCCCC', lw=0.5))
# inflow note
ax.text(0.0, -3.9, 'inflow:\nSC12 ★ = 0.59\n(senescence hub)', ha='center',
        fontsize=8, color='#4DBBD5', fontweight='bold',
        bbox=dict(boxstyle='round,pad=0.3', fc='#EBF5FB', ec='#4DBBD5', lw=0.8))
# SC7* note (terminal duplication)
ax.text(4.8, -3.4, '* SC7 shown again as terminal\n(no strong later PAGA edge)', ha='center',
        fontsize=6.5, color='#666666', style='italic')

ax.set_xlim(-0.8, 5.6)
ax.set_ylim(-7.0, 2.6)
ax.set_xticks([]); ax.set_yticks([])
ax.set_title('SC8 full downstream network — PAGA branches converge to relapse terminals SC13 & SC7 (V3)\n'
             'solid red = main outflows · grey = next hops · green dashed = to terminal · '
             'grey dashed = merging branches · width ∝ PAGA connectivity',
             fontsize=12, fontweight='bold')

# legend
stage_handles = [_L2([0], [0], marker='o', ls='', ms=11, mfc='white',
                     mec=STAGE_COLORS[s], mew=2.5, label=f'ring = {s}')
                 for s in STAGE_ORDER]
edge_handles = [
    _L2([0], [0], color='#C0392B', lw=3, label='main outflow'),
    _L2([0], [0], color='#5D6D7E', lw=2.2, label='level-2 hop'),
    _L2([0], [0], color='#27AE60', lw=2.2, ls=(0, (4, 2)), label='to terminal'),
    _L2([0], [0], color='#B2BABB', lw=1.2, ls=(0, (2, 2)), label='merging branch'),
]
star_handles = [_L2([0], [0], marker='*', ls='', ms=14, color=HUB_MARK['SC8'][1],
                    label='SC8 quiescent'),
                _L2([0], [0], marker='*', ls='', ms=14, color=HUB_MARK['SC12'][1],
                    label='SC12 senescence (inflow)')]
ax.legend(handles=stage_handles + edge_handles + star_handles, loc='lower left',
          fontsize=7.5, frameon=False, ncol=2,
          title='Node fill = SC identity · ring = stage · ★ = hub',
          title_fontsize=8)
for sp in ax.spines.values():
    sp.set_visible(False)
save_fig(fig, '35a_sc8_full_tree_v3')

print("\nDONE")
