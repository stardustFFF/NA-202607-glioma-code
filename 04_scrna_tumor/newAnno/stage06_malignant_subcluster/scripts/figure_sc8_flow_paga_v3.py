"""
figure_sc8_flow_paga_v3.py
============================
35b: SC8 流向叠加在 PAGA 拓扑图上 (V3)

在 22k_a/23d 风格的 PAGA spring-layout 拓扑图上:
  - 全部节点 = SC (填充=SC标识色, 环=主导阶段, ★=hub)
  - 全部边 = PAGA 连接 (浅灰细线)
  - SC8 定向流叠加:
      INFLOW : SC12 ─▶ SC8 (蓝, 0.59)
      OUTFLOW: SC8 ─▶ SC3 (红粗, 1.00), SC8 ─▶ SC14 (红, 0.98),
               SC8 ─▶ SC15 (红, 0.74)   [主要]
               SC8 ─▶ SC11/SC5/SC2/SC13/SC4/SC1... (粉虚, 次要)
  - 箭头粗细 ∝ PAGA 连接度, 颜色区分方向

输出: 35b_sc8_flow_paga_v3.{png,pdf}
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
import networkx as nx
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
SC8_COLOR = '#F39B7F'
SC8_DARK = '#C0392B'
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

# ── same layout as 22k_a / 23d ──
G = nx.from_pandas_adjacency(conn_df)
pos = nx.spring_layout(G, seed=42, k=0.6, iterations=250)

# ── SC8 flow edges (curated from PAGA + pt direction) ──
INFLOW = [('SC12', 'SC8', 0.59)]
OUT_MAIN = [('SC8', 'SC3', 1.00), ('SC8', 'SC14', 0.98), ('SC8', 'SC15', 0.74)]
OUT_MINOR = [('SC8', 'SC11', 0.58), ('SC8', 'SC5', 0.39), ('SC8', 'SC2', 0.38),
             ('SC8', 'SC13', 0.34), ('SC8', 'SC4', 0.31), ('SC8', 'SC1', 0.23),
             ('SC8', 'SC6', 0.15), ('SC8', 'SC7', 0.11), ('SC8', 'SC10', 0.09),
             ('SC8', 'SC0', 0.07)]

fig, ax = plt.subplots(figsize=(14, 11))

# ── base edges (all PAGA, faint) ──
for u, v in G.edges():
    w = G[u][v]['weight']
    if w < 0.2:
        continue
    if u == 'SC8' or v == 'SC8':
        continue  # SC8 edges drawn as flow arrows
    xu, yu = pos[u]
    xv, yv = pos[v]
    ax.plot([xu, xv], [yu, yv], color='#DDDDDD', lw=w * 1.2, alpha=0.5, zorder=1)

# ── SC8 flow arrows ──
def flow_arrow(a, b, w, color, lw_scale, alpha=0.85, dashed=False):
    xa, ya = pos[a]
    xb, yb = pos[b]
    dx, dy = xb - xa, yb - ya
    dist = np.hypot(dx, dy)
    if dist < 1e-6:
        return
    sh = min(0.55, dist * 0.18)
    sx, sy = xa + dx / dist * sh, ya + dy / dist * sh
    ex, ey = xb - dx / dist * sh, yb - dy / dist * sh
    ls = (0, (4, 2)) if dashed else '-'
    ax.annotate('', xy=(ex, ey), xytext=(sx, sy),
                arrowprops=dict(arrowstyle='-|>', color=color,
                                lw=0.8 + w * lw_scale, alpha=alpha,
                                linestyle=ls, mutation_scale=18,
                                shrinkA=0, shrinkB=0, zorder=4))

# inflow (blue, thick)
for a, b, w in INFLOW:
    flow_arrow(a, b, w, '#4DBBD5', 3.0, alpha=0.9)
# main outflows (red, thick)
for a, b, w in OUT_MAIN:
    flow_arrow(a, b, w, '#C0392B', 3.0, alpha=0.95)
# minor outflows (pink, dashed)
for a, b, w in OUT_MINOR:
    flow_arrow(a, b, w, '#F1948A', 2.0, alpha=0.6, dashed=True)

# ── nodes ──
node_sizes = [120 + int(n_cells[s]) * 0.018 for s in sc_order]
for s in sc_order:
    ring_w = 2.8 if s == 'SC8' else 1.6
    sz = node_sizes[sc_order.index(s)] * (1.7 if s == 'SC8' else 1.0)
    ax.scatter(pos[s][0], pos[s][1], s=sz, facecolors=SC_FILL[s],
               edgecolors=STAGE_COLORS[dom_stage[s]], linewidths=ring_w,
               zorder=6, alpha=0.95)
    fs = 9.5 if s == 'SC8' else 8
    if s in ('SC15', 'SC12', 'SC1'):
        # small SCs near SC8: white box for legibility
        ax.text(pos[s][0], pos[s][1], s, ha='center', va='center', fontsize=fs,
                fontweight='bold', color='black', zorder=8,
                bbox=dict(boxstyle='circle,pad=0.15', fc='white', ec='#CCCCCC',
                          lw=0.5, alpha=0.92))
    else:
        ax.text(pos[s][0], pos[s][1], s, ha='center', va='center', fontsize=fs,
                fontweight='bold', color='white', zorder=7)
    if s in HUB_MARK:
        mark, mcol = HUB_MARK[s]
        ax.text(pos[s][0], pos[s][1] + 0.055, mark, ha='center', va='center',
                fontsize=14, color=mcol, zorder=8, fontweight='bold')

# SC8 label annotation (bottom-left of SC8, clear of outflow arrows)
ax.text(pos['SC8'][0] - 0.10, pos['SC8'][1] - 0.16, 'SC8\n(quiescent)', ha='center',
        va='top', fontsize=7, color=SC8_DARK, fontweight='bold',
        bbox=dict(boxstyle='round,pad=0.2', fc='white', ec=SC8_DARK, lw=0.8, alpha=0.9))

# ── annotations ──
# inflow label
xin, yin = pos['SC12']
x8, y8 = pos['SC8']
ax.text((xin + x8) / 2, (yin + y8) / 2 + 0.05, 'IN 0.59', ha='center', fontsize=7.5,
        color='#4DBBD5', fontweight='bold',
        bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='#4DBBD5', lw=0.7))
# outflow labels
for a, b, w in OUT_MAIN:
    xa, ya = pos[a]
    xb, yb = pos[b]
    ax.text((xa + xb) / 2, (ya + yb) / 2 + 0.06, f'{w:.2f}', ha='center',
            fontsize=8, color='#C0392B', fontweight='bold',
            bbox=dict(boxstyle='round,pad=0.12', fc='white', ec='none', alpha=0.85))
for a, b, w in OUT_MINOR[:4]:
    xa, ya = pos[a]
    xb, yb = pos[b]
    ax.text((xa + xb) / 2, (ya + yb) / 2 + 0.05, f'{w:.2f}', ha='center',
            fontsize=6.5, color='#E67E22',
            bbox=dict(boxstyle='round,pad=0.1', fc='white', ec='none', alpha=0.8))

# legend note for minor
ax.text(0.02, 0.02, 'minor outflows (pink dashed): SC11 0.58 · SC5 0.39 · SC2 0.38 · SC13 0.34 ·\n'
        'SC4 0.31 · SC1 0.23 · SC6 0.15 · SC7 0.11 · SC10 0.09 · SC0 0.07',
        transform=ax.transAxes, fontsize=6.5, color='#888888', va='bottom',
        bbox=dict(boxstyle='round,pad=0.3', fc='#FDFEFE', ec='#CCCCCC', lw=0.5))

ax.set_xticks([]); ax.set_yticks([])
ax.set_title('SC8 directional flow on PAGA topology (V3)\n'
             'blue arrow = inflow (SC12 → SC8) · red = main outflows · pink dashed = minor outflows · '
             'arrow width ∝ PAGA connectivity',
             fontsize=12, fontweight='bold')

# legend
stage_handles = [_L2([0], [0], marker='o', ls='', ms=11, mfc='white',
                     mec=STAGE_COLORS[s], mew=2.5, label=f'ring = {s}')
                 for s in STAGE_ORDER]
flow_handles = [
    _L2([0], [0], color='#4DBBD5', lw=3, label='inflow (SC12→SC8)'),
    _L2([0], [0], color='#C0392B', lw=3, label='main outflow'),
    _L2([0], [0], color='#F1948A', lw=2, ls=(0, (4, 2)), label='minor outflow'),
    _L2([0], [0], color='#DDDDDD', lw=2, label='PAGA edge'),
]
star_handles = [
    _L2([0], [0], marker='*', ls='', ms=14, color=HUB_MARK['SC12'][1], label='SC12 senescence'),
    _L2([0], [0], marker='*', ls='', ms=14, color=HUB_MARK['SC8'][1], label='SC8 quiescent'),
    _L2([0], [0], marker='*', ls='', ms=14, color=HUB_MARK['SC1'][1], label='SC1 proliferative'),
]
ax.legend(handles=stage_handles + flow_handles + star_handles, loc='upper right',
          fontsize=7.5, frameon=False, ncol=2,
          title='Node fill = SC identity · ring = stage · ★ = hub',
          title_fontsize=8)
for sp in ax.spines.values():
    sp.set_visible(False)
save_fig(fig, '35b_sc8_flow_paga_v3')

print("\nDONE")
