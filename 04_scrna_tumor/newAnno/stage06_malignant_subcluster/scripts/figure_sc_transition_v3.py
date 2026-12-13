"""
figure_sc_transition_v3.py (v2 — 颜色系统修复版)
=================================================
SC 转变关系图 (PAGA × pseudotime)

配色规范 (修复颜色混淆):
  - 节点填充 = SC 标识色 (tab20 深色系, 每 SC 唯一)
  - 节点外环 = 主导阶段色 (粗环)  ← 阶段信息从填充移到环, 避免与 hub 冲突
  - hub 标记  = ★ 星形 (替代圈, 彻底解耦: SC12红★ SC8粉★ SC1黄★)
  - 箭头     = 深灰色带箭头头, 粗细 ∝ PAGA 连接度
  - 参考线   = 浅灰虚线 (与实箭头区分)

图:
  31_sc_transition_graph_v3        — PAGA 有向转变图 (x=pt, y=DC2)
  32_sc_transition_flow_matrix_v3  — 转变强度上三角热图 + 最强对标注
  33_sc_transition_paths_v3        — 贪心转变链 (链色 = 起点 SC 色)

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
from matplotlib.lines import Line2D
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
n_sc = len(sc_order)

conn = malig.uns['paga']['connectivities'].toarray()
conn_df = pd.DataFrame(conn, index=sc_order, columns=sc_order)

pt_med = obs.groupby('malig_subcluster')['monocle3_pseudotime'].median().reindex(sc_order)
n_cells = obs['malig_subcluster'].value_counts().reindex(sc_order)
dom_stage = obs.groupby('malig_subcluster')['progression_stage_v4'].agg(
    lambda x: x.mode().iloc[0]).reindex(sc_order)
diffmap = malig.obsm['X_diffmap']

# ── SC identity colors: tab20 dark half (deep, distinct, colorblind-safe-ish) ──
tab20 = plt.get_cmap('tab20').colors
tab20b = plt.get_cmap('tab20b').colors
SC_IDS = [f'SC{i}' for i in range(16)]
SC_FILL = {s: SUB_CLUSTER_COLORS[s] for s in sc_order}  # unified palette (matches 02_malig_subcluster_umap_v3)

# ═══════════════════════════════════════════════════════════
# 31: directed transition graph (x=pt, y=DC2, node ring=stage, star=hub)
# ═══════════════════════════════════════════════════════════
print("31 sc transition graph ...")
y_pos = {s: diffmap[obs['malig_subcluster'] == s, 1].mean() * 3.0 for s in sc_order}

fig, ax = plt.subplots(figsize=(15, 9))

# lineage reference lines (dashed, faint)
lin_cols = [f'slingshot_pt_{i}' for i in range(1, 8)]
dom_lin = {}
for s in sc_order:
    m = obs['malig_subcluster'] == s
    counts = [int(obs.loc[m, c].notna().sum()) for c in lin_cols]
    dom_lin[s] = np.argmax(counts) + 1
for lin in range(1, 8):
    ax.axhline(lin, color='#EEEEEE', lw=0.8, ls='--', zorder=0)
    ax.text(-0.3, lin, f'L{lin}', ha='right', va='center', fontsize=8, color='#BBBBBB')

# forward arrows (early -> late)
rng = np.random.default_rng(7)
y_of = {s: dom_lin[s] + rng.uniform(-0.18, 0.18) for s in sc_order}
for u in sc_order:
    for v in sc_order:
        if u == v:
            continue
        w = conn_df.loc[u, v]
        if w < 0.3:
            continue
        if pt_med[v] <= pt_med[u]:
            continue
        if dom_lin[u] != dom_lin[v] and w < 0.6:
            continue
        xu, yu = pt_med[u], y_of[u]
        xv, yv = pt_med[v], y_of[v]
        dx, dy = xv - xu, yv - yu
        dist = np.hypot(dx, dy)
        if dist < 1e-6:
            continue
        sh = min(0.5, dist * 0.22)
        sx, sy = xu + dx / dist * sh, yu + dy / dist * sh
        ex, ey = xv - dx / dist * sh, yv - dy / dist * sh
        ax.annotate('', xy=(ex, ey), xytext=(sx, sy),
                    arrowprops=dict(arrowstyle='-|>', color='#555555',
                                    lw=0.8 + w * 2.6, alpha=0.35 + w * 0.5,
                                    shrinkA=0, shrinkB=0))

# nodes: fill = SC identity color, ring = stage color, star = hub
for s in sc_order:
    ring_w = 3.2 if s in HUB_MARK else 1.8
    ax.scatter(pt_med[s], y_of[s], s=320 + n_cells[s] * 0.03,
               facecolors=SC_FILL[s], edgecolors=STAGE_COLORS[dom_stage[s]],
               linewidths=ring_w, zorder=5, alpha=0.95)
    ax.text(pt_med[s], y_of[s], s, ha='center', va='center', fontsize=7.8,
            fontweight='bold', color='white', zorder=6,
            bbox=dict(boxstyle='circle,pad=0.12', fc='none', ec='none', alpha=0))
    if s in HUB_MARK:
        mark, mcol = HUB_MARK[s]
        ax.text(pt_med[s], y_of[s] + 0.32, mark, ha='center', va='center',
                fontsize=15, color=mcol, zorder=7, fontweight='bold')

ax.set_xlabel('Monocle3 pseudotime (SC median)', fontsize=11)
ax.set_ylabel('Dominant Slingshot lineage (trajectory branch)', fontsize=11)
ax.set_title('SC transition graph — PAGA arrows along pseudotime, rows = trajectory branches (V3)\n'
             'node fill = SC identity · node ring = dominant stage · ★ = senescence-related SC · arrow width ∝ PAGA connectivity',
             fontsize=11, fontweight='bold')
ax.set_xlim(-1.2, pt_med.max() + 1.5)
ax.set_ylim(0.3, 7.8)

# legend: stage ring + SC identity sample + star
stage_handles = [Line2D([0], [0], marker='o', ls='', ms=13, mfc='white',
                        mec=STAGE_COLORS[s], mew=3, label=f'ring = {s}')
                 for s in STAGE_ORDER]
star_handles = [
    Line2D([0], [0], marker='*', ls='', ms=15, color=HUB_MARK['SC12'][1], label='SC12 senescence hub'),
    Line2D([0], [0], marker='*', ls='', ms=15, color=HUB_MARK['SC8'][1], label='SC8 quiescent'),
    Line2D([0], [0], marker='*', ls='', ms=15, color=HUB_MARK['SC1'][1], label='SC1 proliferative'),
]
fill_handles = [
    Line2D([0], [0], marker='o', ls='', ms=11, mfc=SC_FILL['SC0'], mec='none', label='fill = SC identity'),
    Line2D([0], [0], lw=2.5, color='#555555', label='arrow = early→late transition'),
]
leg1 = ax.legend(handles=stage_handles, loc='upper left', fontsize=7.5, frameon=False,
                 title='Node ring (stage)', title_fontsize=8, ncol=2)
ax.add_artist(leg1)
leg2 = ax.legend(handles=star_handles + fill_handles, loc='lower right', fontsize=7.5,
                 frameon=False, title='Other elements', title_fontsize=8, ncol=1)
ax.add_artist(leg2)
ax.spines[['top', 'right']].set_visible(False)
save_fig(fig, '31_sc_transition_graph_v3')

# ═══════════════════════════════════════════════════════════
# 32: transition strength matrix (upper triangle) + top pairs
# ═══════════════════════════════════════════════════════════
print("32 sc transition flow matrix ...")
sc_sorted = list(pt_med.sort_values().index)
mat = np.zeros((n_sc, n_sc))
for i, u in enumerate(sc_sorted):
    for j, v in enumerate(sc_sorted):
        if pt_med[v] > pt_med[u]:
            mat[i, j] = conn_df.loc[u, v]

fig, ax = plt.subplots(figsize=(11, 9))
im = ax.imshow(mat, cmap='YlOrRd', vmin=0, vmax=mat.max())
ax.set_xticks(range(n_sc)); ax.set_xticklabels(sc_sorted, rotation=90, fontsize=8)
ax.set_yticks(range(n_sc)); ax.set_yticklabels(sc_sorted, fontsize=8)
ax.set_xlabel('Later SC (higher pseudotime) →', fontsize=10)
ax.set_ylabel('Earlier SC (lower pseudotime)', fontsize=10)
ax.plot([0, n_sc], [0, n_sc], color='#666666', ls='--', lw=0.8, alpha=0.5)
# top 3 strongest pairs annotated
pairs = []
for i, u in enumerate(sc_sorted):
    for j, v in enumerate(sc_sorted):
        if mat[i, j] > 0:
            pairs.append((mat[i, j], u, v, i, j))
pairs.sort(reverse=True)
for w, u, v, i, j in pairs[:3]:
    ax.annotate(f'{u}→{v}\n{w:.2f}', xy=(j, i), xytext=(j + 0.4, i - 0.4),
                fontsize=7, color='#8B0000', fontweight='bold',
                bbox=dict(boxstyle='round,pad=0.2', fc='white', ec='#8B0000', lw=0.8, alpha=0.9))
    ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False,
                               edgecolor='#8B0000', lw=1.5))
ax.set_title('Directed transition strength (PAGA × early→late pseudotime, V3)\n'
             'red boxes = 3 strongest transitions', fontsize=12, fontweight='bold')
cbar = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
cbar.set_label('PAGA connectivity (forward)', fontsize=8)
save_fig(fig, '32_sc_transition_flow_matrix_v3')

# ═══════════════════════════════════════════════════════════
# 33: greedy transition paths (chain colour = start SC colour)
# ═══════════════════════════════════════════════════════════
print("33 sc transition paths ...")
def greedy_path(start, sc_sorted_l, conn_df, pt_med, max_steps=16):
    path = [start]
    cur = start
    visited = {start}
    for _ in range(max_steps):
        later = [v for v in sc_sorted_l if pt_med[v] > pt_med[cur] and v not in visited]
        if not later:
            break
        nxt = max(later, key=lambda v: conn_df.loc[cur, v])
        w = conn_df.loc[cur, nxt]
        if w < 0.15:
            break
        path.append(nxt)
        visited.add(nxt)
        cur = nxt
    return path

starts = sc_sorted[:4]
paths = {s: greedy_path(s, sc_sorted, conn_df, pt_med) for s in starts}

fig, ax = plt.subplots(figsize=(14, 8))
for pi, (start, path) in enumerate(paths.items()):
    chain_col = SC_FILL[start]
    for k in range(len(path) - 1):
        u, v = path[k], path[k + 1]
        w = conn_df.loc[u, v]
        ax.annotate('', xy=(pt_med[v], pi), xytext=(pt_med[u], pi),
                    arrowprops=dict(arrowstyle='-|>', color=chain_col,
                                    lw=1.5 + w * 2.5, alpha=0.85,
                                    mutation_scale=18,
                                    shrinkA=2, shrinkB=2))
    for k, s in enumerate(path):
        ax.scatter(pt_med[s], pi, s=240 + n_cells[s] * 0.025,
                   facecolors=SC_FILL[s], edgecolors=STAGE_COLORS[dom_stage[s]],
                   linewidths=1.6, zorder=5)
        ax.text(pt_med[s], pi, s, ha='center', va='center', fontsize=8,
                fontweight='bold', color='white', zorder=6)
        if s in HUB_MARK:
            mark, mcol = HUB_MARK[s]
            ax.text(pt_med[s], pi + 0.30, mark, ha='center', fontsize=13,
                    color=mcol, zorder=7, fontweight='bold')
    ax.text(-0.8, pi, f'from {start}', ha='right', fontsize=8.5, fontweight='bold',
            color=chain_col)

ax.set_xlim(-1.2, pt_med.max() + 1.5)
ax.set_ylim(-0.6, len(paths) - 0.4)
ax.set_yticks(range(len(paths)))
ax.set_yticklabels([f'{s}' for s in starts], fontsize=9)
ax.set_xlabel('Monocle3 pseudotime', fontsize=10)
ax.set_title('Main SC transition chains (greedy: strongest PAGA link to later SC, V3)\n'
             'chain colour = starting SC · node fill = SC identity · node ring = stage · ★ = senescence hub',
             fontsize=12, fontweight='bold')
ring_handles = [Line2D([0], [0], marker='o', ls='', ms=11, mfc='white',
                       mec=STAGE_COLORS[s], mew=2.5, label=f'ring = {s}')
                for s in STAGE_ORDER]
star_handles = [
    Line2D([0], [0], marker='*', ls='', ms=14, color=HUB_MARK['SC12'][1], label='SC12 hub'),
    Line2D([0], [0], marker='*', ls='', ms=14, color=HUB_MARK['SC8'][1], label='SC8 quiescent'),
    Line2D([0], [0], marker='*', ls='', ms=14, color=HUB_MARK['SC1'][1], label='SC1 proliferative'),
]
ax.legend(handles=ring_handles + star_handles, loc='lower right', fontsize=7.5,
          frameon=False, ncol=2, title='Node ring (stage) / ★', title_fontsize=8)
ax.spines[['top', 'right']].set_visible(False)
save_fig(fig, '33_sc_transition_paths_v3')

print("\nDONE")
