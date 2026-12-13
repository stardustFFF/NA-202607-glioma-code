"""
figure_sc_lineage_transition_v3.py
====================================
SC 转变关系的 lineage 分解版 (V3)

31_sc_lineage_transition_graph_v3  — PAGA 前向转变图, x=monocle3 pt, y=主导 lineage 行,
                                      节点=SC(大小=细胞数, 色=主导阶段, hub 圈),
                                      箭头=早期→晚期 PAGA 边
34_lineage_sc_transition_chains_v3 — 每条 lineage 的 SC 转变链 (7 行),
                                      行内 SC 按该 lineage 的 slingshot pt 排序,
                                      节点间箭头 = PAGA 连接, 标注阶段演变

配色: unified_palette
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
SC8_COLOR = '#F39B7F'
HUB_COLORS = {'SC12': '#E64B35', 'SC8': '#F39B7F', 'SC1': '#FFD92F'}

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

# ── dominant lineage per SC ──
lin_cols = [f'slingshot_pt_{i}' for i in range(1, 8)]
dom_lin = {}
lin_sc = {i: [] for i in range(1, 8)}
for s in sc_order:
    m = obs['malig_subcluster'] == s
    counts = [int(obs.loc[m, c].notna().sum()) for c in lin_cols]
    dom = np.argmax(counts) + 1
    dom_lin[s] = dom
    lin_sc[dom].append(s)

SC_FILL = {s: SUB_CLUSTER_COLORS[s] for s in sc_order}  # unified palette (matches 02_malig_subcluster_umap_v3)
HUB_MARK = {'SC12': ('★', '#E64B35'), 'SC8': ('★', '#F39B7F'), 'SC1': ('★', '#FFD92F')}

# ═══════════════════════════════════════════════════════════
# 31: transition graph by lineage rows (x=pt, y=lineage)
# ═══════════════════════════════════════════════════════════
print("31 sc lineage transition graph ...")
fig, ax = plt.subplots(figsize=(15, 9))
rng = np.random.default_rng(7)
# node y positions: lineage row + small jitter
y_of = {s: dom_lin[s] + rng.uniform(-0.18, 0.18) for s in sc_order}

# forward arrows (early -> late), only within similar lineage or strong PAGA
for u in sc_order:
    for v in sc_order:
        if u == v:
            continue
        w = conn_df.loc[u, v]
        if w < 0.3:
            continue
        if pt_med[v] <= pt_med[u]:
            continue
        # prefer same-lineage transitions; cross-lineage only if strong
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
                    arrowprops=dict(arrowstyle='-|>', color='#888888',
                                    lw=0.8 + w * 2.6, alpha=0.4 + w * 0.5,
                                    shrinkA=0, shrinkB=0))

# nodes: fill = SC identity, ring = stage, star = hub
for s in sc_order:
    ring_w = 3.2 if s in HUB_MARK else 1.8
    ax.scatter(pt_med[s], y_of[s], s=320 + n_cells[s] * 0.03,
               facecolors=SC_FILL[s], edgecolors=STAGE_COLORS[dom_stage[s]],
               linewidths=ring_w, zorder=5, alpha=0.95)
    ax.text(pt_med[s], y_of[s], s, ha='center', va='center', fontsize=7.8,
            fontweight='bold', color='white', zorder=6)
    if s in HUB_MARK:
        mark, mcol = HUB_MARK[s]
        ax.text(pt_med[s], y_of[s] + 0.32, mark, ha='center', va='center',
                fontsize=15, color=mcol, zorder=7, fontweight='bold')

# lineage row lines
for lin in range(1, 8):
    ax.axhline(lin, color='#EEEEEE', lw=0.8, zorder=0)
    ax.text(-0.3, lin, f'L{lin}', ha='right', va='center', fontsize=8,
            color='#999999', fontweight='bold')

ax.set_xlabel('Monocle3 pseudotime (SC median)', fontsize=11)
ax.set_ylabel('Dominant Slingshot lineage (trajectory branch)', fontsize=11)
ax.set_title('SC transition graph — PAGA arrows along pseudotime, rows = trajectory branches (V3)\n'
             'node fill = SC identity · ring = dominant stage · ★ = senescence-related SC · arrow width ∝ PAGA connectivity',
             fontsize=11, fontweight='bold')
ax.set_xlim(-1.2, pt_med.max() + 1.5)
ax.set_ylim(0.3, 7.8)
stage_handles = [_L2([0], [0], marker='o', ls='', ms=12, mfc='white',
                     mec=STAGE_COLORS[s], mew=3, label=f'ring = {s}')
                 for s in STAGE_ORDER]
star_handles = [
    _L2([0], [0], marker='*', ls='', ms=15, color=HUB_MARK['SC12'][1], label='SC12 senescence hub'),
    _L2([0], [0], marker='*', ls='', ms=15, color=HUB_MARK['SC8'][1], label='SC8 quiescent'),
    _L2([0], [0], marker='*', ls='', ms=15, color=HUB_MARK['SC1'][1], label='SC1 proliferative'),
]
fill_handles = [
    _L2([0], [0], marker='o', ls='', ms=11, mfc=SC_FILL['SC0'], mec='none', label='fill = SC identity'),
    _L2([0], [0], lw=2.5, color='#555555', label='arrow = early→late transition'),
]
leg1 = ax.legend(handles=stage_handles, loc='upper left', fontsize=7.5, frameon=False,
                 title='Node ring (stage)', title_fontsize=8, ncol=2)
ax.add_artist(leg1)
leg2 = ax.legend(handles=star_handles + fill_handles, loc='lower right', fontsize=7.5,
                 frameon=False, title='Other elements', title_fontsize=8)
ax.add_artist(leg2)
ax.spines[['top', 'right']].set_visible(False)
save_fig(fig, '31_sc_lineage_transition_graph_v3')

# ═══════════════════════════════════════════════════════════
# 34: per-lineage SC transition chains
# ═══════════════════════════════════════════════════════════
print("34 lineage sc transition chains ...")
fig, axes = plt.subplots(7, 1, figsize=(15, 13), sharex=True)

for li, lin in enumerate(range(1, 8)):
    ax = axes[li]
    scs = lin_sc[lin]
    if not scs:
        ax.set_visible(True)
        ax.set_ylim(-0.6, 0.6)
        ax.set_yticks([])
        ax.set_ylabel(f'L{lin}\n(no dominant SC)', fontsize=7, rotation=0, ha='right', va='center')
        ax.text(0.5, 0, 'secondary branch — no SC with dominant membership',
                ha='center', va='center', fontsize=8, color='#AAAAAA', style='italic')
        ax.spines[['top', 'right', 'left']].set_visible(False)
        continue
    # order SCs by their lineage-specific pt (median of slingshot_pt_lin)
    lcol = f'slingshot_pt_{lin}'
    lin_pt = {s: obs.loc[(obs['malig_subcluster'] == s) & obs[lcol].notna(), lcol].median()
              for s in scs}
    scs_ord = sorted(scs, key=lambda s: lin_pt.get(s, np.inf))
    # enforce minimum x spacing so labels don't overlap
    x_of = {}
    min_gap = 1.6
    for k, s in enumerate(scs_ord):
        x = lin_pt.get(s, k)
        if k > 0:
            x = max(x, x_of[scs_ord[k - 1]] + min_gap)
        x_of[s] = x
    # nodes + arrows
    x_prev = None
    for k, s in enumerate(scs_ord):
        x = x_of[s]
        ax.scatter(x, 0, s=300 + n_cells[s] * 0.03, facecolors=SC_FILL[s],
                   edgecolors=STAGE_COLORS[dom_stage[s]], linewidths=1.8, zorder=5)
        if s in HUB_MARK:
            mark, mcol = HUB_MARK[s]
            ax.text(x, 0.34, mark, ha='center', va='center', fontsize=13,
                    color=mcol, zorder=7, fontweight='bold')
        ax.text(x, 0, s, ha='center', va='center', fontsize=7.5, fontweight='bold',
                color='white', zorder=6)
        if x_prev is not None and k > 0:
            prev_s = scs_ord[k - 1]
            w = conn_df.loc[prev_s, s]
            if w > 0.15:
                ax.annotate('', xy=(x - 0.35, 0), xytext=(x_prev + 0.35, 0),
                            arrowprops=dict(arrowstyle='-|>', color='#555555',
                                            lw=1.2 + w * 2.5, alpha=0.8))
            elif w > 0.03:
                ax.annotate('', xy=(x - 0.35, 0), xytext=(x_prev + 0.35, 0),
                            arrowprops=dict(arrowstyle='-|>', color='#BBBBBB',
                                            lw=0.8, alpha=0.6, linestyle=(0, (3, 2))))
        x_prev = x
    # stage annotation under each node (small)
    for k, s in enumerate(scs_ord):
        x = x_of[s]
        ax.text(x, -0.28, dom_stage[s][:4], ha='center', fontsize=6, color='#666666')
    ax.set_ylim(-0.6, 0.6)
    ax.set_yticks([])
    ax.set_ylabel(f'L{lin}\n({len(scs)} SC)', fontsize=8, rotation=0, ha='right', va='center')
    ax.spines[['top', 'right', 'left']].set_visible(False)
    ax.tick_params(axis='x', labelsize=0)

axes[-1].tick_params(axis='x', labelsize=8)
axes[-1].set_xlabel('Slingshot lineage-specific pseudotime', fontsize=10)
# unified legend at bottom
from matplotlib.lines import Line2D as _L2
ring_handles = [_L2([0], [0], marker='o', ls='', ms=10, mfc='white',
                    mec=STAGE_COLORS[s], mew=2.5, label=f'ring = {s}')
                for s in STAGE_ORDER]
star_handles = [
    _L2([0], [0], marker='*', ls='', ms=14, color=HUB_MARK['SC12'][1], label='SC12 senescence hub'),
    _L2([0], [0], marker='*', ls='', ms=14, color=HUB_MARK['SC8'][1], label='SC8 quiescent'),
    _L2([0], [0], marker='*', ls='', ms=14, color=HUB_MARK['SC1'][1], label='SC1 proliferative'),
]
arrow_handles = [
    _L2([0], [0], color='#555555', lw=2.5, label='strong link (PAGA)'),
    _L2([0], [0], color='#BBBBBB', lw=1.2, ls=(0, (3, 2)), label='weak link'),
]
axes[-1].legend(handles=ring_handles + star_handles + arrow_handles,
                loc='upper center', bbox_to_anchor=(0.5, -0.35), fontsize=7.5,
                frameon=False, ncol=3,
                title='Node fill = SC identity · ring = stage · ★ = senescence-related SC',
                title_fontsize=8)
fig.suptitle('SC transition chains within each Slingshot lineage (V3)\n'
             'node = SC (fill = identity, ring = stage, ★ = hub), arrow = PAGA link between consecutive SCs (solid = strong, dashed = weak)',
             fontsize=12, fontweight='bold')
fig.tight_layout(rect=[0, 0, 1, 0.93])
save_fig(fig, '34_lineage_sc_transition_chains_v3')

print("\nDONE")
