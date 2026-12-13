"""
figure_stage_progression_v3.py
================================
整体 WT→CIN→Treat→Relapse 阶段进程图 (V3, C0+C6+C7, 53,265 cells)

Panel A: 四阶段沿 monocle3 pt 的比例堆叠 (20 bins) — 进程主线
Panel B: 四阶段 pt 密度曲线 + 中位垂线 — 阶段峰位
Panel C: UMAP 阶段着色 + WT root 标注 + 阶段质心箭头 (WT→CIN→Relapse 流形路径)
Panel D: 各阶段关键亚群组成 (SC8/SC12/SC13/SC0 沿进程)

配色: unified_palette (WT/CIN/Treat/Relapse)
输出: 30_stage_progression_v3.{png,pdf}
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
import os
import sys
import warnings
warnings.filterwarnings("ignore")

PROJECT = r"D:\wisp-sci\ScMice\newAnno"
sys.path.insert(0, os.path.join(PROJECT, "stage06_malignant_subcluster", "scripts"))
from stage06_panels import (draw_stage_composition, draw_pseudotime_density,
                            assert_no_text_collisions)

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
    assert_no_text_collisions(fig)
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
umap = malig.obsm['X_umap']
pt = obs['monocle3_pseudotime']
v = ~pt.isna()
pt_v = pt[v].values

# stage fraction per pt bin
n_bins = 20

# stage centroids on UMAP
centroids = {}
for st in STAGE_ORDER:
    m = obs['progression_stage_v4'] == st
    centroids[st] = umap[m.values].mean(axis=0)

fig = plt.figure(figsize=(20, 15))
gs = fig.add_gridspec(3, 2, hspace=0.4, wspace=0.3)

# ═══════════ A: stage fraction along pt (stacked) ═══════════
axa = fig.add_subplot(gs[0, 0])
frac = draw_stage_composition(axa, obs, pt, v, STAGE_ORDER, STAGE_COLORS, n_bins)

# ═══════════ B: density curves per stage ═══════════
axb = fig.add_subplot(gs[0, 1])
draw_pseudotime_density(axb, obs, pt, v, STAGE_ORDER, STAGE_COLORS, bins=80)

# ═══════════ C: UMAP stage + centroids + arrows (full width, row 1) ═══════════
axc = fig.add_subplot(gs[1, :])
# stage-colored cells (Treat in distinct color, enlarged)
for st in STAGE_ORDER:
    m = obs['progression_stage_v4'] == st
    if st == 'Treat':
        axc.scatter(umap[m.values, 0], umap[m.values, 1], s=18, c=STAGE_COLORS[st],
                    alpha=0.9, edgecolors='black', linewidths=0.3, rasterized=True,
                    label=f'{st} (n={m.sum():,})')
    else:
        axc.scatter(umap[m.values, 0], umap[m.values, 1], s=1.2, c=STAGE_COLORS[st],
                    alpha=0.5, rasterized=True, label=f'{st} (n={m.sum():,})')
# WT root marker
iroot = malig.uns.get('iroot')
if iroot is not None:
    axc.scatter(umap[iroot, 0], umap[iroot, 1], marker='*', s=400, c='white',
                edgecolors='black', linewidths=1.5, zorder=6)
    axc.annotate('WT root\n(iroot)', xy=(umap[iroot, 0], umap[iroot, 1]),
                 xytext=(umap[iroot, 0] + 2.5, umap[iroot, 1] + 2.5),
                 fontsize=8, fontweight='bold', ha='left',
                 arrowprops=dict(arrowstyle='->', color='black', lw=1.2))
# centroids + path arrows WT->CIN->Relapse (Treat shown as isolated quiescent pocket)
for st in ['WT', 'CIN', 'Relapse']:
    c = centroids[st]
    axc.scatter(c[0], c[1], marker='o', s=220, facecolors='white',
                edgecolors=STAGE_COLORS[st], linewidths=2.5, zorder=5)
    axc.text(c[0], c[1] - 1.2, st, ha='center', fontsize=9, fontweight='bold',
             color=STAGE_COLORS[st], zorder=6)
# arrow WT -> CIN -> Relapse
for a, b in [('WT', 'CIN'), ('CIN', 'Relapse')]:
    axc.annotate('', xy=centroids[b], xytext=centroids[a],
                 arrowprops=dict(arrowstyle='-|>', color='#333333', lw=2.2,
                                 shrinkA=28, shrinkB=28))
# Treat centroid (small, isolated)
tc = centroids['Treat']
axc.scatter(tc[0], tc[1], marker='o', s=140, facecolors='white',
            edgecolors=STAGE_COLORS['Treat'], linewidths=2.5, zorder=5)
axc.text(tc[0], tc[1] - 1.2, 'Treat', ha='center', fontsize=8, fontweight='bold',
         color=STAGE_COLORS['Treat'], zorder=6)
axc.set_xlabel('UMAP1', fontsize=10)
axc.set_ylabel('UMAP2', fontsize=10)
axc.set_xticks([]); axc.set_yticks([])
axc.set_title('C. Stage landscape on UMAP — WT→CIN→Relapse path, Treat as residual quiescent pocket (SC8)', fontsize=11, fontweight='bold')
axc.legend(fontsize=7.5, markerscale=3, loc='upper left', frameon=False)
for sp in axc.spines.values():
    sp.set_visible(False)

# ═══════════ D: experimental timeline (time order) ═══════════
axd = fig.add_subplot(gs[2, :])
n_stage = [int((obs['progression_stage_v4'] == s).sum()) for s in STAGE_ORDER]
x_t = np.arange(4)
# timeline arrow
axd.annotate('', xy=(3.2, 1.35), xytext=(-0.2, 1.35),
             arrowprops=dict(arrowstyle='-|>', color='#555555', lw=2.5))
axd.text(1.5, 1.5, 'experimental time →', ha='center', fontsize=10, color='#555555', fontweight='bold')
# stage boxes (width ∝ log n cells)
for i, st in enumerate(STAGE_ORDER):
    w = 0.6 + 0.15 * np.log10(max(n_stage[i], 1))
    rect = plt.Rectangle((i - w / 2, 0.3), w, 0.8, facecolor=STAGE_COLORS[st],
                         edgecolor='black', linewidth=1.2, alpha=0.9)
    axd.add_patch(rect)
    axd.text(i, 0.7, f'{st}\nn={n_stage[i]:,}', ha='center', va='center',
             fontsize=10, fontweight='bold', color='white')
# event annotations below
events = [
    'tumour\ninitiation',
    'chromosomal\ninstability\n(p21↑ in SC8)',
    'therapy\n→ quiescence\n(SC8 survives,\nMki67↓×6)',
    'clonal\nre-growth\n(Gadd45b↑)',
]
for i, ev in enumerate(events):
    axd.text(i, -0.15, ev, ha='center', va='top', fontsize=8, color='#333333')
# biological note
axd.text(3.2, 0.7, 'Treat cells are transcriptionally\nWT-like (pt 0.26) but temporally\nbetween CIN and Relapse —\nthe quiescent bottleneck',
         ha='left', va='center', fontsize=8.5, color='#E64B35',
         bbox=dict(boxstyle='round,pad=0.4', fc='#FFF5F5', ec='#E64B35', lw=1))
axd.set_xlim(-0.5, 5.2)
axd.set_ylim(-1.6, 1.9)
axd.set_xticks([]); axd.set_yticks([])
axd.set_title('D. Experimental timeline — Treat is the quiescent bottleneck between CIN and Relapse', fontsize=11, fontweight='bold')
for sp in axd.spines.values():
    sp.set_visible(False)

# ═══════════ (merged) ═══════════
fig.suptitle('Whole-disease progression: WT → CIN → Treat (quiescence) → Relapse\n'
             'monocle3 WT-rooted pseudotime (V3, C0+C6+C7, 53,265 cells); '
             'Treat = 80 residual cells, 50% SC8 quiescent (Mki67 0.04 vs 0.23)',
             fontsize=13, fontweight='bold')
fig.tight_layout(rect=[0, 0, 1, 0.94])
save_fig(fig, '30_stage_progression_v3')

print("\nDONE")
