"""
figure_sc_evolution_v3.py
===========================
Subcluster 时序演变综合图 (V3, C0+C6+C7, 53,265 cells)

Panel a:  SC x stage 组成冲积式堆叠条 (按 monocle3 pseudotime 排序) — 时序演变
Panel b:  SC x 克隆来源 (C0/C6/C7) 堆叠条 — 克隆谱系
Panel c:  Pseudotime 排序 + 衰老/增殖 z 分数点图 (hub 高亮) — 功能轴
Panel d:  PAGA 网络, 节点=SC, 着色=主导阶段, 边宽=connectivity — 拓扑演变

配色: 延续 unified_palette (GROUP_COLORS / SUB_CLUSTER_COLORS / 衰老-增殖轴)
输出: PNG -> newAnno/figures/, PDF+PNG -> stage06 figures/
"""
import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import to_hex
import networkx as nx
import os, sys
from pathlib import Path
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

# ── Stage colours (延续 GROUP_COLORS, 映射 WT/CIN/Treat/Relapse) ──
STAGE_COLORS = {
    "WT":     GROUP_COLORS["Wildtype"],   # #4DBBD5 teal
    "CIN":    GROUP_COLORS["CIN"],        # #E64B35 red
    "Treat":  GROUP_COLORS["Treat"],      # #F39B7F salmon
    "Relapse": GROUP_COLORS["Relapse"],   # #00A087 green
}
STAGE_ORDER = ["WT", "CIN", "Treat", "Relapse"]

# ── Load ──
print("Loading ...")
malig = sc.read_h5ad(H5AD)
obs = malig.obs
sc_order = sorted(obs['malig_subcluster'].unique(), key=lambda x: int(x.replace('SC', '')))
n_sc = len(sc_order)

evo = pd.read_csv(os.path.join(TBL, "sc_evolution_v3.csv"), index_col=0)
evo = evo.loc[[s for s in sc_order if s in evo.index]]

# hub highlight colours (consistent with prior analyses)
HUB_COLORS = {"SC12": "#E64B35", "SC8": "#F39B7F", "SC1": "#FFD92F"}

def save_fig(fig, name):
    for ext in ["png", "pdf"]:
        fig.savefig(os.path.join(FIG, f"{name}.{ext}"), dpi=300,
                    bbox_inches="tight", facecolor="white", edgecolor="none")
    fig.savefig(os.path.join(FIG_TOP, f"{name}.png"), dpi=300,
                bbox_inches="tight", facecolor="white", edgecolor="none")
    plt.close(fig)
    print(f"  saved {name}")

# ═══════════════════════════════════════════════════════════
# a) SC x stage composition (stacked, sorted by monocle3 pt)
# ═══════════════════════════════════════════════════════════
fig, ax = plt.subplots(figsize=(11, 6.2))
order = evo.sort_values("monocle3_pseudotime_median").index
stage_pct = evo.loc[order, [f"pct_{s}" for s in STAGE_ORDER]].values
bottom = np.zeros(len(order))
x = np.arange(len(order))
for i, s in enumerate(STAGE_ORDER):
    ax.bar(x, stage_pct[:, i], bottom=bottom, color=STAGE_COLORS[s],
           width=0.78, label=s, edgecolor="white", linewidth=0.4)
    bottom += stage_pct[:, i]

# hub markers above bars
for k, sc_id in enumerate(order):
    if sc_id in HUB_COLORS:
        ax.plot(k, 103.5, marker="*", ms=17, color=HUB_COLORS[sc_id],
                markeredgecolor="black", markeredgewidth=0.8, zorder=5)
        ax.text(k, 108, sc_id, ha="center", fontsize=8.5, fontweight="bold",
                color=HUB_COLORS[sc_id],
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec=HUB_COLORS[sc_id],
                          lw=0.8, alpha=0.95))

ax.set_xticks(x)
ax.set_xticklabels(order, fontsize=9)
ax.set_xlabel("Subcluster (sorted by Monocle3 pseudotime, early → late)", fontsize=10)
ax.set_ylabel("Fraction of cells (%)", fontsize=10)
ax.set_ylim(0, 116)
ax.set_title("Malignant subclusters shift from WT to Relapse along pseudotime", fontsize=11, fontweight="bold")
# Combined legend: stage colours + senescence-star markers (single call, no override)
stage_handles = [mpatches.Patch(color=STAGE_COLORS[s], label=s) for s in STAGE_ORDER]
star_handles = [
    plt.Line2D([0], [0], marker='*', ls='', ms=13, color=HUB_COLORS['SC12'], label='★ SC12: senescence hub'),
    plt.Line2D([0], [0], marker='*', ls='', ms=13, color=HUB_COLORS['SC8'], label='★ SC8: quiescent'),
    plt.Line2D([0], [0], marker='*', ls='', ms=13, color=HUB_COLORS['SC1'], label='★ SC1: proliferative'),
]
ax.legend(handles=stage_handles + star_handles, loc="upper left", fontsize=7.5,
          title="Bar colour = stage   |   ★ = senescence-related SC",
          title_fontsize=8.5, frameon=False, ncol=4)
ax.spines[["top", "right"]].set_visible(False)
# pseudotime annotation arrow
ax.annotate("", xy=(len(order) - 1, -10), xytext=(0, -10),
            arrowprops=dict(arrowstyle="-|>", color="#555555", lw=1.6))
ax.text(len(order) / 2, -18, "monocle3 pseudotime →", ha="center", fontsize=9, color="#555555")
save_fig(fig, "23a_sc_stage_evolution_v3")

# ═══════════════════════════════════════════════════════════
# b) SC x clone origin (C0/C6/C7)
# ═══════════════════════════════════════════════════════════
CLONE_COLORS = {"0": "#E41A1C", "6": "#4DBBD5", "7": "#FFD92F"}  # 与 PARENT_CLUSTER_COLORS 一致
fig, ax = plt.subplots(figsize=(11, 5.4))
clone_pct = evo.loc[order, ["pct_C0", "pct_C6", "pct_C7"]].values
bottom = np.zeros(len(order))
for i, cl in enumerate(["0", "6", "7"]):
    ax.bar(x, clone_pct[:, i], bottom=bottom, color=CLONE_COLORS[cl],
           width=0.78, label=f"C{cl}", edgecolor="white", linewidth=0.4)
    bottom += clone_pct[:, i]
for k, sc_id in enumerate(order):
    if sc_id in HUB_COLORS:
        ax.plot(k, 103.5, marker="*", ms=17, color=HUB_COLORS[sc_id],
                markeredgecolor="black", markeredgewidth=0.8, zorder=5)
ax.set_xticks(x); ax.set_xticklabels(order, fontsize=9)
ax.set_xlabel("Subcluster (same order as panel a)", fontsize=10)
ax.set_ylabel("Fraction of cells (%)", fontsize=10)
ax.set_ylim(0, 116)
ax.set_title("Clone origin of each subcluster (C0 / C6 / C7)", fontsize=11, fontweight="bold")
clone_handles = [mpatches.Patch(color=CLONE_COLORS[cl], label=f"C{cl}") for cl in ["0", "6", "7"]]
star_handles = [
    plt.Line2D([0], [0], marker='*', ls='', ms=13, color=HUB_COLORS['SC12'], label='★ SC12: senescence hub'),
    plt.Line2D([0], [0], marker='*', ls='', ms=13, color=HUB_COLORS['SC8'], label='★ SC8: quiescent'),
    plt.Line2D([0], [0], marker='*', ls='', ms=13, color=HUB_COLORS['SC1'], label='★ SC1: proliferative'),
]
ax.legend(handles=clone_handles + star_handles, loc="upper left", fontsize=7.5,
          title="Bar colour = parent cluster   |   ★ = senescence-related SC",
          title_fontsize=8.5, frameon=False, ncol=3)
ax.spines[["top", "right"]].set_visible(False)
save_fig(fig, "23b_sc_clone_origin_v3")

# ═══════════════════════════════════════════════════════════
# c) Senescence & proliferation axes vs pseudotime (hub highlight)
# ═══════════════════════════════════════════════════════════
fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.4), sharex=True)
pt = evo["monocle3_pseudotime_median"].values
sen = evo["SenMayo_score_z"].values
sasp = evo["SASP_score_z"].values
prolif = evo["Mki67_expr_z"].values
np.random.seed(42)
jitter = np.random.uniform(-0.12, 0.12, len(order))

for ax, yvals, ylab, title, color in [
    (axes[0], sen, "SenMayo score (z)", "Senescence axis: SenMayo", "#E64B35"),
    (axes[1], sasp, "SASP score (z)", "Senescence axis: SASP", "#F39B7F"),
]:
    for k, sc_id in enumerate(order):
        if sc_id in HUB_COLORS:
            ax.scatter(pt[k] + jitter[k], yvals[k], s=90, color=HUB_COLORS[sc_id],
                       edgecolor="black", linewidth=0.6, zorder=4)
            ax.annotate(sc_id, (pt[k] + jitter[k], yvals[k]),
                        textcoords="offset points", xytext=(6, 5), fontsize=8,
                        fontweight="bold", color=HUB_COLORS[sc_id])
        else:
            ax.scatter(pt[k] + jitter[k], yvals[k], s=55, color="#B0B0B0",
                       edgecolor="white", linewidth=0.4, alpha=0.85, zorder=3)
    # trend
    m, b = np.polyfit(pt, yvals, 1)
    xs = np.linspace(pt.min(), pt.max(), 50)
    ax.plot(xs, m * xs + b, color=color, lw=1.8, ls="--", alpha=0.7)
    ax.set_xlabel("Monocle3 pseudotime (median)", fontsize=10)
    ax.set_ylabel(ylab, fontsize=10)
    ax.set_title(title, fontsize=10.5, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    ax.axhline(0, color="#999999", lw=0.6, ls=":")
    # legend per panel (identical across the two panels)
    hub_labels = {
        'SC12': 'SC12: senescence hub',
        'SC8': 'SC8: quiescent',
        'SC1': 'SC1: proliferative',
    }
    legend_handles = [
        plt.scatter([], [], s=55, color="#B0B0B0", edgecolor="white", linewidth=0.4,
                    label="non-hub subcluster"),
    ] + [
        plt.scatter([], [], s=90, color=HUB_COLORS[s], edgecolor="black", linewidth=0.6,
                    label=hub_labels[s])
        for s in ["SC12", "SC8", "SC1"]
    ] + [
        plt.Line2D([0], [0], color=color, lw=1.8, ls="--", alpha=0.7, label="linear trend"),
    ]
    ax.legend(handles=legend_handles, loc="lower left", fontsize=7, frameon=False,
              title="Subcluster identity", title_fontsize=8)

fig.suptitle("Senescence programs across the WT → Relapse trajectory (hubs highlighted)", fontsize=12, fontweight="bold")
fig.tight_layout(rect=[0, 0, 1, 0.95])
save_fig(fig, "23c_senescence_vs_pseudotime_v3")

# ═══════════════════════════════════════════════════════════
# d) PAGA network: nodes = SC, colour = dominant stage, edge = connectivity
# ═══════════════════════════════════════════════════════════
if "paga" in malig.uns:
    fig, ax = plt.subplots(figsize=(10.5, 8.5))
    conn = malig.uns["paga"]["connectivities"].toarray()
    conn_df = pd.DataFrame(conn, index=sc_order, columns=sc_order)
    G = nx.from_pandas_adjacency(conn_df)
    pos = nx.spring_layout(G, seed=42, k=0.55, iterations=200)
    node_colors = [STAGE_COLORS[evo.loc[s, "dominant_stage"]] for s in sc_order]
    node_sizes = [80 + evo.loc[s, "n_cells"] * 0.02 for s in sc_order]
    # edges: keep top connectivities
    edges, weights = [], []
    for u, v in G.edges():
        w = G[u][v]["weight"]
        if w > 0.3:
            edges.append((u, v)); weights.append(w)
    nx.draw_networkx_edges(G, pos, edgelist=edges, width=[w * 2.2 for w in weights],
                           alpha=0.35, edge_color="#888888", ax=ax)
    nx.draw_networkx_nodes(G, pos, node_size=node_sizes, node_color=node_colors,
                           edgecolors="white", linewidths=1.2, ax=ax)
    # labels
    for s in sc_order:
        ax.text(pos[s][0], pos[s][1] + 0.045, s, ha="center", va="center",
                fontsize=8.5, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="#cccccc", lw=0.5, alpha=0.9))
    # hub star
    for s in HUB_COLORS:
        if s in pos:
            ax.plot(pos[s][0], pos[s][1], marker="*", ms=16, color=HUB_COLORS[s],
                    markeredgecolor="black", markeredgewidth=0.4, zorder=6)
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_title("PAGA topology of malignant subclusters — node = dominant stage, edge = connectivity", fontsize=11, fontweight="bold")
    # Legend: node colour (stage) + star (hub) + node-size scale + edge-width scale
    present_stages = [s for s in STAGE_ORDER if (evo.loc[sc_order, "dominant_stage"] == s).any()]
    stage_handles = [mpatches.Patch(color=STAGE_COLORS[s], label=f"{s}") for s in present_stages]
    star_handles = [
        plt.Line2D([0], [0], marker='*', ls='', ms=14, color=HUB_COLORS['SC12'],
                   markeredgecolor='black', markeredgewidth=0.4, label='SC12: senescence hub'),
        plt.Line2D([0], [0], marker='*', ls='', ms=14, color=HUB_COLORS['SC8'],
                   markeredgecolor='black', markeredgewidth=0.4, label='SC8: quiescent'),
        plt.Line2D([0], [0], marker='*', ls='', ms=14, color=HUB_COLORS['SC1'],
                   markeredgecolor='black', markeredgewidth=0.4, label='SC1: proliferative'),
    ]
    leg1 = ax.legend(handles=stage_handles + star_handles, loc="lower left",
                     fontsize=7.5, title="Node = dominant stage | ★ = senescence SC",
                     title_fontsize=8.5, frameon=False)
    ax.add_artist(leg1)
    # size scale (node = cell count)
    size_samples = [500, 3000, 6000]
    size_handles = [plt.scatter([], [], s=80 + n * 0.02, color='#cccccc',
                                edgecolor='white', linewidth=0.6, label=f'n={n:,}')
                    for n in size_samples]
    leg2 = ax.legend(handles=size_handles, loc="lower right", fontsize=7.5,
                     title="Node size = cells", title_fontsize=8.5, frameon=False)
    ax.add_artist(leg2)
    # edge width scale (connectivity)
    edge_handles = [
        plt.Line2D([0], [0], lw=0.7, color='#888888', alpha=0.6, label='connectivity 0.3'),
        plt.Line2D([0], [0], lw=2.0, color='#888888', alpha=0.6, label='connectivity 0.6'),
        plt.Line2D([0], [0], lw=3.5, color='#888888', alpha=0.6, label='connectivity 0.9'),
    ]
    leg3 = ax.legend(handles=edge_handles, loc="upper left", fontsize=7,
                     title="Edge = PAGA connectivity", title_fontsize=8, frameon=False)
    ax.add_artist(leg3)
    for sp in ax.spines.values():
        sp.set_visible(False)
    save_fig(fig, "23d_paga_topology_v3")
else:
    print("PAGA not found, skipping panel d")

print("DONE")
