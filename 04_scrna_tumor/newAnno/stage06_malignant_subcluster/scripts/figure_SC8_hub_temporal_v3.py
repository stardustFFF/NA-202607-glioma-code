"""
figure_SC8_hub_temporal_v3.py
===============================
SC8 时序转换 hub 综合图 + 单 panel 版 (22k 系列, 不覆盖旧 22)

Panel a: PAGA 网络 — SC8 高亮为时序枢纽 (加权度 #2/16, 桥接 WT 早期 ↔ Relapse 晚期)
Panel b: SC8 沿 monocle3 pseudotime 密度 vs 全恶性 (中段静止中转站)
Panel c: SC8 阶段存在度 + Cdkn1a(p21)/Mki67 表达 (CIN 诱导 → Treat 存活 → Relapse 收缩)
Panel d: SC8 连接谱系 — top 6 邻居的阶段组成堆叠条 + PAGA connectivity

输出:
  综合: 22k_sc8_hub_temporal_v3.{png,pdf}
  单panel: 22k_a_paga_hub_v3, 22k_b_pseudotime_v3, 22k_c_stage_transition_v3, 22k_d_connection_spectrum_v3
  图注:   FIG/22k_captions.txt (详细图注)
配色: GROUP_COLORS (stage) + SC8=#F39B7F (粉, 全项目一致)
"""
import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import to_rgba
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
SC8_COLOR = '#8E44AD'      # SC8 hub fill — deep purple (unused in pipeline, distinct from Treat pink)
SC8_DARK = '#5B2C6F'       # SC8 ring — dark purple
SC8_EDGE = '#9B59B6'       # SC8-linked edges — medium purple

def save_fig(fig, name):
    for ext in ["png", "pdf"]:
        fig.savefig(os.path.join(FIG, f"{name}.{ext}"), dpi=300,
                    bbox_inches="tight", facecolor="white", edgecolor="none")
    fig.savefig(os.path.join(FIG_TOP, f"{name}.png"), dpi=300,
                bbox_inches="tight", facecolor="white", edgecolor="none")
    plt.close(fig)
    print(f"  saved {name}")

# ── load ──
print("Loading ...")
malig = sc.read_h5ad(H5AD)
obs = malig.obs
sc_order = sorted(obs['malig_subcluster'].unique(), key=lambda x: int(x.replace('SC', '')))
sc8_mask = obs['malig_subcluster'] == 'SC8'
sc8_idx = sc_order.index('SC8')

if 'Mki67' in malig.var_names:
    obs['Mki67_expr'] = malig[:, 'Mki67'].X.toarray().flatten()
if 'Cdkn1a' in malig.var_names:
    obs['Cdkn1a_expr'] = malig[:, 'Cdkn1a'].X.toarray().flatten()

# ── shared PAGA precompute ──
conn = malig.uns['paga']['connectivities'].toarray() if 'paga' in malig.uns else None
conn_df = pd.DataFrame(conn, index=sc_order, columns=sc_order) if conn is not None else None
G = nx.from_pandas_adjacency(conn_df) if conn_df is not None else None
pos = nx.spring_layout(G, seed=42, k=0.6, iterations=250) if G is not None else None
dom_stage = obs.groupby('malig_subcluster')['progression_stage_v4'].agg(
    lambda x: x.mode().iloc[0]) if conn is not None else None

# ═══════════════════════════════════════════════════════════
# Panel functions (reused by composite and single-panel outputs)
# ═══════════════════════════════════════════════════════════

def draw_panel_a(ax, annotate_caption=False):
    """PAGA network with SC8 as temporal hub."""
    node_colors = [STAGE_COLORS[dom_stage[s]] if s != 'SC8' else '#FFFFFF' for s in sc_order]
    node_sizes = [120 + int((obs['malig_subcluster'] == s).sum()) * 0.018 for s in sc_order]
    for u, v in G.edges():
        w = G[u][v]['weight']
        if w < 0.3:
            continue
        is_sc8 = (u == 'SC8') or (v == 'SC8')
        nx.draw_networkx_edges(G, pos, edgelist=[(u, v)],
                               width=w * 3.2 if is_sc8 else w * 1.6,
                               alpha=0.85 if is_sc8 else 0.25,
                               edge_color=SC8_EDGE if is_sc8 else '#BBBBBB', ax=ax)
    nonhub = [s for s in sc_order if s != 'SC8']
    nx.draw_networkx_nodes(G, pos, nodelist=nonhub,
                           node_size=[node_sizes[sc_order.index(s)] for s in nonhub],
                           node_color=[node_colors[sc_order.index(s)] for s in nonhub],
                           edgecolors='white', linewidths=1.0, alpha=0.85, ax=ax)
    nx.draw_networkx_nodes(G, pos, nodelist=['SC8'], node_size=[node_sizes[sc8_idx] * 1.6],
                           node_color=[SC8_COLOR], edgecolors=SC8_DARK, linewidths=2.2, ax=ax)
    for s in sc_order:
        lw = 2.0 if s == 'SC8' else 0.5
        ax.text(pos[s][0], pos[s][1] + 0.05, s, ha='center', va='center',
                fontsize=9.5 if s == 'SC8' else 7.5,
                fontweight='bold' if s == 'SC8' else 'normal',
                bbox=dict(boxstyle='round,pad=0.18', fc='white',
                          ec=SC8_DARK if s == 'SC8' else '#CCCCCC',
                          lw=lw, alpha=0.95))
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_title('(a) SC8 bridges WT-early and Relapse-late branches', fontsize=11, fontweight='bold')
    # ── Legend 1: node colour = dominant stage (all 4 stages listed) ──
    stage_handles = [mpatches.Patch(color=STAGE_COLORS[s], label=f'{s}') for s in STAGE_ORDER]
    leg1 = ax.legend(handles=stage_handles, loc='lower left', fontsize=8, frameon=False,
                     title='Node colour = dominant stage', title_fontsize=8.5)
    ax.add_artist(leg1)
    # ── Legend 2: SC8 hub identity (distinct purple, not used elsewhere) ──
    sc8_handle = [
        plt.scatter([], [], s=220, marker='o', c=SC8_COLOR,
                    edgecolors=SC8_DARK, linewidths=2.0,
                    label='SC8: quiescent hub\n(enlarged, dark ring)'),
        plt.Line2D([0], [0], color=SC8_EDGE, lw=3, alpha=0.85, label='SC8-linked edge'),
        plt.Line2D([0], [0], color='#BBBBBB', lw=1.5, alpha=0.6, label='other edge'),
    ]
    leg2 = ax.legend(handles=sc8_handle, loc='upper right', fontsize=7.5, frameon=False,
                     title='SC8 highlight', title_fontsize=8)
    ax.add_artist(leg2)
    # ── Legend 3: node size = cell count ──
    size_samples = [500, 3000, 6000]
    size_handles = [plt.scatter([], [], s=120 + n * 0.018, color='#CCCCCC',
                                edgecolor='white', linewidth=0.6, label=f'n={n:,}')
                    for n in size_samples]
    leg3 = ax.legend(handles=size_handles, loc='lower right', fontsize=7,
                     title='Node size = cells', title_fontsize=7.5, frameon=False)
    ax.add_artist(leg3)
    for sp in ax.spines.values():
        sp.set_visible(False)
    if annotate_caption:
        ax.text(0.01, -0.10, 'SC8 (purple, ringed) has PAGA weighted degree #2/16 (5.98);\n'
                'its edges connect WT-early (SC5/12/15) and Relapse-late (SC3/11/14).',
                transform=ax.transAxes, fontsize=7.5, color='#333333', va='top')

def draw_panel_b(ax, annotate_caption=False):
    """SC8 pseudotime density vs all malignant."""
    pt_all = obs['monocle3_pseudotime'].dropna()
    pt_sc8 = obs.loc[sc8_mask, 'monocle3_pseudotime'].dropna()
    ax.hist(pt_all, bins=50, density=True, alpha=0.35, color='#AAAAAA',
            edgecolor='white', label='all malignant (n=53,265)')
    ax.hist(pt_sc8, bins=40, density=True, alpha=0.8, color=SC8_COLOR,
            edgecolor='white', label='SC8 quiescent (n=2,798)')
    ax.axvline(pt_sc8.median(), color=SC8_DARK, ls='--', lw=1.5,
               label=f'SC8 median = {pt_sc8.median():.2f}')
    ax.axvline(pt_all.median(), color='#555555', ls=':', lw=1.2,
               label=f'all median = {pt_all.median():.2f}')
    ax.set_xlabel('Monocle3 pseudotime', fontsize=10)
    ax.set_ylabel('Density', fontsize=10)
    ax.set_title('(b) SC8 occupies the early–mid trajectory', fontsize=11, fontweight='bold')
    ax.legend(fontsize=8, frameon=False)
    ax.spines[['top', 'right']].set_visible(False)
    if annotate_caption:
        ax.text(0.01, -0.14, 'SC8 pseudotime median 0.34 < all-malignant 0.77;\n'
                'density peaks in early–mid trajectory (quiescent way-station).',
                transform=ax.transAxes, fontsize=7.5, color='#333333', va='top')

def draw_panel_c(ax, annotate_caption=False):
    """SC8 stage presence + Cdkn1a/Mki67 state genes."""
    stage_tot = obs['progression_stage_v4'].value_counts()
    sc8_by_stage = obs.loc[sc8_mask, 'progression_stage_v4'].value_counts()
    fracs = [sc8_by_stage.get(s, 0) / stage_tot.get(s, 1) * 100 for s in STAGE_ORDER]
    ck_means = []
    mk_means = []
    for st in STAGE_ORDER:
        m = sc8_mask & (obs['progression_stage_v4'] == st)
        ck_means.append(obs.loc[m, 'Cdkn1a_expr'].mean() if 'Cdkn1a_expr' in obs and m.sum() > 0 else np.nan)
        mk_means.append(obs.loc[m, 'Mki67_expr'].mean() if 'Mki67_expr' in obs and m.sum() > 0 else np.nan)
    x = np.arange(len(STAGE_ORDER))
    ax2 = ax.twinx()
    # Treat bar uses the Treat stage colour (pink #F39B7F) with a dark edge to flag the 50% enrichment
    bar_colors = [STAGE_COLORS[s] if s == 'Treat' else '#D0D0D0' for s in STAGE_ORDER]
    bars = ax.bar(x, fracs, color=bar_colors,
                  width=0.55, edgecolor='white', label='SC8 % of stage')
    for i, f in enumerate(fracs):
        ax.text(i, f + 0.6, f'{f:.1f}%', ha='center', fontsize=9,
                fontweight='bold', color='#E64B35' if i == 2 else '#444444')
    if 'Cdkn1a_expr' in obs:
        ax2.plot(x, ck_means, marker='o', ms=6, lw=2, color='#E64B35', label='Cdkn1a (p21)')
    if 'Mki67_expr' in obs:
        ax2.plot(x, mk_means, marker='s', ms=6, lw=2, color='#00A087', ls='--', label='Mki67')
    ax.set_xticks(x); ax.set_xticklabels(STAGE_ORDER, fontsize=10)
    ax.set_ylabel('SC8 / malignant of stage (%)', fontsize=10)
    ax2.set_ylabel('Mean expression', fontsize=10)
    ax.set_title('(c) CIN-induced quiescence → survives Treat → recedes at Relapse', fontsize=11, fontweight='bold')
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=8, frameon=False, loc='upper left')
    ax.spines[['top']].set_visible(False)
    ax2.spines[['top']].set_visible(False)
    if annotate_caption:
        ax.text(0.01, -0.16, 'SC8 = 50.0% of the 80 surviving malignant cells in Treat\n'
                '(WT 6.4%, CIN 7.2%, Relapse 2.5%); p21 induced at CIN (1.29),\n'
                'maintained in Treat, falls at Relapse (0.98) with Gadd45b rise.',
                transform=ax.transAxes, fontsize=7.5, color='#333333', va='top')

def draw_panel_d(ax, annotate_caption=False):
    """SC8 connection spectrum — neighbour stage composition."""
    top_nb = conn_df.loc['SC8'].sort_values(ascending=False).head(6)
    nb_order = list(top_nb.index)
    nb_stage_comp = {}
    for nb in nb_order:
        m = obs['malig_subcluster'] == nb
        comp = obs.loc[m, 'progression_stage_v4'].value_counts(normalize=True)
        nb_stage_comp[nb] = [comp.get(s, 0) * 100 for s in STAGE_ORDER]
    comp_mat = np.array([nb_stage_comp[nb] for nb in nb_order])
    y = np.arange(len(nb_order))
    left = np.zeros(len(nb_order))
    for i, st in enumerate(STAGE_ORDER):
        ax.barh(y, comp_mat[:, i], left=left, color=STAGE_COLORS[st],
                height=0.6, edgecolor='white', linewidth=0.4, label=st)
        left += comp_mat[:, i]
    for j, nb in enumerate(nb_order):
        ax.text(102, j, f'conn={top_nb[nb]:.2f}', va='center', fontsize=7.5, color='#555555')
    ax.set_yticks(y)
    ax.set_yticklabels([f'{nb} (n={(obs["malig_subcluster"]==nb).sum():,})' for nb in nb_order], fontsize=8.5)
    ax.set_xlim(0, 118)
    ax.set_xlabel('Neighbor stage composition (%)', fontsize=10)
    ax.set_title('(d) SC8 connects WT-early and Relapse-late neighbours', fontsize=11, fontweight='bold')
    ax.legend(fontsize=7.5, frameon=False, ncol=4, loc='lower right', title='Stage')
    ax.spines[['top', 'right']].set_visible(False)
    if annotate_caption:
        ax.text(0.01, -0.16, 'Top 6 SC8 neighbours split between WT-dominant (SC5 78% WT,\n'
                'SC15 55%, SC12 37%) and Relapse-dominant (SC3 50%, SC14 87%, SC11 68%).',
                transform=ax.transAxes, fontsize=7.5, color='#333333', va='top')

# ═══════════════════════════════════════════════════════════
# Composite figure 22k (4 panels)
# ═══════════════════════════════════════════════════════════
fig = plt.figure(figsize=(13, 11))
gs = fig.add_gridspec(2, 2, hspace=0.32, wspace=0.26)
axa = fig.add_subplot(gs[0, 0]); draw_panel_a(axa)
axb = fig.add_subplot(gs[0, 1]); draw_panel_b(axb)
axc = fig.add_subplot(gs[1, 0]); draw_panel_c(axc)
axd = fig.add_subplot(gs[1, 1]); draw_panel_d(axd)
for ax, letter in [(axa, 'a'), (axb, 'b'), (axc, 'c'), (axd, 'd')]:
    ax.text(-0.05, 1.05, letter, transform=ax.transAxes, fontsize=13,
            fontweight='bold', va='bottom', ha='right')
fig.suptitle('SC8 as a temporal hub: quiescence gate between WT and Relapse', fontsize=14, fontweight='bold')
fig.tight_layout(rect=[0, 0, 1, 0.95])
save_fig(fig, '22k_sc8_hub_temporal_v3')

# ═══════════════════════════════════════════════════════════
# Single-panel versions with detailed captions
# ═══════════════════════════════════════════════════════════
CAPTIONS = {
    '22k_a_paga_hub_v3': (
        'Figure 22k-a. SC8 as a topological hub in the malignant PAGA network.\n'
        'Nodes = 16 malignant subclusters (SC0–SC15), sized by cell number and coloured by\n'
        'dominant experimental stage (WT/CIN/Treat/Relapse). SC8 (purple, dark ring) is enlarged;\n'
        'purple edges are PAGA connectivities involving SC8. SC8 has the 2nd-highest weighted\n'
        'degree (5.98 of 16, after SC3 = 6.05) and its strongest edges span both the WT-early\n'
        'branch (SC5 0.39, SC12 0.59, SC15 0.74) and the Relapse-late branch (SC11 0.58,\n'
        'SC14 0.98, SC3 1.00), placing it as the bridge between early and late tumour states.\n'
        'Data: malignant_subset_v3.h5ad (53,265 cells, C0+C6+C7).'),
    '22k_b_pseudotime_v3': (
        'Figure 22k-b. SC8 occupies the early–mid trajectory.\n'
        'Density of Monocle3 pseudotime for all malignant cells (grey) vs SC8 quiescent cells\n'
        '(pink). SC8 median pseudotime = 0.34, well below the all-malignant median (0.77);\n'
        'the distribution peaks in the early–mid region, consistent with a quiescent\n'
        'way-station that is transcriptionally close to WT but positioned before the\n'
        'Relapse-late branch in trajectory space.'),
    '22k_c_stage_transition_v3': (
        'Figure 22k-c. SC8 stage-presence and quiescence-state genes.\n'
        'Bars: SC8 cells as % of all malignant cells per stage (WT 6.4% → CIN 7.2% →\n'
        'Treat 50.0% → Relapse 2.5%); the Treat bar (pink) marks the treatment-resistant\n'
        'quiescent pool (40 of 80 surviving malignant cells). Lines: mean Cdkn1a (p21, red)\n'
        'and Mki67 (green dashed) in SC8 cells per stage. p21 is induced from WT (0.88) to\n'
        'CIN (1.29) and maintained in Treat (1.30), while Mki67 stays near zero —\n'
        'demonstrating CIN-induced, treatment-sustained growth arrest; at Relapse p21 falls\n'
        '(0.98) with Gadd45b up (0.47), marking quiescence exit.'),
    '22k_d_connection_spectrum_v3': (
        'Figure 22k-d. SC8 connection spectrum spans both temporal worlds.\n'
        'Stacked horizontal bars show the stage composition of the 6 strongest SC8\n'
        'neighbours (PAGA connectivity in parentheses). Neighbours split between\n'
        'WT-dominant (SC5 78% WT, SC15 55%, SC12 37%) and Relapse-dominant\n'
        '(SC3 50% Relapse, SC14 87%, SC11 68%), quantitatively demonstrating that\n'
        'SC8 couples the early primary-tumour programme to the late relapse programme.\n'
        'Treat-stage cells are negligible in all neighbours (<0.2%), consistent with\n'
        'SC8 being the exclusive surviving malignant state after treatment.'),
}

for name, caption in CAPTIONS.items():
    fig = plt.figure(figsize=(9, 7))
    ax = fig.add_axes([0.08, 0.20, 0.88, 0.72])
    if 'paga_hub' in name:
        draw_panel_a(ax)
    elif 'pseudotime' in name:
        draw_panel_b(ax)
    elif 'stage_transition' in name:
        draw_panel_c(ax)
    else:
        draw_panel_d(ax)
    fig.text(0.08, 0.05, caption, fontsize=8, va='top', ha='left',
             family='sans-serif', color='#111111',
             bbox=dict(boxstyle='round,pad=0.5', fc='#F7F7F7', ec='#CCCCCC', lw=0.8))
    for ext in ["png", "pdf"]:
        fig.savefig(os.path.join(FIG, f"{name}.{ext}"), dpi=300,
                    bbox_inches="tight", facecolor="white", edgecolor="none")
    fig.savefig(os.path.join(FIG_TOP, f"{name}.png"), dpi=300,
                bbox_inches="tight", facecolor="white", edgecolor="none")
    plt.close(fig)
    print(f"  saved single-panel {name}")

# ── central caption file ──
with open(os.path.join(FIG, '22k_captions.txt'), 'w', encoding='utf-8') as fh:
    fh.write("SC8 temporal-hub figure captions (V3, C0+C6+C7 malignant subset)\n")
    fh.write("=" * 72 + "\n\n")
    for name, caption in CAPTIONS.items():
        fh.write(caption + "\n\n")
    fh.write("Composite figure: 22k_sc8_hub_temporal_v3 (panels a-d).\n")
print("  saved 22k_captions.txt")
print("DONE")
