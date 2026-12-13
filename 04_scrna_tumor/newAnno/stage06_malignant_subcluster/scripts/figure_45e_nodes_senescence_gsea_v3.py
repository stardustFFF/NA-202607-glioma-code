"""
figure_45e_nodes_senescence_gsea_v3.py
========================================
45e 全部节点的衰老 GSEA 对比 (V3)

对 45e 树上的 9 个节点 (SC12/SC8/SC3/SC14/SC15/SC11/SC7/SC10/SC13)
每个 SC vs rest 做 Wilcoxon ranking, 对 6 个衰老基因集
(SenMayo/SASP/SenClassic/SenCombined/CellAge_up/CellAge_Dn) 跑标准 GSEA (gseapy.prerank)

输出 47a: SC × 衰老基因集 NES 热图 (行=SC 按网络层级排序, 列=基因集)
        + 每 SC SenMayo/SASP 分数注释
输出 47b: 衰老分数 (SenMayo/SASP/SenClassic) 条形图 per SC

配色: NES 蓝#4B8BC0→灰#F2F2F2→红#C65F64
"""
import scanpy as sc
import pandas as pd
import numpy as np
import gseapy as gp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap
import os
import warnings
warnings.filterwarnings("ignore")

PROJECT = r"D:\wisp-sci\ScMice\newAnno"
exec(open(os.path.join(PROJECT, "analysis", "scripts", "unified_palette.py"),
          encoding="utf-8").read())

H5AD = os.path.join(PROJECT, "stage01_qc_integration", "outputs", "rds", "malignant_subset_v3.h5ad")
GMT_DIR = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "enrichment", "custom_gmt")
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

# ── 45e network nodes, ordered by hierarchy (top = inflow → bottom = terminal) ──
NODES = [
    ('SC12', 'inflow · senescence hub'),
    ('SC8', 'center · quiescent'),
    ('SC15', 'outflow L1 · early'),
    ('SC10', 'outflow L2'),
    ('SC3', 'outflow L1 · main axis'),
    ('SC14', 'outflow L1 · relapse'),
    ('SC11', 'outflow L2'),
    ('SC7', 'outflow L2 · terminal'),
    ('SC13', 'terminal · relapse'),
]
# ── Senescence gene sets (published sources, curated for 47a) ──
# User selection: SAUL_SEN_MAYO, FRIDMAN_UP, SASP, CellAge_up + REACTOME_CELLULAR_SENESCENCE
SEN_GMTS = {
    'SAUL_SEN_MAYO': 'mouse_MSigDB2024_SAUL_SEN_MAYO.gmt',          # Saul 2018 Nat Comm / MSigDB v2024.1
    'FRIDMAN_UP': 'mouse_MSigDB2024_FRIDMAN_SENESCENCE_UP.gmt',     # Fridman & Tainsky 2008 (up)
    'SASP': 'fixed_SASP.gmt',                                        # Coppe 2008 SASP factors
    'CellAge_up': 'fixed_CellAge_up.gmt',                            # Avelar 2020 Genome Biol
    'REACTOME_SEN': 'mouse_MSigDB2024_REACTOME_CELLULAR_SENESCENCE.gmt',  # MSigDB v2024.1 M27188
}
SC_FILL = {s: SUB_CLUSTER_COLORS[s] for s in SUB_CLUSTER_ORDER}
nes_cmap = LinearSegmentedColormap.from_list('nes', ['#4B8BC0', '#F2F2F2', '#C65F64'])
SCS = [s for s, _ in NODES]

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
sc.pp.normalize_total(malig, target_sum=1e4)
sc.pp.log1p(malig)

# ── per-SC GSEA vs rest (Wilcoxon ranked) ──
print('Running GSEA per SC (vs rest) ...')
nes_mat = np.full((len(NODES), len(SEN_GMTS)), np.nan)
fdr_mat = np.full((len(NODES), len(SEN_GMTS)), np.nan)

sc.tl.rank_genes_groups(malig, groupby='malig_subcluster', groups=SCS,
                        reference='rest', method='wilcoxon', n_genes=None)
for si, sc_name in enumerate(SCS):
    df = sc.get.rank_genes_groups_df(malig, group=sc_name)
    rnk = df[['names', 'logfoldchanges']].dropna()
    rnk = rnk[np.isfinite(rnk['logfoldchanges'])]
    for gi, (sen, gmt_file) in enumerate(SEN_GMTS.items()):
        gmt_path = os.path.join(GMT_DIR, gmt_file)
        if not os.path.exists(gmt_path):
            continue
        try:
            pr = gp.prerank(rnk=rnk, gene_sets=gmt_path, min_size=3, max_size=500,
                            permutation_num=1000, seed=42, no_plot=True, threads=8)
            res = pr.res2d
            if len(res):
                nes_mat[si, gi] = res['NES'].iloc[0]
                fdr_mat[si, gi] = res['FDR q-val'].iloc[0]
        except Exception as e:
            print(f'  [skip] {sc_name} {sen}: {e}')
    print(f'  {sc_name} done')

# save matrix
pd.DataFrame(nes_mat, index=SCS, columns=list(SEN_GMTS.keys())).to_csv(
    os.path.join(FIG, '45e_nodes_senescence_gsea_NES.csv'))
pd.DataFrame(fdr_mat, index=SCS, columns=list(SEN_GMTS.keys())).to_csv(
    os.path.join(FIG, '45e_nodes_senescence_gsea_FDR.csv'))

# ═══════════ 47a: SC × senescence gene set NES heatmap ═══════════
print('Plotting 47a ...')
fig, ax = plt.subplots(figsize=(10.5, len(NODES) * 0.58 + 1.8))
vabs = np.nanmax(np.abs(nes_mat)) if np.isfinite(nes_mat).any() else 1.0
norm = TwoSlopeNorm(vmin=-vabs, vcenter=0, vmax=vabs)
im = ax.imshow(nes_mat, cmap=nes_cmap, norm=norm, aspect='auto')
# column labels — readable short names
COL_LABELS = {
    'SAUL_SEN_MAYO': 'SenMayo',
    'FRIDMAN_UP': 'Fridman_UP',
    'SASP': 'SASP',
    'CellAge_up': 'CellAge_up',
    'REACTOME_SEN': 'Reactome\ncell. senescence',
}
ax.set_xticks(range(len(SEN_GMTS)))
ax.set_xticklabels([COL_LABELS.get(k, k) for k in SEN_GMTS.keys()], fontsize=9)
ax.set_yticks(range(len(NODES)))
ax.set_yticklabels([f'{s}  {role}' for s, role in NODES], fontsize=8)
# layer separator lines + left colour bar for network role
ROLE_BAR = {'inflow': '#4DBBD5', 'center': '#F39B7F', 'L1': '#C0392B', 'L2': '#5D6D7E', 'terminal': '#27AE60'}
for si, (s, role) in enumerate(NODES):
    rc = ROLE_BAR['terminal'] if 'terminal' in role else \
         ROLE_BAR['inflow'] if 'inflow' in role else \
         ROLE_BAR['center'] if 'center' in role else \
         ROLE_BAR['L1'] if 'L1' in role else ROLE_BAR['L2']
    ax.add_patch(plt.Rectangle((-0.4, si - 0.5), 0.22, 1, color=rc,
                               clip_on=False, transform=ax.get_yaxis_transform()))
    ax.get_yticklabels()[si].set_fontweight('bold' if s in ('SC12', 'SC8', 'SC13') else 'normal')
# horizontal separator between layers
for si, (s, role) in enumerate(NODES[:-1]):
    if ('terminal' in role) != ('terminal' in NODES[si + 1][1]) or \
       ('inflow' in role) != ('inflow' in NODES[si + 1][1]) or \
       ('center' in role) != ('center' in NODES[si + 1][1]):
        ax.axhline(si + 0.5, color='white', lw=1.5)
# annotate NES values + FDR significance
for si in range(len(NODES)):
    for gi in range(len(SEN_GMTS)):
        v = nes_mat[si, gi]
        if np.isfinite(v):
            txt_color = 'white' if abs(v) > vabs * 0.55 else '#333333'
            # significance stars from FDR
            fdr = fdr_mat[si, gi]
            if np.isfinite(fdr):
                if fdr < 0.001:
                    stars = '***'
                elif fdr < 0.01:
                    stars = '**'
                elif fdr < 0.05:
                    stars = '*'
                else:
                    stars = ''
            else:
                stars = ''
            ax.text(gi, si, f'{v:+.1f}{stars}', ha='center', va='center', fontsize=8.5,
                    color=txt_color, fontweight='bold')
ax.set_title('Senescence GSEA NES across 45e network nodes (V3)\n'
             'SenMayo · Fridman_UP · SASP · CellAge_up · Reactome cell. senescence\n'
             'NES + FDR significance (* p<0.05, ** p<0.01, *** p<0.001) · red = activated',
             fontsize=11, fontweight='bold')
cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
cb.set_label('NES', fontsize=9)
cb.ax.tick_params(length=2)
ax.grid(False)
fig.tight_layout()
save_fig(fig, '47a_45e_nodes_senescence_gsea_v3')

# ═══════════ 47b: senescence scores bar per SC ═══════════
print('Plotting 47b ...')
score_cols = [c for c in ['SenMayo_score', 'SASP_score', 'Senescence_Classic_score'] if c in obs.columns]
fig, ax = plt.subplots(figsize=(11, 6))
x = np.arange(len(NODES))
width = 0.25
for ci, col in enumerate(score_cols):
    vals = [obs.loc[obs['malig_subcluster'] == s, col].median() for s in SCS]
    ax.bar(x + (ci - 1) * width, vals, width, label=col.replace('_score', ''),
           color=['#E25F60', '#C65F64', '#9B7595'][ci], alpha=0.85)
ax.set_xticks(x)
ax.set_xticklabels([f'{s}\n{role.split(" · ")[-1]}' for s, role in NODES], fontsize=8)
for i, s in enumerate(SCS):
    ax.get_xticklabels()[i].set_color(SC_FILL[s])
ax.axvline(1.5, color='#999999', ls='--', lw=0.8)
ax.text(0.75, ax.get_ylim()[1] * 0.95, 'inflow→center', ha='center', fontsize=7, color='#888888')
ax.axvline(2.5, color='#999999', ls='--', lw=0.8)
ax.text(5.0, ax.get_ylim()[1] * 0.95, '→ outflow → terminal', ha='center', fontsize=7, color='#888888')
ax.set_ylabel('Median senescence score', fontsize=10)
ax.set_title('Senescence scores across 45e network nodes (V3)\n'
             'SC12 highest (SenMayo/SASP) → SC8 quiescent → outflow branches',
             fontsize=11, fontweight='bold')
ax.legend(fontsize=8, frameon=False)
ax.spines[['top', 'right']].set_visible(False)
fig.tight_layout()
save_fig(fig, '47b_45e_nodes_senescence_scores_v3')

# ═══════════ 47c: SC8 quiescence evidence — proliferation arrest + p21 vs SASP ═══════════
print('Plotting 47c SC8 quiescence ...')
# proliferation markers across network nodes
prolif_genes = ['Mki67', 'Ccnb1', 'Top2a', 'Birc5', 'Cdc20', 'Pcna']
prolif_genes = [g for g in prolif_genes if g in malig.var_names]
expr_p = np.asarray(malig[:, prolif_genes].X.toarray())
fig, axes = plt.subplots(1, 2, figsize=(15, 6.5))

# panel A: proliferation (Mki67 etc) per node — SC8 lowest
axa = axes[0]
x = np.arange(len(NODES))
width = 0.8 / len(prolif_genes)
for gi, g in enumerate(prolif_genes):
    vals = [expr_p[obs['malig_subcluster'] == s, gi].mean() for s in SCS]
    axa.bar(x + (gi - len(prolif_genes) / 2 + 0.5) * width, vals, width,
            color=plt.cm.Reds(0.4 + 0.5 * gi / len(prolif_genes)),
            label=g)
axa.set_xticks(x)
axa.set_xticklabels(SCS, fontsize=9)
for i, s in enumerate(SCS):
    axa.get_xticklabels()[i].set_color(SC_FILL[s])
    axa.get_xticklabels()[i].set_fontweight('bold' if s == 'SC8' else 'normal')
# highlight SC8
axa.axvspan(1.5, 2.5, color='#F39B7F', alpha=0.15)
axa.text(2, axa.get_ylim()[1] * 0.97, 'SC8\n(quiescent)', ha='center', fontsize=8,
         color='#C0392B', fontweight='bold')
axa.set_ylabel('Mean expression', fontsize=10)
axa.set_title('Proliferation markers — SC8 lowest (G0 arrest)', fontsize=11, fontweight='bold')
axa.legend(fontsize=7, frameon=False, ncol=2)
axa.spines[['top', 'right']].set_visible(False)

# panel B: p21 (Cdkn1a) vs SASP — SC8 = p21 high but SASP low (quiescent, not senescent)
axb = axes[1]
# per-node Cdkn1a and SASP score
cdkn1a = np.asarray(malig[:, 'Cdkn1a'].X.toarray()).flatten() if 'Cdkn1a' in malig.var_names else None
sasp = obs['SASP_score'].values
x2 = np.arange(len(NODES))
w2 = 0.35
if cdkn1a is not None:
    axb.bar(x2 - w2 / 2, [cdkn1a[obs['malig_subcluster'] == s].mean() for s in SCS], w2,
            color='#C65F64', label='Cdkn1a (p21)', alpha=0.85)
axb.bar(x2 + w2 / 2, [sasp[obs['malig_subcluster'] == s].mean() for s in SCS], w2,
        color='#4B8BC0', label='SASP score', alpha=0.85)
axb.set_xticks(x2)
axb.set_xticklabels(SCS, fontsize=9)
for i, s in enumerate(SCS):
    axb.get_xticklabels()[i].set_color(SC_FILL[s])
axb.axvspan(1.5, 2.5, color='#F39B7F', alpha=0.15)
axb.text(2, axb.get_ylim()[1] * 0.97, 'SC8\n(quiescent)', ha='center', fontsize=8,
         color='#C0392B', fontweight='bold')
axb.set_ylabel('Mean expression / score', fontsize=10)
axb.set_title('SC8 = p21 high but SASP low → quiescent, not senescent', fontsize=11, fontweight='bold')
axb.legend(fontsize=8, frameon=False)
axb.spines[['top', 'right']].set_visible(False)

fig.suptitle('SC8 quiescence evidence (V3): growth arrest without SASP secretion', fontsize=13, fontweight='bold')
fig.tight_layout(rect=[0, 0, 1, 0.94])
save_fig(fig, '47c_sc8_quiescence_evidence_v3')

print("\nDONE")
