"""
figure_sc12sc8_senescence_gsea_v3.py
======================================
SC12→SC8 轨迹线全节点衰老表型 GSEA 热图 (V3)

设计:
  1. 轨迹线 = SC12→SC8 (PAGA 0.59, pseudotime 0.15-0.5 窗口, 覆盖两 cluster 主峰)
  2. 全节点 = 该窗口内的所有细胞 (n≈12377), 按 monocle3 pseudotime 分 6 bin
  3. 每 bin 用标准 GSEA (gseapy.prerank, ranked by Wilcoxon log2FC vs 其余细胞)
     对衰老基因集: SenMayo / SASP / SenClassic / SenCombined / CellAge_up / CellAge_Dn
  4. 输出 NES 热图 (bin × gene set) + 每 bin SenMayo/SASP 分数曲线

配色: NES 蓝#4B8BC0→灰#F2F2F2→红#C65F64; 衰老分数 SenMayo 红系
输出: 46a_senescence_gsea_sc12sc8_v3 (NES热图)
      46b_senescence_scores_sc12sc8_v3 (SenMayo/SASP along trajectory)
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

SEN_GMTS = {
    'SenMayo': 'fixed_SenMayo.gmt',
    'SASP': 'fixed_SASP.gmt',
    'SenClassic': 'fixed_SenClassic.gmt',
    'SenCombined': 'fixed_SenCombined.gmt',
    'CellAge_up': 'fixed_CellAge_up.gmt',
    'CellAge_Dn': 'fixed_CellAge_Dn.gmt',
}
nes_cmap = LinearSegmentedColormap.from_list('nes', ['#4B8BC0', '#F2F2F2', '#C65F64'])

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
pt = obs['monocle3_pseudotime']

# ── trajectory window: SC12→SC8 (pseudotime 0.15-0.5) ──
WIN_LO, WIN_HI = 0.15, 0.5
win = (pt >= WIN_LO) & (pt <= WIN_HI) & ~pt.isna()
print(f'Trajectory window [{WIN_LO},{WIN_HI}]: {win.sum()} cells '
      f'(SC12: {((obs["malig_subcluster"]=="SC12")&win).sum()}, '
      f'SC8: {((obs["malig_subcluster"]=="SC8")&win).sum()})')

# subset to window for ranking
ad_win = malig[win].copy()
sc.pp.normalize_total(ad_win, target_sum=1e4)
sc.pp.log1p(ad_win)

# ── 6 pseudotime bins along trajectory ──
pt_win = ad_win.obs['monocle3_pseudotime'].values
n_bins = 6
bins = np.quantile(pt_win, np.linspace(0, 1, n_bins + 1))
bin_idx = np.digitize(pt_win, bins[1:-1])
ad_win.obs['_bin'] = bin_idx

# ── per-bin GSEA (Wilcoxon vs rest of window cells) ──
print('Running GSEA per bin ...')
nes_matrix = {}
fdr_matrix = {}
for b in range(n_bins):
    m = ad_win.obs['_bin'] == b
    if m.sum() < 50:
        continue
    label = f'b{b}'
    ad_win.obs['_grp'] = np.where(m.values, label, 'rest')
    sc.tl.rank_genes_groups(ad_win, groupby='_grp', groups=[label],
                            reference='rest', method='wilcoxon', n_genes=None)
    df = sc.get.rank_genes_groups_df(ad_win, group=label)
    rnk = df[['names', 'logfoldchanges']].dropna()
    rnk = rnk[np.isfinite(rnk['logfoldchanges'])]
    for sen, gmt_file in SEN_GMTS.items():
        gmt_path = os.path.join(GMT_DIR, gmt_file)
        if not os.path.exists(gmt_path):
            continue
        try:
            pr = gp.prerank(rnk=rnk, gene_sets=gmt_path, min_size=3, max_size=500,
                            permutation_num=100, seed=42, no_plot=True, threads=4)
            res = pr.res2d
            if len(res):
                # pick the top pathway term (usually the gmt name)
                nes_matrix.setdefault(sen, {})[b] = res['NES'].iloc[0]
                fdr_matrix.setdefault(sen, {})[b] = res['FDR q-val'].iloc[0]
        except Exception as e:
            print(f'  [skip] bin{b} {sen}: {e}')
    print(f'  bin {b} done ({m.sum()} cells, pt [{pt_win[m].min():.2f},{pt_win[m].max():.2f}])')

# ── 46a: NES heatmap (gene set × bin) ──
print('Plotting 46a NES heatmap ...')
sens = list(nes_matrix.keys())
mat = np.full((len(sens), n_bins), np.nan)
for si, sen in enumerate(sens):
    for b in range(n_bins):
        if b in nes_matrix[sen]:
            mat[si, b] = nes_matrix[sen][b]

fig, ax = plt.subplots(figsize=(10, 6))
vabs = np.nanmax(np.abs(mat)) if np.isfinite(mat).any() else 1.0
norm = TwoSlopeNorm(vmin=-vabs, vcenter=0, vmax=vabs)
im = ax.imshow(mat, cmap=nes_cmap, norm=norm, aspect='auto')
ax.set_xticks(range(n_bins))
ax.set_xticklabels([f'{pt_win[bin_idx==b].min():.2f}-{pt_win[bin_idx==b].max():.2f}' for b in range(n_bins)],
                   fontsize=8, rotation=30)
ax.set_xlabel('Pseudotime along SC12→SC8 trajectory (early → late)', fontsize=10)
ax.set_yticks(range(len(sens)))
ax.set_yticklabels(sens, fontsize=9)
ax.set_title('Senescence GSEA NES along SC12→SC8 trajectory (V3)\n'
             'SC12 (senescence hub, pt≈0.34) → SC8 (quiescent); red = senescence activated',
             fontsize=11, fontweight='bold')
cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
cb.set_label('NES', fontsize=8)
ax.grid(False)
fig.tight_layout()
save_fig(fig, '46a_senescence_gsea_sc12sc8_v3')

# ── 46b: SenMayo/SASP scores along trajectory ──
print('Plotting 46b scores along trajectory ...')
fig, ax = plt.subplots(figsize=(10, 5.5))
for col, color in [('SenMayo_score', '#E25F60'), ('SASP_score', '#C65F64'),
                   ('Senescence_Classic_score', '#9B7595')]:
    if col in ad_win.obs.columns:
        means = [ad_win.obs.loc[ad_win.obs['_bin'] == b, col].mean() for b in range(n_bins)]
        xs = [(bins[b] + bins[b+1]) / 2 for b in range(n_bins)]
        ax.plot(xs, means, marker='o', ms=5, lw=2, color=color, label=col)
ax.set_xlabel('Pseudotime along SC12→SC8 trajectory', fontsize=10)
ax.set_ylabel('Senescence score (mean)', fontsize=10)
ax.set_title('Senescence scores along SC12→SC8 trajectory (V3)\n'
             'SC12 high (SenMayo/SASP) → SC8 lower (quiescent)', fontsize=11, fontweight='bold')
ax.legend(fontsize=8, frameon=False)
ax.spines[['top', 'right']].set_visible(False)
fig.tight_layout()
save_fig(fig, '46b_senescence_scores_sc12sc8_v3')

print("\nDONE")
