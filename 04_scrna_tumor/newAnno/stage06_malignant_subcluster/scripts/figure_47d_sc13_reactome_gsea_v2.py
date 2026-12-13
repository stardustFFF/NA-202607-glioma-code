"""
figure_47d_sc13_reactome_gsea.py
=================================
47d: SC13 × Reactome_Cellular_Senescence 单基因集 GSEA 富集图 — v2 重跑版

与 v1 (figure_47d_sc13_reactome_gsea.py) 唯一区别: 删除在已 log1p 的 h5ad 上
再次 normalize_total+log1p 的二次变换 (v2 直接用 h5ad 存储的 log1p 表达量做
wilcoxon 全基因排名, 与 run_gsea_standard_v4.py 一致)。其余管线不变:
prerank, 1000 置换, seed 42。结论不变: 仍不显著 (n.s.)。

输出: figures/enrichment_v2/47d_sc13_reactome_gsea.{png,pdf} + stage06 副本
"""
import scanpy as sc
import gseapy as gp
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.gridspec import GridSpec
import os
import warnings
warnings.filterwarnings("ignore")

PROJECT = r"D:\wisp-sci\ScMice\newAnno"
exec(open(os.path.join(PROJECT, "analysis", "scripts", "unified_palette.py"),
          encoding="utf-8").read())

H5AD = os.path.join(PROJECT, "stage01_qc_integration", "outputs", "rds", "malignant_subset_v3.h5ad")
GMT = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "enrichment", "custom_gmt",
                   "mouse_MSigDB2024_REACTOME_CELLULAR_SENESCENCE.gmt")
FIG = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "figures", "enrichment_v2")
FIG_TOP = os.path.join(PROJECT, "figures", "enrichment_v2")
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

# ── project colors ──
RED_POS = '#C65F64'      # positive enrichment (activated)
BLUE_NEG = '#4B8BC0'     # negative enrichment
LE_RED = '#C0392B'       # leading-edge hits
HIT_LIGHT = '#E8B4B8'    # non-leading-edge hits
SC13_GREEN = '#27AE60'   # SC13 identity (terminal role)

# ── data ──
print('Loading ...')
malig = sc.read_h5ad(H5AD)
# v2: h5ad 已 log1p, 不再二次 normalize_total+log1p (v1 的问题)

print('SC13 vs rest, Reactome Cellular Senescence, 1000 permutations ...')
sc.tl.rank_genes_groups(malig, groupby='malig_subcluster', groups=['SC13'],
                        reference='rest', method='wilcoxon', n_genes=None)
df = sc.get.rank_genes_groups_df(malig, group='SC13')
rnk = df[['names', 'logfoldchanges']].dropna()
rnk = rnk[np.isfinite(rnk['logfoldchanges'])]

pr = gp.prerank(rnk=rnk, gene_sets=GMT, min_size=3, max_size=500,
                permutation_num=1000, seed=42, no_plot=True, threads=8)
res = pr.res2d.iloc[0]
term = res['Term']
r = pr.results[term]

RUN = np.asarray(r['RES'], dtype=float)            # running ES across ranked genes
HITS = np.asarray(r['hits'], dtype=int)            # rank positions of matched genes
es, nes, pval, fdr = float(res['ES']), float(res['NES']), float(res['NOM p-val']), float(res['FDR q-val'])
lead_genes = [g for g in str(res['Lead_genes']).split(';') if g]
n_matched = int(res['Tag %'].split('/')[1]) if isinstance(res['Tag %'], str) else len(HITS)
tag_frac = float(res['Tag %'].split('/')[0]) / n_matched if isinstance(res['Tag %'], str) else np.nan
gene_frac = float(str(res['Gene %']).rstrip('%')) / 100.0 if isinstance(res['Gene %'], str) else np.nan

# gene set total size (from gmt file)
n_gmt = sum(1 for _ in open(GMT, encoding='utf-8').read().strip().split('\t')[2:])

# peak & leading edge (hits at/under the running-score peak for positive ES)
peak_i = int(np.argmax(RUN)) if es > 0 else int(np.argmin(RUN))
LE = HITS[HITS <= peak_i] if es > 0 else HITS[HITS >= peak_i]
print(f'  {term}: ES={es:+.4f}  NES={nes:+.4f}  NOM p={pval:.4f}  FDR q={fdr:.4f}')
print(f'  gene set {n_gmt} genes, matched {n_matched}, leading edge {len(LE)} '
      f'({len(LE)/n_matched*100:.0f}%), peak rank {peak_i}/{len(RUN)}')

# ── figure: 3 GSEA panels + stats box ──
fig = plt.figure(figsize=(12.5, 8.2))
gs = GridSpec(3, 2, width_ratios=[3.4, 1.6], height_ratios=[3.2, 0.9, 0.9],
              left=0.09, right=0.985, top=0.88, bottom=0.10, hspace=0.38, wspace=0.06)
ax1 = fig.add_subplot(gs[0, 0])   # running score
ax2 = fig.add_subplot(gs[1, 0], sharex=ax1)  # barcode
ax3 = fig.add_subplot(gs[2, 0], sharex=ax1)  # metric strip
ax4 = fig.add_subplot(gs[:, 1])   # stats box

x = np.arange(len(RUN))

# ── panel 1: running enrichment score ──
ax1.plot(x, RUN, color='#7F7F7F', lw=0.9)
ax1.fill_between(x, 0, RUN, where=RUN >= 0, color=RED_POS, alpha=0.55, label='positive (activated)')
ax1.fill_between(x, 0, RUN, where=RUN < 0, color=BLUE_NEG, alpha=0.55, label='negative (repressed)')
ax1.axhline(0, color='#555555', lw=0.7)
ax1.axvline(peak_i, color=LE_RED, ls='--', lw=1.1)
ax1.annotate(f'peak ES = {es:+.3f}\nrank {peak_i:,}',
             xy=(peak_i, es), xytext=(peak_i + len(RUN) * 0.13, 0.01),
             fontsize=9, color=LE_RED, fontweight='bold',
             bbox=dict(boxstyle='round,pad=0.3', fc='white', ec=LE_RED, lw=0.8, alpha=0.9),
             arrowprops=dict(arrowstyle='->', color=LE_RED, lw=1.0))
ax1.set_ylabel('Running enrichment score', fontsize=10)
ax1.set_title('SC13 vs rest · Reactome Cellular Senescence (M27188)\n'
              f'running score (ES {es:+.3f} · NES {nes:+.2f} · NOM p = {pval:.3f} · FDR q = {fdr:.3f})',
              fontsize=11, fontweight='bold', loc='left')
ax1.legend(fontsize=8, frameon=False, loc='lower right')
ax1.spines[['top', 'right']].set_visible(False)
ax1.tick_params(labelbottom=False)

# ── panel 2: hit barcode (leading edge dark red) ──
le_mask = np.isin(HITS, LE)
ax2.vlines(HITS[~le_mask], 0, 1, color=HIT_LIGHT, lw=0.6)
ax2.vlines(HITS[le_mask], 0, 1, color=LE_RED, lw=1.0)
ax2.axvline(peak_i, color=LE_RED, ls='--', lw=1.1)
ax2.set_ylim(0, 1)
ax2.set_yticks([])
ax2.set_ylabel('Hits', fontsize=10)
ax2.tick_params(labelbottom=False)
ax2.spines[['top', 'left', 'right']].set_visible(False)

# ── panel 3: ranked metric strip (log2FC, blue→red, 99th-pct contrast) ──
metric = rnk['logfoldchanges'].values.astype(float)
vabs = float(np.nanpercentile(np.abs(metric), 99))
mnorm = TwoSlopeNorm(vmin=-vabs, vcenter=0, vmax=vabs)
mcmap = LinearSegmentedColormap.from_list('metric', ['#2E6F9E', '#FFFFFF', '#B03A46'])
im3 = ax3.imshow(metric[np.newaxis, :], aspect='auto', cmap=mcmap, norm=mnorm,
                 extent=[0, len(metric), 0, 1])
ax3.axvline(peak_i, color=LE_RED, ls='--', lw=1.1)
ax3.set_yticks([])
ax3.set_ylabel('log$_2$FC', fontsize=10)
ax3.set_xlabel('Ranked genes (n = {:,}, SC13 vs rest)'.format(len(metric)), fontsize=9)
ax3.spines[['top', 'left', 'right']].set_visible(False)
# colorbar in the whitespace right of the strip
pos = ax3.get_position()
cax = fig.add_axes([pos.x1 + 0.012, pos.y0, 0.008, pos.height])
cb = fig.colorbar(im3, cax=cax)
cb.set_label('log$_2$FC', fontsize=8)
cb.ax.tick_params(labelsize=7, length=2)
cb.outline.set_visible(False)

# ── stats box ──
ax4.axis('off')
n_sig = fdr < 0.05
badge_color = LE_RED if n_sig else '#7F8C8D'
badge_txt = 'SIGNIFICANT' if n_sig else 'NOT SIGNIFICANT (n.s.)'
ax4.text(0.03, 0.97, 'GSEA summary', transform=ax4.transAxes, fontsize=11,
         fontweight='bold', va='top', color='#333333')
rows = [
    ('Gene set', 'Reactome Cellular\nSenescence (M27188)'),
    ('Gene set size', f'{n_gmt:,} genes'),
    ('Matched', f'{n_matched:,} genes'),
    ('Enrichment score (ES)', f'{es:+.3f}'),
    ('Normalized ES (NES)', f'{nes:+.2f}'),
    ('Nominal p-value', f'{pval:.3f}'),
    ('FDR q-value', f'{fdr:.3f}'),
    ('Leading edge', f'{len(LE)}/{n_matched} ({len(LE)/n_matched*100:.0f}%)'),
    ('Leading genes', ', '.join(lead_genes[:6]) + (' …' if len(lead_genes) > 6 else '')),
]
yy = 0.88
for k, v in rows:
    ax4.text(0.03, yy, k, transform=ax4.transAxes, fontsize=9, va='top',
             color='#555555', fontweight='bold')
    ax4.text(0.62, yy, v, transform=ax4.transAxes, fontsize=9, va='top',
             color='#222222')
    yy -= 0.095
# significance badge
ax4.text(0.03, 0.135, badge_txt, transform=ax4.transAxes, fontsize=12,
         fontweight='bold', color=badge_color,
         bbox=dict(boxstyle='round,pad=0.55', fc='#F4F6F7', ec=badge_color, lw=2.0))
ax4.text(0.03, 0.045, '1000 permutations · seed 42\nSC13 n=1,425 vs rest n=51,840',
         transform=ax4.transAxes, fontsize=8, va='top', color='#888888')

# figure title
fig.suptitle('SC13 · Reactome Cellular Senescence — single-set GSEA (SC13 vs rest · v2 rerun)',
             fontsize=13, fontweight='bold', y=0.97)
fig.text(0.09, 0.925,
         'SC13 是 45e 网络 terminal 节点 (复发期)。该基因集在 SC13 中仅有弱上调趋势，'
         f'FDR q = {fdr:.3f} 未达显著 → SC13 不携带完整 Reactome 衰老程序（与其分泌型/标志基因型特征一致）\n'
         'v2: 全基因组 wilcoxon 排名 (无二次归一化) · 1000 置换 · seed 42',
         fontsize=9, color='#555555', style='italic')

fig.savefig(os.path.join(FIG, '47d_sc13_reactome_gsea.png'), dpi=300,
            bbox_inches='tight', facecolor='white', edgecolor='none')
fig.savefig(os.path.join(FIG, '47d_sc13_reactome_gsea.pdf'), dpi=300,
            bbox_inches='tight', facecolor='white', edgecolor='none')
fig.savefig(os.path.join(FIG_TOP, '47d_sc13_reactome_gsea.png'), dpi=300,
            bbox_inches='tight', facecolor='white', edgecolor='none')
plt.close(fig)
print('\nDONE — 47d_sc13_reactome_gsea.png/pdf saved')
