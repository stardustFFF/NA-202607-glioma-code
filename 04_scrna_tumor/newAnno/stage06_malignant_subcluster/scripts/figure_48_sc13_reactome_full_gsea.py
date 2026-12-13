"""
figure_48_sc13_reactome_full_gsea.py
=====================================
48: SC13 全 Reactome 通路 GSEA 分析（完整版，鼠源库）

1. 将 Enrichr Reactome_2022.gmt (人源, 1816 组) 经大小写不敏感匹配转换为
   小鼠符号库 (与 mouse_MSigDB2024_* 转换方式一致), 保留 >=5 基因的组
2. SC13 vs rest (Wilcoxon logfoldchange 排序, 全基因) 对完整 Reactome 库
   跑 gseapy.prerank, 1000 置换, seed=42, threads=8 (与 47 系列一致)
3. 输出:
   - 完整结果表  stage06/outputs/enrichment/GSEA_Reactome/SC13_full_GSEA_Reactome_mouse.csv
   - 顶部通路图  48a: 显著上调/下调通路 dotplot (NES 颜色, FDR 星星, 基因数大小)
                 48b: 全库 NES vs -log10(FDR) 火山图 (标注 FDR<0.05)
   - 衰老通路在完整 Reactome 背景中的位置标注
"""
import scanpy as sc
import gseapy as gp
import pandas as pd
import numpy as np
import re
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
GMT_HUMAN = os.path.join(PROJECT, "stage03_enrichment", "outputs", "_gmt_cache", "Reactome_2022.gmt")
GMT_MOUSE = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "enrichment",
                         "custom_gmt", "mouse_Reactome_2022.gmt")
OUT_ENR = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "enrichment", "GSEA_Reactome")
FIG = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "figures")
FIG_TOP = os.path.join(PROJECT, "figures")
os.makedirs(OUT_ENR, exist_ok=True); os.makedirs(FIG, exist_ok=True); os.makedirs(FIG_TOP, exist_ok=True)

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

RED_POS = '#C65F64'; BLUE_NEG = '#4B8BC0'; GREY = '#7F7F7F'
SEN_TERMS = ['CELLULAR_SENESCENCE', 'DNA_DAMAGE_TELOMERE', 'ONCOGENE_INDUCED_SENESCENCE']

# ── 1. build mouse Reactome library ──
if not os.path.exists(GMT_MOUSE):
    print('Building mouse Reactome library ...')
    malig0 = sc.read_h5ad(H5AD)
    var_lower = {g.lower(): g for g in malig0.var_names}
    lines = open(GMT_HUMAN, encoding='utf-8').read().strip().split('\n')
    out_lines = []
    for ln in lines:
        parts = ln.split('\t')
        name, desc, genes = parts[0], parts[1], parts[2:]
        mg = []
        for g in genes:
            gl = g.strip().lower()
            if gl in var_lower:
                mg.append(var_lower[gl])
            else:
                cand = re.sub(r'[^a-z0-9]', '', gl)
                if cand in var_lower:
                    mg.append(var_lower[cand])
        mg = list(dict.fromkeys(mg))
        if len(mg) >= 5:
            out_lines.append('\t'.join([name, desc] + mg))
    open(GMT_MOUSE, 'w', encoding='utf-8').write('\n'.join(out_lines))
    print(f'  mouse Reactome: {len(out_lines)}/{len(lines)} sets kept')
else:
    print('mouse Reactome library exists:', GMT_MOUSE)

# ── 2. SC13 vs rest ranking ──
print('Loading ...')
malig = sc.read_h5ad(H5AD)
sc.pp.normalize_total(malig, target_sum=1e4)
sc.pp.log1p(malig)
sc.tl.rank_genes_groups(malig, groupby='malig_subcluster', groups=['SC13'],
                        reference='rest', method='wilcoxon', n_genes=None)
df = sc.get.rank_genes_groups_df(malig, group='SC13')
rnk = df[['names', 'logfoldchanges']].dropna()
rnk = rnk[np.isfinite(rnk['logfoldchanges'])]
print(f'  ranked {len(rnk)} genes')

# ── 3. full Reactome prerank ──
print('Running full Reactome GSEA (SC13 vs rest, 1000 perm) ...')
pr = gp.prerank(rnk=rnk, gene_sets=GMT_MOUSE, min_size=5, max_size=500,
                permutation_num=1000, seed=42, no_plot=True, threads=8)
res = pr.res2d.copy()
res.to_csv(os.path.join(OUT_ENR, 'SC13_full_GSEA_Reactome_mouse.csv'), index=False)
print(f'  {len(res)} Reactome pathways tested')
n_sig = (res['FDR q-val'] < 0.05).sum()
n_trend = ((res['FDR q-val'] < 0.25)).sum()
print(f'  FDR<0.05: {n_sig}, FDR<0.25: {n_trend}')

# clean term names (strip trailing R-HSA-xxxx)
def clean_term(t):
    return re.sub(r'\s*R-HSA-\d+\s*$', '', t).strip()
res['Term_clean'] = res['Term'].apply(clean_term)

# ── 4. figures ──
def save_fig(fig, name):
    for ext in ["png", "pdf"]:
        fig.savefig(os.path.join(FIG, f"{name}.{ext}"), dpi=300,
                    bbox_inches="tight", facecolor="white", edgecolor="none")
    fig.savefig(os.path.join(FIG_TOP, f"{name}.png"), dpi=300,
                bbox_inches="tight", facecolor="white", edgecolor="none")
    plt.close(fig)
    print(f"  saved {name}")

# ══ 48a: top up / down dotplot ══
print('Plotting 48a ...')
up = res[res['NES'] > 0].sort_values('NES', ascending=False).head(12)
down = res[res['NES'] < 0].sort_values('NES').head(12)
top = pd.concat([up, down])
top['dir'] = np.where(top['NES'] > 0, 'up', 'down')

fig, ax = plt.subplots(figsize=(11.5, 9.5))
y = np.arange(len(top))[::-1]
# colorbar NES
vabs = float(np.nanpercentile(np.abs(top['NES']), 100))
norm = TwoSlopeNorm(vmin=-vabs, vcenter=0, vmax=vabs)
cmap = LinearSegmentedColormap.from_list('nes', [BLUE_NEG, '#F2F2F2', RED_POS])
sizes = 40 + 130 * (top['Lead_genes'].astype(str).str.split(';').str.len() / top['Lead_genes'].astype(str).str.split(';').str.len().max())
scat = ax.scatter(top['NES'], y, s=sizes, c=top['NES'], cmap=cmap, norm=norm,
                  edgecolors='#333333', linewidths=0.6, zorder=3)
ax.axvline(0, color='#999999', lw=0.8, ls='--')
# y-tick labels embed NES + FDR stars/trend (no separate text to avoid overlap)
y_labels = []
for _, r in top.iterrows():
    fdr = r['FDR q-val']
    stars = '***' if fdr < 0.001 else '**' if fdr < 0.01 else '*' if fdr < 0.05 else ''
    trend = ' †' if (fdr < 0.25 and fdr >= 0.05) else ''
    arrow = '↑' if r['NES'] > 0 else '↓'
    y_labels.append(f"{arrow} {r['Term_clean'][:70]:<70} {r['NES']:+.2f}{stars}{trend}")
ax.set_yticks(y)
ax.set_yticklabels(y_labels, fontsize=8)
ax.set_xlabel('Normalized Enrichment Score (NES)', fontsize=10)
ax.set_title('SC13 · Complete Reactome pathway GSEA (vs rest)\n'
             'top 12 up / down · † FDR<0.25 (trend) · no pathway reached FDR<0.05 · dot size = leading-edge genes',
             fontsize=11, fontweight='bold')
cb = fig.colorbar(scat, ax=ax, fraction=0.035, pad=0.02)
cb.set_label('NES', fontsize=9)
cb.ax.tick_params(length=2)
# dot-size legend (leading-edge genes) — same formula as scatter
le_counts = top['Lead_genes'].astype(str).str.split(';').str.len()
le_max = le_counts.max()
for cnt, lab in [(10, '10'), (30, '30'), (le_max, f'{le_max}')]:
    s = 40 + 130 * (cnt / le_max)
    ax.scatter([], [], s=s, c='#BBBBBB', edgecolors='#333333', linewidths=0.6,
               label=f'leading edge ≈ {lab}')
ax.legend(loc='lower right', fontsize=7.5, frameon=False, title='dot size', title_fontsize=8)
ax.spines[['top', 'right']].set_visible(False)
ax.grid(axis='x', color='#EEEEEE', lw=0.6)
fig.tight_layout()
save_fig(fig, '48a_sc13_reactome_full_gsea_top')

# ══ 48b: volcano NES vs -log10 FDR, highlight senescence sets ══
print('Plotting 48b ...')
fdr_v = res['FDR q-val'].replace(0, np.nan).fillna(1e-4)
fig, ax = plt.subplots(figsize=(11, 7.5))
ax.scatter(res['NES'], -np.log10(fdr_v), s=26, c='#BBBBBB', alpha=0.7,
           edgecolors='none', label='Reactome pathway', zorder=2)
# significant
sig = res[res['FDR q-val'] < 0.05]
if len(sig):
    ax.scatter(sig['NES'], -np.log10(sig['FDR q-val'].replace(0, 1e-4)), s=34,
               c=np.where(sig['NES'] > 0, RED_POS, BLUE_NEG), alpha=0.95,
               edgecolors='#333333', linewidths=0.5, label='FDR < 0.05', zorder=3)
# senescence sets (fuzzy match on SENESCEN)
sen = res[res['Term'].str.upper().str.contains('SENESCEN', na=False)]
print('  senescence Reactome sets found:')
for _, r in sen.iterrows():
    print(f"    {r['Term_clean']}: NES={r['NES']:+.2f} FDR={r['FDR q-val']:.3f}")
if len(sen):
    sen_fdr = sen['FDR q-val'].replace(0, 1e-4)
    ax.scatter(sen['NES'], -np.log10(sen_fdr), s=90,
               facecolors='none', edgecolors='#27AE60', linewidths=2.0,
               label='Senescence pathway', zorder=4)
    # staggered labels to avoid overlap (all senescence sets sit at FDR=1 -> y≈0)
    sen_sorted = sen.sort_values('NES')
    for k, (_, r) in enumerate(sen_sorted.iterrows()):
        fdr_v = r['FDR q-val'] if r['FDR q-val'] > 0 else 1e-4
        x0, y0 = r['NES'], -np.log10(fdr_v)
        yoff = 0.18 + 0.34 * k          # stagger upward
        xoff = 0.0 if k % 2 == 0 else 0.45
        ax.annotate(r['Term_clean'][:56].replace(' ', '\n'),
                    xy=(x0, y0), xytext=(x0 + xoff, y0 + yoff),
                    fontsize=6.5, ha='center', color='#1E8449',
                    arrowprops=dict(arrowstyle='-', color='#27AE60', lw=0.7))
        ax.set_xlim(ax.get_xlim()[0] - 0.1, ax.get_xlim()[1] + 0.8)
        ax.set_ylim(ax.get_ylim()[0], max(ax.get_ylim()[1], y0 + yoff + 0.35))
ax.axhline(-np.log10(0.05), color='#C0392B', ls='--', lw=0.9)
ax.text(ax.get_xlim()[1] * 0.97, -np.log10(0.05) + 0.12, 'FDR = 0.05', fontsize=8,
        ha='right', color='#C0392B')
ax.axvline(0, color='#999999', lw=0.8, ls='--')
ax.set_xlabel('NES (SC13 vs rest)', fontsize=10)
ax.set_ylabel('-log$_{10}$(FDR q-value)', fontsize=10)
ax.set_title('SC13 · full Reactome GSEA landscape (n = %d pathways, 1000 perm)\n'
             'green ring = senescence-related pathways (all FDR = 1.000, n.s.) · no pathway passed FDR<0.05' % len(res),
             fontsize=11, fontweight='bold')
ax.legend(fontsize=8, frameon=False, loc='upper left')
ax.spines[['top', 'right']].set_visible(False)
fig.tight_layout()
save_fig(fig, '48b_sc13_reactome_full_gsea_volcano')

# ── summary table ──
pd.DataFrame({
    'n_pathways_tested': [len(res)],
    'n_FDR_0.05': [int(n_sig)],
    'n_FDR_0.25': [int(n_trend)],
    'top_up': [up['Term_clean'].iloc[0] if len(up) else ''],
    'top_down': [down['Term_clean'].iloc[0] if len(down) else ''],
    'Cellular_senescence_NES': [sen.loc[sen['Term'].str.upper().str.contains('CELLULAR_SENESCENCE', na=False), 'NES'].iloc[0] if (sen['Term'].str.upper().str.contains('CELLULAR_SENESCENCE')).any() else np.nan],
    'Cellular_senescence_FDR': [sen.loc[sen['Term'].str.upper().str.contains('CELLULAR_SENESCENCE', na=False), 'FDR q-val'].iloc[0] if (sen['Term'].str.upper().str.contains('CELLULAR_SENESCENCE')).any() else np.nan],
}).to_csv(os.path.join(OUT_ENR, 'SC13_full_GSEA_Reactome_summary.csv'), index=False)
print('\nDONE')
