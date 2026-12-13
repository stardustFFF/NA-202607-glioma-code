"""
figure_outflow_enrich_v3.py
=============================
SC8 主要复发 outflow 群 (SC3/SC14/SC11/SC13) 的 enrichment + GSEA 作图

参照模板: clusterProfiler 风格 KEGG ORA dotplot
  - Y = 10 条通路, X = GeneRatio, 点大小 = Count, 颜色 = p.adjust (红蓝渐变)
  - "Cellular senescence" 红字高亮, 浅灰网格, 右侧 Count/p.adjust 双图例

输出:
  37a-d: 每 SC 的 KEGG ORA dotplot (SC3/SC14/SC11/SC13)
  38:    KEGG ORA 合并对比 (4 SC × 显著通路)
  39:    GSEA NES dotplot (KEGG + HALLMARK, 4 SC 对比)
配色: 统一规范
输出路径: PNG -> newAnno/figures + stage06; PDF -> stage06
"""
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

ENR = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "enrichment")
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

OUTFLOW_SCS = ['SC3', 'SC14', 'SC11', 'SC13']
SC_FILL = {s: SUB_CLUSTER_COLORS[s] for s in SUB_CLUSTER_ORDER}

def save_fig(fig, name):
    for ext in ["png", "pdf"]:
        fig.savefig(os.path.join(FIG, f"{name}.{ext}"), dpi=300,
                    bbox_inches="tight", facecolor="white", edgecolor="none")
    fig.savefig(os.path.join(FIG_TOP, f"{name}.png"), dpi=300,
                bbox_inches="tight", facecolor="white", edgecolor="none")
    plt.close(fig)
    print(f"  saved {name}")

# ── load ORA data ──
def load_ora(sc):
    f = os.path.join(ENR, 'KEGG', f'cluster_SC{sc}_KEGG.csv')
    df = pd.read_csv(f)
    # parse GeneRatio from Overlap "k/N"
    df['Count'] = df['Overlap'].apply(lambda x: int(x.split('/')[0]))
    df['GeneRatio'] = df['Overlap'].apply(lambda x: int(x.split('/')[0]) / int(x.split('/')[1]))
    df['p.adjust'] = df['Adjusted P-value']
    return df

ora_data = {sc: load_ora(sc) for sc in OUTFLOW_SCS}

# p.adjust gradient (user spec): red = significant (small p) -> purple -> blue = not significant
# padj_grad <- c("#E25F60", "#9B7595", "#407CB4")
from matplotlib.colors import LinearSegmentedColormap
p_cmap = LinearSegmentedColormap.from_list('padj', ['#E25F60', '#9B7595', '#407CB4'])

def draw_ora_dotplot(ax, df, title, top_n=10, highlight_sen=False):
    """clusterProfiler-style KEGG ORA dotplot on given axes."""
    # select top_n by p.adjust; force-include Cellular senescence if present
    sel = df.nsmallest(top_n, 'p.adjust').copy()
    sen = df[df['Term'].str.contains('enesc', case=False, na=False)]
    if highlight_sen and len(sen) and sen.iloc[0]['Term'] not in sel['Term'].values:
        sel = pd.concat([sel.iloc[:-1], sen.iloc[[0]]])  # swap last with senescence
    sel = sel.sort_values('p.adjust', ascending=True)
    y = np.arange(len(sel))
    # colour: p.adjust -> colormap (red significant), dynamic per-panel range
    pvals = sel['p.adjust'].values
    pmin = pvals.min() if len(pvals) else 1
    pmax = pvals.max() if len(pvals) else pmin + 1e-6
    if pmax <= pmin:
        pmax = pmin * 1.1 + 1e-9
    norm = plt.Normalize(vmin=pmin, vmax=pmax)
    colors = [p_cmap(norm(p)) for p in pvals]
    # dynamic dot size from Count
    cnt = sel['Count'].values
    cmin, cmax = cnt.min(), cnt.max()
    if cmax <= cmin:
        cmax = cmin + 1
    sizes = 40 + (cnt - cmin) / (cmax - cmin) * 160
    ax.scatter(sel['GeneRatio'].values, y, s=sizes, c=colors, alpha=0.85,
               edgecolors='#666666', linewidths=0.4, zorder=3)
    # y labels (all black, no highlight)
    labels = [r['Term'] for _, r in sel.iterrows()]
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_xlabel('GeneRatio', fontsize=10)
    ax.set_title(title, fontsize=11, fontweight='bold')
    ax.grid(True, axis='both', color='#E5E5E5', lw=0.5, zorder=0)
    ax.spines[['top', 'right']].set_visible(False)
    ax.invert_yaxis()  # most significant at top
    return sel

# ═══════════════════════════════════════════════════════════
# 37: per-SC KEGG ORA dotplots (2x2)
# ═══════════════════════════════════════════════════════════
print("37 outflow KEGG ORA dotplots ...")
fig, axes = plt.subplots(2, 2, figsize=(16, 13))
axes = axes.flatten()
sel_data = {}
for i, sc in enumerate(OUTFLOW_SCS):
    ax = axes[i]
    sel_data[sc] = draw_ora_dotplot(ax, ora_data[sc], f'{sc} KEGG Pathways\n(SC8 outflow, relapse branch)')
    # SC colour tag
    ax.text(0.02, 0.98, f'n={ora_data[sc]["Count"].sum()} marker genes',
            transform=ax.transAxes, fontsize=7, color='#999999', va='top')

# shared legend (count + p.adjust) — right side like template
for ax in axes:
    for sp in ['top', 'right']:
        ax.spines[sp].set_visible(False)
# dynamic Count legend from displayed data
all_counts = pd.concat([sel_data[sc]['Count'] for sc in OUTFLOW_SCS])
c_lo, c_mid, c_hi = (all_counts.min(), all_counts.median(), all_counts.max())
c_lo, c_mid, c_hi = int(c_lo), int(round(c_mid)), int(c_hi)
count_handles = []
for cval, csz in [(c_lo, 40), (c_mid, 40 + 80), (c_hi, 40 + 160)]:
    count_handles.append(_L2([0], [0], marker='o', ls='', ms=np.sqrt(csz / np.pi) * 1.6,
                             mfc='#888888', mec='#666666', label=str(cval)))
# p.adjust colorbar range: dynamic across all displayed terms
sel_pvals = pd.concat([sel_data[sc]['p.adjust'] for sc in OUTFLOW_SCS])
padj_hi = sel_pvals.max() if sel_pvals.max() > 0 else 1e-6
sm = plt.cm.ScalarMappable(cmap=p_cmap, norm=plt.Normalize(0, padj_hi))
sm.set_array([])
# right-side legends: Count (top) + p.adjust colorbar (bottom), template style
cax = fig.add_axes([0.86, 0.10, 0.012, 0.30])
cb = fig.colorbar(sm, cax=cax)
cb.set_label('Adj. P', fontsize=9, loc='center')
# dynamic breaks (2 decimals)
import numpy as np
n_breaks = 5
br_dyn = np.linspace(0, padj_hi, n_breaks)
cb.set_ticks(br_dyn)
cb.set_ticklabels([f'{b:.2f}' for b in br_dyn], fontsize=7)
cb.ax.tick_params(length=2)
fig.legend(handles=count_handles, loc='center right', bbox_to_anchor=(0.90, 0.78),
           fontsize=8, ncol=1, frameon=False, title='Count', title_fontsize=9)
fig.suptitle('KEGG enrichment of SC8 relapse-outflow subclusters (ORA, V3)',
             fontsize=13, fontweight='bold')
fig.tight_layout(rect=[0, 0, 0.85, 0.93])
save_fig(fig, '37_outflow_kegg_ora_v3')

# ═══════════════════════════════════════════════════════════
# 38: merged comparison — significant pathways across 4 SCs
# ═══════════════════════════════════════════════════════════
print("38 outflow KEGG merged comparison ...")
# union of top pathways (p.adj < 0.05) across SCs — fully data-driven, no forced senescence
sig_terms = {}
for sc in OUTFLOW_SCS:
    df = ora_data[sc]
    sig = df[df['p.adjust'] < 0.05].nsmallest(8, 'p.adjust')
    for _, r in sig.iterrows():
        sig_terms.setdefault(r['Term'], {})[sc] = (r['p.adjust'], r['Count'], r['GeneRatio'])

# order terms by avg significance (min p.adjust across SCs)
def term_rank(t):
    vals = [v[0] for v in sig_terms[t].values()]
    return min(vals) if vals else 1
terms = sorted(sig_terms.keys(), key=term_rank)
terms = terms[:14]

fig, ax = plt.subplots(figsize=(14, 9))
# p.adjust range: limits = c(0, padj_hi), red = significant -> purple -> blue
all_p_38 = [v[0] for v in sig_terms.values() for v in v.values()]
p38_hi = max(all_p_38) if all_p_38 else 1e-6
norm38 = plt.Normalize(0, p38_hi)
for si, sc in enumerate(OUTFLOW_SCS):
    for ti, t in enumerate(terms):
        if t in sig_terms and sc in sig_terms[t]:
            p, cnt, gr = sig_terms[t][sc]
            x = si
            y = ti
            # dynamic dot size
            all_cnt38 = [v[1] for v in sig_terms.values() for v in v.values()]
            cmin38, cmax38 = min(all_cnt38), max(all_cnt38)
            if cmax38 <= cmin38:
                cmax38 = cmin38 + 1
            sz = 40 + (cnt - cmin38) / (cmax38 - cmin38) * 160
            ax.scatter(x, y, s=sz, c=[p_cmap(norm38(p))],
                       alpha=0.85, edgecolors='#666666', linewidths=0.4, zorder=3)
ax.set_xticks(range(4))
ax.set_xticklabels([f'{sc}' for sc in OUTFLOW_SCS], fontsize=10)
# color the SC labels with their unified colours
for i, sc in enumerate(OUTFLOW_SCS):
    ax.get_xticklabels()[i].set_color(SC_FILL[sc])
ax.set_yticks(range(len(terms)))
ax.set_yticklabels(terms, fontsize=8.5)
ax.set_xlabel('Subcluster', fontsize=10)
ax.grid(True, axis='both', color='#E5E5E5', lw=0.5, zorder=0)
ax.spines[['top', 'right']].set_visible(False)
ax.set_title('KEGG enrichment across SC8 relapse-outflow subclusters (p.adj<0.05, V3)\n'
             'dot size ∝ gene count · colour = p.adjust',
             fontsize=12, fontweight='bold')
sm = plt.cm.ScalarMappable(cmap=p_cmap, norm=norm38)
sm.set_array([])
cb = fig.colorbar(sm, ax=ax, fraction=0.03, pad=0.02)
cb.set_label('Adj. P', fontsize=8)
# dynamic breaks + precision based on padj_hi magnitude (template: sprintf("%.2f", br_dyn))
br38 = np.linspace(0, p38_hi, 5)
if p38_hi < 0.01:
    br_fmt = '%.4f'
elif p38_hi < 0.1:
    br_fmt = '%.3f'
else:
    br_fmt = '%.2f'
cb.set_ticks(br38)
cb.set_ticklabels([br_fmt % b for b in br38], fontsize=7)
cb.ax.tick_params(length=2)
save_fig(fig, '38_outflow_kegg_merged_v3')

# ═══════════════════════════════════════════════════════════
# 39: GSEA NES dotplot (KEGG + HALLMARK, top terms per SC)
# ═══════════════════════════════════════════════════════════
print("39 outflow GSEA NES dotplot ...")
gsea = pd.read_csv(os.path.join(ENR, 'GSEA_manual', 'all_GSEA_manual_results.csv'))

# NES diverging colormap (user spec): top red #C65F64 / mid light-grey #F2F2F2 / bottom blue #4B8BC0
from matplotlib.colors import TwoSlopeNorm
nes_cmap = LinearSegmentedColormap.from_list('nes', ['#4B8BC0', '#F2F2F2', '#C65F64'])

fig, axes = plt.subplots(1, 2, figsize=(18, 10))
for ax, db in zip(axes, ['KEGG', 'HALLMARK']):
    sub = gsea[(gsea['Database'] == db) & (gsea['Cluster'].isin(OUTFLOW_SCS))]
    # top up + down by |NES| with FDR < 0.05
    sub_sig = sub[sub['FDR_q'] < 0.05]
    # collect top 6 up & down overall for shared axis
    up = sub_sig[sub_sig['NES'] > 0].nlargest(6, 'NES')
    dn = sub_sig[sub_sig['NES'] < 0].nsmallest(6, 'NES')
    top_terms = list(dict.fromkeys(up['Term'].tolist() + dn['Term'].tolist()))[:12]
    # grid: rows = terms, cols = SCs, colour = NES (blue negative, grey 0, red positive)
    mat = np.full((len(top_terms), 4), np.nan)
    for ti, t in enumerate(top_terms):
        for si, sc in enumerate(OUTFLOW_SCS):
            row = sub_sig[(sub_sig['Term'] == t) & (sub_sig['Cluster'] == sc)]
            if len(row):
                mat[ti, si] = row.iloc[0]['NES']
    # dynamic symmetric vmin/vmax around 0
    vabs = np.nanmax(np.abs(mat)) if np.isfinite(mat).any() else 1.0
    vabs = max(vabs, 1e-6)
    norm_nes = TwoSlopeNorm(vmin=-vabs, vcenter=0.0, vmax=vabs)
    im = ax.imshow(mat, cmap=nes_cmap, norm=norm_nes, aspect='auto')
    ax.set_xticks(range(4))
    ax.set_xticklabels(OUTFLOW_SCS, fontsize=9)
    for i, sc in enumerate(OUTFLOW_SCS):
        ax.get_xticklabels()[i].set_color(SC_FILL[sc])
    ax.set_yticks(range(len(top_terms)))
    ax.set_yticklabels(top_terms, fontsize=7.5)
    ax.set_title(f'{db} GSEA NES (FDR<0.05, V3)', fontsize=11, fontweight='bold')
    cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
    cb.set_label('NES', fontsize=8)
    cb.ax.tick_params(length=2)
    ax.grid(False)

fig.suptitle('GSEA of SC8 relapse-outflow subclusters — top pathways by |NES| (V3)\n'
             'red = activated (positive NES) · blue = suppressed (negative NES) · grey = 0',
             fontsize=13, fontweight='bold')
fig.tight_layout(rect=[0, 0, 1, 0.93])
save_fig(fig, '39_outflow_gsea_nes_v3')

print("\nDONE")
