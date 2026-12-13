"""
figure_outflow_neural_v4.py
============================
神经样特征专题图 V4（2026-08-28 修正版）—— 旧 40a/40b/40c 的 v4 规范重做

背景:
  旧 40a/40c 数据源 = v1 manual GSEA (run_gsea_manual.py) —— 双 log1p + 人 GMT + 有偏置换
  null -> NES 虚高 / FDR 塌缩，不可信（40a/40c 判废）。
  旧 40b 数据源 = ORA 超几何检验 (04_enrichment_analysis_v3.py, wilcoxon 全基因 marker,
  无二次变换) —— 统计无偏，仍有效。ORA 检验 "marker 是否富集于通路" (超几何重叠)，
  GSEA 检验 "通路整体在排名中是否激活"，两者可并存（ORA 阳 + GSEA NES 负）。

本次更新（v4 最终版 = SC8 outflow 谱系 8 列，SC0 不在 outflow 中已剔除）:
  1) 40a 热图: v4 标准 GSEA GOBP 神经术语 NES x 8 SC
     (SC8 root + outflow: SC15/SC3/SC14/SC10/SC11/SC7/SC13)。
     每格显示 NES + FDR<0.05 星号；每列顶部标注 神经-vs-非神经 NES 分布
     Wilcoxon 单尾 p 值 + 复发比例。
  2) 40b dotplot: SC13 与 SC7 双行 x KEGG/Reactome 双列 2x2；点=adj p(色)+Count(大小)，
     点旁标注具体 adj P 值。
  3) 40c 强度条: v4 数据，8 SC 神经术语 FDR<0.05 up/down 计数 + 每 SC Wilcoxon p。

输出: figures/enrichment_v2/40{a,b,c}_neural_v4.png + stage06 outputs/figures/enrichment/ png+pdf
不覆盖旧 v3 图（v1 存档原则）。
"""
import os, re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap
from matplotlib.lines import Line2D as _L2
from scipy.stats import mannwhitneyu
import warnings
warnings.filterwarnings("ignore")

PROJECT = r"D:\wisp-sci\ScMice\newAnno"
exec(open(os.path.join(PROJECT, "analysis", "scripts", "unified_palette.py"),
          encoding="utf-8").read())

ENR_V4 = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "enrichment_v2")
ENR_OLD = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "enrichment")
FIG_TOP = os.path.join(PROJECT, "figures", "enrichment_v2")
FIG_STAGE = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "figures", "enrichment")
os.makedirs(FIG_TOP, exist_ok=True); os.makedirs(FIG_STAGE, exist_ok=True)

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

nes_cmap = LinearSegmentedColormap.from_list('nes', ['#4B8BC0', '#F2F2F2', '#C65F64'])
p_cmap = LinearSegmentedColormap.from_list('padj', ['#E25F60', '#9B7595', '#407CB4'])

# ── 神经术语定义（与 50 系列一致：258 术语正则 + 精选 19）──────────────
NEURAL_PAT = re.compile(
    r'neuro|synap|axon|neurit|dendrite(?!\s*cell)|dendritic(?!\s*cell)|glutamat|gaba|dopamin|'
    r'seroton|cholinerg|adrenerg|circadian|neurotrophin|oligodendro|myelin|schwann|node of ranvier|'
    r'presynap|postsynap|nervous|\bcognition\b|learning|memory|pain|sensory|olfact|'
    r'phototrans|retin|vestibul|auditor|taste|nocicept|glutamatergic', re.I)
EXCL_PAT = re.compile(r'immunological synapse|immune synapse|dendritic cell|recognition|'
                      r'antigen|odorant', re.I)
CURATED = [
    'Nervous System Development (GO:0007399)', 'Central Nervous System Development (GO:0007417)',
    'Generation Of Neurons (GO:0048699)', 'Neuron Differentiation (GO:0030182)',
    'Axon Guidance (GO:0007411)', 'Axonogenesis (GO:0007409)', 'Neuron Projection Guidance (GO:0097485)',
    'Synapse Organization (GO:0050808)', 'Modulation Of Chemical Synaptic Transmission (GO:0050804)',
    'Chemical Synaptic Transmission (GO:0007268)', 'Regulation Of Neuron Projection Development (GO:0010975)',
    'Neurotransmitter Transport (GO:0006836)', 'Neuron Projection Morphogenesis (GO:0048812)',
    'Positive Regulation Of Synaptic Transmission (GO:0050806)', 'Neuron Development (GO:0048666)',
    'Neuron Projection Extension (GO:1990138)', 'Neuron Projection Development (GO:0031175)',
    'Axon Development (GO:0061564)', 'Synaptic Vesicle Exocytosis (GO:0016079)',
]
NEURAL_ORA = re.compile(
    r'neurotrophin|axon guid|circadian|dopaminerg|synap|nervous system|neuron|myelin|'
    r'glutamat|seroton|cholinerg|adrenerg|schwann|oligodendro|retin|phototrans|pain|olfact', re.I)

def short(t):
    return re.sub(r'\s*\(GO:\d+\)\s*$', '', t).strip()

def save_both(fig, name):
    fig.savefig(os.path.join(FIG_TOP, f"{name}.png"), dpi=300, bbox_inches="tight",
                facecolor="white", edgecolor="none")
    for ext in ["png", "pdf"]:
        fig.savefig(os.path.join(FIG_STAGE, f"{name}.{ext}"), dpi=300,
                    bbox_inches="tight", facecolor="white", edgecolor="none")
    plt.close(fig)
    print(f"  saved {name}")

# ── 载入 v4 GSEA GOBP (16 SC) ───────────────────────────────────────────────
SC_ORDER = [f"SC{i}" for i in range(16)]
g = pd.concat([pd.read_csv(os.path.join(ENR_V4, "GSEA_GOBP", f"cluster_{sc}_GSEA_GOBP.csv"))
               for sc in SC_ORDER], ignore_index=True)
g['neural'] = g['Term'].str.contains(NEURAL_PAT, na=False) & ~g['Term'].str.contains(EXCL_PAT, na=False)
CURATED = [c for c in CURATED if c in set(g['Term'])]

OUTFLOW = ['SC8', 'SC15', 'SC3', 'SC14', 'SC10', 'SC11', 'SC7', 'SC13']  # SC8 outflow 谱系（PAGA 拓扑序）
SHOW = OUTFLOW  # 40a/40c 展示 8 列（SC8 root + 全 outflow；SC0 权重0.07最低档不在谱系内）
REL = {'SC8': 16.4, 'SC15': 17.1, 'SC3': 49.5, 'SC14': 87.3, 'SC10': 15.7,
       'SC11': 68.2, 'SC7': 76.9, 'SC13': 86.2}
PT = {'SC8': 0.34, 'SC15': 0.63, 'SC3': 0.91, 'SC14': 1.79, 'SC10': 0.80,
      'SC11': 3.02, 'SC7': 5.22, 'SC13': 9.78}
LBL = {'SC8': 'root', 'SC15': 'L1·early', 'SC3': 'L1·main', 'SC14': 'L1·relapse',
       'SC10': 'L2', 'SC11': 'L2', 'SC7': 'L2·term', 'SC13': 'term'}

# 每 SC: 神经 vs 非神经 NES Wilcoxon 单尾 p
wilcox_p = {}
for sc in SC_ORDER:
    sub = g[g['Cluster'] == sc]
    neur = sub[sub['neural']]['NES']; non = sub[~sub['neural']]['NES']
    try:
        _, wilcox_p[sc] = mannwhitneyu(neur, non, alternative='greater')
    except Exception:
        wilcox_p[sc] = np.nan

# ═══════════════════════════════════════════════════════════════════════
# 40a V4: 神经 GOBP NES 热图 × 8 SC（v4 规范, SC8 outflow 谱系, SC0 已剔除,
#          单元格 NES + FDR 星号, 列顶 Wilcoxon p + 复发%）
# ═══════════════════════════════════════════════════════════════════════
print("40a_v4 heatmap ...")
sig_terms = g[(g['neural']) & (g['FDR q-val'] < 0.05)]['Term'].unique()
rows_terms = list(dict.fromkeys(CURATED + [t for t in sig_terms if t not in set(CURATED)]))
# 行排序: 按 SC13(terminal) NES 升序(最负在上) 再按 SC8(root) NES 降序
sc13_nes = {t: g[(g['Cluster'] == 'SC13') & (g['Term'] == t)]['NES'].iloc[0]
            for t in rows_terms if len(g[(g['Cluster'] == 'SC13') & (g['Term'] == t)])}
sc8_nes = {t: g[(g['Cluster'] == 'SC8') & (g['Term'] == t)]['NES'].iloc[0]
           for t in rows_terms if len(g[(g['Cluster'] == 'SC8') & (g['Term'] == t)])}
rows_terms.sort(key=lambda t: (-sc13_nes.get(t, 99), -sc8_nes.get(t, 99)))
rows_terms = rows_terms[:40]

mat = np.full((len(rows_terms), len(SHOW)), np.nan)
fdr = np.zeros((len(rows_terms), len(SHOW)), bool)
nom = np.full((len(rows_terms), len(SHOW)), np.nan)
for i, t in enumerate(rows_terms):
    for j, sc in enumerate(SHOW):
        r = g[(g['Term'] == t) & (g['Cluster'] == sc)]
        if len(r):
            mat[i, j] = r['NES'].iloc[0]
            fdr[i, j] = r['FDR q-val'].iloc[0] < 0.05
            nom[i, j] = r['NOM p-val'].iloc[0]

vmax = float(np.nanmax(np.abs(mat))) if np.isfinite(mat).any() else 1.0
norm = TwoSlopeNorm(vmin=-vmax, vcenter=0.0, vmax=vmax)
fig, ax = plt.subplots(figsize=(9.5, 12.5))
im = ax.imshow(mat, cmap=nes_cmap, norm=norm, aspect='auto')
# 单元格: NES 数值 (+ 星号 if FDR<0.05)
for i in range(len(rows_terms)):
    for j in range(len(SHOW)):
        if np.isfinite(mat[i, j]):
            star = '*' if fdr[i, j] else ''
            ax.text(j, i, f"{mat[i, j]:+.1f}{star}", ha='center', va='center',
                    fontsize=6.2, color='#222222')
ax.set_xticks(range(len(SHOW)))
ax.set_xticklabels([f"{s}\n{REL[s]:.0f}%R\n{LBL[s]}" for s in SHOW], fontsize=7.5)
for j, s in enumerate(SHOW):
    ax.get_xticklabels()[j].set_color(SUB_CLUSTER_COLORS[s])
    ax.get_xticklabels()[j].set_fontweight('bold' if s in ('SC7', 'SC13') else 'normal')
    if s == 'SC8':
        ax.get_xticklabels()[j].set_fontstyle('italic')
# 列顶 Wilcoxon p（神经 vs 非神经 NES, 单尾）—— clip_on=False 避免被坐标区裁剪
ax.set_ylim(len(rows_terms) - 0.5, -2.0)
for j, s in enumerate(SHOW):
    p = wilcox_p[s]
    lab = f"p={p:.2g}" if p < 0.05 else "n.s."
    ax.text(j, -1.05, lab, ha='center', va='center', fontsize=7,
            color='#C65F64' if p < 0.05 else '#888888', fontweight='bold' if p < 0.05 else 'normal',
            clip_on=False)
ax.text(-1.1, -1.05, 'Wilcoxon\nneural>rest:', ha='right', va='center', fontsize=6.5,
        color='#444444', clip_on=False)
ax.set_yticks(range(len(rows_terms)))
ax.set_yticklabels([short(t) for t in rows_terms], fontsize=7)
ax.set_title('Neural GOBP GSEA NES — SC8 outflow lineage, V4 standard (mouse GMT · full-genome wilcoxon · 1000 perm)\n'
             'SC8 root (quiescent, 16%R) suppresses neural programs; only SC10 (L2) shows distribution-level '
             'up-shift (p=0.006);\nterminal SC7/SC13 mostly negative · cell= NES, *=FDR<0.05, '
             'top=Wilcoxon p neural-vs-rest (SC0 not in outflow, excluded)',
             fontsize=10.5, fontweight='bold')
cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
cb.set_label('NES', fontsize=9)
ax.grid(False)
save_both(fig, '40a_neural_gsea_heatmap_v4')

# ═══════════════════════════════════════════════════════════════════════
# 40b V4: ORA dotplot — SC13 & SC7 × KEGG/Reactome（2x2, 点旁标 adj P）
# ═══════════════════════════════════════════════════════════════════════
print("40b_v4 ORA 2x2 ...")
fig, axes = plt.subplots(2, 2, figsize=(16.5, 11))
for si, scn in enumerate(['SC13', 'SC7']):
    for di, db in enumerate(['KEGG', 'Reactome']):
        ax = axes[si, di]
        df = pd.read_csv(os.path.join(ENR_OLD, db, f'cluster_SCSC{scn[2:]}_{db}.csv'))
        df['Count'] = df['Overlap'].apply(lambda x: int(str(x).split('/')[0]))
        df['GeneRatio'] = df['Overlap'].apply(lambda x: int(str(x).split('/')[0]) / int(str(x).split('/')[1]))
        nn = df[df['Term'].str.contains(NEURAL_ORA, na=False)].nsmallest(8, 'Adjusted P-value')
        if len(nn) == 0:
            nn = df.nsmallest(8, 'Adjusted P-value')
        nn = nn.sort_values('Adjusted P-value', ascending=True)
        cnt = nn['Overlap'].apply(lambda x: int(str(x).split('/')[0])).values
        pv = nn['Adjusted P-value'].values
        y = np.arange(len(nn))
        p_hi = pv.max()
        normp = plt.Normalize(0, p_hi)
        colors = [p_cmap(normp(p)) for p in pv]
        cmin, cmax = cnt.min(), cnt.max()
        if cmax <= cmin:
            cmax = cmin + 1
        sizes = 40 + (cnt - cmin) / (cmax - cmin) * 200
        ax.scatter(nn['GeneRatio'].values, y, s=sizes, c=colors, alpha=0.88,
                   edgecolors='#666666', linewidths=0.4, zorder=3)
        gr_max = float(nn['GeneRatio'].max()) if len(nn) else 1.0
        ax.set_xlim(0, max(gr_max * 1.65, 0.35))  # 右侧留白避免 adj P 标签截断
        # 点旁标注 adj P
        for yi, (yy, p) in enumerate(zip(y, pv)):
            txt = f"{p:.1e}" if p < 0.01 else f"{p:.3f}"
            ax.text(nn['GeneRatio'].values[yi] + gr_max * 0.03, yy, txt, fontsize=6.6,
                    color='#222222', va='center')
        ax.invert_yaxis()
        ax.set_yticks(y)
        ax.set_yticklabels([str(t)[:48] for t in nn['Term'].values], fontsize=8)
        ax.set_xlabel('GeneRatio', fontsize=9)
        sig = pv.min() < 0.05
        ax.set_title(f"{scn} {db} — neural-related ORA{' *' if sig else ''}",
                     fontsize=10.5, fontweight='bold',
                     color='#B03A2E' if sig else '#777777')
        ax.grid(True, axis='both', color='#E5E5E5', lw=0.5, zorder=0)
        ax.spines[['top', 'right']].set_visible(False)
        sm = plt.cm.ScalarMappable(cmap=p_cmap, norm=normp)
        sm.set_array([])
        cba = fig.colorbar(sm, ax=ax, fraction=0.028, pad=0.02)
        cba.set_label('Adj. P', fontsize=8)
        cba.set_ticks(np.linspace(0, p_hi, 4))
        cba.set_ticklabels([f"{b:.2g}" for b in np.linspace(0, p_hi, 4)], fontsize=6.5)
        cl, cm_, ch = int(cnt.min()), int(round(cnt.mean())), int(cnt.max())
        handles = []
        for cv in [cl, cm_, ch]:
            csz = 40 + (cv - cl) / max(ch - cl, 1) * 200
            handles.append(_L2([0], [0], marker='o', ls='', ms=np.sqrt(csz / np.pi) * 1.6,
                               mfc='#999999', mec='#666666', label=str(cv)))
        ax.legend(handles=handles, loc='lower right', fontsize=6.5, frameon=False,
                  title='Count', title_fontsize=7)
fig.suptitle('SC13 vs SC7 neural-like ORA (overlap hypergeometric, valid pipeline) — '
             'both relapse-terminal SCs show marker enrichment for neural genes '
             'although v4 GSEA NES is negative\n'
             'ORA tests "are DEG markers enriched in pathway genes"; GSEA tests "is the pathway '
             'up in ranking" — two complementary questions',
             fontsize=11.5, fontweight='bold')
fig.tight_layout(rect=[0, 0, 1, 0.9])
save_both(fig, '40b_neural_ora_sc13_sc7_v4')

# ═══════════════════════════════════════════════════════════════════════
# 40c V4: 强度条形 — 6 SC 神经术语 FDR<0.05 up/down + Wilcoxon p
# ═══════════════════════════════════════════════════════════════════════
print("40c_v4 strength bars ...")
fig, ax = plt.subplots(figsize=(10.5, 6.5))
n_up, n_down = [], []
for sc in SHOW:
    sub = g[(g['Cluster'] == sc) & (g['neural']) & (g['FDR q-val'] < 0.05)]
    n_up.append(int((sub['NES'] > 0).sum()))
    n_down.append(int((sub['NES'] < 0).sum()))
x = np.arange(len(SHOW))
b1 = ax.bar(x - 0.2, n_up, 0.4, color='#C65F64', label='neural activated (NES>0, FDR<0.05)')
b2 = ax.bar(x + 0.2, n_down, 0.4, color='#4B8BC0', label='neural suppressed (NES<0, FDR<0.05)')
for i in range(len(SHOW)):
    ax.text(i - 0.2, n_up[i] + 0.25, str(n_up[i]), ha='center', fontsize=9, fontweight='bold')
    ax.text(i + 0.2, n_down[i] + 0.25, str(n_down[i]), ha='center', fontsize=9, fontweight='bold')
ax.set_xticks(x)
ax.set_xticklabels([f"{s}\n{REL[s]:.0f}%R\n{LBL[s]}" for s in SHOW], fontsize=8)
for i, s in enumerate(SHOW):
    ax.get_xticklabels()[i].set_color(SUB_CLUSTER_COLORS[s])
    ax.get_xticklabels()[i].set_fontweight('bold' if s in ('SC7', 'SC13') else 'normal')
ax.set_ylabel('# significant neural GOBP terms (v4, FDR<0.05)', fontsize=9.5)
ax.set_title('Neural-like program strength — SC8 outflow lineage (v4 standard) · '
             'no clear neural activation along outflow;\n'
             'SC10 only distribution-level up-shift (p=0.006) · '
             'bottom: Wilcoxon p (neural vs non-neural NES, SC0 not in outflow)',
             fontsize=10.5, fontweight='bold')
for i, s in enumerate(SHOW):
    p = wilcox_p[s]
    lab = f"p={p:.2g}" if p < 0.05 else "n.s."
    ax.text(i, -max(max(n_up), max(n_down), 4) * 0.12, lab, ha='center', fontsize=8,
            color='#C65F64' if p < 0.05 else '#888888', fontweight='bold' if p < 0.05 else 'normal')
ax.legend(fontsize=8.5, frameon=False)
ax.spines[['top', 'right']].set_visible(False)
save_both(fig, '40c_neural_strength_v4')

print("\nDONE")
