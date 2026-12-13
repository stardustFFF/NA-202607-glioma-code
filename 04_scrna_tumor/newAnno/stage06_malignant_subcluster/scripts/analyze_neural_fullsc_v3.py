"""
analyze_neural_fullsc_v3.py
============================
全 SC 神经样特征表征 — v4 标准 GSEA 规范结果（16 个恶性亚簇全覆盖）

背景（2026-08 审计）:
  旧 v1 叙述 "SC13(复发终末) 激活神经程序 (Nervous System Dev NES+5.44)" 来自失效的
  GSEA_manual v1 引擎（人类 GMT + 二次 normalize_total+log1p + 有偏置换 null，见 README
  "GSEA 全量重跑" 章节）。v4 标准引擎（鼠源 GMT + 全基因组 wilcoxon 排名 + 1000 置换,
  seed 42）下该通路 SC13 NES = -1.13 (FDR=1.0)。本脚本用 v4 规范结果重新表征
  "神经相关特征是否在复发阶段富集"，覆盖全部 16 个 SC。

证据层次:
  1) 通路层: 16 SC × 神经类 GOBP 术语 (258 条, 正则+排除法) 的 NES 分布偏移
     (神经 vs 非神经 NES, Wilcoxon 单尾), 精选 19 术语神经程序 mean NES
  2) 关联层: 各 SC 神经分数 vs 复发样本比例 / Monocle3 pseudotime (Spearman)
  3) 表达层: Neftel 2019 四程序 (NPC/OPC/AC/MES) 按阶段与按 SC 的均值,
     细胞级 pseudotime 相关

输出:
  表格 -> results/tables/neural_fullsc_v3_{summary,nes_matrix,neftel_stage}.csv
  图件 -> figures/50{a,b,c,d}_*.png  + stage06 outputs/figures/50{a,b,c,d}_*.{png,pdf}
  脚本: stage06_malignant_subcluster/scripts/analyze_neural_fullsc_v3.py
"""
import os
import re
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap
from matplotlib.patches import Rectangle
from scipy.stats import mannwhitneyu, spearmanr
import warnings
warnings.filterwarnings("ignore")

PROJECT = r"D:\wisp-sci\ScMice\newAnno"
exec(open(os.path.join(PROJECT, "analysis", "scripts", "unified_palette.py"),
          encoding="utf-8").read())

H5AD = os.path.join(PROJECT, "stage01_qc_integration", "outputs", "rds", "malignant_subset_v3.h5ad")
ENR_V4 = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "enrichment_v2")
FIG = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "figures")
FIG_TOP = os.path.join(PROJECT, "figures")
TAB = os.path.join(PROJECT, "results", "tables")
for d in (FIG, FIG_TOP, TAB):
    os.makedirs(d, exist_ok=True)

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
STAGE_COLORS = {s: GROUP_COLORS[{'WT': 'Wildtype', 'CIN': 'CIN', 'Treat': 'Treat',
                                 'Relapse': 'Relapse'}[s]] for s in STAGE_ORDER}
SC_ORDER = SUB_CLUSTER_ORDER  # SC0..SC15
NES_CMAP = LinearSegmentedColormap.from_list('nes', ['#4B8BC0', '#F2F2F2', '#C65F64'])
RED_POS, BLUE_NEG = '#C65F64', '#4B8BC0'

# ── 神经类 GOBP 术语（正则 + 排除法；修正 40a 时代误报）──────────────────────
NEURAL_PAT = re.compile(
    r'neuro|synap|axon|neurit|dendrite(?!\s*cell)|dendritic(?!\s*cell)|glutamat|gaba|dopamin|'
    r'seroton|cholinerg|adrenerg|circadian|neurotrophin|oligodendro|myelin|schwann|node of ranvier|'
    r'presynap|postsynap|nervous|\bcognition\b|learning|memory|pain|sensory|olfact|'
    r'phototrans|retin|vestibul|auditor|taste|nocicept|glutamatergic', re.I)
EXCL_PAT = re.compile(r'immunological synapse|immune synapse|dendritic cell|recognition|'
                      r'antigen|odorant', re.I)

# 精选 19 术语神经程序（继承 figure_outflow_neural_v3.py 的 40a 定义，剔除不存在的 4 条）
CURATED_RAW = [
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

def short_term(t):
    return re.sub(r'\s*\(GO:\d+\)\s*$', '', t).strip()

# ── 载入 v4 标准 GSEA GOBP（16 SC × 4452 术语）──────────────────────────────
print("Loading v4 GOBP GSEA (16 SC) ...")
g = pd.concat([pd.read_csv(os.path.join(ENR_V4, "GSEA_GOBP", f"cluster_{sc}_GSEA_GOBP.csv"))
               for sc in SC_ORDER], ignore_index=True)
g['neural'] = g['Term'].str.contains(NEURAL_PAT, na=False) & ~g['Term'].str.contains(EXCL_PAT, na=False)
NN = g[g['neural']].copy()
CURATED = [c for c in CURATED_RAW if c in set(g['Term'])]
print(f"  neural terms/SC: {NN.groupby('Cluster')['Term'].nunique().unique().tolist()}, "
      f"unique neural terms: {NN['Term'].nunique()}, curated present: {len(CURATED)}")

# ── obs 元数据（backed, 只取 obs）───────────────────────────────────────────
malig = sc.read_h5ad(H5AD, backed='r')
obs = malig.obs.copy()
malig.file.close()
NEFTEL = ['Neftel_NPC_score', 'Neftel_OPC_score', 'Neftel_AC_score', 'Neftel_MES_score']

sc_meta = pd.DataFrame({'SC': SC_ORDER})
sc_meta['n_cells'] = obs.groupby('malig_subcluster', observed=True).size().reindex(SC_ORDER).values
sf = pd.crosstab(obs['malig_subcluster'], obs['progression_stage_v4'], normalize='index').reindex(SC_ORDER)
for st in STAGE_ORDER:
    sc_meta[f'frac_{st}'] = sf[st].values
sc_meta['frac_Relapse'] = sc_meta['frac_Relapse']
pt_med = obs.groupby('malig_subcluster', observed=True)['monocle3_pseudotime'].median().reindex(SC_ORDER)
pt_n = obs.groupby('malig_subcluster', observed=True)['monocle3_pseudotime'].count().reindex(SC_ORDER)
sc_meta['med_monocle3_pt'] = pt_med.values
sc_meta['n_pt'] = pt_n.values

# ── 每 SC 神经富集统计 ───────────────────────────────────────────────────────
rows = []
for sc in SC_ORDER:
    sub = g[g['Cluster'] == sc]
    neur = sub[sub['neural']]['NES']
    non = sub[~sub['neural']]['NES']
    try:
        _, p = mannwhitneyu(neur, non, alternative='greater')
    except Exception:
        p = np.nan
    cur = sub[sub['Term'].isin(CURATED)]['NES']
    rows.append(dict(
        SC=sc,
        mean_NES_neural_258=neur.mean(), med_NES_neural_258=neur.median(),
        pct_pos_NES_neural_258=(neur > 0).mean(),
        wilcox_p_neural_gt_rest=p,
        n_neural_FDR05=int((sub[sub['neural']]['FDR q-val'] < 0.05).sum()),
        mean_NES_curated19=cur.mean(), n_pos_curated19=int((cur > 0).sum()),
    ))
neu = pd.DataFrame(rows)

neftel_mean = obs.groupby('malig_subcluster', observed=True)[NEFTEL].mean().reindex(SC_ORDER).reset_index().rename(columns={'malig_subcluster': 'SC'})
summary = sc_meta.merge(neu, on='SC').merge(neftel_mean, on='SC')
summary = summary.rename(columns={c: c.replace('Neftel_', 'Neftel_') for c in NEFTEL})
summary['Neftel_MES_minus_NPC'] = summary['Neftel_MES_score'] - summary['Neftel_NPC_score']
summary.to_csv(os.path.join(TAB, "neural_fullsc_v3_summary.csv"), index=False)
print(f"\n[table] results/tables/neural_fullsc_v3_summary.csv ({len(summary)} rows)")

# NES 矩阵（258 神经术语 × 16 SC）
nes_mat = NN.pivot_table(index='Term', columns='Cluster', values='NES').reindex(columns=SC_ORDER)
nes_mat.to_csv(os.path.join(TAB, "neural_fullsc_v3_nes_matrix.csv"))
print(f"[table] results/tables/neural_fullsc_v3_nes_matrix.csv ({nes_mat.shape[0]}x{nes_mat.shape[1]})")

# Neftel 阶段表
st_rows = []
for nf in NEFTEL:
    for st in STAGE_ORDER:
        v = obs.loc[obs['progression_stage_v4'] == st, nf]
        st_rows.append(dict(program=nf.replace('Neftel_', '').replace('_score', ''), stage=st,
                            mean=v.mean(), median=v.median(), n=int(v.count())))
nef_stage = pd.DataFrame(st_rows)
_, p_npc = mannwhitneyu(obs.loc[obs['progression_stage_v4'] == 'WT', 'Neftel_NPC_score'],
                        obs.loc[obs['progression_stage_v4'] == 'Relapse', 'Neftel_NPC_score'])
nef_stage.to_csv(os.path.join(TAB, "neural_fullsc_v3_neftel_stage.csv"), index=False)
print(f"[table] results/tables/neural_fullsc_v3_neftel_stage.csv ({len(nef_stage)} rows)")

# ── 关联统计 ────────────────────────────────────────────────────────────────
rel = summary.dropna(subset=['frac_Relapse'])
rho1, p1 = spearmanr(rel['mean_NES_neural_258'], rel['frac_Relapse'])
rho1c, p1c = spearmanr(rel['mean_NES_curated19'], rel['frac_Relapse'])
pt_sc = summary[summary['n_pt'] >= 500].dropna(subset=['med_monocle3_pt'])
rho2, p2 = spearmanr(pt_sc['mean_NES_neural_258'], pt_sc['med_monocle3_pt'])
rho2c, p2c = spearmanr(pt_sc['mean_NES_curated19'], pt_sc['med_monocle3_pt'])
pt_cell = obs['monocle3_pseudotime']
v = pt_cell.notna()
cell_rhos = {nf.replace('Neftel_', '').replace('_score', ''):
             spearmanr(obs.loc[v, nf], pt_cell[v])[0] for nf in NEFTEL}

print("\n=== 关联（SC 级, n=16）===")
print(f"  Spearman(mean_NES_neural258, frac_Relapse)  rho={rho1:+.3f} p={p1:.4f}")
print(f"  Spearman(mean_NES_curated19, frac_Relapse)  rho={rho1c:+.3f} p={p1c:.4f}")
print(f"  Spearman(mean_NES_neural258, med_pt, n_pt>=500, n={len(pt_sc)})  rho={rho2:+.3f} p={p2:.4f}")
print(f"  Spearman(mean_NES_curated19, med_pt)        rho={rho2c:+.3f} p={p2c:.4f}")
print("  cell-level Spearman(program, pt): " + ", ".join(f"{k}={r:+.3f}" for k, r in cell_rhos.items()))
print("\n=== 关键 SC ===")
for sc in ['SC0', 'SC7', 'SC11', 'SC13', 'SC14', 'SC3', 'SC12']:
    r = summary[summary['SC'] == sc].iloc[0]
    print(f"  {sc}: Rel={r['frac_Relapse']*100:5.1f}%  pt={r['med_monocle3_pt']:5.2f}  "
          f"meanN258={r['mean_NES_neural_258']:+.3f}  cur19={r['mean_NES_curated19']:+.3f}  "
          f"NPC={r['Neftel_NPC_score']:+.3f}  MES={r['Neftel_MES_score']:+.3f}")
sc13 = summary[summary['SC'] == 'SC13'].iloc[0]
sc0 = summary[summary['SC'] == 'SC0'].iloc[0]
print(f"\n=== v4 规范值（vs v1 manual 声称）===")
for t in ['Nervous System Development (GO:0007399)', 'Generation Of Neurons (GO:0048699)',
          'Chemical Synaptic Transmission (GO:0007268)', 'Axon Guidance (GO:0007411)']:
    r = g[(g['Cluster'] == 'SC13') & (g['Term'] == t)]
    print(f"  SC13 {short_term(t):32s} v4 NES={r['NES'].iloc[0]:+.2f} FDR={r['FDR q-val'].iloc[0]:.3f} "
          f"(v1 manual 声称 +3.7~+5.4, FDR=0.000)")

# ── 绘图辅助 ────────────────────────────────────────────────────────────────
def save_fig(fig, name):
    fig.savefig(os.path.join(FIG, f"{name}.png"), dpi=300, bbox_inches="tight",
                facecolor="white", edgecolor="none")
    fig.savefig(os.path.join(FIG, f"{name}.pdf"), bbox_inches="tight",
                facecolor="white", edgecolor="none")
    fig.savefig(os.path.join(FIG_TOP, f"{name}.png"), dpi=300, bbox_inches="tight",
                facecolor="white", edgecolor="none")
    check_collisions(fig, name)
    plt.close(fig)
    print(f"  saved {name}")

def check_collisions(fig, name):
    try:
        rend = fig.canvas.get_renderer()
        labels = [(t, t.get_window_extent(rend)) for t in fig.findobj(matplotlib.text.Text)
                  if t.get_text().strip() and t.get_visible()]
        frames = [(s, s.get_window_extent(rend)) for ax in fig.axes
                  for s in ax.spines.values() if s.get_visible()]
        own = {ax: set(ax.get_xticklabels(which='both') + ax.get_yticklabels(which='both'))
               for ax in fig.axes}
        hits = []
        for i, (a, ba) in enumerate(labels):
            for b, bb in labels[i + 1:]:
                if ba.overlaps(bb):
                    hits.append((a.get_text()[:18], b.get_text()[:18]))
        for t, bt in labels:
            for s, bs in frames:
                if bt.overlaps(bs) and t not in own.get(s.axes, set()):
                    hits.append((t.get_text()[:18], 'SPINE'))
        print(f"  [collision] {name}: {'clean' if not hits else str(hits[:5])}")
    except Exception as e:
        print(f"  [collision] {name}: skipped ({e})")

# ═══ 50a: 全 16 SC × 神经 GOBP 术语 NES 热图 ═══
print("\nPlotting 50a heatmap ...")
sig_terms = NN[NN['FDR q-val'] < 0.05]['Term'].unique()
extra = [t for t in sig_terms if t not in set(CURATED)]
rows_terms = list(dict.fromkeys(CURATED + extra))
sc13_nes = {t: NN[(NN['Cluster'] == 'SC13') & (NN['Term'] == t)]['NES'].iloc[0]
            for t in rows_terms if len(NN[(NN['Cluster'] == 'SC13') & (NN['Term'] == t)])}
sc0_nes = {t: NN[(NN['Cluster'] == 'SC0') & (NN['Term'] == t)]['NES'].iloc[0]
           for t in rows_terms if len(NN[(NN['Cluster'] == 'SC0') & (NN['Term'] == t)])}
rows_terms.sort(key=lambda t: -sc0_nes.get(t, -99))  # SC0(最强复发神经信号) 顶置
rows_terms = rows_terms[:45]
print(f"  heatmap rows: {len(rows_terms)} (curated {len([t for t in rows_terms if t in CURATED])} + sig-extra)")

col_order = summary.sort_values('frac_Relapse', ascending=True)['SC'].tolist()  # 右侧=更复发
mat = np.full((len(rows_terms), len(col_order)), np.nan)
fdr05 = np.zeros((len(rows_terms), len(col_order)), bool)
for i, t in enumerate(rows_terms):
    for j, scn in enumerate(col_order):
        r = NN[(NN['Term'] == t) & (NN['Cluster'] == scn)]
        if len(r):
            mat[i, j] = r['NES'].iloc[0]
            fdr05[i, j] = r['FDR q-val'].iloc[0] < 0.05

vmax = float(np.nanmax(np.abs(mat))) if np.isfinite(mat).any() else 1.0
norm = TwoSlopeNorm(vmin=-vmax, vcenter=0.0, vmax=vmax)
fig = plt.figure(figsize=(12.5, 13.5))
gs = fig.add_gridspec(2, 1, height_ratios=[1.5, 22], hspace=0.12)
axs = fig.add_subplot(gs[1])
im = axs.imshow(mat, cmap=NES_CMAP, norm=norm, aspect='auto')
for i in range(len(rows_terms)):
    for j in range(len(col_order)):
        if fdr05[i, j]:
            axs.text(j, i, '*', ha='center', va='center', fontsize=6, color='#111111')
axs.set_xticks(range(len(col_order)))
axs.set_xticklabels([f'{s}\n{summary.set_index("SC").loc[s,"frac_Relapse"]*100:.0f}%R'
                     for s in col_order], fontsize=8)
for j, s in enumerate(col_order):
    axs.get_xticklabels()[j].set_color(SUB_CLUSTER_COLORS[s])
axs.tick_params(axis='x', length=0)
axs.set_yticks(range(len(rows_terms)))
axs.set_yticklabels([short_term(t) for t in rows_terms], fontsize=7.5)
axs.set_xlabel('malignant subclusters (sorted by relapse fraction, right = most relapse; '
               '* = FDR<0.05)', fontsize=9)
axs.set_title('Neural GOBP GSEA NES across all 16 malignant subclusters (v4 standard · '
              '258 neural terms, subset shown)\n'
              'relapse-enriched SC0 shows the strongest positive neural signal; '
              'terminal SC13 (86% Relapse) suppresses most neural programs',
              fontsize=11, fontweight='bold')
cb = fig.colorbar(im, ax=axs, fraction=0.03, pad=0.02)
cb.set_label('NES', fontsize=9)
axs.grid(False)
axp = fig.add_subplot(gs[0])
rel_vals = [summary.set_index('SC').loc[s, 'frac_Relapse'] for s in col_order]
axp.bar(range(len(col_order)), [v * 100 for v in rel_vals], color=STAGE_COLORS['Relapse'], width=0.8)
axp.set_xticks([])
axp.set_ylabel('Relapse cells %', fontsize=8, labelpad=10)
axp.set_ylim(0, 100)
axp.set_title(' ', fontsize=1)
axp.spines[['top', 'right', 'left', 'bottom']].set_visible(False)
save_fig(fig, '50a_neural_fullsc_gsea_heatmap_v3')

# ═══ 50b: 神经分数 vs 复发比例 / pseudotime ═══
print("Plotting 50b scatter ...")
fig, axes = plt.subplots(1, 2, figsize=(13.5, 6), gridspec_kw={'wspace': 0.24})
sc13_row = summary[summary['SC'] == 'SC13'].iloc[0]
OFF_L = {'SC0': (8, 2), 'SC1': (8, 4), 'SC2': (10, 4), 'SC3': (-6, 6), 'SC4': (8, 6),
         'SC5': (0, -10), 'SC6': (6, 8), 'SC7': (6, -2), 'SC8': (-14, -12), 'SC9': (-14, 4),
         'SC10': (-10, 4), 'SC11': (-6, -8), 'SC12': (8, -4), 'SC13': (4, -12), 'SC15': (8, 4)}
OFF_R = {'SC0': (8, 6), 'SC1': (8, 4), 'SC2': (10, 0), 'SC3': (-8, 6), 'SC4': (10, 14),
         'SC5': (0, -12), 'SC6': (-8, 8), 'SC7': (-8, -4), 'SC8': (10, -14), 'SC9': (-10, -4),
         'SC10': (8, 10), 'SC11': (-6, -8), 'SC12': (8, -6), 'SC13': (-16, 10), 'SC14': (8, -12),
         'SC15': (8, -2)}
for ax, (xcol, xlab, rho, p, subset, off) in zip(axes, [
    ('med_monocle3_pt', 'median Monocle3 pseudotime per SC (n_pt ≥ 500)', rho2, p2, pt_sc, OFF_L),
    ('frac_Relapse', 'fraction of Relapse cells per SC', rho1, p1, summary, OFF_R),
]):
    x = subset[xcol].values
    y = subset['mean_NES_neural_258'].values
    ax.scatter(x, y, s=60, c='#CCCCCC', edgecolors='#666666', zorder=2)
    for _, r in subset.iterrows():
        dx, dy = off.get(r['SC'], (4, 4))
        ax.annotate(r['SC'], (r[xcol], r['mean_NES_neural_258']),
                    fontsize=8, color=SUB_CLUSTER_COLORS[r['SC']], fontweight='bold',
                    xytext=(dx, dy), textcoords='offset points')
    ax.scatter([sc13_row[xcol]], [sc13_row['mean_NES_neural_258']], s=120, facecolors='none',
               edgecolors=RED_POS, linewidths=2, zorder=3, label='SC13 (relapse terminal)')
    ax.text(0.03, 0.95, f'Spearman ρ={rho:+.2f}\np={p:.3f}', transform=ax.transAxes,
            fontsize=9, va='top', ha='left',
            bbox=dict(boxstyle='round,pad=0.3', fc='white', ec='#CCCCCC', lw=0.6))
    ax.set_xlabel(xlab, fontsize=9)
    ax.set_ylabel('mean NES of 258 neural GOBP terms (v4)', fontsize=9)
    ax.legend(fontsize=8, frameon=False, loc='lower right')
    ax.spines[['top', 'right']].set_visible(False)
    ax.axhline(0, color='#BBBBBB', lw=0.7, ls='--')
axes[0].set_title('Neural pathway score does NOT rise along pseudotime\n'
                  '(late SC13/SC7/SC11 all negative)', fontsize=10, fontweight='bold')
axes[1].set_title('Weak positive SC-level link to relapse fraction\n'
                  '(driven by SC0; SC13 the counterexample)', fontsize=10, fontweight='bold')
save_fig(fig, '50b_neural_score_vs_relapse_v3')

# ═══ 50c: Neftel 四程序 — 阶段 × SC ═══
print("Plotting 50c Neftel ...")
fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.8), gridspec_kw={'width_ratios': [1.05, 1]})
ax = axes[0]
prog = [n.replace('Neftel_', '').replace('_score', '') for n in NEFTEL]
x = np.arange(len(STAGE_ORDER))
w = 0.18
for k, nf in enumerate(NEFTEL):
    lab = nf.replace('Neftel_', '').replace('_score', '')
    means = [obs.loc[obs['progression_stage_v4'] == st, nf].mean() for st in STAGE_ORDER]
    ax.bar(x + (k - 1.5) * w, means, w, color=NEFTEL_COLORS[lab], label=lab, alpha=0.92)
ax.set_xticks(x)
ax.set_xticklabels([f'{s}\n(n={obs.loc[obs["progression_stage_v4"]==s].shape[0]:,})'
                    for s in STAGE_ORDER], fontsize=8)
ax.axhline(0, color='#999999', lw=0.8)
ax.set_ylabel('mean Neftel score (per cell)', fontsize=9)
ax.set_title('Neftel programs by stage — relapse shifts\nMES up, NPC/OPC down (all p<1e-100)',
             fontsize=10, fontweight='bold')
ax.legend(fontsize=8, frameon=False, ncol=2, loc='upper left')
ax.spines[['top', 'right']].set_visible(False)
ax2 = axes[1]
rel_v = summary.set_index('SC')['frac_Relapse']
ax2.scatter(summary['Neftel_NPC_score'], summary['Neftel_MES_score'],
            s=110, c=rel_v.values, cmap='RdYlBu_r', vmin=0, vmax=1,
            edgecolors='#333333', linewidths=0.5, zorder=2)
OFF_N = {'SC0': (8, 4), 'SC1': (-10, 12), 'SC2': (6, -2), 'SC3': (8, 4), 'SC4': (8, 8),
         'SC5': (6, 2), 'SC6': (6, -4), 'SC7': (6, 4), 'SC8': (8, -8), 'SC9': (-12, -10),
         'SC10': (-10, 4), 'SC11': (6, 10), 'SC12': (-14, 0), 'SC13': (8, 6), 'SC14': (8, 2),
         'SC15': (10, -14)}
for _, r in summary.iterrows():
    dx, dy = OFF_N.get(r['SC'], (3, 3))
    ax2.annotate(r['SC'], (r['Neftel_NPC_score'], r['Neftel_MES_score']),
                 fontsize=7.5, color=SUB_CLUSTER_COLORS[r['SC']], fontweight='bold',
                 xytext=(dx, dy), textcoords='offset points')
ax2.set_xlabel('mean Neftel NPC score (neural-progenitor-like)', fontsize=9)
ax2.set_ylabel('mean Neftel MES score (mesenchymal-like)', fontsize=9)
ax2.set_title('Per-SC NPC vs MES — relapse-rich SCs sit\nhigh-MES / low-NPC '
              '(SC13/11/4; SC0 mid)', fontsize=10, fontweight='bold')
cb = fig.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(0, 1), cmap='RdYlBu_r'),
                  ax=ax2, fraction=0.045, pad=0.02)
cb.set_label('Relapse fraction', fontsize=8)
ax2.spines[['top', 'right']].set_visible(False)
save_fig(fig, '50c_neftel_relapse_programs_v3')

# ═══ 50d: 精选 19 术语神经程序 mean NES（全 16 SC lollipop）═══
print("Plotting 50d lollipop ...")
d = summary.sort_values('mean_NES_curated19', ascending=True)
fig, ax = plt.subplots(figsize=(9.5, 6.5))
y = np.arange(len(d))
colors = [RED_POS if v > 0 else BLUE_NEG for v in d['mean_NES_curated19']]
ax.hlines(y, 0, d['mean_NES_curated19'].values, color='#AAAAAA', lw=1.2, zorder=1)
ax.scatter(d['mean_NES_curated19'].values, y, s=70, c=colors, edgecolors='#333333',
           linewidths=0.5, zorder=3)
for yi, (_, r) in enumerate(d.iterrows()):
    ax.annotate(f"{r['SC']} ({r['frac_Relapse']*100:.0f}%R)", (0, yi),
                fontsize=7.5, color=SUB_CLUSTER_COLORS[r['SC']], fontweight='bold',
                xytext=(-4, 0), textcoords='offset points', ha='right', va='center')
    ax.annotate(f"{r['mean_NES_curated19']:+.2f}", (r['mean_NES_curated19'], yi),
                fontsize=7.5, color='#222222', xytext=(4, 0), textcoords='offset points',
                va='center')
row13 = int(np.flatnonzero(d['SC'].values == 'SC13')[0])
ax.scatter([sc13['mean_NES_curated19']], [row13], s=170,
           facecolors='none', edgecolors='#E64B35', linewidths=2.2, zorder=4,
           label='SC13 (86% Relapse, terminal)')
ax.axvline(0, color='#444444', lw=0.9)
ax.set_yticks([])
ax.set_ylim(-0.6, len(d) - 0.4)
ax.set_xlabel('mean NES of curated 19-term neural program (v4 standard GSEA GOBP)', fontsize=9)
ax.set_title('Curated neural program across all 16 malignant subclusters — '
             'only SC0/SC12 positive,\nSC13 terminal negative (v1 "SC13 neural NES+5.44" was a manual-engine artifact)',
             fontsize=10.5, fontweight='bold')
ax.legend(fontsize=8, frameon=False, loc='lower right')
ax.spines[['top', 'right']].set_visible(False)
save_fig(fig, '50d_neural_program_strength_allsc_v3')

print("\nDONE")
