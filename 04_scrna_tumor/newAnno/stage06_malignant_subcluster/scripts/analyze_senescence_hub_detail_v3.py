"""
analyze_senescence_hub_detail_v3.py
====================================
深度验证新 subcluster 衰老 hub (SC12 vs SC8):
  1. SenMayo 分布形态 (双峰 vs 均匀), 单细胞层面
  2. 衰老标志基因 (Cdkn2a/p16, Cdkn1a/p21, Glb1, Serpine1...) 表达
  3. Hub 与其余 SC 的 PAGA connectivity / 伪时间关系
  4. 各 SC 内衰老细胞比例 (严格定义: 多模块同时高)
输出: 表格 + 图 (PNG -> newAnno/figures, PDF+PNG -> stage06)
"""
import scanpy as sc
import pandas as pd
import numpy as np
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
import warnings
warnings.filterwarnings("ignore")

H5AD = Path(r"D:\wisp-sci\ScMice\newAnno\stage01_qc_integration\outputs\rds\malignant_subset_v3.h5ad")
TBL = Path(r"D:\wisp-sci\ScMice\newAnno\stage06_malignant_subcluster\outputs\tables")
FIG = Path(r"D:\wisp-sci\ScMice\newAnno\stage06_malignant_subcluster\outputs\figures")
FIG_TOP = Path(r"D:\wisp-sci\ScMice\newAnno\figures")
TBL.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True); FIG_TOP.mkdir(parents=True, exist_ok=True)

print("Loading ...")
malig = sc.read_h5ad(H5AD)
obs = malig.obs
sc_order = sorted(obs['malig_subcluster'].unique(), key=lambda x: int(x.replace('SC', '')))

def save_fig(fig, name):
    for ext in ['png', 'pdf']:
        fig.savefig(FIG / f"{name}.{ext}", dpi=300, bbox_inches='tight', facecolor='white')
    fig.savefig(FIG_TOP / f"{name}.png", dpi=300, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print(f"  saved {name}")

# ── 1. SenMayo distribution per SC (skewness, bimodality) ──
print("\n=== 1. SenMayo distribution shape per SC ===")
shape_rows = []
for sc in sc_order:
    s = obs.loc[obs['malig_subcluster'] == sc, 'SenMayo_score']
    shape_rows.append({
        'SC': sc, 'n': len(s), 'median': s.median(), 'mean': s.mean(),
        'skew': s.skew(), 'pct_zero': (s <= s.quantile(0.05)).mean() * 100,
        'pct_top10': (s >= obs['SenMayo_score'].quantile(0.9)).mean() * 100,
        'pct_top5': (s >= obs['SenMayo_score'].quantile(0.95)).mean() * 100,
    })
shape = pd.DataFrame(shape_rows).set_index('SC').sort_values('pct_top10', ascending=False)
print(shape.round(2).to_string())
shape.to_csv(TBL / "subcluster_senmayo_distribution_v3.csv")

# ── 2. Senescence marker gene expression ──
print("\n=== 2. Senescence markers per SC (mean log-normalized) ===")
sen_genes = ['Cdkn2a', 'Cdkn1a', 'Cdkn2b', 'Glb1', 'Serpine1', 'Tp53', 'Mki67',
             'Il6', 'Cxcl1', 'Igfbp3', 'Gadd45a', 'Gadd45b', 'Trp53inp1', 'Ccnb1']
valid_genes = [g for g in sen_genes if g in malig.var_names]
print(f"Valid: {valid_genes}")

gene_rows = []
for sc in sc_order:
    mask = obs['malig_subcluster'] == sc
    row = {'SC': sc}
    for g in valid_genes:
        row[g] = malig[mask.values, g].X.toarray().mean()
    gene_rows.append(row)
gene_df = pd.DataFrame(gene_rows).set_index('SC')
print(gene_df.round(3).to_string())
gene_df.to_csv(TBL / "subcluster_senescence_genes_v3.csv")

# Proliferation (Mki67) vs senescence correlation across SC
if 'Mki67' in gene_df.columns and 'Cdkn1a' in gene_df.columns:
    r, p = stats.spearmanr(gene_df['Mki67'], gene_df['Cdkn1a'])
    print(f"\nSC-level Mki67 vs Cdkn1a: r={r:.3f}, p={p:.2e}")

# ── 3. Strict senescence cell definition ──
print("\n=== 3. Strict senescence cells (SenMayo top-20% AND SASP top-20%) ===")
thr_sen = obs['SenMayo_score'].quantile(0.8)
thr_sasp = obs['SASP_score'].quantile(0.8)
obs['strict_sen'] = (obs['SenMayo_score'] > thr_sen) & (obs['SASP_score'] > thr_sasp)
strict_by_sc = obs.groupby('malig_subcluster')['strict_sen'].mean() * 100
print("Strict senescence % by SC:")
print(strict_by_sc.sort_values(ascending=False).round(1).to_string())
print(f"\nTotal strict-senescent cells: {obs['strict_sen'].sum()} ({obs['strict_sen'].mean()*100:.1f}%)")

# ── 4. PAGA connectivity of hubs ──
print("\n=== 4. PAGA connectivity (if computed) ===")
if 'paga' in malig.uns:
    conn = malig.uns['paga']['connectivities'].toarray()
    conn_df = pd.DataFrame(conn, index=sc_order, columns=sc_order)
    print("PAGA connectivities matrix (round 2):")
    print(conn_df.round(2).to_string())
    conn_df.to_csv(TBL / "subcluster_paga_connectivity_v3.csv")
    # hub connectivity strength
    for hub in ['SC8', 'SC12']:
        if hub in conn_df.index:
            top = conn_df.loc[hub].sort_values(ascending=False).head(6)
            print(f"\n{hub} top neighbors: {dict(top.round(2))}")

# ── 5. Hub stage & trajectory position ──
print("\n=== 5. Hub cells: stage + pseudotime ===")
for hub in ['SC8', 'SC12', 'SC1']:
    m = obs['malig_subcluster'] == hub
    sub = obs.loc[m]
    print(f"\n{hub} (n={m.sum()}):")
    print(f"  stage: {dict(sub['progression_stage_v4'].value_counts(normalize=True).round(3))}")
    print(f"  orig: {dict(sub['orig_cluster'].value_counts(normalize=True).round(3))}")
    if 'monocle3_pseudotime' in sub.columns:
        print(f"  monocle3_pt median: {sub['monocle3_pseudotime'].median():.3f}")
    if 'slingshot_pt' in sub.columns:
        print(f"  slingshot_pt median: {sub['slingshot_pt'].median():.3f}")

# ── 6. Figure: senescence hub overview ──
print("\n=== 6. Figures ===")
# A: SenMayo violin per SC (highlight hubs)
fig, ax = plt.subplots(figsize=(14, 5))
data = [obs.loc[obs['malig_subcluster'] == sc, 'SenMayo_score'].values for sc in sc_order]
parts = ax.violinplot(data, positions=range(16), showmeans=False, showmedians=True, widths=0.8)
# Hub colours — CONSISTENT across all figures: SC12=red (primary hub), SC8=pink, SC1=yellow
hub_colors = {'SC12': '#E64B35', 'SC8': '#F39B7F', 'SC1': '#FFD92F'}
for i, sc in enumerate(sc_order):
    if sc in hub_colors:
        parts['bodies'][i].set_facecolor(hub_colors[sc])
        parts['bodies'][i].set_alpha(0.85)
    else:
        parts['bodies'][i].set_facecolor('#B0B0B0')
        parts['bodies'][i].set_alpha(0.4)
parts['cmedians'].set_color('black')
ax.set_xticks(range(16)); ax.set_xticklabels(sc_order, rotation=90, fontsize=8)
ax.axhline(thr_sen, color='red', ls='--', lw=1, label=f'80th pct ({thr_sen:.2f})')
ax.set_ylabel('SenMayo Score'); ax.set_title('SenMayo by Subcluster (V3) — hubs in color', fontsize=12)
# hub colour legend (consistent with 22f/23a-d)
hub_legend_handles = [
    plt.Line2D([0], [0], marker='s', ls='', color=hub_colors['SC12'], ms=9, label='SC12: senescence hub'),
    plt.Line2D([0], [0], marker='s', ls='', color=hub_colors['SC8'], ms=9, label='SC8: quiescent'),
    plt.Line2D([0], [0], marker='s', ls='', color=hub_colors['SC1'], ms=9, label='SC1: proliferative'),
    plt.Line2D([0], [0], color='red', ls='--', lw=1, label=f'80th pct ({thr_sen:.2f})'),
]
ax.legend(handles=hub_legend_handles, loc='upper left', fontsize=7.5, frameon=False, title='Subcluster identity')
save_fig(fig, '22d_senmayo_violin_hubs_v3')

# B: senescence gene heatmap
fig, ax = plt.subplots(figsize=(10, 7))
g = sns.heatmap(gene_df[valid_genes].T, cmap='RdBu_r', center=0, ax=ax,
                yticklabels=valid_genes, xticklabels=sc_order,
                cbar_kws={'label': 'mean log-norm expr'})
ax.set_title('Senescence markers by subcluster (V3)')
plt.tight_layout()
save_fig(fig, '22e_senescence_gene_heatmap_v3')

# C: strict senescence fraction bar
fig, ax = plt.subplots(figsize=(12, 4))
bars = strict_by_sc.sort_values(ascending=False)
colors = [hub_colors.get(s, '#8C8C8C') for s in bars.index]
ax.bar(range(len(bars)), bars.values, color=colors, alpha=0.85)
ax.set_xticks(range(len(bars))); ax.set_xticklabels(bars.index, rotation=90, fontsize=8)
ax.set_ylabel('% strict senescent'); ax.set_title('Strict senescence (SenMayo+SASP top-20%) by subcluster (V3)')
ax.axhline(obs['strict_sen'].mean()*100, color='grey', ls='--', lw=1)
# legend for hub colours (consistent with 23 series)
hub_handles = [
    plt.Line2D([0], [0], marker='s', ls='', color=hub_colors['SC12'], ms=9, label='SC12: secretory senescence hub (SASP high)'),
    plt.Line2D([0], [0], marker='s', ls='', color=hub_colors['SC8'], ms=9, label='SC8: quiescent/dormant (low cycling)'),
    plt.Line2D([0], [0], marker='s', ls='', color=hub_colors['SC1'], ms=9, label='SC1: proliferative–senescence transition'),
]
ax.legend(handles=hub_handles, fontsize=7.5, loc='upper right', frameon=False, ncol=1)
save_fig(fig, '22f_strict_senescence_bar_v3')

print("\nDONE")
