"""
analysis_SC8_hub_temporal_v3.py
================================
SC8 作为时序转换 hub 的分析 — 从时序演变角度量化 SC8 的枢纽作用

指标:
  1. PAGA hub-ness: SC8 的 weighted degree / betweenness / top neighbors
  2. Pseudotime 位置: SC8 的 monocle3/slingshot/DPT 分布 vs 全恶性
  3. 状态转变: SC8 内沿 pseudotime 的 Mki67/Cdkn1a 比值 (静止→激活切换点)
  4. 连接谱系: SC8 top neighbors 的 stage 组成 (连接 WT 早期 ↔ Relapse 晚期)
"""
import scanpy as sc
import pandas as pd
import numpy as np
import networkx as nx
from pathlib import Path
import warnings
warnings.filterwarnings("ignore")

H5AD = Path(r"D:\wisp-sci\ScMice\newAnno\stage01_qc_integration\outputs\rds\malignant_subset_v3.h5ad")
TBL = Path(r"D:\wisp-sci\ScMice\newAnno\stage06_malignant_subcluster\outputs\tables")
TBL.mkdir(parents=True, exist_ok=True)

print("Loading ...")
malig = sc.read_h5ad(H5AD)
obs = malig.obs
sc_order = sorted(obs['malig_subcluster'].unique(), key=lambda x: int(x.replace('SC', '')))
sc8 = obs['malig_subcluster'] == 'SC8'
print(f"SC8: {sc8.sum()} cells")

# ── 1. PAGA hub-ness ──
print("\n=== 1. PAGA hub metrics (weighted degree, top neighbors) ===")
if 'paga' in malig.uns:
    conn = malig.uns['paga']['connectivities'].toarray()
    conn_df = pd.DataFrame(conn, index=sc_order, columns=sc_order)
    G = nx.from_pandas_adjacency(conn_df)
    # weighted degree
    deg = dict(G.degree(weight='weight'))
    deg_df = pd.DataFrame({'SC': sc_order, 'weighted_degree': [deg[s] for s in sc_order]})
    deg_df = deg_df.sort_values('weighted_degree', ascending=False)
    print("Top 6 by weighted degree:")
    print(deg_df.head(6).to_string(index=False))
    # SC8 rank
    sc8_rank = deg_df['weighted_degree'].rank(ascending=False).loc[deg_df['SC'] == 'SC8'].values[0]
    print(f"\nSC8 weighted degree rank: #{int(sc8_rank)}/{len(sc_order)}")
    # top neighbors
    top_nb = conn_df.loc['SC8'].sort_values(ascending=False).head(6)
    print(f"\nSC8 top neighbors:")
    for nb, w in top_nb.items():
        dom_stage = obs.loc[obs['malig_subcluster'] == nb, 'progression_stage_v4'].mode().iloc[0]
        n_cells = int((obs['malig_subcluster'] == nb).sum())
        print(f"  {nb}: conn={w:.2f}  n={n_cells}  dominant_stage={dom_stage}")
    conn_df.to_csv(TBL / "SC8_hub_paga_connectivity_v3.csv")

# ── 2. Pseudotime position ──
print("\n=== 2. SC8 pseudotime distribution vs all malignant ===")
pt_cols = [c for c in ['monocle3_pseudotime', 'slingshot_pt', 'dpt_wt_root'] if c in obs.columns]
for c in pt_cols:
    sc8_v = obs.loc[sc8, c].dropna()
    all_v = obs[c].dropna()
    print(f"  {c}:")
    print(f"    SC8  median={sc8_v.median():.3f}  (Q1={sc8_v.quantile(0.25):.3f}, Q3={sc8_v.quantile(0.75):.3f})")
    print(f"    All  median={all_v.median():.3f}")

# ── 3. State transition along pseudotime (Mki67 vs Cdkn1a) ──
print("\n=== 3. SC8 state transition along pseudotime ===")
if 'monocle3_pseudotime' in obs.columns and 'Mki67' in malig.var_names:
    obs['Mki67_expr'] = malig[:, 'Mki67'].X.toarray().flatten()
    genes = [g for g in ['Cdkn1a', 'Cdkn2a', 'Serpine1', 'Gadd45b'] if g in malig.var_names]
    for g in genes:
        obs[f'{g}_expr'] = malig[:, g].X.toarray().flatten()
    # bin SC8 cells by monocle3 pseudotime
    sc8_pt = obs.loc[sc8, 'monocle3_pseudotime']
    bins = pd.qcut(sc8_pt, 5, labels=False, duplicates='drop')
    print("  SC8 along monocle3 pseudotime (quintile bins):")
    print(f"  {'bin':<4} {'pt_range':<22} {'n':>5} {'Mki67':>8} {'Cdkn1a':>8} {'M/C ratio':>10}")
    for b in sorted(bins.unique()):
        m = (obs['malig_subcluster'] == 'SC8') & (bins == b)
        if m.sum() < 5:
            continue
        pt_min = obs.loc[m, 'monocle3_pseudotime'].min()
        pt_max = obs.loc[m, 'monocle3_pseudotime'].max()
        mk = obs.loc[m, 'Mki67_expr'].mean()
        ck = obs.loc[m, 'Cdkn1a_expr'].mean()
        ratio = mk / ck if ck > 0 else np.nan
        print(f"  {int(b):<4} [{pt_min:.2f},{pt_max:.2f}]  {m.sum():>5} {mk:>8.3f} {ck:>8.3f} {ratio:>10.2f}")

# ── 4. SC8 connection spectrum: neighbors' stage composition ──
print("\n=== 4. SC8 connection spectrum (neighbors stage composition) ===")
nb_stages = {}
for nb in top_nb.index:
    m = obs['malig_subcluster'] == nb
    comp = obs.loc[m, 'progression_stage_v4'].value_counts(normalize=True)
    nb_stages[nb] = {s: comp.get(s, 0) * 100 for s in ['WT', 'CIN', 'Treat', 'Relapse']}
nb_df = pd.DataFrame(nb_stages).T
print(nb_df.round(1).to_string())
nb_df.to_csv(TBL / "SC8_hub_neighbor_stages_v3.csv")

print("\nDONE")
