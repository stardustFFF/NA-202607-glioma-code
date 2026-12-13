"""
analyze_subcluster_senescence_v3.py
====================================
在新 malignant subcluster (SC0-SC15, C0+C6+C7, 53,265 cells) 中鉴定:
  1. Senescence hub: 各 SC 的 SenMayo/SASP/CIN70/Senescence_Classic 分数
  2. Hub 与其他 SC 的关系: orig_cluster 组成、阶段组成、DPT/伪时间
  3. 通讯度 (CellChat degree 若可用)
输出表格到 newAnno/stage06_malignant_subcluster/outputs/tables/
"""
import scanpy as sc
import pandas as pd
import numpy as np
from pathlib import Path
import warnings
warnings.filterwarnings("ignore")

H5AD = Path(r"D:\wisp-sci\ScMice\newAnno\stage01_qc_integration\outputs\rds\malignant_subset_v3.h5ad")
TBL = Path(r"D:\wisp-sci\ScMice\newAnno\stage06_malignant_subcluster\outputs\tables")
FIG = Path(r"D:\wisp-sci\ScMice\newAnno\stage06_malignant_subcluster\outputs\figures")
FIG_TOP = Path(r"D:\wisp-sci\ScMice\newAnno\figures")
TBL.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)
FIG_TOP.mkdir(parents=True, exist_ok=True)

print("Loading malignant_subset_v3.h5ad ...")
malig = sc.read_h5ad(H5AD)
print(f"  {malig.shape[0]} cells, {malig.obs['malig_subcluster'].nunique()} subclusters")

obs = malig.obs
sc_order = sorted(obs['malig_subcluster'].unique(), key=lambda x: int(x.replace('SC', '')))

sen_cols = ['SenMayo_score', 'SASP_score', 'CIN70_score', 'Senescence_Classic_score',
            'Anti_Apoptotic_score', 'DNA_Repair_score']
available = [c for c in sen_cols if c in obs.columns]
print(f"Senescence columns: {available}")

# ── 1. Per-SC senescence summary ──
summary = pd.DataFrame(index=sc_order)
for c in available:
    summary[c] = [obs.loc[obs['malig_subcluster'] == sc, c].median() for sc in sc_order]
summary['n_cells'] = [int((obs['malig_subcluster'] == sc).sum()) for sc in sc_order]

# Composite senescence score (z-score mean of available modules)
for c in available:
    summary[f'{c}_z'] = (summary[c] - summary[c].mean()) / summary[c].std()
zcols = [f'{c}_z' for c in available]
summary['Senescence_composite_z'] = summary[zcols].mean(axis=1)

# orig cluster composition
for cl in ['0', '6', '7']:
    summary[f'pct_from_C{cl}'] = obs.groupby('malig_subcluster')['orig_cluster'].apply(
        lambda x: (x == cl).mean() * 100).reindex(sc_order).values

# stage composition
for st in ['WT', 'CIN', 'Treat', 'Relapse']:
    summary[f'pct_{st}'] = obs.groupby('malig_subcluster')['progression_stage_v4'].apply(
        lambda x: (x == st).mean() * 100).reindex(sc_order).values

# pseudotime
for pt in ['dpt_wt_root', 'monocle3_pseudotime', 'slingshot_pt']:
    if pt in obs.columns:
        summary[f'{pt}_median'] = obs.groupby('malig_subcluster')[pt].median().reindex(sc_order).values

# CNV
if 'cnv_score' in obs.columns:
    summary['cnv_score_median'] = obs.groupby('malig_subcluster')['cnv_score'].median().reindex(sc_order).values

summary = summary.sort_values('Senescence_composite_z', ascending=False)
print("\n=== Subcluster senescence ranking (by composite z) ===")
cols_show = ['n_cells', 'SenMayo_score', 'SASP_score', 'Senescence_composite_z',
             'pct_from_C0', 'pct_from_C6', 'pct_from_C7', 'pct_WT', 'pct_Relapse', 'dpt_wt_root_median']
cols_show = [c for c in cols_show if c in summary.columns]
print(summary[cols_show].round(3).to_string())

summary.to_csv(TBL / "subcluster_senescence_ranking_v3.csv")

# ── 2. Hub identification ──
print("\n=== Senescence HUB candidates ===")
# Hub = top composite z + strong SenMayo + consistent across modules
rank = summary['Senescence_composite_z']
print("Top 5 by composite z:")
print(summary[['n_cells', 'SenMayo_score', 'SASP_score', 'CIN70_score',
               'Senescence_composite_z']].head(5).round(3).to_string())

# Hub cell fraction (cells with top 10% SenMayo per SC)
thr = np.percentile(obs['SenMayo_score'], 90)
obs['is_sen_high'] = obs['SenMayo_score'] > thr
summary['pct_sen_high'] = obs.groupby('malig_subcluster')['is_sen_high'].mean().reindex(sc_order).values * 100
summary = summary.sort_values('pct_sen_high', ascending=False)
print("\nBy % cells in top-10% SenMayo:")
print(summary[['n_cells', 'pct_sen_high', 'SenMayo_score']].head(6).round(2).to_string())

# ── 3. Save ──
summary.to_csv(TBL / "subcluster_senescence_hub_analysis_v3.csv")
print(f"\nSaved: {TBL / 'subcluster_senescence_hub_analysis_v3.csv'}")
print("DONE")
