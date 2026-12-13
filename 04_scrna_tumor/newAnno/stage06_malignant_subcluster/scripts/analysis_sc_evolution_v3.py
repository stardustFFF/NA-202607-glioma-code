"""
analysis_sc_evolution_v3.py
============================
Subcluster 时序演变分析 (C0+C6+C7, 53,265 cells, SC0-SC15):
  1. SC × stage 组成矩阵 (WT/CIN/Treat/Relapse)
  2. SC × orig_cluster (C0/C6/C7) 来源
  3. Pseudotime 排序 (monocle3 + slingshot + DPT)
  4. PAGA 拓扑 + 阶段加权方向
  5. 衰老轴 (SenMayo/SASP) 与增殖轴 (Mki67) 分数
输出: newAnno/stage06_malignant_subcluster/outputs/tables/sc_evolution_v3.csv
"""
import scanpy as sc
import pandas as pd
import numpy as np
from pathlib import Path
import warnings
warnings.filterwarnings("ignore")

H5AD = Path(r"D:\wisp-sci\ScMice\newAnno\stage01_qc_integration\outputs\rds\malignant_subset_v3.h5ad")
TBL = Path(r"D:\wisp-sci\ScMice\newAnno\stage06_malignant_subcluster\outputs\tables")
TBL.mkdir(parents=True, exist_ok=True)

malig = sc.read_h5ad(H5AD)
obs = malig.obs
sc_order = sorted(obs['malig_subcluster'].unique(), key=lambda x: int(x.replace('SC', '')))

# ── 1. SC x stage composition ──
stage_mat = pd.crosstab(obs['malig_subcluster'], obs['progression_stage_v4'])
stage_mat = stage_mat.reindex(sc_order)
stage_pct = stage_mat.div(stage_mat.sum(axis=1), axis=0) * 100

# ── 2. SC x orig cluster ──
orig_mat = pd.crosstab(obs['malig_subcluster'], obs['orig_cluster'])
orig_mat = orig_mat.reindex(sc_order)
orig_pct = orig_mat.div(orig_mat.sum(axis=1), axis=0) * 100

# ── 3. Pseudotime medians ──
pt_cols = [c for c in ['dpt_wt_root', 'monocle3_pseudotime', 'slingshot_pt'] if c in obs.columns]
pt_med = obs.groupby('malig_subcluster')[pt_cols].median().reindex(sc_order)

# ── 4. Senescence & proliferation axes ──
axes_cols = ['SenMayo_score', 'SASP_score', 'CIN70_score', 'Senescence_Classic_score']
for c in axes_cols:
    if c not in obs.columns:
        axes_cols.remove(c)
# proliferation: Mki67 mean expression per SC
if 'Mki67' in malig.var_names:
    expr = malig[:, 'Mki67'].X.toarray().flatten()
    obs['Mki67_expr'] = expr
    axes_cols.append('Mki67_expr')
med = obs.groupby('malig_subcluster')[axes_cols].median().reindex(sc_order)

# z-score within SC for axis comparability
zcols = {}
for c in axes_cols:
    zcols[c] = (med[c] - med[c].mean()) / med[c].std()

# ── 5. Composite trajectory position (monocle3 rank) ──
evo = pd.DataFrame(index=sc_order)
evo['n_cells'] = obs['malig_subcluster'].value_counts().reindex(sc_order).astype(int)
evo['dominant_stage'] = stage_mat.idxmax(axis=1)
for st in ['WT', 'CIN', 'Treat', 'Relapse']:
    evo[f'pct_{st}'] = stage_pct[st].values
evo['stage_entropy'] = -np.sum(stage_pct.values / 100 * np.log(stage_pct.values / 100 + 1e-9), axis=1)
evo['pct_C0'] = orig_pct['0'].values
evo['pct_C6'] = orig_pct['6'].values if '6' in orig_pct.columns else 0
evo['pct_C7'] = orig_pct['7'].values if '7' in orig_pct.columns else 0
for c in pt_cols:
    evo[f'{c}_median'] = pt_med[c].values
for c in axes_cols:
    evo[f'{c}_median'] = med[c].values
    evo[f'{c}_z'] = zcols[c].values

# monocle3-based trajectory order (early -> late)
evo['monocle3_rank'] = evo['monocle3_pseudotime_median'].rank(method='min')
evo = evo.sort_values('monocle3_pseudotime_median')

print("=== SC evolution table (sorted by monocle3 pseudotime) ===")
show = ['n_cells', 'dominant_stage', 'pct_WT', 'pct_CIN', 'pct_Relapse',
        'pct_C0', 'pct_C6', 'pct_C7',
        'monocle3_pseudotime_median', 'slingshot_pt_median', 'dpt_wt_root_median',
        'SenMayo_score_z', 'SASP_score_z', 'Mki67_expr_z']
show = [c for c in show if c in evo.columns]
print(evo[show].round(3).to_string())

evo.to_csv(TBL / "sc_evolution_v3.csv")
print(f"\nSaved: {TBL / 'sc_evolution_v3.csv'}")
print("DONE")
