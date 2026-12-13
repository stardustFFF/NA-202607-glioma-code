"""
analyze_SC8_CIN_Treat_v3.py
=============================
分析 SC8 (quiescent/dormant subcluster) 在 CIN 和 Treat 阶段中的作用。

关键问题:
  1. SC8 各阶段细胞数/占比变化 (WT→CIN→Treat→Relapse)
  2. SC8 的静止/衰老特征是否在 CIN/Treat 增强 (SenMayo, SASP, Cdkn1a, Mki67, CNV)
  3. SC8 是否在 Treat 期残留 (治疗抵抗的静止池)?
  4. SC8 vs 非 SC8 恶性细胞在 CIN/Treat 的差异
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

print("Loading ...")
malig = sc.read_h5ad(H5AD)
obs = malig.obs
print(f"  {malig.shape[0]} cells, stages: {dict(obs['progression_stage_v4'].value_counts())}")

# ── 1. SC8 across stages ──
print("\n=== 1. SC8 cell counts & fraction per stage ===")
sc8 = obs['malig_subcluster'] == 'SC8'
print(f"SC8 total: {sc8.sum()} ({sc8.mean()*100:.1f}% of malignant)")
stage_tot = obs['progression_stage_v4'].value_counts()
sc8_by_stage = obs.loc[sc8, 'progression_stage_v4'].value_counts()
for st in ['WT', 'CIN', 'Treat', 'Relapse']:
    n = sc8_by_stage.get(st, 0)
    frac_in_sc8 = n / sc8.sum() * 100 if sc8.sum() else 0
    frac_of_stage = n / stage_tot.get(st, 1) * 100
    print(f"  {st:8s}: n_SC8={n:5d}  | 占SC8 {frac_in_sc8:5.1f}%  | 占该阶段恶性 {frac_of_stage:5.2f}%")

# ── 2. SC8 features by stage ──
print("\n=== 2. SC8 functional features by stage (median) ===")
feat_cols = ['SenMayo_score', 'SASP_score', 'CIN70_score', 'Senescence_Classic_score',
             'dpt_wt_root', 'cnv_score']
for c in feat_cols:
    if c not in obs.columns:
        feat_cols.remove(c)
if 'Mki67' in malig.var_names:
    obs['Mki67_expr'] = malig[:, 'Mki67'].X.toarray().flatten()
    feat_cols.append('Mki67_expr')
for st in ['WT', 'CIN', 'Treat', 'Relapse']:
    m = (obs['malig_subcluster'] == 'SC8') & (obs['progression_stage_v4'] == st)
    if m.sum() < 10:
        print(f"  {st:8s}: n={m.sum():3d}  (too few for stable stats)")
        continue
    row = obs.loc[m, feat_cols].median().round(4)
    print(f"  {st:8s}: n={m.sum():3d}  " + "  ".join(f"{c}={row[c]:.3f}" for c in feat_cols))

# ── 3. SC8 vs non-SC8 within CIN and Treat ──
print("\n=== 3. SC8 vs non-SC8 malignant cells (CIN & Treat) ===")
for st in ['CIN', 'Treat']:
    m_stage = obs['progression_stage_v4'] == st
    m_sc8 = (obs['malig_subcluster'] == 'SC8') & m_stage
    m_rest = m_stage & (obs['malig_subcluster'] != 'SC8')
    if m_sc8.sum() < 5 or m_rest.sum() < 5:
        print(f"  {st}: too few (SC8 n={m_sc8.sum()}, rest n={m_rest.sum()})")
        continue
    print(f"\n  {st}: SC8 n={m_sc8.sum()} vs non-SC8 n={m_rest.sum()}")
    for c in feat_cols:
        a = obs.loc[m_sc8, c].median()
        b = obs.loc[m_rest, c].median()
        from scipy.stats import mannwhitneyu
        try:
            u, p = mannwhitneyu(obs.loc[m_sc8, c], obs.loc[m_rest, c], alternative='two-sided')
            sig = '***' if p < 0.001 else '**' if p < 0.01 else '*' if p < 0.05 else ''
        except Exception:
            p, sig = np.nan, ''
        print(f"    {c:28s}: SC8={a:.4f}  nonSC8={b:.4f}  fold={a/b if b else np.nan:.2f}  p={p:.2e}{sig}")

# ── 4. SC8 markers in CIN vs WT (induction evidence) ──
print("\n=== 4. SC8 key genes: WT vs CIN (induction) ===")
genes = ['Cdkn1a', 'Cdkn2a', 'Mki67', 'Glb1', 'Serpine1', 'Gadd45a', 'Gadd45b', 'Tp53']
valid = [g for g in genes if g in malig.var_names]
for st_a, st_b in [('WT', 'CIN'), ('WT', 'Treat'), ('CIN', 'Relapse')]:
    ma = (obs['malig_subcluster'] == 'SC8') & (obs['progression_stage_v4'] == st_a)
    mb = (obs['malig_subcluster'] == 'SC8') & (obs['progression_stage_v4'] == st_b)
    if ma.sum() < 5 or mb.sum() < 5:
        print(f"  {st_a}->{st_b}: too few (n={ma.sum()},{mb.sum()})")
        continue
    print(f"\n  SC8 {st_a} (n={ma.sum()}) vs {st_b} (n={mb.sum()}):")
    for g in valid:
        xa = malig[ma.values, g].X.toarray().flatten().mean()
        xb = malig[mb.values, g].X.toarray().flatten().mean()
        print(f"    {g:12s}: {st_a}={xa:.3f}  {st_b}={xb:.3f}  log2FC={np.log2((xb+0.01)/(xa+0.01)):.2f}")

# ── 5. Export summary table ──
summary = pd.DataFrame({
    'stage': ['WT', 'CIN', 'Treat', 'Relapse'],
    'SC8_n': [sc8_by_stage.get(s, 0) for s in ['WT', 'CIN', 'Treat', 'Relapse']],
    'SC8_pct_of_stage_malig': [
        sc8_by_stage.get(s, 0) / stage_tot.get(s, 1) * 100 for s in ['WT', 'CIN', 'Treat', 'Relapse']],
})
summary.to_csv(TBL / "SC8_CIN_Treat_analysis_v3.csv", index=False)
print(f"\nSaved: {TBL / 'SC8_CIN_Treat_analysis_v3.csv'}")
print("DONE")
