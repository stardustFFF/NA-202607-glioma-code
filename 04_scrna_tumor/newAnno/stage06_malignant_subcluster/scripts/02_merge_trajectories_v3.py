"""
Stage06 V3 · Step 2 — Merge Slingshot & Monocle3 pseudotime back into h5ad
===========================================================================
Run after trajectory_analysis_v3.R completes.
Merges slingshot_pt and monocle3_pseudotime into malignant_subset_v3.h5ad.
"""
import scanpy as sc
import pandas as pd
import numpy as np

OUT_DIR = "newAnno/stage06_malignant_subcluster/outputs"
H5AD_PATH = "newAnno/stage01_qc_integration/outputs/rds/malignant_subset_v3.h5ad"

print("Loading h5ad...")
malig = sc.read_h5ad(H5AD_PATH)
print(f"  {malig.shape}")

# ── Merge Slingshot ──
ss_pt = pd.read_csv(f"{OUT_DIR}/malig_v3_slingshot_pt.csv", index_col=0)
print(f"Slingshot PT: {ss_pt.shape[1]} columns, {ss_pt.shape[0]} rows")
common = malig.obs_names.intersection(ss_pt.index)
print(f"  overlap: {len(common)} / {malig.n_obs}")

for col in ss_pt.columns:
    if col in malig.obs.columns:
        malig.obs.drop(columns=[col], inplace=True)
malig.obs[ss_pt.columns] = ss_pt.loc[malig.obs_names].values

# ── Merge Monocle3 ──
mc_pt = pd.read_csv(f"{OUT_DIR}/malig_v3_monocle3_pt.csv", index_col=0)
mc_pt = mc_pt.replace([np.inf, -np.inf], np.nan)
print(f"Monocle3 PT: {mc_pt.shape[1]} columns, {mc_pt.shape[0]} rows")
malig.obs['monocle3_pseudotime'] = mc_pt.loc[malig.obs_names, 'monocle3_pseudotime'].values

# ── Summary ──
pt_cols = [c for c in malig.obs.columns if any(k in c for k in ['slingshot', 'monocle', 'dpt'])]
print(f"Pseudotime columns: {pt_cols}")

for c in pt_cols:
    vals = malig.obs[c].values
    finite = vals[np.isfinite(vals)]
    print(f"  {c}: {len(finite)} finite, range [{finite.min():.3f}, {finite.max():.3f}]")

malig.write_h5ad(H5AD_PATH)
print(f"\nUpdated h5ad saved: {H5AD_PATH}")

