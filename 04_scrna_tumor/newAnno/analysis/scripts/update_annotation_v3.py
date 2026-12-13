"""
update_annotation_v3.py
=======================
newAnno 注释更新 (v3, 修订):
  将 C13 (leiden==13, 1,138 cells) 注释为 Astrocyte（与 C14 一致）。
  依据: C13 表达画像 = 反应性星形胶质 (Gfap/Serpina3n/Vim 高) + 少突谱系亚群;
        用户决定注释为 Astrocyte。
  同时更新 cell_type_cluster 列。
  输出: 覆盖 newAnno 的 scvi_gpu_final.h5ad
"""
import scanpy as sc
import pandas as pd
from pathlib import Path

H5AD = Path(r"D:\wisp-sci\ScMice\newAnno\stage01_qc_integration\outputs\rds\scvi_gpu_final.h5ad")

print("Loading...")
adata = sc.read_h5ad(H5AD)
print(f"  {adata.n_obs} cells x {adata.n_vars} genes")

# ── Sanity check ──
c13 = adata.obs["leiden"].astype(str) == "13"
print(f"C13 cells: {c13.sum()}")
print(f"  Before — C13 cell_type_refined: {adata.obs.loc[c13, 'cell_type_refined'].value_counts().to_dict()}")

# ── Update cell_type_refined: C13 -> Astrocyte ──
ct_refined = adata.obs["cell_type_refined"].astype(str).copy()
ct_refined.loc[c13] = "Astrocyte"
adata.obs["cell_type_refined"] = pd.Categorical(ct_refined)

# ── Update cell_type_cluster (per-cluster dominant) ──
ct_cluster = adata.obs["cell_type_cluster"].astype(str).copy()
ct_cluster.loc[c13] = "Astrocyte"
adata.obs["cell_type_cluster"] = pd.Categorical(ct_cluster)

# ── is_malignant recompute ──
adata.obs["is_malignant"] = adata.obs["cell_type_refined"] == "Malignant"

# ── Verify ──
print("\nAfter:")
print(f"  C13 cell_type_refined: {adata.obs.loc[c13, 'cell_type_refined'].value_counts().to_dict()}")
print(f"  C13 is_malignant: {adata.obs.loc[c13, 'is_malignant'].sum()} / {c13.sum()}")
print(f"\n  Global cell_type_refined counts:")
print(adata.obs["cell_type_refined"].value_counts().to_string())
print(f"\n  Malignant total: {(adata.obs['cell_type_refined']=='Malignant').sum():,}")

# Cross-tab
print("\n  Cluster x cell_type_refined (key clusters):")
ct = pd.crosstab(adata.obs["leiden"].astype(str), adata.obs["cell_type_refined"])
for cl in ["0", "6", "7", "13", "14"]:
    row = ct.loc[cl]
    dom = row.idxmax()
    print(f"    C{cl}: {dom} (n={row.sum()})")

# ── Save ──
print("\nSaving...")
adata.write(H5AD, compression="gzip")
print(f"  ✓ Saved: {H5AD}")
print("DONE")
