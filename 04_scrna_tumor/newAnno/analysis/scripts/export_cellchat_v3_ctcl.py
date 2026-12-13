#!/usr/bin/env python3
"""
export_cellchat_v3_ctcl.py  (per-cluster revision)
==================================================
Export counts + metadata for CellChat grouped by PER-CLUSTER annotation.

Per-cluster annotation (V3 semantics, one label per leiden cluster):
  - cluster 0/6/7/13 -> Malignant  (V3 malignant definition C0+C6+C7+C13,
    whole-cluster override, matching malignant_subset_v3.h5ad)
  - other clusters  -> dominant cell_type_refined of that cluster
Group id = f"{cluster_type}_{leiden}"  (18 groups, all n>=10)

Outputs:
  counts_matrix_v3_ctcl.csv    (ALL 151,363 cells x genes)
  cell_metadata_v3_ctcl.csv    (celltype_cluster, cluster_type, leiden, group, sample)
"""
import os
import time

import numpy as np
import pandas as pd
import scanpy as sc

RDS = r"D:\wisp-sci\ScMice\newAnno\stage01_qc_integration\outputs\rds\scvi_gpu_final.h5ad"
OUT = r"D:\wisp-sci\ScMice\newAnno\stage04_cell_communication\outputs\cellchat"
MALIG_CLUSTERS = {"0", "6", "7"}
CHUNK = 20000

os.makedirs(OUT, exist_ok=True)
t0 = time.time()
print(f"Loading {RDS} ...")
adata = sc.read_h5ad(RDS)
print(f"  shape: {adata.shape} ({time.time()-t0:.0f}s)")

# ── per-cluster type: dominant cell_type_refined per leiden, V3 override ──
obs = adata.obs
cross = obs.groupby(["leiden", "cell_type_refined"], observed=True).size().reset_index(name="n")
dom = cross.loc[cross.groupby("leiden", observed=True)["n"].idxmax()]
cluster_type = dict(zip(dom["leiden"].astype(str), dom["cell_type_refined"].astype(str)))
for cl in MALIG_CLUSTERS:
    cluster_type[cl] = "Malignant"
print("Per-cluster annotation:")
for cl in sorted(cluster_type, key=int):
    print(f"  leiden {cl}: {cluster_type[cl]}  (n={int((obs['leiden'].astype(str)==cl).sum()):,})")

leiden_s = obs["leiden"].astype(str).values
ctcl = np.array([f"{cluster_type[cl]}_{cl}" for cl in leiden_s])
print(f"\nGroups: {len(set(ctcl))}")

# ── Export counts (ALL cells) ──────────────────────────────────────────────
counts_path = os.path.join(OUT, "counts_matrix_v3_ctcl.csv")
meta_path = os.path.join(OUT, "cell_metadata_v3_ctcl.csv")
var_names = list(adata.var_names)
obs_names = list(adata.obs_names)
n_cells = adata.shape[0]

print("Exporting counts matrix (all cells, chunked) ...")
counts = adata.layers["counts"]
with open(counts_path, "w", newline="") as fh:
    fh.write(",".join([""] + var_names) + "\n")
    for i in range(0, n_cells, CHUNK):
        j = min(i + CHUNK, n_cells)
        block = np.asarray(counts[i:j].toarray())
        dfb = pd.DataFrame(block, index=obs_names[i:j], columns=var_names)
        dfb.to_csv(fh, header=False)
        print(f"  rows {i}-{j} ({time.time()-t0:.0f}s)")
print(f"Counts done: {os.path.getsize(counts_path)/1e9:.2f} GB")

# ── Export metadata ────────────────────────────────────────────────────────
meta = obs[["group", "sample"]].copy()
meta.insert(0, "celltype_cluster", ctcl)
meta.insert(1, "cluster_type", [ctcl[i].rsplit("_", 1)[0] for i in range(len(ctcl))])
meta.insert(2, "leiden", leiden_s)
meta.to_csv(meta_path)
print(f"Metadata done: {meta_path}")
print(f"Total {time.time()-t0:.0f}s")

