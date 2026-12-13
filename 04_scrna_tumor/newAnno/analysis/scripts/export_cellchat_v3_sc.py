#!/usr/bin/env python3
"""
export_cellchat_v3_sc.py
========================
Export counts + metadata for CellChat grouped by MALIGNANT SUBCLUSTER (SC) +
NON-MALIGNANT CELL TYPE (per-cluster semantics).

- Malignant cells: 16 subclusters SC0-SC15 from malignant_subset_v3.h5ad
  (54,403 cells, malig_subcluster, Leiden r=1.0)
- Non-malignant cells: per-cluster dominant cell_type_refined of each
  non-malignant leiden cluster (10 types; Plasma_cell/Mast_cell have no
  dominant cluster and are absent)

Group id = "SC0".."SC15" or cell type name  -> 26 groups.
Outputs:
  counts_matrix_v3_sc.csv    (ALL 151,363 cells x genes)
  cell_metadata_v3_sc.csv    (celltype_group, sc_or_type, leiden, group, sample)
"""
import os
import time

import numpy as np
import pandas as pd
import scanpy as sc

FULL = r"D:\wisp-sci\ScMice\newAnno\stage01_qc_integration\outputs\rds\scvi_gpu_final.h5ad"
V3   = r"D:\wisp-sci\ScMice\newAnno\stage01_qc_integration\outputs\rds\malignant_subset_v3.h5ad"
OUT  = r"D:\wisp-sci\ScMice\newAnno\stage04_cell_communication\outputs\cellchat"
CHUNK = 20000
MALIG_CLUSTERS = {"0", "6", "7"}

os.makedirs(OUT, exist_ok=True)
t0 = time.time()

# ── load SC annotation from V3 ─────────────────────────────────────────────
V3 = sc.read_h5ad(V3, backed="r")
sc_map = V3.obs["malig_subcluster"].astype(str).to_dict()   # barcode -> SCxx
print(f"V3: {V3.shape[0]} malignant cells, {len(set(sc_map.values()))} subclusters")
V3.file.close()

# ── load full ──────────────────────────────────────────────────────────────
print(f"Loading {FULL} ...")
adata = sc.read_h5ad(FULL)
print(f"  shape: {adata.shape} ({time.time()-t0:.0f}s)")

obs = adata.obs
# per-cluster type (dominant cell_type_refined, V3 override 0/6/7/13)
cross = obs.groupby(["leiden", "cell_type_refined"], observed=True).size().reset_index(name="n")
dom = cross.loc[cross.groupby("leiden", observed=True)["n"].idxmax()]
cluster_type = dict(zip(dom["leiden"].astype(str), dom["cell_type_refined"].astype(str)))
for cl in MALIG_CLUSTERS:
    cluster_type[cl] = "Malignant"

leiden_s = obs["leiden"].astype(str).values
barcodes = list(obs.index)

# group id per cell
groups = []
for i, bc in enumerate(barcodes):
    if bc in sc_map:
        groups.append(sc_map[bc])                    # SC0..SC15
    else:
        t = cluster_type.get(leiden_s[i], "Other")
        groups.append(t)                              # 10 non-malignant types
groups = np.array(groups)
print(f"Groups: {len(set(groups))}")
print("Group counts (top):")
print(pd.Series(groups).value_counts().head(30).to_string())

# ── export counts (all cells) ──────────────────────────────────────────────
counts_path = os.path.join(OUT, "counts_matrix_v3_sc.csv")
meta_path = os.path.join(OUT, "cell_metadata_v3_sc.csv")
var_names = list(adata.var_names)
n_cells = adata.shape[0]

print("Exporting counts matrix (chunked) ...")
counts = adata.layers["counts"]
with open(counts_path, "w", newline="") as fh:
    fh.write(",".join([""] + var_names) + "\n")
    for i in range(0, n_cells, CHUNK):
        j = min(i + CHUNK, n_cells)
        block = np.asarray(counts[i:j].toarray())
        pd.DataFrame(block, index=barcodes[i:j], columns=var_names).to_csv(fh, header=False)
        print(f"  rows {i}-{j} ({time.time()-t0:.0f}s)")
print(f"Counts done: {os.path.getsize(counts_path)/1e9:.2f} GB")

# ── export metadata ────────────────────────────────────────────────────────
meta = obs[["group", "sample"]].copy()
meta.insert(0, "celltype_group", groups)
meta.insert(1, "sc_or_type", ["SC" if g.startswith("SC") else "type" for g in groups])
meta.insert(2, "leiden", leiden_s)
meta.to_csv(meta_path)
print(f"Metadata done: {meta_path}")
print(f"Total {time.time()-t0:.0f}s")

