"""
stage02_compute_markers_v3.py
=============================
从 newAnno scvi_gpu_final.h5ad (18 clusters) 重新计算 per-cluster marker genes，
覆盖 stage02/outputs/markers/all_cluster_markers.csv（旧版是 26-cluster，需更新）。

输出:
  newAnno/stage02_cell_annotation/outputs/markers/all_cluster_markers.csv
  newAnno/stage02_cell_annotation/outputs/markers/top10_markers_per_cluster.csv
"""
import scanpy as sc
import pandas as pd
from pathlib import Path
import warnings
warnings.filterwarnings("ignore")

H5AD = Path(r"D:\wisp-sci\ScMice\newAnno\stage01_qc_integration\outputs\rds\scvi_gpu_final.h5ad")
MKR_DIR = Path(r"D:\wisp-sci\ScMice\newAnno\stage02_cell_annotation\outputs\markers")
MKR_DIR.mkdir(parents=True, exist_ok=True)

print("Loading h5ad...")
adata = sc.read_h5ad(H5AD)
print(f"  {adata.n_obs} cells, {adata.n_vars} genes, {adata.obs['leiden'].nunique()} clusters")

# Normalize + log1p
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

print("Computing rank_genes_groups (Wilcoxon)...")
sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon",
                        n_genes=200, corr_method="bonferroni")

marker_results = {}
for cluster in adata.obs["leiden"].cat.categories:
    df = sc.get.rank_genes_groups_df(adata, group=cluster, key="rank_genes_groups")
    df["cluster"] = cluster
    marker_results[cluster] = df

markers_all = pd.concat(marker_results.values(), ignore_index=True)
markers_all.to_csv(MKR_DIR / "all_cluster_markers.csv", index=False)
print(f"  OK all_cluster_markers.csv ({len(markers_all)} rows, "
      f"{markers_all['cluster'].nunique()} clusters)")

top10 = markers_all.groupby("cluster").head(10)
top10.to_csv(MKR_DIR / "top10_markers_per_cluster.csv", index=False)
print(f"  OK top10_markers_per_cluster.csv ({len(top10)} rows)")

# Cluster summary
print("\nClusters:")
print(markers_all.groupby("cluster").size().to_string())
print("DONE")

