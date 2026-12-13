"""02_integrate_cluster.py — Harmony 整合 + PCA/UMAP + Leiden 聚类

输入: data/01_filtered_raw.h5ad (raw counts, 已过滤)
流程: normalize_total(1e4) -> log1p -> HVG(2000, flavor=seurat) -> scale(max_value=10)
      -> PCA(50) -> Harmony(batch=sample) -> neighbors(harmony 30 PCs)
      -> UMAP -> Leiden(resolution=0.6; 同时计算 0.4 与 1.0 供参考)

与 R 工作流 (cell合并多数据集.R) 对齐: harmony 批次变量为 sample(6 个样本)。
"""
import os
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "/home/user/smzy_cell_scRNA"
OUT = os.path.join(ROOT, "pyScCell", "output")
FIG = os.path.join(OUT, "figures")
TAB = os.path.join(OUT, "tables")
DATA = os.path.join(ROOT, "pyScCell", "data")
os.makedirs(FIG, exist_ok=True)
os.makedirs(TAB, exist_ok=True)

TIME_ORDER = ["WT", "CIN", "Treat", "Relapse"]
TIME_COLORS = {"WT": "#3C5488", "CIN": "#E64B35", "Treat": "#00A087", "Relapse": "#F39B7F"}

sc.settings.set_figure_params(dpi=150, frameon=False, fontsize=10)
sc.settings.figdir = FIG
np.random.seed(0)

# ---------------- load ----------------
adata = sc.read_h5ad(os.path.join(DATA, "01_filtered_raw.h5ad"))
print("Loaded:", adata.shape)

# ---------------- normalize & feature selection ----------------
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
adata.raw = adata  # keep raw log-normalized for DE
sc.pp.highly_variable_genes(adata, n_top_genes=2000, flavor="seurat")
print("HVG:", adata.var["highly_variable"].sum())

adata_hvg = adata[:, adata.var["highly_variable"]].copy()
sc.pp.scale(adata_hvg, max_value=10)

# ---------------- PCA + Harmony ----------------
sc.tl.pca(adata_hvg, n_comps=50, svd_solver="arpack", random_state=0)
adata_hvg.obsm["X_pca"] = adata_hvg.obsm["X_pca"]  # keep explicit
print("PCA done: variance ratio (first 10):",
      np.round(adata_hvg.uns["pca"]["variance_ratio"][:10], 4))

import harmonypy
harmony_out = harmonypy.run_harmony(
    adata_hvg.obsm["X_pca"],
    adata_hvg.obs,
    "sample",
    max_iter_harmony=20,
    random_state=0,
    verbose=False,
)
# harmonypy 2.0.0: Z_corr is (n_cells, n_pcs); scanpy 1.10.4 wrapper expects 1.x layout,
# so we assign directly instead of using sc.external.pp.harmony_integrate.
adata_hvg.obsm["X_pca_harmony"] = np.asarray(harmony_out.Z_corr)
print("Harmony done:", adata_hvg.obsm["X_pca_harmony"].shape)

# ---------------- neighbors / UMAP / leiden ----------------
sc.pp.neighbors(adata_hvg, use_rep="X_pca_harmony", n_neighbors=15, n_pcs=30, random_state=0)
sc.tl.umap(adata_hvg, random_state=0)

for res in (0.4, 0.6, 1.0):
    sc.tl.leiden(adata_hvg, resolution=res, key_added=f"leiden_{res}", random_state=0)
    print(f"leiden_{res}: {adata_hvg.obs[f'leiden_{res}'].nunique()} clusters")

adata_hvg.obs["leiden"] = adata_hvg.obs["leiden_0.6"].astype(str)

# attach back the full gene space for DE: store in adata (full) too
adata.obsm = adata_hvg.obsm
adata.uns = adata_hvg.uns
adata.obs["leiden"] = adata_hvg.obs["leiden"].values
adata.obs["leiden_0.4"] = adata_hvg.obs["leiden_0.4"].values
adata.obs["leiden_1.0"] = adata_hvg.obs["leiden_1.0"].values

# ---------------- figures ----------------
# UMAP colored by time state
fig, ax = plt.subplots(figsize=(6.5, 5.5))
sc.pl.umap(adata_hvg, color="time", palette=TIME_COLORS, ax=ax, show=False,
           title="UMAP colored by time state", size=4)
ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
fig.savefig(os.path.join(FIG, "02_umap_time.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# UMAP colored by sample
fig, ax = plt.subplots(figsize=(6.5, 5.5))
sc.pl.umap(adata_hvg, color="sample", ax=ax, show=False,
           title="UMAP colored by sample", size=4)
ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
fig.savefig(os.path.join(FIG, "02_umap_sample.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# UMAP colored by leiden clusters
fig, ax = plt.subplots(figsize=(6.5, 5.5))
sc.pl.umap(adata_hvg, color="leiden", ax=ax, show=False,
           title="UMAP colored by Leiden clusters (res=0.6)", size=4,
           legend_loc="right margin")
ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
fig.savefig(os.path.join(FIG, "02_umap_leiden.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# UMAP faceted by time
fig, axes = plt.subplots(1, 4, figsize=(20, 5))
for ax, t in zip(axes, TIME_ORDER):
    subset = adata_hvg[adata_hvg.obs["time"] == t]
    ax.scatter(subset.obsm["X_umap"][:, 0], subset.obsm["X_umap"][:, 1],
               s=4, c=TIME_COLORS[t], alpha=0.6, rasterized=True)
    ax.set_title(t, fontsize=12)
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_xticks([]); ax.set_yticks([])
fig.suptitle("UMAP faceted by time state", fontsize=13)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "02_umap_time_facet.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# ---------------- tables ----------------
counts = adata_hvg.obs.groupby(["time", "leiden"], observed=True).size().unstack(fill_value=0)
counts.to_csv(os.path.join(TAB, "02_cell_counts_time_by_cluster.csv"))

# ---------------- save ----------------
adata.write_h5ad(os.path.join(DATA, "02_analyzed.h5ad"))
adata_hvg.write_h5ad(os.path.join(DATA, "02_analyzed_hvg.h5ad"))
print("[save] data/02_analyzed.h5ad", adata.shape)
print("DONE 02_integrate_cluster")
