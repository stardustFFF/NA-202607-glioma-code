"""07_relapse_two_components.py — 检验复发"两成分"模型
假设: 复发 = 与 WT 共性的保留成分 + 新分化成分

方法:
- 每 cluster / 每时间状态的平均表达谱(HVG 2000)与 WT 平均谱的 Pearson 相关
- 每细胞: 与 WT / Treat / Relapse 质心平均谱的 Pearson 相关 (HVG)
- 复发细胞散点: r_vs_WT (x) vs r_vs_Treat (y), 恒等线划分"WT-common / Treat-like"
输出: tables/07_*, figures/07_*
"""
import os
import numpy as np
import pandas as pd
import scipy.sparse
import scanpy as sc
from scipy.stats import pearsonr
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
sc.settings.set_figure_params(dpi=150, frameon=False, fontsize=10)
np.random.seed(0)

# ---------------- load ----------------
adata = sc.read_h5ad(os.path.join(DATA, "05_analyzed_pseudotime.h5ad"))
print("Loaded:", adata.shape)

# HVG (02 已计算, 保险起见兜底)
if "highly_variable" not in adata.var.columns:
    sc.pp.highly_variable_genes(adata, n_top_genes=2000, flavor="seurat")
hvg = adata.var_names[adata.var["highly_variable"].values]
print("HVG used:", hvg.shape[0])

X = adata[:, hvg].X
if not scipy.sparse.issparse(X):
    X = scipy.sparse.csr_matrix(X)
X = X.toarray()  # n_cells x 2000

wt_mask = (adata.obs["time"] == "WT").values
treat_mask = (adata.obs["time"] == "Treat").values
rel_mask = (adata.obs["time"] == "Relapse").values

wt_centroid = X[wt_mask].mean(0)
treat_centroid = X[treat_mask].mean(0)
rel_centroid = X[rel_mask].mean(0)


def corr_to(X, c):
    xm = X - X.mean(1, keepdims=True)
    cm = c - c.mean()
    denom = np.linalg.norm(xm, axis=1) * np.linalg.norm(cm)
    return (xm @ cm) / (denom + 1e-12)


r_wt = corr_to(X, wt_centroid)
r_treat = corr_to(X, treat_centroid)
r_rel = corr_to(X, rel_centroid)
print("r_vs_WT range:", r_wt.min().round(3), "-", r_wt.max().round(3))

# ---------------- per-cluster similarity ----------------
clusters = sorted(set(adata.obs["leiden"]), key=int)
rows = []
for cl in clusters:
    m = (adata.obs["leiden"] == cl).values
    prof = X[m].mean(0)
    rows.append({
        "cluster": cl,
        "n_cells": int(m.sum()),
        "r_vs_WT": pearsonr(prof, wt_centroid)[0],
        "r_vs_Treat": pearsonr(prof, treat_centroid)[0],
        "r_vs_Relapse": pearsonr(prof, rel_centroid)[0],
        "dpt_median": float(adata.obs.loc[m, "dpt_pseudotime"].median()),
        "dominant_time": str(adata.obs.loc[m, "time"].value_counts().idxmax()),
        "pct_WT": 100 * float((adata.obs.loc[m, "time"] == "WT").mean()),
        "pct_Relapse": 100 * float((adata.obs.loc[m, "time"] == "Relapse").mean()),
    })
cl_df = pd.DataFrame(rows).sort_values("dpt_median")
cl_df.to_csv(os.path.join(TAB, "07_cluster_similarity_to_states.csv"), index=False)
print("\n[per-cluster similarity]")
print(cl_df.round(3).to_string())

# ---------------- per-cell table ----------------
pd.DataFrame({
    "cell": adata.obs_names,
    "time": adata.obs["time"].values,
    "leiden": adata.obs["leiden"].values,
    "dpt_pseudotime": adata.obs["dpt_pseudotime"].values,
    "r_vs_WT": r_wt, "r_vs_Treat": r_treat, "r_vs_Relapse": r_rel,
}).to_csv(os.path.join(TAB, "07_cell_similarity_to_states.csv"), index=False)

# ---------------- figures ----------------
# 1) cluster similarity to WT/Treat (ordered by DPT)
fig, ax = plt.subplots(figsize=(7.2, 4.8))
xs = np.arange(len(cl_df))
ax.plot(xs, cl_df["r_vs_WT"], marker="o", color="#3C5488", lw=1.6, ms=6, label="r vs WT")
ax.plot(xs, cl_df["r_vs_Treat"], marker="s", color="#00A087", lw=1.2, ms=5, label="r vs Treat")
ax.axhline(0, color="grey", lw=0.8)
ax.set_xticks(xs)
ax.set_xticklabels(cl_df["cluster"], fontsize=9)
ax.set_xlabel("Leiden cluster (sorted by median DPT)")
ax.set_ylabel("Pearson r (mean expression profile)")
ax.set_title("Cluster similarity to WT / Treat programs", fontsize=11)
ax.legend(frameon=False, loc="lower left", fontsize=8)
for i, (_, r) in enumerate(cl_df.iterrows()):
    ax.annotate(f"{r['pct_Relapse']:.0f}%R", (i, r["r_vs_WT"]),
                fontsize=6.5, xytext=(0, 4), textcoords="offset points",
                ha="center", color="#B8542F")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "07_cluster_similarity_to_WT.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 2) UMAP colored by per-cell r vs WT
fig, ax = plt.subplots(figsize=(6.8, 5.6))
sc_ = ax.scatter(adata.obsm["X_umap"][:, 0], adata.obsm["X_umap"][:, 1], c=r_wt, s=3,
                 cmap="coolwarm", vmin=-0.2, vmax=0.8, rasterized=True)
ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
ax.set_title("Per-cell similarity to WT program", fontsize=11)
ax.set_xticks([]); ax.set_yticks([])
cbar = fig.colorbar(sc_, ax=ax, shrink=0.85)
cbar.set_label("Pearson r vs WT")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "07_umap_wt_similarity.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 3) relapse cells: r_wt vs r_treat, colored by cluster (identity line)
rel = (adata.obs["time"] == "Relapse").values
fig, ax = plt.subplots(figsize=(7, 5.8))
cmap = plt.cm.tab10
for i, cl in enumerate(clusters):
    m = rel & (adata.obs["leiden"] == cl).values
    ax.scatter(r_wt[m], r_treat[m], s=2, c=cmap(i % 10), alpha=0.45,
               label=f"C{cl}", rasterized=True)
ax.plot([-0.6, 1.0], [-0.6, 1.0], color="grey", ls="--", lw=0.8)
ax.axvline(0, color="grey", lw=0.6, ls=":"); ax.axhline(0, color="grey", lw=0.6, ls=":")
ax.set_xlabel("r vs WT centroid")
ax.set_ylabel("r vs Treat centroid")
ax.set_title("Relapse cells: WT-common vs Treat-like (identity line)", fontsize=10.5)
ax.legend(frameon=False, fontsize=7, loc="lower right", markerscale=3)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "07_relapse_wt_vs_treat_scatter.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 4) histogram of r_vs_WT by time state
fig, ax = plt.subplots(figsize=(7, 4.6))
for t in TIME_ORDER:
    m = (adata.obs["time"] == t).values
    ax.hist(r_wt[m], bins=40, density=True, alpha=0.45, histtype="stepfilled",
            color={"WT": "#3C5488", "CIN": "#E64B35", "Treat": "#00A087", "Relapse": "#F39B7F"}[t],
            label=f"{t} (n={m.sum():,})")
ax.set_xlabel("Per-cell Pearson r vs WT program")
ax.set_ylabel("Density")
ax.set_title("Distribution of WT-similarity by time state", fontsize=11)
ax.legend(frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "07_hist_r_wt_by_time.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# ---------------- two-component classification for relapse ----------------
rel_df = pd.DataFrame({
    "leiden": adata.obs["leiden"].values[rel],
    "dpt": adata.obs["dpt_pseudotime"].values[rel],
    "r_wt": r_wt[rel], "r_treat": r_treat[rel],
})
# WT-common: r_wt > r_treat; novel: r_wt < r_treat (相对 Treat 更不像 WT)
rel_df["component"] = np.where(rel_df["r_wt"] >= rel_df["r_treat"], "WT-common", "Treat/novel-like")
comp_ct = pd.crosstab(rel_df["leiden"], rel_df["component"])
comp_ct["n"] = comp_ct.sum(axis=1)
comp_ct = comp_ct.sort_values("n", ascending=False)
comp_ct.to_csv(os.path.join(TAB, "07_relapse_two_component_by_cluster.csv"))
print("\n[relapse two-component by cluster]")
print(comp_ct.to_string())

print("\nDONE 07_relapse_two_components")
