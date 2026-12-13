"""05_pseudotime.py — 四阶段拟时序分析 (scanpy DPT, WT 为 root)

输入: data/02_analyzed.h5ad (log-normalized, 含 harmony neighbors/UMAP/leiden)
方法:
  1) 使用已有 neighbors 图 (X_pca_harmony) 计算 diffusion map
  2) root 细胞 = WT 细胞中 DC1 极值侧 (WT 聚集端)
  3) DPT (n_dcs=10) 得到每个细胞的扩散拟时序
  4) 评估: dpt 与 time 状态的关系, cluster 沿 dpt 的位置 (早期/中期/晚期),
     每个 dpt 分箱的 time 组成, 与 dpt 相关性最高的动态基因
输出: output/tables/05_*.csv, output/figures/05_*.png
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
TIME_COLORS = {"WT": "#3C5488", "CIN": "#E64B35", "Treat": "#00A087", "Relapse": "#F39B7F"}
N_DCS = 10
N_DPT_BINS = 24
N_DYN_GENES = 30

sc.settings.set_figure_params(dpi=150, frameon=False, fontsize=10)
np.random.seed(0)

# ---------------- load ----------------
adata = sc.read_h5ad(os.path.join(DATA, "02_analyzed.h5ad"))
print("Loaded:", adata.shape)
adata.obs["time"] = adata.obs["time"].astype("category").cat.reorder_categories(TIME_ORDER)
adata.obs["leiden"] = adata.obs["leiden"].astype(str)

# 重建 neighbors（02 的 h5ad 未保存 obsp connectivities；参数与 02 完全一致以保证可复现）
print("[neighbors] rebuilding on X_pca_harmony (n_neighbors=15, n_pcs=30)")
sc.pp.neighbors(adata, use_rep="X_pca_harmony", n_neighbors=15, n_pcs=30, random_state=0)

# ---------------- diffusion map ----------------
print("\n[diffmap]")
sc.tl.diffmap(adata, n_comps=15)
dc1 = adata.obsm["X_diffmap"][:, 0]
wt_mask = adata.obs["time"].values == "WT"

# root: WT 聚集端 (WT 平均 DC1 相对全体中位数, 取同侧极值)
wt_side = "low" if np.mean(dc1[wt_mask]) < np.median(dc1) else "high"
if wt_side == "low":
    root_idx = int(np.where(wt_mask)[0][np.argmin(dc1[wt_mask])])
else:
    root_idx = int(np.where(wt_mask)[0][np.argmax(dc1[wt_mask])])
print(f"root cell: {adata.obs_names[root_idx]}, time={adata.obs['time'].values[root_idx]}, DC1 side={wt_side}")

# ---------------- DPT ----------------
print("\n[dpt]")
# scanpy >=1.10: root cell 通过 uns['iroot'] 指定
adata.uns["iroot"] = root_idx
sc.tl.dpt(adata, n_dcs=N_DCS, n_branchings=0)
adata.obs["dpt_pseudotime"] = adata.obs["dpt_pseudotime"].astype(float)
print("dpt range:", adata.obs["dpt_pseudotime"].min().round(4),
      "->", adata.obs["dpt_pseudotime"].max().round(4))

# ---------------- figures ----------------
# 1) UMAP colored by dpt
fig, ax = plt.subplots(figsize=(6.5, 5.5))
sc_ = ax.scatter(adata.obsm["X_umap"][:, 0], adata.obsm["X_umap"][:, 1],
                 c=adata.obs["dpt_pseudotime"].values, s=4, cmap="viridis",
                 rasterized=True)
ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
ax.set_title("Diffusion pseudotime on UMAP", fontsize=11)
cbar = fig.colorbar(sc_, ax=ax, shrink=0.85)
cbar.set_label("DPT pseudotime")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "05_dpt_umap.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 2) dpt distribution by time state
fig, ax = plt.subplots(figsize=(6.5, 4.8))
data = [adata.obs.loc[adata.obs["time"] == t, "dpt_pseudotime"].values for t in TIME_ORDER]
bp = ax.boxplot(data, labels=TIME_ORDER, patch_artist=True, widths=0.55,
                medianprops=dict(color="black", linewidth=1.2))
for patch, c in zip(bp["boxes"], [TIME_COLORS[t] for t in TIME_ORDER]):
    patch.set_facecolor(c); patch.set_alpha(0.75)
ax.set_xlabel("Time state"); ax.set_ylabel("DPT pseudotime")
ax.set_title("DPT pseudotime by time state", fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "05_dpt_by_time.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 3) dpt distribution by cluster (sorted by median)
med = adata.obs.groupby("leiden", observed=True)["dpt_pseudotime"].median()
cl_order = med.sort_values().index.tolist()
fig, ax = plt.subplots(figsize=(7, 4.8))
data = [adata.obs.loc[adata.obs["leiden"] == c, "dpt_pseudotime"].values for c in cl_order]
bp = ax.boxplot(data, labels=cl_order, patch_artist=True, widths=0.6,
                medianprops=dict(color="black", linewidth=1.2))
pal = plt.cm.turbo(np.linspace(0.05, 0.95, len(cl_order)))
for patch, c in zip(bp["boxes"], pal):
    patch.set_facecolor(c); patch.set_alpha(0.8)
ax.set_xlabel("Leiden cluster (sorted by median DPT)")
ax.set_ylabel("DPT pseudotime")
ax.set_title("Cluster ordering along pseudotime", fontsize=11)
ax.tick_params(axis="x", labelsize=8)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "05_dpt_by_cluster.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 4) time composition along dpt (stacked area)
dpt = adata.obs["dpt_pseudotime"].values
bins = pd.cut(dpt, bins=N_DPT_BINS)
comp = pd.crosstab(bins, adata.obs["time"]) / pd.crosstab(bins, adata.obs["time"]).sum(axis=1)
comp = comp.reindex(columns=TIME_ORDER).fillna(0)
fig, ax = plt.subplots(figsize=(8, 4.5))
x = np.arange(len(comp))
bottom = np.zeros(len(comp))
for t in TIME_ORDER:
    ax.fill_between(x, bottom, bottom + comp[t].values, label=t,
                    color=TIME_COLORS[t], alpha=0.9, step="mid")
    bottom += comp[t].values
ax.set_xticks(range(len(comp)))
ax.set_xticklabels([f"{i.left:.2f}" for i in comp.index], fontsize=6, rotation=45)
ax.set_xlabel("DPT pseudotime bin")
ax.set_ylabel("Fraction of cells")
ax.set_title("Time-state composition along pseudotime", fontsize=11)
ax.legend(frameon=False, title="Time state", loc="upper left", bbox_to_anchor=(1.01, 1))
fig.tight_layout()
fig.savefig(os.path.join(FIG, "05_time_composition_along_dpt.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 5) dynamic genes along dpt (top corr genes, smoothed)
X = adata.X
if not scipy.sparse.issparse(X):
    X = scipy.sparse.csr_matrix(X)
# genes expressed in >=5% cells
gene_mask = np.asarray((X > 0).mean(axis=0)).ravel() >= 0.05
expr = X[:, gene_mask]
corrs = []
for i in range(expr.shape[1]):
    g = np.asarray(expr[:, i].todense()).ravel()
    if g.std() == 0:
        corrs.append(0.0)
    else:
        corrs.append(pearsonr(g, dpt)[0])
corrs = np.array(corrs)
genes_all = adata.var_names[gene_mask].tolist()
dyn_idx = np.argsort(-np.abs(corrs))[:N_DYN_GENES]
dyn_genes = [genes_all[i] for i in dyn_idx]
dyn_corrs = [(corrs[i], genes_all[i]) for i in dyn_idx]

# binned mean expression (z-scored per gene)
bin_labels = bins.codes
mat = np.zeros((len(dyn_genes), len(np.unique(bin_labels))))
for gi, i in enumerate(dyn_idx):
    g = np.asarray(expr[:, i].todense()).ravel()
    means = [g[bin_labels == b].mean() for b in sorted(set(bin_labels))]
    v = np.array(means)
    v = (v - v.mean()) / (v.std() + 1e-8)
    mat[gi] = v
fig, ax = plt.subplots(figsize=(7.5, 6.5))
im = ax.imshow(mat, aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2)
ax.set_yticks(range(len(dyn_genes)))
ax.set_yticklabels(dyn_genes, fontsize=7)
ax.set_xticks(range(len(comp)))
ax.set_xticklabels([f"{i.left:.2f}" for i in comp.index], fontsize=6, rotation=45)
ax.set_xlabel("DPT pseudotime bin (WT -> late)")
ax.set_ylabel("Top genes correlated with DPT")
ax.set_title("Dynamic genes along pseudotime (z-scored)", fontsize=11)
cbar = fig.colorbar(im, ax=ax, shrink=0.7)
cbar.set_label("z-score")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "05_dynamic_genes_along_dpt.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# ---------------- tables ----------------
# per-cluster dpt summary + dominant time
cl_sum = adata.obs.groupby("leiden", observed=True)["dpt_pseudotime"].agg(
    n_cells="size", dpt_median="median", dpt_mean="mean", dpt_min="min", dpt_max="max")
ct = pd.crosstab(adata.obs["leiden"], adata.obs["time"], normalize="index") * 100
cl_sum["dominant_time"] = [ct.loc[c].idxmax() for c in cl_sum.index]
cl_sum["dominant_time_pct"] = [ct.loc[c].max() for c in cl_sum.index]
cl_sum = cl_sum.sort_values("dpt_median")
cl_sum.to_csv(os.path.join(TAB, "05_dpt_summary_per_cluster.csv"))

dyn_df = pd.DataFrame(dyn_corrs, columns=["pearson_r_with_dpt", "gene"])
dyn_df.to_csv(os.path.join(TAB, "05_dynamic_genes_along_dpt.csv"), index=False)

# dpt per-cell table (obs names, time, cluster, dpt)
pd.DataFrame({
    "cell": adata.obs_names,
    "time": adata.obs["time"].values,
    "leiden": adata.obs["leiden"].values,
    "dpt_pseudotime": adata.obs["dpt_pseudotime"].values,
}).to_csv(os.path.join(TAB, "05_dpt_per_cell.csv"), index=False)

print("\n[cluster ordering along pseudotime]")
print(cl_sum.round(3).to_string())
print("\n[top dynamic genes]")
print(dyn_df.head(15).to_string(index=False))

# save analyzed object with dpt
adata.write_h5ad(os.path.join(DATA, "05_analyzed_pseudotime.h5ad"))
print("\n[save] data/05_analyzed_pseudotime.h5ad")
print("DONE 05_pseudotime")
