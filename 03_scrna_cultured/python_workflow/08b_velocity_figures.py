"""08b_velocity_figures.py — 从已保存的 08_velocity.h5ad 生成图表与 per-cell 表
（08 主脚本在保存 h5ad 后因缺列 KeyError 中断；本脚本只读 h5ad，不重算 velocity）
"""
import os
import numpy as np
import pandas as pd
import scvelo as scv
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

TIME_COLORS = {"WT": "#3C5488", "CIN": "#E64B35", "Treat": "#00A087", "Relapse": "#F39B7F"}
np.random.seed(0)

import anndata as ad
velo = ad.read_h5ad(os.path.join(DATA, "08_velocity.h5ad"))
print("loaded:", velo.shape)
print("obs cols:", list(velo.obs.columns))
print("uns keys:", list(velo.uns.keys())[:10])
clusters = sorted(set(velo.obs["leiden"]), key=int)
n_cl = len(clusters)
XU = velo.obsm["X_umap"]

# ---------------- transition matrix (recompute, fast) ----------------
T = scv.tl.transition_matrix(velo).tocsr()
cl_arr = velo.obs["leiden"].values
trans = np.zeros((n_cl, n_cl))
for i, ci in enumerate(clusters):
    rows = np.where(cl_arr == ci)[0]
    for j, cj in enumerate(clusters):
        cols = np.where(cl_arr == cj)[0]
        trans[i, j] = T[rows][:, cols].sum() / len(rows)
trans_df = pd.DataFrame(trans, index=[f"C{c}" for c in clusters],
                        columns=[f"C{c}" for c in clusters])
trans_df.to_csv(os.path.join(TAB, "08_cluster_transition_matrix.csv"))

# ---------------- velocity field via expected displacement ----------------
V = np.zeros_like(XU)
for i in range(velo.n_obs):
    row = T[i]
    if row.nnz > 0:
        j = row.indices
        w = row.data
        V[i] = (w[:, None] * (XU[j] - XU[i])).sum(0)

rng = np.random.default_rng(0)
sub = np.sort(rng.choice(velo.n_obs, size=min(2500, velo.n_obs), replace=False))

def draw_stream(ax, color_col, palette_map=None, title="", show_legend=True, scale=2.0):
    cats = velo.obs[color_col].astype(str)
    uniq = list(dict.fromkeys(cats.tolist()))
    for c in uniq:
        m = (cats == c).values
        col = palette_map[c] if palette_map else plt.cm.tab10(uniq.index(c) % 10)
        ax.scatter(XU[m, 0], XU[m, 1], s=3, c=col, alpha=0.6, rasterized=True, label=c)
    ax.quiver(XU[sub, 0], XU[sub, 1], V[sub, 0], V[sub, 1],
              color="black", alpha=0.55, width=0.0018, scale=scale,
              headwidth=3, headlength=3)
    ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
    ax.set_title(title, fontsize=11)
    ax.set_xticks([]); ax.set_yticks([])
    if show_legend:
        ax.legend(frameon=False, fontsize=7, loc="center left",
                  bbox_to_anchor=(1.01, 0.5), markerscale=2)

# 1) cluster
fig, ax = plt.subplots(figsize=(7, 5.6))
draw_stream(ax, "leiden", title="RNA velocity (expected displacement) — Leiden clusters")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "08_velocity_umap_cluster.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 2) time
fig, ax = plt.subplots(figsize=(7, 5.6))
draw_stream(ax, "time", palette_map=TIME_COLORS,
            title="RNA velocity (expected displacement) — time state")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "08_velocity_umap_time.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 3) transition barplot
fig, ax = plt.subplots(figsize=(9, 5.2))
x = np.arange(n_cl)
width = 0.8 / n_cl
for j in range(n_cl):
    ax.bar(x + (j - n_cl / 2) * width, trans[:, j], width=width,
           label=f"C{clusters[j]}", color=plt.cm.tab10(j % 10))
ax.set_xticks(x); ax.set_xticklabels([f"C{c}" for c in clusters], fontsize=9)
ax.set_xlabel("Source cluster")
ax.set_ylabel("Transition probability to target cluster")
ax.set_title("Velocity transition probability (source → target)", fontsize=11)
ax.legend(frameon=False, fontsize=7, ncol=2, loc="upper left", bbox_to_anchor=(1.01, 1))
fig.tight_layout()
fig.savefig(os.path.join(FIG, "08_transition_barplot.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 4) transition heatmap
fig, ax = plt.subplots(figsize=(7, 6))
im = ax.imshow(trans, cmap="viridis", aspect="auto")
ax.set_xticks(range(n_cl)); ax.set_xticklabels([f"C{c}" for c in clusters], fontsize=8)
ax.set_yticks(range(n_cl)); ax.set_yticklabels([f"C{c}" for c in clusters], fontsize=8)
ax.set_xlabel("Target cluster"); ax.set_ylabel("Source cluster")
ax.set_title("Cluster velocity transition matrix", fontsize=11)
fig.colorbar(im, ax=ax, shrink=0.85, label="transition probability")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "08_transition_matrix_heatmap.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 5) C1 vs C7 context
fig, axes = plt.subplots(1, 2, figsize=(13, 5.4))
for ax, cl in zip(axes, ["1", "7"]):
    m_hi = velo.obs["leiden"].values == cl
    m_lo = ~m_hi
    ax.scatter(XU[m_lo, 0], XU[m_lo, 1], s=2, c="#CCCCCC", alpha=0.4, rasterized=True)
    ax.scatter(XU[m_hi, 0], XU[m_hi, 1], s=5, c="#D62728", alpha=0.8, rasterized=True)
    ax.quiver(XU[sub, 0], XU[sub, 1], V[sub, 0], V[sub, 1],
              color="black", alpha=0.5, width=0.0018, scale=2.0,
              headwidth=3, headlength=3)
    ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
    ax.set_title(f"Velocity around cluster C{cl}", fontsize=11)
    ax.set_xticks([]); ax.set_yticks([])
fig.suptitle("C1 (proliferative) vs C7 (senescent) velocity context", fontsize=12)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "08_velocity_c1_c7_context.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 6) confidence boxplot
fig, ax = plt.subplots(figsize=(7, 4.6))
data = [velo.obs.loc[velo.obs["leiden"] == c, "velocity_confidence"].values for c in clusters]
bp = ax.boxplot(data, labels=[f"C{c}" for c in clusters], patch_artist=True, widths=0.6,
                medianprops=dict(color="black", linewidth=1.2), showfliers=False)
for patch, cc in zip(bp["boxes"], [plt.cm.tab10(i % 10) for i in range(n_cl)]):
    patch.set_facecolor(cc); patch.set_alpha(0.7)
ax.set_xlabel("Leiden cluster"); ax.set_ylabel("Velocity confidence")
ax.set_title("Velocity confidence by cluster", fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "08_velocity_confidence_by_cluster.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# ---------------- per-cell table (only existing cols) ----------------
keep = [c for c in ["time", "leiden", "dpt_pseudotime", "velocity_confidence",
                    "velocity_length", "velocity_genes"] if c in velo.obs.columns]
velo.obs[keep].to_csv(os.path.join(TAB, "08_velocity_per_cell.csv"))
print("saved per-cell table with cols:", keep)

# confidence per cluster
conf = velo.obs.groupby("leiden", observed=True)["velocity_confidence"].agg(["mean", "median", "size"])
conf.to_csv(os.path.join(TAB, "08_velocity_confidence_per_cluster.csv"))
print(conf.round(3).to_string())

print("DONE 08b")
