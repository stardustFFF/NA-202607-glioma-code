"""08_velocity.py — scVelo RNA velocity：检验 C1(增殖) 是否从 C7(衰老) 逃逸

输入:
  - resource/looms/{u251_WT,A251,A251_T,A251_R,A251_Tr,A251_Rr}.loom (velocyto spliced/unspliced)
  - data/05_analyzed_pseudotime.h5ad (cell 标注 time/leiden/dpt + UMAP + harmony PCA)
方法:
  1) 读取 6 个 loom，条码转换 sample:barcode(x) -> sample_barcode-1，按 05 h5ad 对齐
  2) scv.pp.filter_and_normalize (min_shared_counts=20, n_top_genes=2000)
  3) scv.pp.moments (n_neighbors=15, n_pcs=30, use_rep=X_pca_harmony)
  4) scv.tl.velocity (stochastic) + velocity_graph + transition_matrix + velocity_confidence
  5) cluster 间 velocity 流向: C7->C1 vs C1->C7 (逃逸方向检验)
输出: tables/08_*, figures/08_*
"""
import os
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
import scanpy as sc
import scvelo as scv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "/home/user/smzy_cell_scRNA"
OUT = os.path.join(ROOT, "pyScCell", "output")
FIG = os.path.join(OUT, "figures")
TAB = os.path.join(OUT, "tables")
DATA = os.path.join(ROOT, "pyScCell", "data")
LOOM_DIR = os.path.join(ROOT, "resource", "looms")
os.makedirs(FIG, exist_ok=True)
os.makedirs(TAB, exist_ok=True)

TIME_ORDER = ["WT", "CIN", "Treat", "Relapse"]
TIME_COLORS = {"WT": "#3C5488", "CIN": "#E64B35", "Treat": "#00A087", "Relapse": "#F39B7F"}
scv.settings.verbosity = 1
scv.settings.set_figure_params(dpi=150, frameon=False, fontsize=10)
np.random.seed(0)

SAMPLES = ["u251_WT", "A251", "A251_T", "A251_R", "A251_Tr", "A251_Rr"]

# ---------------- load reference annotations ----------------
ref = sc.read_h5ad(os.path.join(DATA, "05_analyzed_pseudotime.h5ad"))
print("ref:", ref.shape)
ref.obs["time"] = ref.obs["time"].astype("category").cat.reorder_categories(TIME_ORDER)
ref.obs["leiden"] = ref.obs["leiden"].astype(str)

# ---------------- read looms & align to ref order ----------------
print("\n[read looms]")
spliced_list, unspliced_list, barcode_list = [], [], []
for s in SAMPLES:
    loom_path = os.path.join(LOOM_DIR, f"{s}.loom")
    adl = ad.read_loom(loom_path)
    print(f"  {s}: loom={adl.n_obs}")
    spliced_list.append(adl.layers["spliced"])
    unspliced_list.append(adl.layers["unspliced"])
    for b in adl.obs_names.tolist():
        if ":" in b:
            samp, bc = b.split(":", 1)
        else:
            samp, bc = s, b
        bc = bc[:-1] if bc.endswith("x") else bc
        barcode_list.append(f"{samp}_{bc}-1")

# concat layers (same var order across looms assumed; verify)
var_names = None
for s, adl in zip(SAMPLES, [None]*len(SAMPLES)):
    pass
first = ad.read_loom(os.path.join(LOOM_DIR, f"{SAMPLES[0]}.loom"))
var_names = first.var_names.tolist()

S = sp.vstack(spliced_list).tocsr()
U = sp.vstack(unspliced_list).tocsr()
print("spliced shape:", S.shape, "unspliced:", U.shape)

barcodes = pd.Series(barcode_list)
ref_names = pd.Series(ref.obs_names.tolist())
idx = barcodes[barcodes.isin(set(ref_names))].index
print("aligned cells:", len(idx))
S = S[idx]
U = U[idx]
order = barcodes[idx].tolist()
pos = {b: i for i, b in enumerate(ref_names.tolist())}
order_pos = np.array([pos[b] for b in order])
# 正确重排：S_new[i] 必须对应 ref_names[i]
# order_pos[k] = ref 中 order[k] 的位置；argsort 得到逆排列
inv = np.argsort(order_pos)
S = S[inv]
U = U[inv]
check = np.array_equal(np.array(order)[inv], ref_names.values)
print("final order aligned:", check)
if not check:
    raise RuntimeError("barcode alignment failed after reorder")

velo = ad.AnnData(X=S, layers={"spliced": S, "unspliced": U})
velo.var_names = var_names
velo.obs_names = ref_names.tolist()
velo.obs = ref.obs[["time", "leiden", "dpt_pseudotime", "sample"]].copy()
velo.obsm["X_umap"] = ref.obsm["X_umap"]
velo.obsm["X_pca_harmony"] = ref.obsm["X_pca_harmony"]
print("velo adata:", velo.shape)

# ---------------- scvelo pipeline ----------------
print("\n[filter_and_normalize]")
scv.pp.filter_and_normalize(velo, min_shared_counts=20, n_top_genes=2000)
print("after filter:", velo.shape)

print("\n[moments]")
scv.pp.moments(velo, n_neighbors=15, n_pcs=30, use_rep="X_pca_harmony")

print("\n[velocity estimation (stochastic)]")
scv.tl.velocity(velo, mode="stochastic")

print("\n[velocity graph + confidence]")
scv.tl.velocity_graph(velo)
scv.tl.velocity_confidence(velo)
print("velocity confidence range:",
      velo.obs["velocity_confidence"].min().round(3),
      "-", velo.obs["velocity_confidence"].max().round(3))

# ---------------- transition matrix ----------------
print("\n[transition matrix]")
T = scv.tl.transition_matrix(velo).tocsr()  # row=source, col=target (probability)

clusters = sorted(set(velo.obs["leiden"]), key=int)
cl_arr = velo.obs["leiden"].values
n_cl = len(clusters)
trans = np.zeros((n_cl, n_cl))
for i, ci in enumerate(clusters):
    rows = np.where(cl_arr == ci)[0]
    for j, cj in enumerate(clusters):
        cols = np.where(cl_arr == cj)[0]
        trans[i, j] = T[rows][:, cols].sum() / len(rows)
trans_df = pd.DataFrame(trans, index=[f"C{c}" for c in clusters], columns=[f"C{c}" for c in clusters])
trans_df.to_csv(os.path.join(TAB, "08_cluster_transition_matrix.csv"))

# C7 -> C1 vs C1 -> C7
i7 = clusters.index("7"); i1 = clusters.index("1")
t71 = trans[i7, i1]; t17 = trans[i1, i7]
print(f"\n*** C7->C1 transition prob: {t71:.4f}")
print(f"*** C1->C7 transition prob: {t17:.4f}")
print(f"*** ratio C7->C1 / C1->C7: {t71/max(t17,1e-9):.2f}")
print("\n[full cluster transition matrix]")
print(trans_df.round(4).to_string())
# C7 outgoing breakdown
print("\n[C7 outgoing flows (top)]")
c7_out = trans_df.loc["C7"].sort_values(ascending=False).head(6)
print(c7_out.round(4).to_string())
print("\n[C1 outgoing flows (top)]")
c1_out = trans_df.loc["C1"].sort_values(ascending=False).head(6)
print(c1_out.round(4).to_string())

# per-cluster velocity confidence
conf = velo.obs.groupby("leiden", observed=True)["velocity_confidence"].agg(
    ["mean", "median", "size"])
conf.to_csv(os.path.join(TAB, "08_velocity_confidence_per_cluster.csv"))
print("\n[velocity confidence per cluster]")
print(conf.round(3).to_string())

# ---------------- save intermediate (before figures) ----------------
velo.write_h5ad(os.path.join(DATA, "08_velocity.h5ad"))
print("[save intermediate] data/08_velocity.h5ad")
velo.obs[["time", "leiden", "dpt_pseudotime", "velocity_confidence", "velocity_length", "velocity_genes"]].to_csv(
    os.path.join(TAB, "08_velocity_per_cell.csv"))

# ---------------- figures (manual matplotlib; scvelo 0.3.3 plotting/embedding incompatible with matplotlib 3.10/anndata 0.11) ----------------
pal = [TIME_COLORS[t] for t in TIME_ORDER]

# velocity field on UMAP: expected displacement under transition matrix (robust, no scvelo internals)
print("\n[velocity field via transition matrix expected displacement]")
XU = velo.obsm["X_umap"]
V = np.zeros_like(XU)
for i in range(velo.n_obs):
    row = T[i]
    if row.nnz > 0:
        j = row.indices
        w = row.data
        V[i] = (w[:, None] * (XU[j] - XU[i])).sum(0)
print("velocity field (expected displacement) computed")

rng = np.random.default_rng(0)
n_arrows = 2500
sub = np.sort(rng.choice(velo.n_obs, size=min(n_arrows, velo.n_obs), replace=False))

def draw_stream(ax, color_col, palette_map=None, title="", show_legend=True, scale=2.0):
    cats = velo.obs[color_col].astype(str)
    uniq = list(dict.fromkeys(cats.tolist()))
    for c in uniq:
        m = (cats == c).values
        col = palette_map[c] if palette_map else (plt.cm.tab10(uniq.index(c) % 10))
        ax.scatter(XU[m, 0], XU[m, 1], s=3, c=col, alpha=0.6, rasterized=True, label=c)
    ax.quiver(XU[sub, 0], XU[sub, 1], V[sub, 0], V[sub, 1],
              color="black", alpha=0.55, width=0.0018, scale=scale, headwidth=3, headlength=3)
    ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
    ax.set_title(title, fontsize=11)
    ax.set_xticks([]); ax.set_yticks([])
    if show_legend:
        ax.legend(frameon=False, fontsize=7, loc="center left", bbox_to_anchor=(1.01, 0.5), markerscale=2)

figures_ok = {}

def safe_fig(name, fn):
    try:
        fn()
        figures_ok[name] = True
        print(f"  figure OK: {name}")
    except Exception as e:
        figures_ok[name] = False
        print(f"  figure FAILED: {name}: {type(e).__name__}: {e}")

# 1) velocity on UMAP colored by cluster
def f1():
    fig, ax = plt.subplots(figsize=(7, 5.6))
    draw_stream(ax, "leiden", title="RNA velocity (expected displacement) — Leiden clusters")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "08_velocity_umap_cluster.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
safe_fig("cluster", f1)

# 2) velocity colored by time
def f2():
    fig, ax = plt.subplots(figsize=(7, 5.6))
    draw_stream(ax, "time", palette_map=TIME_COLORS, title="RNA velocity (expected displacement) — time state")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "08_velocity_umap_time.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
safe_fig("time", f2)

# 3) cluster transition bar plot
def f3():
    fig, ax = plt.subplots(figsize=(9, 5.2))
    x = np.arange(n_cl)
    width = 0.8 / n_cl
    for j in range(n_cl):
        ax.bar(x + (j - n_cl / 2) * width, trans[:, j], width=width,
               label=f"C{clusters[j]}", color=plt.cm.tab10(j % 10))
    ax.set_xticks(x)
    ax.set_xticklabels([f"C{c}" for c in clusters], fontsize=9)
    ax.set_xlabel("Source cluster")
    ax.set_ylabel("Transition probability to target cluster")
    ax.set_title("Velocity transition probability (source → target)", fontsize=11)
    ax.legend(frameon=False, fontsize=7, ncol=2, loc="upper left", bbox_to_anchor=(1.01, 1))
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "08_transition_barplot.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
safe_fig("transition_bar", f3)

# 4) transition matrix heatmap (row-normalized)
def f4():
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
safe_fig("transition_heatmap", f4)

# 5) highlight C1 vs C7 on UMAP with velocity arrows
def f5():
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.4))
    for ax, cl in zip(axes, ["1", "7"]):
        m_hi = velo.obs["leiden"].values == cl
        m_lo = ~m_hi
        ax.scatter(XU[m_lo, 0], XU[m_lo, 1], s=2, c="#CCCCCC", alpha=0.4, rasterized=True)
        ax.scatter(XU[m_hi, 0], XU[m_hi, 1], s=5, c="#D62728", alpha=0.8, rasterized=True)
        ax.quiver(XU[sub, 0], XU[sub, 1], V[sub, 0], V[sub, 1],
                  color="black", alpha=0.5, width=0.0018, scale=2.0, headwidth=3, headlength=3)
        ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
        ax.set_title(f"Velocity around cluster C{cl}", fontsize=11)
        ax.set_xticks([]); ax.set_yticks([])
    fig.suptitle("C1 (proliferative) vs C7 (senescent) velocity context", fontsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "08_velocity_c1_c7_context.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
safe_fig("c1_c7_context", f5)

# 6) velocity confidence by cluster boxplot
def f6():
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
safe_fig("confidence", f6)

print("\nfigures completed:", figures_ok)
print("\nDONE 08_velocity")

# ---------------- save ----------------
velo.obs[["time", "leiden", "dpt_pseudotime", "velocity_confidence", "velocity_length", "velocity_genes"]].to_csv(
    os.path.join(TAB, "08_velocity_per_cell.csv"))
velo.write_h5ad(os.path.join(DATA, "08_velocity.h5ad"))
print("\n[save] data/08_velocity.h5ad, tables/08_*")
print("DONE 08_velocity")
