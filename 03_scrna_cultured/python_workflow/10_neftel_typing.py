"""10_neftel_typing.py — Neftel 2019 (Cell) GBM 细胞状态分型
判断 WT → CIN → Treat → Relapse 进程中的肿瘤分型 (NPC/OPC/AC/MES) 变化

方法: 对四个状态的核心标志基因集做 sc.tl.score_genes (log-normalized X, 与 03/06 一致)，
      每个细胞取 4 个评分最高者为该细胞分型；另计算 clarity = max - 次高 (可塑性/混合性指标)。
基因集来源: Neftel et al., Cell 2019, "An Integrative Model of Cellular States..." (Table S2 核心标志),
           取文献中广泛引用的核心基因 (本研究为 U251/A251 细胞系, 注释见 README)。

输出: tables/10_* (逐细胞分型、按 time/cluster/DPT bin 的分型组成), figures/10_*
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
STATE_ORDER = ["NPC", "OPC", "AC", "MES"]
STATE_COLORS = {"NPC": "#4E79A7", "OPC": "#F28E2B", "AC": "#59A14F", "MES": "#E15759"}
N_BINS = 24

sc.settings.set_figure_params(dpi=150, frameon=False, fontsize=10)
np.random.seed(0)

# ---------------- Neftel 2019 canonical core signatures ----------------
NEFTEL = {
    "NPC": ["SOX2", "SOX4", "SOX11", "DCX", "NCAM1", "STMN2", "TUBB3", "GAP43",
            "DLL3", "ASCL1", "PAX6", "MAP2", "NEFL", "NEFM", "BEX1", "BEX2",
            "CEND1", "DPYSL3", "DPYSL5", "ELAVL4", "RTN1", "SYT1", "OLIG2"],
    "OPC": ["PDGFRA", "OLIG1", "OLIG2", "SOX6", "PCDH15", "BCAN", "PTPRZ1",
            "LHFPL3", "C1QL1", "APOD", "MOBP", "PLP1", "MBP", "MAG", "CNP",
            "MOG", "CLDN11", "GPR17", "TNR", "CSPG4", "ST18", "SOX10"],
    "AC":  ["GFAP", "AQP4", "S100B", "CLU", "SPARCL1", "APOE", "GPM6B", "ATP1B2",
            "SLC1A3", "SLC1A2", "GLUL", "F3", "GJA1", "NDRG2", "ALDH1L1",
            "S100A6", "S100A11", "S100A16", "S100A10", "AQP1"],
    "MES": ["VIM", "CD44", "CHI3L1", "OSMR", "STAT3", "TGFBI", "PLAUR",
            "SERPINE1", "ANXA1", "ANXA2", "LGALS1", "LGALS3", "EMP3", "TGM2",
            "TIMP1", "MMP14", "FN1", "SPARC", "SPP1", "LOX", "CTGF", "C1S", "C3",
            "TAP1", "CST3"],
}

# ---------------- load ----------------
adata = sc.read_h5ad(os.path.join(DATA, "05_analyzed_pseudotime.h5ad"))
print("Loaded:", adata.shape)
adata.obs["time"] = adata.obs["time"].astype("category").cat.reorder_categories(TIME_ORDER)
adata.obs["leiden"] = adata.obs["leiden"].astype(str)

# ---------------- score 4 states ----------------
for st in STATE_ORDER:
    genes = [g for g in NEFTEL[st] if g in adata.var_names]
    print(f"{st}: {len(genes)}/{len(NEFTEL[st])} genes present")
    sc.tl.score_genes(adata, gene_list=genes, score_name=f"neftel_{st}",
                      use_raw=False, random_state=0)

score_cols = [f"neftel_{s}" for s in STATE_ORDER]
S = adata.obs[score_cols].values
neftel_state = [STATE_ORDER[i] for i in np.argmax(S, axis=1)]
s_sorted = np.sort(S, axis=1)
clarity = s_sorted[:, -1] - s_sorted[:, -2]
adata.obs["neftel_state"] = pd.Categorical(neftel_state, categories=STATE_ORDER, ordered=True)
adata.obs["neftel_clarity"] = clarity
print("\ncell state counts:", adata.obs["neftel_state"].value_counts().to_dict())

# ---------------- tables ----------------
# per-cell
adata.obs[["time", "leiden", "dpt_pseudotime"] + score_cols +
          ["neftel_state", "neftel_clarity"]].to_csv(os.path.join(TAB, "10_neftel_per_cell.csv"))

# time x state
ct_time = pd.crosstab(adata.obs["time"], adata.obs["neftel_state"])
ct_time = ct_time.reindex(columns=STATE_ORDER).fillna(0).astype(int)
ct_time.to_csv(os.path.join(TAB, "10_neftel_counts_time.csv"))
ct_time_pct = ct_time.div(ct_time.sum(axis=1), axis=0) * 100
ct_time_pct.to_csv(os.path.join(TAB, "10_neftel_pct_time.csv"))
print("\n[time x state counts]")
print(ct_time.to_string())
print("\n[time x state %]")
print(ct_time_pct.round(1).to_string())

# cluster x state
ct_cl = pd.crosstab(adata.obs["leiden"], adata.obs["neftel_state"])
ct_cl = ct_cl.reindex(columns=STATE_ORDER).fillna(0).astype(int)
ct_cl.to_csv(os.path.join(TAB, "10_neftel_counts_cluster.csv"))
ct_cl_pct = ct_cl.div(ct_cl.sum(axis=1), axis=0) * 100
ct_cl_pct.to_csv(os.path.join(TAB, "10_neftel_pct_cluster.csv"))
print("\n[cluster x state %]")
print(ct_cl_pct.round(1).to_string())

# DPT bin x state
dpt = adata.obs["dpt_pseudotime"].values
bins = pd.cut(dpt, bins=N_BINS)
ct_dpt = pd.crosstab(bins, adata.obs["neftel_state"])
ct_dpt = ct_dpt.reindex(columns=STATE_ORDER).fillna(0)
ct_dpt_pct = ct_dpt.div(ct_dpt.sum(axis=1), axis=0) * 100
ct_dpt_pct.index = [f"{iv.left:.2f}" for iv in ct_dpt_pct.index]
ct_dpt_pct.to_csv(os.path.join(TAB, "10_neftel_pct_along_dpt.csv"))

# per-cluster median scores
cl_med = adata.obs.groupby("leiden", observed=True)[score_cols].median()
cl_med.to_csv(os.path.join(TAB, "10_neftel_score_median_cluster.csv"))

# ---------------- figures ----------------
# 1) state composition by time (stacked bar)
fig, ax = plt.subplots(figsize=(7, 4.8))
bottom = np.zeros(len(TIME_ORDER))
for st in STATE_ORDER:
    ax.bar(range(len(TIME_ORDER)), ct_time_pct[st].values, bottom=bottom,
           label=st, color=STATE_COLORS[st], width=0.6)
    bottom += ct_time_pct[st].values
ax.set_xticks(range(len(TIME_ORDER)))
ax.set_xticklabels(TIME_ORDER, fontsize=10)
ax.set_ylabel("Fraction of cells (%)")
ax.set_title("Neftel 2019 state composition by time state", fontsize=11)
ax.legend(frameon=False, bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=9)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "10_neftel_composition_by_time.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 2) state composition along DPT (stacked area)
fig, ax = plt.subplots(figsize=(8, 4.6))
x = np.arange(len(ct_dpt_pct))
bottom = np.zeros(len(ct_dpt_pct))
for st in STATE_ORDER:
    ax.fill_between(x, bottom, bottom + ct_dpt_pct[st].values, label=st,
                    color=STATE_COLORS[st], alpha=0.9, step="mid")
    bottom += ct_dpt_pct[st].values
ax.set_xticks(range(len(ct_dpt_pct)))
ax.set_xticklabels(ct_dpt_pct.index, fontsize=6, rotation=45)
ax.set_xlabel("DPT pseudotime bin (WT root -> late)")
ax.set_ylabel("Fraction of cells (%)")
ax.set_ylim(0, 100)
ax.set_title("Neftel state composition along pseudotime", fontsize=11)
ax.legend(frameon=False, bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "10_neftel_along_dpt.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 3) UMAP colored by state
fig, ax = plt.subplots(figsize=(6.8, 5.6))
for st in STATE_ORDER:
    m = (adata.obs["neftel_state"] == st).values
    ax.scatter(adata.obsm["X_umap"][m, 0], adata.obsm["X_umap"][m, 1],
               s=3, c=STATE_COLORS[st], alpha=0.65, label=st, rasterized=True)
ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
ax.set_title("Neftel 2019 cell states on UMAP", fontsize=11)
ax.set_xticks([]); ax.set_yticks([])
ax.legend(frameon=False, fontsize=9, loc="center left", bbox_to_anchor=(1.01, 0.5), markerscale=2)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "10_neftel_umap.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 4) per-cluster state composition (stacked, sorted by median DPT)
dpt_med = adata.obs.groupby("leiden", observed=True)["dpt_pseudotime"].median()
cl_order = dpt_med.sort_values().index.tolist()
ct_cl_plot = ct_cl_pct.reindex(cl_order)
fig, ax = plt.subplots(figsize=(8, 4.8))
bottom = np.zeros(len(cl_order))
for st in STATE_ORDER:
    ax.bar(range(len(cl_order)), ct_cl_plot[st].values, bottom=bottom,
           label=st, color=STATE_COLORS[st], width=0.7)
    bottom += ct_cl_plot[st].values
ax.set_xticks(range(len(cl_order)))
ax.set_xticklabels([f"C{c}" for c in cl_order], fontsize=9)
ax.set_xlabel("Leiden cluster (sorted by median DPT)")
ax.set_ylabel("Fraction of cells (%)")
ax.set_title("Neftel state composition by cluster (DPT-ordered)", fontsize=11)
ax.legend(frameon=False, bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "10_neftel_by_cluster.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 5) state score heatmap per cluster (z-scored medians)
fig, ax = plt.subplots(figsize=(6.5, 3.8))
mat = cl_med.reindex(cl_order).values
mat = (mat - mat.mean(0)) / (mat.std(0) + 1e-8)
im = ax.imshow(mat.T, aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2)
ax.set_yticks(range(len(STATE_ORDER))); ax.set_yticklabels(STATE_ORDER, fontsize=9)
ax.set_xticks(range(len(cl_order))); ax.set_xticklabels([f"C{c}" for c in cl_order], fontsize=8)
ax.set_xlabel("Leiden cluster (DPT-ordered)")
ax.set_title("Neftel state scores per cluster (z-scored median)", fontsize=10.5)
fig.colorbar(im, ax=ax, shrink=0.8, label="z-score")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "10_neftel_score_cluster_heatmap.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 6) clarity distribution by time (state purity / plasticity)
fig, ax = plt.subplots(figsize=(6.8, 4.6))
data = [adata.obs.loc[adata.obs["time"] == t, "neftel_clarity"].values for t in TIME_ORDER]
bp = ax.boxplot(data, labels=TIME_ORDER, patch_artist=True, widths=0.55,
                medianprops=dict(color="black", linewidth=1.2), showfliers=False)
for patch, c in zip(bp["boxes"], [TIME_COLORS[t] for t in TIME_ORDER]):
    patch.set_facecolor(c); patch.set_alpha(0.75)
ax.set_xlabel("Time state"); ax.set_ylabel("State clarity (max score - 2nd)")
ax.set_title("Neftel state clarity by time state", fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "10_neftel_clarity_by_time.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

print("\nDONE 10_neftel_typing")
