"""03_de_markers.py — 差异表达与可视化

输入: data/02_analyzed.h5ad (X=raw counts, 含 harmony/UMAP/leiden 结果)
流程: normalize_total(1e4)+log1p 后:
  1) 每个 Leiden cluster (res 0.6) 的 marker 基因 (wilcoxon)
  2) time 状态 vs WT 的差异表达 (CIN, Treat, Relapse vs WT)
  3) 增殖模块评分 (MKI67/TOP2A/CDC20/CCNE1 等) 按 time 展示
  4) 各 time 状态下 cluster 组成比例

输出: output/tables/*.csv, output/figures/03_*.png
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
TOP_N_CLUSTER = 10   # 每个 cluster 保留的 marker 数（表格）
TOP_N_PLOT = 5       # dotplot/heatmap 每 cluster 展示数

sc.settings.set_figure_params(dpi=150, frameon=False, fontsize=10)
np.random.seed(0)

# ---------------- load (X already log-normalized from 02) ----------------
adata = sc.read_h5ad(os.path.join(DATA, "02_analyzed.h5ad"))
print("Loaded:", adata.shape)
print("X is log-normalized counts (from 02); no re-normalization performed")

# ensure categories
adata.obs["time"] = adata.obs["time"].astype("category").cat.reorder_categories(TIME_ORDER)
adata.obs["leiden"] = adata.obs["leiden"].astype(str)

# ---------------- 1) cluster markers ----------------
print("\n[1] rank_genes_groups by leiden (wilcoxon)...")
sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon", use_raw=False)

rows = []
groups = list(dict.fromkeys(adata.obs["leiden"].tolist()))
for grp in groups:
    d = sc.get.rank_genes_groups_df(adata, group=grp)
    d.insert(0, "cluster", grp)
    rows.append(d.head(TOP_N_CLUSTER))
marker_df = pd.concat(rows, ignore_index=True)
marker_df.to_csv(os.path.join(TAB, "03_markers_per_cluster_top10.csv"), index=False)
print("cluster markers saved:", marker_df.shape)

# dotplot top markers per cluster (去重保持顺序)
top_genes = []
for grp in groups:
    d = sc.get.rank_genes_groups_df(adata, group=grp)
    for g in d.head(TOP_N_PLOT)["names"].tolist():
        if g not in top_genes:
            top_genes.append(g)
fig_w = max(10, 0.42 * len(set(top_genes)))
fig, ax = plt.subplots(figsize=(fig_w, 5.5))
sc.pl.dotplot(adata, var_names=top_genes, groupby="leiden", use_raw=False,
              cmap="Reds", standard_scale="var", show=False, ax=ax)
ax.set_title("Top 5 marker genes per Leiden cluster", fontsize=11)
plt.setp(ax.get_xticklabels(), rotation=90, fontsize=7)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "03_dotplot_cluster_markers.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# heatmap top markers (rank_genes_groups_heatmap returns dict of axes; save via gcf)
sc.pl.rank_genes_groups_heatmap(
    adata, n_genes=TOP_N_PLOT, use_raw=False, show=False, cmap="Reds",
    vmin=-2, vmax=2, swap_axes=True, figsize=(7, 10))
plt.gcf().savefig(os.path.join(FIG, "03_heatmap_cluster_markers.png"), dpi=300, bbox_inches="tight")
plt.close(plt.gcf())

# ---------------- 2) time DE vs WT ----------------
print("\n[2] rank_genes_groups by time vs WT (wilcoxon)...")
sc.tl.rank_genes_groups(adata, groupby="time",
                        groups=["CIN", "Treat", "Relapse"], reference="WT",
                        method="wilcoxon", use_raw=False)

time_de_rows = []
for grp in ["CIN", "Treat", "Relapse"]:
    d = sc.get.rank_genes_groups_df(adata, group=grp)
    d.insert(0, "comparison", f"{grp}_vs_WT")
    time_de_rows.append(d.head(200))
time_de_df = pd.concat(time_de_rows, ignore_index=True)
time_de_df.to_csv(os.path.join(TAB, "03_de_time_vs_WT_top200.csv"), index=False)

# summary counts of significant up/down (padj<0.05, |log2FC|>=0.5)
summary = []
for grp in ["CIN", "Treat", "Relapse"]:
    d = sc.get.rank_genes_groups_df(adata, group=grp)
    sig = d[(d["pvals_adj"] < 0.05) & (d["logfoldchanges"].abs() >= 0.5)]
    summary.append({
        "comparison": f"{grp}_vs_WT",
        "n_up": int((sig["logfoldchanges"] > 0).sum()),
        "n_down": int((sig["logfoldchanges"] < 0).sum()),
    })
summary_df = pd.DataFrame(summary)
summary_df.to_csv(os.path.join(TAB, "03_de_summary_updown.csv"), index=False)
print(summary_df.to_string(index=False))

# volcano-style: top DE per comparison (log2FC vs -log10 padj), adjustText 避让
from adjustText import adjust_text

for grp in ["CIN", "Treat", "Relapse"]:
    d = sc.get.rank_genes_groups_df(adata, group=grp)
    d = d.dropna(subset=["logfoldchanges", "pvals_adj"])
    # padj 封顶显示在 1e-50（统计表仍保留真实值）
    d["p_display"] = d["pvals_adj"].clip(lower=1e-50)
    d["nlog10p"] = -np.log10(d["p_display"])
    # x 轴裁剪到 [-10, 10]，离群点不显示但保留统计表
    d_show = d[(d["logfoldchanges"] >= -10) & (d["logfoldchanges"] <= 10)]

    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    ax.scatter(d_show["logfoldchanges"], d_show["nlog10p"], s=4, c="#8C8C8C", alpha=0.6, rasterized=True)
    sig = d_show[(d_show["pvals_adj"] < 0.05) & (d_show["logfoldchanges"].abs() >= 0.5)]
    ax.scatter(sig["logfoldchanges"], sig["nlog10p"], s=6, c="#B8542F", alpha=0.7, rasterized=True)
    ax.axvline(0.5, color="grey", lw=0.8, ls="--"); ax.axvline(-0.5, color="grey", lw=0.8, ls="--")
    ax.axhline(-np.log10(0.05), color="grey", lw=0.8, ls="--")
    ax.set_xlim(-10, 10)
    ax.set_ylim(0, 55)
    # 标注 top5 显著基因（按显著性），用 adjustText 自动避让
    top = d_show.reindex(d_show["nlog10p"].sort_values(ascending=False).index).head(5)
    texts = [ax.annotate(r["names"], (r["logfoldchanges"], r["nlog10p"]),
                         fontsize=7) for _, r in top.iterrows()]
    adjust_text(texts, ax=ax, arrowprops=dict(arrowstyle="-", color="grey", lw=0.6),
                only_move={"points": "y", "text": "xy"}, expand=(1.3, 1.5))
    ax.set_xlabel("log2 fold change vs WT")
    ax.set_ylabel("-log10 adjusted p-value (capped at 1e-50)")
    ax.set_title(f"DE {grp} vs WT (padj<0.05, |log2FC|≥0.5)", fontsize=11)
    ax.text(0.995, 0.015, f"n shown={len(d_show):,}",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=7, color="grey")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, f"03_volcano_{grp}_vs_WT.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)

# ---------------- 3) proliferation score ----------------
PROLIF_GENES = ["MKI67", "TOP2A", "CCNB1", "UBE2C", "BIRC5", "CDC20",
                "CCNE1", "AURKA", "AURKB", "PCNA", "TYMS", "CENPF"]
present = [g for g in PROLIF_GENES if g in adata.var_names]
print(f"\n[3] proliferation score genes present: {len(present)}/{len(PROLIF_GENES)}")
sc.tl.score_genes(adata, gene_list=present, score_name="proliferation_score",
                  use_raw=False, random_state=0)

fig, ax = plt.subplots(figsize=(6.5, 4.8))
data = [adata.obs.loc[adata.obs["time"] == t, "proliferation_score"].values for t in TIME_ORDER]
bp = ax.boxplot(data, labels=TIME_ORDER, patch_artist=True, widths=0.55,
                medianprops=dict(color="black", linewidth=1.2))
for patch, c in zip(bp["boxes"], [TIME_COLORS[t] for t in TIME_ORDER]):
    patch.set_facecolor(c); patch.set_alpha(0.75)
ax.set_xlabel("Time state"); ax.set_ylabel("Proliferation module score")
ax.set_title("Proliferation module score by time state", fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "03_proliferation_score_by_time.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# ---------------- 4) cluster composition by time ----------------
print("\n[4] cluster composition by time...")
ct = pd.crosstab(adata.obs["time"], adata.obs["leiden"], normalize="columns") * 100
ct.to_csv(os.path.join(TAB, "03_cluster_composition_by_time_pct.csv"))
cn = pd.crosstab(adata.obs["time"], adata.obs["leiden"])
cn.to_csv(os.path.join(TAB, "03_cell_counts_time_by_cluster.csv"))

fig, ax = plt.subplots(figsize=(9, 5))
order = [str(i) for i in range(len(groups))]
plot_df = ct[order]
plot_df.T.plot(kind="bar", stacked=True, ax=ax,
               color=[TIME_COLORS[t] for t in plot_df.index], width=0.7)
ax.set_ylabel("Cluster composition (%)")
ax.set_xlabel("Leiden cluster")
ax.set_title("Cluster composition by time state (%)", fontsize=11)
ax.legend(title="Time state", bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)
ax.set_xticks(range(len(order)))
ax.set_xticklabels(order, fontsize=8, rotation=0)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "03_cluster_composition_by_time.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# ---------------- record versions ----------------
import importlib.metadata as im
vers = {
    "scanpy": im.version("scanpy"), "anndata": im.version("anndata"),
    "harmonypy": im.version("harmonypy"), "leidenalg": im.version("leidenalg"),
    "igraph": im.version("igraph"), "numpy": im.version("numpy"),
    "pandas": im.version("pandas"), "scipy": im.version("scipy"),
    "umap-learn": im.version("umap-learn"), "scikit-learn": im.version("scikit-learn"),
    "matplotlib": im.version("matplotlib"),
}
with open(os.path.join(OUT, "python_environment_versions.txt"), "w") as f:
    for k, v in vers.items():
        f.write(f"{k}={v}\n")
print("versions recorded:", vers)

print("DONE 03_de_markers")
