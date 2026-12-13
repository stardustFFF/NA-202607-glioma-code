"""01_preprocess.py — U251/A251 四时间状态单细胞预处理

读取 6 个样本的 Cell Ranger filtered_feature_bc_matrix (10X mtx)，
合并、QC 指标计算、双阈值过滤（基因数 / 线粒体比例 / 基因 min_cells），
保存过滤后的 raw count h5ad 供下游使用。

样本 -> 时间状态（沿用 R 脚本 cell合并多数据集.R 的映射）:
    u251_WT -> WT, A251 -> CIN, A251_T/A251_R -> Treat, A251_Tr/A251_Rr -> Relapse
"""
import os
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---------------- config ----------------
ROOT = "/home/user/smzy_cell_scRNA"
RAW = os.path.join(ROOT, "rawdata", "2.Summary")
OUT = os.path.join(ROOT, "pyScCell", "output")
FIG = os.path.join(OUT, "figures")
TAB = os.path.join(OUT, "tables")
DATA = os.path.join(ROOT, "pyScCell", "data")
for d in (FIG, TAB, DATA):
    os.makedirs(d, exist_ok=True)

SAMPLE_TIME = {
    "u251_WT": "WT",
    "A251": "CIN",
    "A251_T": "Treat",
    "A251_R": "Treat",
    "A251_Tr": "Relapse",
    "A251_Rr": "Relapse",
}
TIME_ORDER = ["WT", "CIN", "Treat", "Relapse"]
TIME_COLORS = {"WT": "#3C5488", "CIN": "#E64B35", "Treat": "#00A087", "Relapse": "#F39B7F"}

# QC 阈值
MIN_GENES = 200          # 每个细胞最少检测基因数
MAX_GENES = 6000         # 每个细胞最多检测基因数（排除双重体/异常高）
MAX_PCT_MT = 20.0        # 线粒体 reads 比例上限 (%)
MIN_CELLS = 3            # 基因至少在 3 个细胞中表达

# ---------------- read 10x ----------------
adatas = []
for sample, time in SAMPLE_TIME.items():
    mtx_dir = os.path.join(RAW, sample, "filtered_feature_bc_matrix")
    print(f"[read] {sample} <- {mtx_dir}")
    ad = sc.read_10x_mtx(mtx_dir, var_names="gene_symbols", cache=False)
    ad.var_names_make_unique()
    ad.obs_names = [f"{sample}_{bc}" for bc in ad.obs_names]
    ad.obs["sample"] = sample
    ad.obs["time"] = time
    # 仅保留 Gene Expression 特征
    if "feature_types" in ad.var:
        ad = ad[:, ad.var["feature_types"] == "Gene Expression"].copy()
    print(f"    cells={ad.n_obs}, genes={ad.n_vars}")
    adatas.append(ad)

adata = sc.concat(adatas, join="outer")
del adatas
print("Merged shape:", adata.shape)

# ---------------- QC metrics ----------------
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, inplace=True)

qc_cols = ["n_genes_by_counts", "total_counts", "pct_counts_mt"]
qc_before = adata.obs.groupby("sample")[qc_cols].agg(
    cells=("n_genes_by_counts", "size"),
    median_genes=("n_genes_by_counts", "median"),
    median_umis=("total_counts", "median"),
    median_pct_mt=("pct_counts_mt", "median"),
)
print("\n[QC summary before filtering]")
print(qc_before.round(2))
print("\nGlobal quantiles (before filtering):")
print(adata.obs[qc_cols].quantile([0.01, 0.05, 0.5, 0.95, 0.99]).round(2))

# ---------------- QC figures (before filtering) ----------------
sc.settings.set_figure_params(dpi=150, frameon=False, fontsize=10)
palette = [TIME_COLORS[t] for t in TIME_ORDER]

fig, axes = plt.subplots(1, 3, figsize=(15, 4.2))
for ax, col in zip(axes, qc_cols):
    order = TIME_ORDER
    data = [adata.obs.loc[adata.obs["time"] == t, col].values for t in order]
    bp = ax.boxplot(data, labels=order, patch_artist=True, widths=0.6,
                    medianprops=dict(color="black", linewidth=1.2))
    for patch, c in zip(bp["boxes"], palette):
        patch.set_facecolor(c)
        patch.set_alpha(0.75)
    ax.set_title({"n_genes_by_counts": "Genes per cell",
                  "total_counts": "UMI counts per cell",
                  "pct_counts_mt": "Mitochondrial fraction (%)"}[col], fontsize=11)
    ax.set_ylabel({"n_genes_by_counts": "n genes",
                   "total_counts": "n UMIs",
                   "pct_counts_mt": "% mitochondrial"}[col])
    ax.tick_params(axis="x", rotation=0)
    # 限制纵轴到有意义范围并叠加过滤阈值参考线
    if col == "pct_counts_mt":
        ax.set_ylim(0, 20.5)  # 上限略高于阈值线，使虚线可见
        ax.axhline(MAX_PCT_MT, color="grey", lw=1.0, ls="--")
        ax.text(0.02, MAX_PCT_MT - 1.8, f"filter >{MAX_PCT_MT:.0f}%", fontsize=7, color="#333333")
    elif col == "total_counts":
        ax.set_ylim(0, 60000)
    elif col == "n_genes_by_counts":
        ax.axhline(MIN_GENES, color="grey", lw=0.9, ls="--")
        ax.axhline(MAX_GENES, color="grey", lw=0.9, ls="--")
fig.suptitle("QC metrics by time state (before filtering)", fontsize=12, y=1.02)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "01_qc_violin_before_filter.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# scatter: total_counts vs n_genes colored by pct_mt
fig, ax = plt.subplots(figsize=(7, 5.5))
sc_ = ax.scatter(adata.obs["total_counts"], adata.obs["n_genes_by_counts"],
                 c=adata.obs["pct_counts_mt"], s=2, cmap="viridis", rasterized=True)
ax.set_xlabel("UMI counts per cell")
ax.set_ylabel("Genes per cell")
ax.set_title("UMI vs genes colored by % mitochondrial (before filtering)", fontsize=11)
cb = fig.colorbar(sc_, ax=ax, label="% mitochondrial")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "01_qc_scatter_before_filter.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# ---------------- filtering ----------------
n_before = adata.n_obs
sc.pp.filter_cells(adata, min_genes=MIN_GENES)
sc.pp.filter_cells(adata, max_genes=MAX_GENES)
adata = adata[adata.obs["pct_counts_mt"] < MAX_PCT_MT, :].copy()
sc.pp.filter_genes(adata, min_cells=MIN_CELLS)
n_after = adata.n_obs
print(f"\n[filter] cells {n_before} -> {n_after} ({100*(n_after/n_before):.1f}% kept); "
      f"genes {adata.n_vars}")

qc_after = adata.obs.groupby("sample")[qc_cols].agg(
    cells=("n_genes_by_counts", "size"),
    median_genes=("n_genes_by_counts", "median"),
    median_umis=("total_counts", "median"),
    median_pct_mt=("pct_counts_mt", "median"),
)
print("\n[QC summary after filtering]")
print(qc_after.round(2))

# ---------------- save tables ----------------
qc_before.columns = pd.MultiIndex.from_tuples([("before", c) for c in qc_before.columns])
qc_after.columns = pd.MultiIndex.from_tuples([("after", c) for c in qc_after.columns])
qc_table = pd.concat([qc_before, qc_after], axis=1)
qc_table.to_csv(os.path.join(TAB, "01_qc_summary_per_sample.csv"))

# ---------------- save filtered raw counts ----------------
adata.write_h5ad(os.path.join(DATA, "01_filtered_raw.h5ad"))
print(f"[save] {DATA}/01_filtered_raw.h5ad  shape={adata.shape}")
print("DONE 01_preprocess")
