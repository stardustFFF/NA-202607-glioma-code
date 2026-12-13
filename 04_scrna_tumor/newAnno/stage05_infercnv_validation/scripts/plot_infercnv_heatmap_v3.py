"""
plot_infercnv_heatmap_v3.py
=============================
用 gene_values_cnv layer + sc.pl.heatmap 画 inferCNV 染色体热图
(绕开 infercnvpy 0.6.1 chromosome_heatmap 的 X_cnv-PCA bug)

标注: reference / C0 / C6 / C7 (leiden cluster), ref 行保留
参考系: WT 免疫细胞 (Microglia/Neutrophil/Mast/T/B), 无内皮
输出: 01_infercnv_heatmap.{png,pdf}
"""
import scanpy as sc
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import os
from pathlib import Path

OUT = Path(r"D:\wisp-sci\ScMice\newAnno\stage05_infercnv_validation\outputs")
H5AD = OUT / "infercnv_validation.h5ad"
FIGDIR = OUT / "figures"

print("Loading...")
adata = sc.read_h5ad(H5AD)
print(f"  {adata.shape}, layers: {list(adata.layers.keys())}")
assert "gene_values_cnv" in adata.layers, "gene_values_cnv missing!"

# ── subsample: all reference + up to 1500/800/7322 per cluster ──
rng = np.random.default_rng(42)
ref_idx = np.where(adata.obs["cnv_group"] == "reference")[0]
c0 = np.where(adata.obs["leiden"] == "0")[0]
c6 = np.where(adata.obs["leiden"] == "6")[0]
c7 = np.where(adata.obs["leiden"] == "7")[0]
sel = np.concatenate([
    ref_idx,
    rng.choice(c0, min(1500, len(c0)), replace=False),
    rng.choice(c6, min(800, len(c6)), replace=False),
    c7,
])
adata_plot = adata[sel].copy()
adata_plot.obs_names_make_unique()
adata_plot.obs["cnv_label"] = np.where(adata_plot.obs["cnv_group"] == "reference",
                                       "reference",
                                       "C" + adata_plot.obs["leiden"].astype(str))

# gene-level CNV values (log2-like, reference-centred)
X_cnv = adata_plot.layers["gene_values_cnv"].toarray() if hasattr(
    adata_plot.layers["gene_values_cnv"], "toarray") else np.asarray(adata_plot.layers["gene_values_cnv"])
# NaN-safe: replace NaN with 0 (no CNV signal)
n_nan = np.isnan(X_cnv).sum()
X_cnv = np.nan_to_num(X_cnv, nan=0.0)
print(f"  NaN filled: {n_nan} -> 0")
adata_plot.X = X_cnv  # put into X for sc.pl.heatmap
print(f"  plot matrix: {adata_plot.shape}, nonzero={np.mean(X_cnv != 0):.3f}")

# chromosome groups for var columns
var_chr = adata_plot.var["chromosome"].astype(str).values
chrom_order = sorted(set(var_chr), key=lambda c: (not c[3:].isdigit(), int(c[3:]) if c[3:].isdigit() else 99))
group_labels = []
group_positions = []
for ch in chrom_order:
    pos = np.where(var_chr == ch)[0]
    if len(pos) > 0:
        group_labels.append(ch)
        group_positions.append((pos.min(), pos.max() + 1))

print(f"  chromosome groups: {len(group_labels)}")

# order cells by cnv_label (reference first, then C0/C6/C7)
order = ["reference", "C0", "C6", "C7"]
adata_plot.obs["cnv_label"] = pd.Categorical(adata_plot.obs["cnv_label"],
                                             categories=[o for o in order if o in adata_plot.obs["cnv_label"].unique()])
adata_plot = adata_plot[adata_plot.obs.sort_values("cnv_label").index]

fig = plt.figure(figsize=(26, 16), facecolor="white")
sc.pl.heatmap(
    adata_plot,
    var_names=adata_plot.var_names,
    groupby="cnv_label",
    use_raw=False,
    cmap="RdBu_r",
    show=False,
    swap_axes=False,
    dendrogram=False,
    var_group_labels=group_labels,
    var_group_positions=group_positions,
    figsize=(26, 16),
)
plt.suptitle("inferCNV gene-level heatmap — C0/C6/C7 vs WT-immune reference (ref row retained)",
             fontsize=14, fontweight="bold")
plt.tight_layout(rect=[0, 0, 1, 0.96])
for ext in ["png", "pdf"]:
    fig.savefig(FIGDIR / f"01_infercnv_heatmap.{ext}", dpi=200,
                bbox_inches="tight", facecolor="white")
plt.close()
print("Heatmap saved.")

# ── CNV score distribution (already exists but regenerate with new ref) ──
fig, ax = plt.subplots(figsize=(10, 5), facecolor="white")
colors = {"0": "#E41A1C", "6": "#4DBBD5", "7": "#FFD92F", "reference": "#7f7f7f"}
for label in ["reference", "0", "6", "7"]:
    mask = adata.obs["cnv_group"] == "reference" if label == "reference" else adata.obs["leiden"] == label
    scores = adata.obs.loc[mask, "cnv_score"]
    ax.hist(scores, bins=60, alpha=0.5, label=f"{label} (n={mask.sum():,})",
            color=colors.get(label, "#333333"), density=True)
ax.set_xlabel("CNV Score", fontsize=12)
ax.set_ylabel("Density", fontsize=12)
ax.set_title("CNV Score: C0/C6/C7 vs Reference (WT immune, no endothelial)", fontsize=13)
ax.legend(fontsize=9)
ax.spines[["top", "right"]].set_visible(False)
for ext in ["png", "pdf"]:
    fig.savefig(FIGDIR / f"02_cnv_score_distribution.{ext}", dpi=200,
                bbox_inches="tight", facecolor="white")
plt.close()
print("CNV score distribution saved.")
print("DONE")
