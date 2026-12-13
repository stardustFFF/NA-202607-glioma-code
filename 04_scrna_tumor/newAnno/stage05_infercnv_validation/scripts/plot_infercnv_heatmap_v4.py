"""
plot_infercnv_heatmap_v4.py
=============================
完全自定义 inferCNV 热图 (matplotlib imshow)
- 数据: gene_values_cnv (NaN->0), 按染色体分组
- 行: reference / C0 / C6 / C7 (leiden cluster), ref 保留
- 每染色体取均值(细胞x染色体 22 列) 增加信号密度; 同时画基因级局部
- 输出: 01_infercnv_heatmap.{png,pdf}
"""
import scanpy as sc
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import os
from pathlib import Path

OUT = Path(r"D:\wisp-sci\ScMice\newAnno\stage05_infercnv_validation\outputs")
H5AD = OUT / "infercnv_validation.h5ad"
FIGDIR = OUT / "figures"

print("Loading...")
adata = sc.read_h5ad(H5AD)
X = adata.layers["gene_values_cnv"]
Xa = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
Xa = np.nan_to_num(Xa, nan=0.0)
var_chr = adata.var["chromosome"].astype(str).values

# chromosome order (numeric first)
chroms = sorted(set(var_chr), key=lambda c: (not c[3:].isdigit(),
                                             int(c[3:]) if c[3:].isdigit() else 99))
chroms = [c for c in chroms if c.startswith("chr")]

# per-chromosome mean CNV per cell -> (n_cells, n_chrom)
mat = np.zeros((Xa.shape[0], len(chroms)))
for j, ch in enumerate(chroms):
    col = var_chr == ch
    if col.sum() > 0:
        mat[:, j] = Xa[:, col].mean(axis=1)

print(f"Chromosome-mean CNV matrix: {mat.shape}, nonzero={np.mean(mat != 0):.3f}")
print(f"Range: [{mat.min():.3f}, {mat.max():.3f}]")

# ── subsample per group ──
rng = np.random.default_rng(42)
ref_idx = np.where(adata.obs["cnv_group"] == "reference")[0]
c0 = np.where(adata.obs["leiden"] == "0")[0]
c6 = np.where(adata.obs["leiden"] == "6")[0]
c7 = np.where(adata.obs["leiden"] == "7")[0]
sel = np.concatenate([
    rng.choice(ref_idx, min(2000, len(ref_idx)), replace=False),
    rng.choice(c0, min(1500, len(c0)), replace=False),
    rng.choice(c6, min(800, len(c6)), replace=False),
    c7,
])
labels = np.where(adata.obs["cnv_group"].values[sel] == "reference", "reference",
                  "C" + adata.obs["leiden"].astype(str).values[sel])
M = mat[sel]
print(f"Plot matrix: {M.shape}")

# order: reference, C0, C6, C7 (with group boundaries)
grp_order = ["reference", "C0", "C6", "C7"]
M_sorted, labels_sorted = [], []
boundaries = [0]
for g in grp_order:
    m = labels == g
    M_sorted.append(M[m]); labels_sorted.extend(labels[m].tolist())
    boundaries.append(boundaries[-1] + int(m.sum()))
M = np.vstack(M_sorted)
n_rows = M.shape[0]

fig, ax = plt.subplots(figsize=(20, 12), facecolor="white")
norm = TwoSlopeNorm(vmin=-max(abs(M.min()), abs(M.max())), vcenter=0,
                    vmax=max(abs(M.min()), abs(M.max())))
im = ax.imshow(M, aspect="auto", cmap="RdBu_r", norm=norm, interpolation="nearest")

# group separators + labels
for b in boundaries[1:-1]:
    ax.axhline(b - 0.5, color="black", lw=1.0)
mid = [(boundaries[i] + boundaries[i+1]) / 2 for i in range(len(grp_order))]
ax.set_yticks(mid)
ax.set_yticklabels([f"{g} (n={boundaries[i+1]-boundaries[i]:,})" for i, g in enumerate(grp_order)],
                   fontsize=11)
ax.set_xticks(range(len(chroms)))
ax.set_xticklabels(chroms, rotation=90, fontsize=9)

# group colour bar for the row annotation
row_colors = []
grp_colors = {"reference": "#7F7F7F", "C0": "#E41A1C", "C6": "#4DBBD5", "C7": "#FFD92F"}
for l in labels_sorted:
    row_colors.append(grp_colors[l])
ax2 = ax.twinx()
ax2.set_ylim(ax.get_ylim())
ax2.set_yticks([])
cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
cb.set_label("mean CNV (log2, ref-centred)", fontsize=11)

ax.set_title("inferCNV chromosome-level CNV — C0/C6/C7 vs WT-immune reference (ref retained)",
             fontsize=14, fontweight="bold")
for ext in ["png", "pdf"]:
    fig.savefig(FIGDIR / f"01_infercnv_heatmap.{ext}", dpi=200,
                bbox_inches="tight", facecolor="white")
plt.close()
print("Heatmap saved.")

# ── CNV score distribution ──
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
