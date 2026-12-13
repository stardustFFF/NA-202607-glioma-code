#!/usr/bin/env python3
"""
umap_cluster_panels.py
======================
18-panel UMAP small-multiples: each leiden cluster highlighted individually.

- Data: scvi_gpu_final.h5ad (151,363 cells, X_umap, leiden 0-17)
- Colour per-cluster semantics: each cluster coloured with its dominant
  cell type colour (CELLTYPE_COLORS from unified_palette.py).
- Background: all cells light grey (faint), foreground: the cluster.

Writes:
  figures/01_umap_cluster_panels.png            — preview
  stage02_cell_annotation/outputs/figures/01_umap_cluster_panels.pdf — archival
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# --- figure style (portable) ---
# The published style module is resolved at run time instead of being
# pinned to one machine: $FIGURE_STYLE_RUNTIME, then a runtime.py or
# kernel.py shipped inside this repository, then the Wisp skills
# toolchain if installed. When none is found the script still runs,
# with a warning and matplotlib defaults, exactly as the original
# try/except fallback did.
def _load_figure_style():
    import os
    from pathlib import Path

    cands = []
    env = os.environ.get("FIGURE_STYLE_RUNTIME")
    if env:
        cands.append(Path(env))
    here = Path(__file__).resolve()
    for up in here.parents:
        cands.append(up / "figure-style" / "runtime.py")
        cands.append(up / "figure-style" / "kernel.py")
        if up.name == "NA202607_code":
            break
    cands.append(Path.home() / "wisp-science" / "skills"
                 / "figure-style" / "runtime.py")
    for c in cands:
        if c.is_file():
            g = {"__name__": "_figure_style"}
            exec(compile(c.read_text(encoding="utf-8"), str(c), "exec"), g)
            if "apply_figure_style" in g:
                return g["apply_figure_style"]
    return None


_style = _load_figure_style()
if _style is None:
    import sys as _sys
    print("[figure-style] style module not found; matplotlib defaults. "
          "Set FIGURE_STYLE_RUNTIME to reproduce the published look.",
          file=_sys.stderr)

    def apply_figure_style(*a, **k):
        return None
else:
    apply_figure_style = _style
apply_figure_style()

PROJ = r"D:\wisp-sci\ScMice\newAnno"
H5AD = os.path.join(PROJ, "stage01_qc_integration",
                    "outputs", "rds", "scvi_gpu_final.h5ad")
FIGPREV = os.path.join(PROJ, "figures")
FIGARCH = os.path.join(PROJ, "stage02_cell_annotation",
                       "outputs", "figures")
os.makedirs(FIGPREV, exist_ok=True)
os.makedirs(FIGARCH, exist_ok=True)

# per-cluster dominant type (18 clusters, per-cluster semantics)
CLUSTER_TYPE = {
    "0": "Malignant", "1": "Macrophage", "2": "T_cell", "3": "Microglia",
    "4": "Endothelial", "5": "Microglia", "6": "Malignant", "7": "Malignant",
    "8": "Macrophage", "9": "T_cell", "10": "Pericyte", "11": "Macrophage",
    "12": "Endothelial", "13": "Reactive_Astrocyte", "14": "Astrocyte",
    "15": "B_cell", "16": "Neutrophil", "17": "Dendritic",
}
TYPE_COLORS = {
    "Malignant": "#E41A1C", "Macrophage": "#377EB8", "Microglia": "#FF7F00",
    "T_cell": "#4DAF4A", "Endothelial": "#984EA3", "Pericyte": "#A65628",
    "Astrocyte": "#F781BF", "Reactive_Astrocyte": "#F781BF", "B_cell": "#525252", "Neutrophil": "#E69F00",
    "Dendritic": "#00CED1",
}

print("Loading h5ad ...")
import scanpy as sc
adata = sc.read_h5ad(H5AD)
umap = adata.obsm["X_umap"]
leiden = adata.obs["leiden"].astype(str)
print(f"{adata.shape[0]} cells")

clusters = sorted(CLUSTER_TYPE, key=int)
n = len(clusters)  # 18
cols, rows = 6, 3
fig, axes = plt.subplots(rows, cols, figsize=(18, 10.5))
fig.patch.set_facecolor("white")

for k, (ax, cl) in enumerate(zip(axes.ravel(), clusters)):
    ax.set_facecolor("white")
    # background: all cells faint grey
    ax.scatter(umap[:, 0], umap[:, 1], s=0.12, c="#f0f0f0",
               rasterized=True, linewidths=0, alpha=0.6)
    mask = (leiden == cl).values
    col = TYPE_COLORS[CLUSTER_TYPE[cl]]
    ax.scatter(umap[mask, 0], umap[mask, 1], s=0.35, c=col,
               rasterized=True, linewidths=0, alpha=0.9)
    n_cl = int(mask.sum())
    ax.set_title(f"C{cl}  ·  {CLUSTER_TYPE[cl]}  (n={n_cl:,})",
                 fontsize=10, fontweight="bold", pad=4)
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ["top", "right", "left", "bottom"]:
        ax.spines[sp].set_visible(False)

fig.suptitle("Leiden cluster distribution on UMAP (18 clusters, 151,363 cells)",
             fontsize=14, fontweight="bold", y=0.995)
fig.tight_layout(rect=[0, 0, 1, 0.985])

for ext, d in [("png", FIGPREV), ("pdf", FIGARCH)]:
    out = os.path.join(d, "01_umap_cluster_panels." + ext)
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    print(f"saved {out}")
plt.close(fig)




