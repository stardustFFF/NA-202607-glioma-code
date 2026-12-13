"""plot_infercnv_heatmap_only.py — 仅重画 inferCNV 热图（复用已算好的 h5ad）"""
import scanpy as sc
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import infercnvpy as icnv
import os

OUT = r"D:\wisp-sci\ScMice\newAnno\stage05_infercnv_validation\outputs"
H5AD = os.path.join(OUT, "infercnv_validation.h5ad")
FIGDIR = os.path.join(OUT, "figures")

print("Loading...")
adata_sub = sc.read_h5ad(H5AD)
print(f"  {adata_sub.shape}, obsm: {list(adata_sub.obsm.keys())}")

rng = np.random.default_rng(42)
ref_idx_all = np.where(adata_sub.obs['cnv_group'] == 'reference')[0]
c0_idx = np.where(adata_sub.obs['leiden'] == '0')[0]
c6_idx = np.where(adata_sub.obs['leiden'] == '6')[0]
c7_idx = np.where(adata_sub.obs['leiden'] == '7')[0]

sample_malig = np.concatenate([
    rng.choice(c0_idx, min(1500, len(c0_idx)), replace=False),
    rng.choice(c6_idx, min(800, len(c6_idx)), replace=False),
    c7_idx,
])
plot_idx = np.concatenate([ref_idx_all, sample_malig])
print(f"Heatmap cells: {len(plot_idx)} (ref={len(ref_idx_all)}, malig={len(sample_malig)})")

adata_plot = adata_sub[plot_idx].copy()
adata_plot.obs_names_make_unique()
lbl = np.where(adata_plot.obs['cnv_group'] == 'reference', 'reference',
               'C' + adata_plot.obs['leiden'].astype(str))
adata_plot.obs['cnv_label'] = lbl

print("Plotting chromosome heatmap...")
fig, ax = plt.subplots(figsize=(26, 16), facecolor='white')
icnv.pl.chromosome_heatmap(
    adata_plot,
    groupby='cnv_label',
    use_rep='cnv',
    dendrogram=False,
    show=False,
    cmap='RdBu_r',
)
plt.suptitle('inferCNV chromosome heatmap — malignant clusters C0/C6/C7 vs WT-immune reference (no endothelial)',
             fontsize=14, fontweight='bold')
plt.tight_layout(rect=[0, 0, 1, 0.96])
for ext in ['png', 'pdf']:
    plt.savefig(os.path.join(FIGDIR, f'01_infercnv_heatmap.{ext}'),
                dpi=200, bbox_inches='tight', facecolor='white')
plt.close()
print("Heatmap saved.")
