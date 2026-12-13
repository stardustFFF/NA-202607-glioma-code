"""
Stage06 V3 · Step 1 — Rebuild malignant subset (C0+C6+C7)
==============================================================
Produces: malignant_subset_v3.h5ad  (53,265 cells × 17,434 genes, 16 subclusters)

What it does:
  1. Subset full dataset to leiden clusters 0, 6, 7
     (C13 removed from malignant set — re-annotated as Astrocyte)
  2. Add progression_stage_v4 (WT / CIN / Treat / Relapse)
  3. Neighbors (scVI latent, 50 neighbors) + UMAP
  4. Subclustering: Leiden r=1.0 → 16 subclusters (SC0–SC15)
  5. Neftel four-state classification (NPC/OPC/AC/MES)
  6. Senescence scores: SenMayo, Senescence_Classic, CIN70, SASP
  7. PAGA on subclusters
  8. Diffusion map + DPT (WT-rooted)
  9. Export HVG matrix + metadata for Monocle3 (R)
 10. Save h5ad

Dependencies: scanpy, pandas, numpy, scikit-learn, scipy, anndata
Runtime: ~3–5 minutes
"""
import scanpy as sc
import pandas as pd
import numpy as np
from scipy.io import mmwrite
from scipy.sparse import issparse
from sklearn.metrics import pairwise_distances
import warnings
warnings.filterwarnings('ignore')

SEED = 42
OUT_DIR = "newAnno/stage06_malignant_subcluster/outputs"
RDS_DIR  = "newAnno/stage01_qc_integration/outputs/rds"

# ═══════════════════════════════════════════════════════════
# Step 1 – Load & subset
# ═══════════════════════════════════════════════════════════
print("=" * 60)
print("Step 1: Load and subset (C0 + C6 + C7 + C13)")
print("=" * 60)

full = sc.read_h5ad(f"{RDS_DIR}/scvi_gpu_final.h5ad")
malig = full[full.obs['leiden'].isin(['0', '6', '7'])].copy()
print(f"Malignant subset: {malig.shape[0]} cells × {malig.shape[1]} genes")

# progression_stage_v4
group_map = {'Wildtype': 'WT', 'CIN': 'CIN', 'Treat': 'Treat', 'Relapse': 'Relapse'}
malig.obs['progression_stage_v4'] = (
    malig.obs['group'].map(group_map).astype('category')
)
malig.obs['progression_stage_v4'] = malig.obs['progression_stage_v4'].cat.reorder_categories(
    ['WT', 'CIN', 'Treat', 'Relapse']
)
print(f"Stages: {dict(malig.obs['progression_stage_v4'].value_counts())}")

# Track original leiden cluster
malig.obs['orig_cluster'] = malig.obs['leiden'].copy()

# ═══════════════════════════════════════════════════════════
# Step 2 – Neighbors & UMAP  (reuse scVI latent)
# ═══════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("Step 2: Neighbors + UMAP")
print("=" * 60)

sc.pp.neighbors(malig, n_neighbors=50, use_rep='X_scVI', random_state=SEED)
sc.tl.umap(malig, min_dist=0.5, random_state=SEED)
print("UMAP done.")

# ═══════════════════════════════════════════════════════════
# Step 3 – Subclustering  (Leiden r=1.0 → 16 clusters)
# ═══════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("Step 3: Subclustering (Leiden r=1.0)")
print("=" * 60)

sc.tl.leiden(malig, resolution=1.0, key_added='malig_subcluster', random_state=SEED)
# Normalize to SC0..SC15 naming (matching v2 convention used by export_cellchat_v3_sc)
malig.obs['malig_subcluster'] = (
    malig.obs['malig_subcluster'].astype(str).map(lambda x: f"SC{x}").astype('category')
)
n_sc = malig.obs['malig_subcluster'].nunique()
sc_counts = malig.obs['malig_subcluster'].value_counts().sort_index()
for k, v in sc_counts.items():
    print(f"  {k}: {v:>6}")
print(f"Total subclusters: {n_sc}")

# ═══════════════════════════════════════════════════════════
# Step 4 – Neftel four-state classification  (mouse genes)
# ═══════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("Step 4: Neftel classification (mouse gene names)")
print("=" * 60)

neftel_genes_mouse = {
    'NPC': ['Sox2', 'Nes', 'Pax6', 'Hes1', 'Dll3', 'Ascl1', 'Olig2'],
    'OPC': ['Pdgfra', 'Cspg4', 'Olig1', 'Sox10', 'Nkx2-2'],
    'AC':  ['Egfr', 'Gfap', 'Aqp4', 'Vim', 'Cd44', 'Slc1a3'],
    'MES': ['Chi3l1', 'Cd44', 'Vim', 'Timp1', 'Serpine1', 'Fn1', 'Lgals3']
}

for state, genes in neftel_genes_mouse.items():
    avail = [g for g in genes if g in malig.var_names]
    missing = [g for g in genes if g not in malig.var_names]
    sc.tl.score_genes(malig, gene_list=avail, score_name=f'Neftel_{state}_score')
    print(f"  {state}: {len(avail)}/{len(genes)} scored  (missing: {missing})")

neftel_cols = [f'Neftel_{s}_score' for s in ['NPC', 'OPC', 'AC', 'MES']]
malig.obs['Neftel_state'] = (
    malig.obs[neftel_cols].idxmax(axis=1)
    .str.replace('Neftel_', '').str.replace('_score', '')
)
print(f"Neftel states: {dict(malig.obs['Neftel_state'].value_counts())}")

# ═══════════════════════════════════════════════════════════
# Step 5 – Senescence & functional scores  (mouse genes)
# ═══════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("Step 5: Senescence scores (mouse gene names)")
print("=" * 60)

# SenMayo (103 genes → 81 found in mouse)
senmayo_mouse = [
    'Acta2','Ang','Angptl4','Areg','Axl','Bmp2','Ccl1','Ccl11','Ccl13',
    'Ccl2','Ccl20','Ccl24','Ccl26','Ccl3','Ccl4','Ccl5','Ccl7','Ccl8',
    'Cdkn1a','Cdkn2a','Cdkn2b','Cebpb','Col1a1','Col3a1','Csf1','Csf2',
    'Csf3','Ctgf','Cxcl1','Cxcl10','Cxcl11','Cxcl12','Cxcl13','Cxcl14',
    'Cxcl2','Cxcl3','Cxcl5','Cxcl8','Cxcl9','Edn1','Egf','Ereg','Fas',
    'Fgf2','Fgf7','Fn1','Gdf15','Hgf','Icam1','Icam5','Ifna2','Ifng',
    'Igf1','Igfbp1','Igfbp2','Igfbp3','Igfbp4','Igfbp5','Igfbp6','Igfbp7',
    'Il10','Il13','Il15','Il17a','Il18','Il1a','Il1b','Il2','Il6','Il7',
    'Il8','Kitlg','Lama1','Lama3','Lamb1','Lamc1','Map2k1','Mmp1a','Mmp10',
    'Mmp12','Mmp13','Mmp14','Mmp2','Mmp3','Mmp9','Nfkb1','Pdgfa','Pdgfb',
    'Plat','Plau','Serpinb2','Serpine1','Spp1','Tgfa','Tgfb1','Timp1',
    'Timp2','Tnf','Tnfrsf10a','Tnfrsf10b','Tnfrsf11b','Vegfa','Vegfc'
]
avail = [g for g in senmayo_mouse if g in malig.var_names]
sc.tl.score_genes(malig, gene_list=avail, score_name='SenMayo_score')
print(f"  SenMayo:         {len(avail)}/{len(senmayo_mouse)} scored")

# Senescence Classic
sen_classic_mouse = ['Cdkn1a','Cdkn2a','Cdkn2b','Trp53','Rb1','Lmnb1','H2afx','Glb1']
avail = [g for g in sen_classic_mouse if g in malig.var_names]
sc.tl.score_genes(malig, gene_list=avail, score_name='Senescence_Classic_score')
print(f"  SenClassic:      {len(avail)}/{len(sen_classic_mouse)} scored")

# CIN70
cin70_mouse = [
    'Aurka','Aurkb','Birc5','Bub1','Bub1b','Ccna2','Ccnb1','Ccnb2',
    'Cdc20','Cdc6','Cdk1','Cenpa','Cenpe','Cenpf','Cks1b','Dlgap5',
    'Foxm1','Hmmr','Kif11','Kif15','Kif20a','Kif2c','Kif4','Mad2l1',
    'Melk','Mki67','Ncapg','Ndc80','Nek2','Nusap1','Pbk','Plk1',
    'Prc1','Pttg1','Racgap1','Spc25','Top2a','Tpx2','Ttk','Ube2c'
]
avail = [g for g in cin70_mouse if g in malig.var_names]
sc.tl.score_genes(malig, gene_list=avail, score_name='CIN70_score')
print(f"  CIN70:           {len(avail)}/{len(cin70_mouse)} scored")

# SASP
sasp_mouse = [
    'Il6','Il8','Il1a','Il1b','Ccl2','Ccl5','Ccl20','Cxcl1',
    'Cxcl2','Cxcl8','Cxcl10','Mmp1a','Mmp3','Mmp9','Mmp10','Serpine1',
    'Timp1','Vegfa','Csf1','Csf2','Tgfb1','Igfbp3','Igfbp5','Igfbp7'
]
avail = [g for g in sasp_mouse if g in malig.var_names]
sc.tl.score_genes(malig, gene_list=avail, score_name='SASP_score')
print(f"  SASP:            {len(avail)}/{len(sasp_mouse)} scored")

# ═══════════════════════════════════════════════════════════
# Step 6 – PAGA
# ═══════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("Step 6: PAGA on subclusters")
print("=" * 60)

sc.tl.paga(malig, groups='malig_subcluster')
print(f"PAGA connectivities: {malig.uns['paga']['connectivities'].shape}")

# ═══════════════════════════════════════════════════════════
# Step 7 – Diffusion map + DPT  (WT-rooted)
# ═══════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("Step 7: Diffusion map + DPT (WT-rooted)")
print("=" * 60)

sc.tl.diffmap(malig, n_comps=15, random_state=SEED)

# Root at WT centroid
wt_mask = malig.obs['progression_stage_v4'] == 'WT'
wt_idx = np.where(wt_mask)[0]
wt_centroid = malig.obsm['X_diffmap'][wt_mask].mean(axis=0)
dists = pairwise_distances(
    malig.obsm['X_diffmap'][wt_idx], wt_centroid.reshape(1, -1)
).ravel()
root_idx = wt_idx[np.argmin(dists)]
print(f"WT root: {malig.obs_names[root_idx]}")

malig.uns['iroot'] = root_idx
sc.tl.dpt(malig, n_dcs=10)
malig.obs['dpt_wt_root'] = malig.obs['dpt_pseudotime'].values
print(f"DPT range: {malig.obs['dpt_wt_root'].min():.4f} – {malig.obs['dpt_wt_root'].max():.4f}")

# ═══════════════════════════════════════════════════════════
# Step 8 – Export for Monocle3 (R)  (HVG + metadata)
# ═══════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("Step 8: Export for Monocle3")
print("=" * 60)

# HVG selection
sc.pp.highly_variable_genes(malig, n_top_genes=3000, flavor='seurat_v3')
hvg_mask = malig.var['highly_variable']
print(f"HVGs: {hvg_mask.sum()}")

# MatrixMarket
expr = malig[:, hvg_mask].X
if issparse(expr):
    expr = expr.tocsc()
mmwrite(f"{OUT_DIR}/malig_v3_hvg.mtx", expr)

# Gene names & barcodes
pd.DataFrame({'gene': malig.var_names[hvg_mask]}).to_csv(
    f"{OUT_DIR}/malig_v3_hvg_genes.csv", index=False)
pd.DataFrame({'barcode': malig.obs_names}).to_csv(
    f"{OUT_DIR}/malig_v3_barcodes.csv", index=False)

# UMAP + cluster metadata (for Slingshot)
slingshot_df = pd.DataFrame({
    'UMAP1': malig.obsm['X_umap'][:, 0],
    'UMAP2': malig.obsm['X_umap'][:, 1],
    'cluster': malig.obs['malig_subcluster'].values,
    'stage':   malig.obs['progression_stage_v4'].values,
    'orig_cluster': malig.obs['orig_cluster'].values
}, index=malig.obs_names)
slingshot_df.to_csv(f"{OUT_DIR}/malig_v3_umap_meta.csv")

# Metadata
meta_cols = [
    'malig_subcluster', 'progression_stage_v4', 'orig_cluster',
    'Neftel_state', 'SenMayo_score', 'SASP_score', 'CIN70_score',
    'Senescence_Classic_score', 'dpt_wt_root', 'group'
]
malig.obs[meta_cols].to_csv(f"{OUT_DIR}/malig_v3_meta.csv")

# Diffmap coords
pd.DataFrame(
    malig.obsm['X_diffmap'],
    columns=[f'DC{i+1}' for i in range(malig.obsm['X_diffmap'].shape[1])],
    index=malig.obs_names
).to_csv(f"{OUT_DIR}/malig_v3_diffmap.csv")

print("All exports written.")

# ═══════════════════════════════════════════════════════════
# Step 9 – Save h5ad
# ═══════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("Step 9: Save")
print("=" * 60)

out_path = f"{RDS_DIR}/malignant_subset_v3.h5ad"
malig.write_h5ad(out_path)
print(f"Saved: {out_path}")
print(f"Shape: {malig.shape}")
print(f"Subclusters: {malig.obs['malig_subcluster'].nunique()}")
print(f"Score columns: {[c for c in malig.obs.columns if 'score' in c.lower()]}")
print("Done – proceed to trajectory_analysis_v3.R")

