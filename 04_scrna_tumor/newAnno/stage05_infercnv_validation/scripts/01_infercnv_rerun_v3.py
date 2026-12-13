"""
inferCNV re-run — clean reference (WT immune+endothelial only, NO glial)
Validating C0/C6/C7 malignancy (C13 re-annotated as Astrocyte, excluded).
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import scanpy as sc
import infercnvpy as icnv

sc.settings.verbosity = 1


def main():
    # ── Paths ──
    INPUT  = 'newAnno/stage01_qc_integration/outputs/rds/scvi_gpu_final.h5ad'
    GORDER = 'newAnno/data/processed/gene_order_mm10.txt'
    OUTDIR = 'newAnno/stage05_infercnv_validation/outputs'
    FIGDIR = os.path.join(OUTDIR, 'figures')
    os.makedirs(FIGDIR, exist_ok=True)

    # ── Load ──
    print('Loading adata...')
    adata = sc.read_h5ad(INPUT)
    print(f'Full adata: {adata.shape}')
    print(f'Layers: {list(adata.layers.keys())}')

    # ── Add genomic coordinates to var from gene_order file ──
    print('Adding genomic coordinates...')
    gene_order = pd.read_csv(GORDER, sep='\t', header=None,
                              names=['gene', 'chromosome', 'start', 'end'])
    gene_order.set_index('gene', inplace=True)
    adata.var['chromosome'] = adata.var_names.map(
        lambda g: str(gene_order.loc[g, 'chromosome']) if g in gene_order.index else np.nan)
    adata.var['start'] = adata.var_names.map(
        lambda g: gene_order.loc[g, 'start'] if g in gene_order.index else np.nan)
    adata.var['end'] = adata.var_names.map(
        lambda g: gene_order.loc[g, 'end'] if g in gene_order.index else np.nan)
    n_has_coords = adata.var['chromosome'].notna().sum()
    print(f'Genes with coordinates: {n_has_coords} / {adata.n_vars} ({n_has_coords/adata.n_vars*100:.1f}%)')

    # Filter to genes with chromosome info for inferCNV
    adata_cnv = adata[:, adata.var['chromosome'].notna()].copy()
    # Normalize chromosome names to 'chr' prefix (infercnvpy requires startswith('chr'))
    adata_cnv.var['chromosome'] = adata_cnv.var['chromosome'].astype(str).map(
        lambda c: f"chr{c}" if not str(c).startswith('chr') else str(c))
    print(f'Filtered adata for CNV: {adata_cnv.shape}')
    print(f"  Chromosomes after normalize: {sorted(adata_cnv.var['chromosome'].unique())[:5]} ...")

    # ── Build reference + malignant subset (C0 + C6 + C7 only) ──
    # Reference: WT immune cells only (NO endothelial — user request)
    reference_types = ['Microglia', 'Neutrophil', 'Mast_cell', 'T_cell', 'B_cell']
    ref_mask = (
        adata_cnv.obs['cell_type_refined'].isin(reference_types) &
        (adata_cnv.obs['group'] == 'Wildtype')
    )
    malig_mask = adata_cnv.obs['leiden'].isin(['0', '6', '7'])
    keep_mask = ref_mask | malig_mask

    adata_sub = adata_cnv[keep_mask].copy()
    adata_sub.obs['cnv_group'] = np.where(ref_mask[keep_mask].values, 'reference', 'malignant')
    print(f'Subset: {adata_sub.shape[0]} cells ({ref_mask.sum()} ref + {malig_mask.sum()} malig)')

    # ── Run inferCNV ──
    print('\nRunning inferCNV (this may take 10-30 min)...')
    icnv.tl.infercnv(
        adata_sub,
        reference_key='cnv_group',
        reference_cat='reference',
        layer='counts',
        window_size=101,
        step=21,
        lfc_clip=3,
        chunksize=256,
        n_jobs=1,
        calculate_gene_values=True,   # keep gene-level CNV values for heatmap
    )

    print('inferCNV done. Computing CNV score...')
    # cnv_score requires cnv-space leiden clustering first
    icnv.tl.pca(adata_sub)
    icnv.pp.neighbors(adata_sub)
    icnv.tl.leiden(adata_sub, resolution=0.3, key_added='cnv_leiden')
    icnv.tl.cnv_score(adata_sub)
    print(f'CNV score range: [{adata_sub.obs["cnv_score"].min():.4f}, {adata_sub.obs["cnv_score"].max():.4f}]')

    # ── Save ──
    out_h5ad = os.path.join(OUTDIR, 'infercnv_validation.h5ad')
    adata_sub.write(out_h5ad)
    print(f'Saved: {out_h5ad}')

    # ── Per-cluster CNV summary ──
    print('\n=== CNV score by original cluster ===')
    for cl in ['0', '6', '7']:
        cl_mask = adata_sub.obs['leiden'] == cl
        if cl_mask.sum() > 0:
            scores = adata_sub.obs.loc[cl_mask, 'cnv_score']
            print(f'  C{cl}: n={cl_mask.sum():,}, CNV score mean={scores.mean():.4f}, '
                  f'median={scores.median():.4f}, std={scores.std():.4f}')

    ref_scores = adata_sub.obs.loc[adata_sub.obs['cnv_group'] == 'reference', 'cnv_score']
    print(f'  Reference: n={len(ref_scores):,}, CNV score mean={ref_scores.mean():.4f}, '
          f'median={ref_scores.median():.4f}, std={ref_scores.std():.4f}')

    # ── Plot CNV heatmap (chromosome-level, ref row retained) ──
    print('\nPlotting CNV heatmap...')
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
    print(f'Heatmap cells: {len(plot_idx)} (ref={len(ref_idx_all)}, malig={len(sample_malig)})')

    # annotate group: reference / C0 / C6 / C7 (original leiden clusters)
    plot_obs = adata_sub.obs.iloc[plot_idx].copy()
    plot_obs['cnv_label'] = np.where(plot_obs['cnv_group'] == 'reference', 'reference',
                                     'C' + plot_obs['leiden'].astype(str))
    adata_plot = adata_sub[plot_idx].copy()
    adata_plot.obs['cnv_label'] = plot_obs['cnv_label'].values

    fig, ax = plt.subplots(figsize=(26, 16), facecolor='white')
    icnv.pl.chromosome_heatmap(
        adata_plot,
        groupby='cnv_label',
        use_rep='cnv',          # internally prefixed to 'X_cnv'
        dendrogram=False,
        show=False,
        cmap='RdBu_r',
    )
    plt.suptitle('inferCNV chromosome heatmap — malignant clusters C0/C6/C7 vs WT-immune reference',
                 fontsize=14, fontweight='bold')
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    for ext in ['png', 'pdf']:
        plt.savefig(os.path.join(FIGDIR, f'01_infercnv_heatmap.{ext}'),
                    dpi=200, bbox_inches='tight', facecolor='white')
    plt.close()
    print('Heatmap saved.')

    # ── CNV score distribution ──
    fig, ax = plt.subplots(figsize=(10, 5), facecolor='white')
    colors = {'0': '#1f77b4', '6': '#ff7f0e', '7': '#2ca02c', 'reference': '#7f7f7f'}
    for label in ['reference', '0', '6', '7']:
        if label == 'reference':
            mask = adata_sub.obs['cnv_group'] == 'reference'
        else:
            mask = adata_sub.obs['leiden'] == label
        scores = adata_sub.obs.loc[mask, 'cnv_score']
        ax.hist(scores, bins=60, alpha=0.5, label=f'{label} (n={mask.sum():,})',
                color=colors.get(label, '#333333'), density=True)
    ax.set_xlabel('CNV Score', fontsize=12)
    ax.set_ylabel('Density', fontsize=12)
    ax.set_title('CNV Score: C0/C6/C7 vs Reference (WT immune+endo)', fontsize=13)
    ax.legend(fontsize=9)
    for ext in ['png', 'pdf']:
        plt.savefig(os.path.join(FIGDIR, f'02_cnv_score_distribution.{ext}'),
                    dpi=200, bbox_inches='tight', facecolor='white')
    plt.close()
    print('All done.')


if __name__ == '__main__':
    main()
    print('\n=== DONE ===')
