# Bulk RNA-seq: DESeq2, clusterProfiler, fgsea (WGCNA delivered by the provider)

**Materials and Methods section:** Bulk RNA-seq, differential expression, and pathway enrichment analysis

**Figures:** Fig. 5; Extended Data Fig. 5

## What this module does

`scripts/NA_Fig5_6_repro/` holds the ordered reproduction pipeline
(`00_config.R` then `01_`-`08_`) for the DESeq2, clusterProfiler and fgsea
analyses behind Fig. 5 and Fig. 6. `scripts/commonTrend/` and
`scripts/U251Trend/` hold the trend analyses for the four-stage cell-line
experiment. `00_config.R` defines the input and output roots — set them first,
then run the numbered scripts in order. The n = 836 gene set entering the
Fig. 5b intersection is produced here (`02_fig5b_venn.R`).

> **On WGCNA.** The reported network, including the soft-thresholding power of
> 11 and the MEbrown module assignments behind Fig. 4f-g and Extended Data
> Fig. 5b, was produced by the sequencing provider and is used as delivered.
> No network-construction code is included here.

## Inputs to obtain

Not shipped; the run will stop until these exist (paths as the scripts expect them):

| path | used by |
|---|---|
| `D:/ALL Data/SMZY/*/20250213-F2OE/results/6.Differential/DiffGenes/U251_FOXP2_vs_U251_NC.diffGenes.xlsx` | `scripts/NA_Fig5_6_repro/06_fig6a_go.R` |
| `D:/ALL Data/SMZY/*/20250213-F2OE/results/7.Enrichment/GO/U251_FOXP2_vs_U251_NC.up/U251_FOXP2_vs_U251_NC.goEnrich.xlsx` | `scripts/NA_Fig5_6_repro/06_fig6a_go.R` |
| `D:/ALL Data/SMZY/202404TIssue-Seq/6.Differential/DiffGenes/WT_High_vs_WT_Low.diffGenes.xlsx` | `scripts/NA_Fig5_6_repro/02_fig5b_venn.R` |
| `R:/BulkSeq/data/processed/sample_metadata_251_4groups.csv` | `scripts/NA_Fig5_6_repro/01_fig5a_retained_heatmap.R` (+1 more) |
| `R:/BulkSeq/data/processed/vst_matrix_251_4groups.csv` | `scripts/NA_Fig5_6_repro/01_fig5a_retained_heatmap.R` (+1 more) |
| `R:/BulkSeq/outputs/senescence/251_4stage_foxp2_priority_final/tables/08_retained_gene_priority_ranking_bulk_fixed.csv` | `scripts/NA_Fig5_6_repro/01_fig5a_retained_heatmap.R` |
| `R:/BulkSeq/outputs/senescence/251_4stage_gene_trace_v3_WT0/tables/07_WT_based_retained_trace_strict_genes.csv` | `scripts/NA_Fig5_6_repro/01_fig5a_retained_heatmap.R` (+4 more) |
| `R:/BulkSeq/outputs/senescence/251_4stage_gene_trace_v3_WT0/tables/07_stage_mean_expression_WT0_reference.csv` | `scripts/NA_Fig5_6_repro/01_fig5a_retained_heatmap.R` |
| `R:/BulkSeq/resource/geneset/geneset.csv` | `scripts/NA_Fig5_6_repro/03_fig5c_senmayo_correlation.R` |
| `R:/BulkSeq/scripts/NA_Fig5_6_repro/config/Fig5a_gene_order.csv` | `scripts/NA_Fig5_6_repro/01_fig5a_retained_heatmap.R` |
| `R:/NTRKs.txt` | `scripts/NA_Fig5_6_repro/07_fig6b_venn.R` |
| `R:/TissueBulk/DiffGenes/WT_High_vs_WT_Low.diffGenes.xlsx` | `scripts/U251Trend/08_retained_vs_tissue_DEG_prioritize_FOXP2_finale.R` (+2 more) |
| `ScMice/newAnno/results/tables/cellline_pseudotime_user_cds_v1/cellline_user_cds_percell_v1.csv` | `scripts/NA_Fig5_6_repro/04_fig5de_singlecell_expression.R` (+1 more) |
| `ScMice/newAnno/results/tables/cellline_pseudotime_user_cds_v1/cellline_user_cds_reference_plot_values_v1.csv` | `scripts/NA_Fig5_6_repro/04_fig5de_singlecell_expression.R` (+1 more) |
| `ScMice/newAnno/results/tables/fig6b_venn_v1/fig6b_set_provenance_v1.csv` | `scripts/NA_Fig5_6_repro/07_fig6b_venn.R` |
| `author_archive/outputs/res0.6/FOXP2_cluster.pdf` | `scripts/NA_Fig5_6_repro/04_fig5de_singlecell_expression.R` |
| `author_archive/outputs/res0.6/monocle3/N2_pseudotime.pdf` | `scripts/NA_Fig5_6_repro/04_fig5de_singlecell_expression.R` (+1 more) |
| `author_archive/resource/All251_CDS0.6/cds_object.rds` | `scripts/NA_Fig5_6_repro/04_fig5de_singlecell_expression.R` (+1 more) |
| `data/processed/rds/dds_251_4groups.rds` | `scripts/U251Trend/05_U251_4stage_trend_analysis.R` (+7 more) |
| `outputs/senescence/251/tables/06_U251_senescence_ssgsea_matrix.csv` | `scripts/U251Trend/07_U251_senescence_history_trace_analysis.R` |
| `outputs/senescence/251_4stage/tables/06_vst_symbol_matrix.csv` | `scripts/U251Trend/07_U251_4stage_gene_trajectory_and_history_trace.R` (+4 more) |
| `outputs/senescence/251_4stage_gene_trace_v3_WT0/tables/07_WT_based_retained_trace_strict_genes.csv` | `scripts/U251Trend/08_U251_FOXP2_priority_analysis.R` (+3 more) |
| `outputs/senescence/251_4stage_gene_trace_v3_WT0/tables/07_sample_info.csv` | `scripts/U251Trend/08_U251_FOXP2_priority_analysis.R` |
| `outputs/senescence/251_4stage_gene_trace_v3_WT0/tables/07_stage_mean_expression_WT0_reference.csv` | `scripts/U251Trend/08_U251_FOXP2_priority_analysis.R` |
| `outputs/senescence/251_4stage_gene_trace_v3_WT0/tables/07_stage_mean_expression_by_symbol.csv` | `scripts/U251Trend/08_U251_FOXP2_priority_analysis.R` |
| `resource/geneset/geneset.csv` | `scripts/U251Trend/06_U251_4stage_senescence_program_dynamics.R` (+7 more) |

Produced by an earlier step of the same pipeline, so it is rebuilt by running that step rather than obtained:

| path | read by |
|---|---|
| `data/processed/gene_annotation.csv` | `scripts/03_build_DESeq2_and_PCA.R` |
| `outputs/tables/common_trend/05_all_gene_trends_enhanced.csv` | `scripts/commonTrend/06_all_in_one_enrichment_and_visualization_human.R` |

`INPUTS.csv` at the repository root carries the full list with the exact script that opens each path.

## Files (29)

Paths are relative to this module; `MANIFEST.csv` lists each shipped
file with its size and MD5.

| file | bytes |
|---|---|
| `scripts/01_setup.R` | 415 |
| `scripts/02_read_expression_data.R` | 8,859 |
| `scripts/03_build_DESeq2_and_PCA.R` | 16,292 |
| `scripts/04_DESeq2_split_by_cellline.R` | 11,467 |
| `scripts/NA_Fig5_6_repro/00_config.R` | 16,400 |
| `scripts/NA_Fig5_6_repro/01_fig5a_retained_heatmap.R` | 8,510 |
| `scripts/NA_Fig5_6_repro/02_fig5b_venn.R` | 11,663 |
| `scripts/NA_Fig5_6_repro/03_fig5c_senmayo_correlation.R` | 6,434 |
| `scripts/NA_Fig5_6_repro/04_fig5de_singlecell_expression.R` | 11,267 |
| `scripts/NA_Fig5_6_repro/05_fig6c_pseudotime_ntrk2.R` | 6,650 |
| `scripts/NA_Fig5_6_repro/06_fig6a_go.R` | 10,133 |
| `scripts/NA_Fig5_6_repro/07_fig6b_venn.R` | 10,364 |
| `scripts/NA_Fig5_6_repro/08_export.R` | 7,362 |
| `scripts/NA_Fig5_6_repro/README.md` | 12,831 |
| `scripts/U251Trend/05_U251_4stage_trend_analysis.R` | 12,648 |
| `scripts/U251Trend/06_U251_4stage_senescence_program_dynamics.R` | 28,640 |
| `scripts/U251Trend/06_U251_4stage_senescence_score_analysis.R` | 21,755 |
| `scripts/U251Trend/07_U251_4stage_gene_trajectory_and_history_trace.R` | 34,896 |
| `scripts/U251Trend/07_U251_4stage_gene_trajectory_and_history_trace_v2.R` | 36,605 |
| `scripts/U251Trend/07_U251_4stage_gene_trajectory_and_history_trace_v3_WT0.R` | 42,761 |
| `scripts/U251Trend/07_U251_senescence_history_trace_analysis.R` | 34,124 |
| `scripts/U251Trend/08_U251_4stage_transition_program_summary.R` | 30,364 |
| `scripts/U251Trend/08_U251_FOXP2_priority_analysis.R` | 28,296 |
| `scripts/U251Trend/08_retained_vs_tissue_DEG_prioritize_FOXP2_finale.R` | 35,013 |
| `scripts/U251Trend/08_retained_vs_tissue_DEG_prioritize_FOXP2_overlap8_final.R` | 35,396 |
| `scripts/U251Trend/Figure_all_in_one_retained_tissue_FOXP2_NatureStyle.R` | 22,903 |
| `scripts/commonTrend/05_common_trend_across_celllines.R` | 27,373 |
| `scripts/commonTrend/06_all_in_one_enrichment_and_visualization_human.R` | 24,777 |
| `scripts/commonTrend/07_complete_tf_analysis_human.R` | 22,653 |
