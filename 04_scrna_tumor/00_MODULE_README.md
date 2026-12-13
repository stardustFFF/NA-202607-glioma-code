# Tumor-derived single-cell: scVelo, Scanpy, PAGA, UCell

**Materials and Methods section:** Single-cell RNA-seq data processing and trajectory analysis

**Figures:** Fig. 2i-n; Fig. 4; Fig. 6; Extended Data Fig. 3f-i

## What this module does

Tumor-derived single-cell pipeline. This module carries two generations:

* `scripts/NoGLIR202603new/` — the R/Seurat stage scripts.
* `newAnno/` — the current Python pipeline, run in stage order:
  `stage01_qc_integration` through `stage11_ntrk2_focus`, driven by
  `newAnno/run_all.py`. The stages behind the published panels are
  `stage06_malignant_subcluster` (subclustering), `stage07_rna_velocity`
  (scVelo), `stage09_foxp2`, `stage10_cellline_pseudotime` and
  `stage11_ntrk2_focus`.

`newAnno/analysis/figureya_templates/` contains third-party plotting templates
(FigureYa) redistributed with the pipeline; they are not part of the analysis
logic.

## Inputs to obtain

Not shipped; the run will stop until these exist (paths as the scripts expect them):

| path | used by |
|---|---|
| `R:/BulkSeq/outputs/senescence/251_4stage_gene_trace_v3_WT0/tables/07_WT_based_retained_trace_strict_genes.csv` | `scripts/NA_Fig5_6_repro/01_fig5a_retained_heatmap.R` (+4 more) |
| `R:/BulkSeq/outputs/senescence/251_4stage_gene_trace_v3_WT0_tissue_priority_final/tables/08_tissue_deg_standardized.csv` | `newAnno/stage09_foxp2/scripts/04_fig5b_venn_3set_reading.R` |
| `ScMice/newAnno/results/tables/gsea_independent_v2/foxp2_targets/malig_v3_barcodes.csv` | `newAnno/stage06_malignant_subcluster/scripts/trajectory_analysis_v3.R` |
| `ScMice/newAnno/results/tables/gsea_independent_v2/foxp2_targets/malig_v3_diffmap.csv` | `newAnno/stage06_malignant_subcluster/scripts/slingshot_fix_v3.R` |
| `ScMice/newAnno/results/tables/gsea_independent_v2/foxp2_targets/malig_v3_hvg_genes.csv` | `newAnno/stage06_malignant_subcluster/scripts/trajectory_analysis_v3.R` |
| `ScMice/newAnno/results/tables/gsea_independent_v2/foxp2_targets/malig_v3_meta.csv` | `newAnno/stage06_malignant_subcluster/scripts/trajectory_analysis_v3.R` |
| `ScMice/newAnno/results/tables/gsea_independent_v2/foxp2_targets/malig_v3_umap_meta.csv` | `newAnno/stage06_malignant_subcluster/scripts/slingshot_fix_v3.R` (+1 more) |
| `ScMice/newAnno/stage01_qc_integration/outputs/rds/malignant_subset_v3.h5ad` | `newAnno/stage06_malignant_subcluster/scripts/convert_go2000772_mouse.py` (+2 more) |
| `cell_metadata_v3_ctcl.csv` | `newAnno/stage04_cell_communication/scripts/run_cellchat_v3_ctcl.R` |
| `cell_metadata_v3_sc.csv` | `newAnno/stage04_cell_communication/scripts/run_cellchat_v3_sc.R` |
| `counts_matrix_v3_ctcl.csv` | `newAnno/stage04_cell_communication/scripts/run_cellchat_v3_ctcl.R` |
| `counts_matrix_v3_sc.csv` | `newAnno/stage04_cell_communication/scripts/run_cellchat_v3_sc.R` |
| `newAnno/data/processed/gene_order_mm10.txt` | `newAnno/stage05_infercnv_validation/scripts/01_infercnv_rerun_v3.py` |
| `newAnno/stage01_qc_integration/outputs/rds/malignant_subset_v3.h5ad` | `newAnno/stage06_malignant_subcluster/scripts/03_figure_generation_v3.py` |
| `outputs/NoGLIR/Glioma_Subtyping/SCENIC_results_mm10/03_regulons/regulons_list.rds` | `scripts/NoGLIR202603new/09_scenic_downstream.R` |
| `outputs/NoGLIR/Glioma_Subtyping/SCENIC_results_mm10/04_auc/regulonAUC_matrix.rds` | `scripts/NoGLIR202603new/09_scenic_downstream.R` |
| `outputs/NoGLIR/Glioma_Subtyping/SCENIC_results_mm10/04_auc/scenicOptions_after_step4.rds` | `scripts/NoGLIR202603new/09_scenic_downstream.R` |
| `outputs/NoGLIR/Glioma_Subtyping/SCENIC_results_mm10/07_rds/glioma_malignant_SCENIC_mm10.rds` | `scripts/NoGLIR202603new/09_scenic_downstream.R` |
| `outputs/NoGLIR/Glioma_Subtyping/glioma_subclustered.rds` | `scripts/NoGLIR202603new/06_senescore_addmodule.R` (+5 more) |
| `outputs/NoGLIR/Glioma_Subtyping/subgliomaEnrichment/Summary/all_subglioma_clusters_all_enrichment_results_with_GSEA_KEGG_repaired.csv` | `scripts/NoGLIR202603new/06b_plot_subglioma_pathway.R` |
| `outputs/NoGLIR/rds/seurat_harmony_NoGLIR.rds` | `scripts/NoGLIR202603new/02_annotate_cell_types.R` |
| `outputs/NoGLIR/rds/seurat_harmony_NoGLIR_annotated_manual.rds` | `scripts/NoGLIR202603new/02b_plot_compact_dotplot.R` (+6 more) |
| `outputs/harmony/AddModuleScore_boxplot/geneset_mouse_conversion_summary.csv` | `scripts/NoGLIR202603new/06_senescore_addmodule.R` (+4 more) |
| `resource/NoGLIR/seurat_harmony_NoGLIR_annotated_manual.rds` | `scripts/NoGLIR202603new/03_enrich_cluster_gsea.R` |

Produced by an earlier step of the same pipeline, so it is rebuilt by running that step rather than obtained:

| path | read by |
|---|---|
| `cellchat_result_v3_ctcl.rds` | `newAnno/stage04_cell_communication/scripts/extract_cellchat_v3_ctcl.R` |
| `cellchat_result_v3_sc.rds` | `newAnno/stage04_cell_communication/scripts/extract_cellchat_v3_sc.R` |
| `outputs/NoGLIR/Glioma_Subtyping/subgliomaEnrichment/Summary/subglioma_subcluster_all_markers.csv` | `scripts/NoGLIR202603new/06a_enrich_subglioma_gsea.R` |
| `outputs/NoGLIR/markers/all_cluster_markers.csv` | `scripts/NoGLIR202603new/03_enrich_cluster_gsea.R` |
| `outputs/NoGLIR/rds/seurat_harmony_NoGLIR_annotated_manual_new.rds` | `scripts/NoGLIR202603new/02a_plot_marker_heatmap.R` |

`INPUTS.csv` at the repository root carries the full list with the exact script that opens each path.

## Files (204)

Paths are relative to this module; `MANIFEST.csv` lists each shipped
file with its size and MD5.

| file | bytes |
|---|---|
| `newAnno/README.md` | 61,392 |
| `newAnno/analysis/figureya_templates/FigureYa318GenesetDEDotplot/TEMPLATE.md` | 4,072 |
| `newAnno/analysis/figureya_templates/FigureYa318GenesetDEDotplot/upstream/FigureYa318GenesetDEDotplot.Rmd` | 11,083 |
| `newAnno/analysis/figureya_templates/FigureYa318GenesetDEDotplot/upstream/install_dependencies.R` | 2,593 |
| `newAnno/analysis/figureya_templates/FigureYa60GSEA_clusterProfilerV2/TEMPLATE.md` | 3,620 |
| `newAnno/analysis/figureya_templates/FigureYa60GSEA_clusterProfilerV2/upstream/FigureYa60GSEA_clusterProfilerV2.Rmd` | 16,119 |
| `newAnno/analysis/figureya_templates/FigureYa60GSEA_clusterProfilerV2/upstream/install_dependencies.R` | 2,305 |
| `newAnno/analysis/figureya_templates/user-cluster-3-senescence-aging-pathway-enric-fd56d49792/TEMPLATE.md` | 898 |
| `newAnno/analysis/scripts/analyze_v1_enrichment_related_files_v3.py` | 19,623 |
| `newAnno/analysis/scripts/analyze_v1_enrichment_related_files_v4.py` | 23,901 |
| `newAnno/analysis/scripts/cellchat_v3_celltype_figures.py` | 21,182 |
| `newAnno/analysis/scripts/cellchat_v3_ctcl_figures.py` | 15,419 |
| `newAnno/analysis/scripts/cellchat_v3_sc_figures.py` | 17,607 |
| `newAnno/analysis/scripts/export_cellchat_v3_ctcl.py` | 3,329 |
| `newAnno/analysis/scripts/export_cellchat_v3_sc.py` | 4,154 |
| `newAnno/analysis/scripts/figure_a_senhigh_vs_senlow_volcano.py` | 10,995 |
| `newAnno/analysis/scripts/gsea_senescence_curves_v2_compute.py` | 8,062 |
| `newAnno/analysis/scripts/gsea_senescence_curves_v2_render.py` | 11,016 |
| `newAnno/analysis/scripts/plot_01_umap_by_cluster_v3.py` | 6,188 |
| `newAnno/analysis/scripts/plot_umap_cluster_celltype_v3.py` | 8,047 |
| `newAnno/analysis/scripts/plot_umap_figures_v3.py` | 17,827 |
| `newAnno/analysis/scripts/umap_cluster_panels_v3.py` | 4,962 |
| `newAnno/analysis/scripts/unified_palette.py` | 3,452 |
| `newAnno/analysis/scripts/update_annotation_v3.py` | 2,279 |
| `newAnno/run_all.py` | 14,861 |
| `newAnno/scripts/smzy_202404/figure_a_senhigh_vs_senlow_volcano.py` | 9,859 |
| `newAnno/shared/README.md` | 3,583 |
| `newAnno/stage01_qc_integration/scripts/01_qc_figures_v3.py` | 18,416 |
| `newAnno/stage02_cell_annotation/README.md` | 4,724 |
| `newAnno/stage02_cell_annotation/scripts/figure_marker_dotplot_type_cluster_v3.py` | 14,335 |
| `newAnno/stage02_cell_annotation/scripts/figure_stage02_markers_v3.py` | 16,343 |
| `newAnno/stage02_cell_annotation/scripts/stage02_compute_markers_v3.py` | 1,948 |
| `newAnno/stage03_enrichment/scripts/03_enrichment.py` | 6,824 |
| `newAnno/stage03_enrichment/scripts/stage03_enrichr_only.py` | 1,992 |
| `newAnno/stage03_enrichment/scripts/stage03_gsea_only.py` | 2,872 |
| `newAnno/stage03_enrichment/scripts/stage03_gsea_only_v2.py` | 3,804 |
| `newAnno/stage04_cell_communication/scripts/export_cellchat_figures_png.py` | 2,110 |
| `newAnno/stage04_cell_communication/scripts/extract_cellchat_v3_ctcl.R` | 1,124 |
| `newAnno/stage04_cell_communication/scripts/extract_cellchat_v3_ntrk.R` | 8,303 |
| `newAnno/stage04_cell_communication/scripts/extract_cellchat_v3_sc.R` | 1,116 |
| `newAnno/stage04_cell_communication/scripts/run_cellchat_v3_ctcl.R` | 3,515 |
| `newAnno/stage04_cell_communication/scripts/run_cellchat_v3_sc.R` | 3,445 |
| `newAnno/stage05_infercnv_validation/scripts/01_infercnv_rerun_v3.py` | 7,500 |
| `newAnno/stage05_infercnv_validation/scripts/plot_infercnv_heatmap_only.py` | 1,992 |
| `newAnno/stage05_infercnv_validation/scripts/plot_infercnv_heatmap_v3.py` | 4,684 |
| `newAnno/stage05_infercnv_validation/scripts/plot_infercnv_heatmap_v4.py` | 4,946 |
| `newAnno/stage06_malignant_subcluster/README.md` | 8,941 |
| `newAnno/stage06_malignant_subcluster/scripts/01_rebuild_subset_v3.py` | 12,802 |
| `newAnno/stage06_malignant_subcluster/scripts/02_merge_trajectories_v3.py` | 1,749 |
| `newAnno/stage06_malignant_subcluster/scripts/03_figure_generation_v3.py` | 24,545 |
| `newAnno/stage06_malignant_subcluster/scripts/04_enrichment_analysis_v3.py` | 23,116 |
| `newAnno/stage06_malignant_subcluster/scripts/analysis_SC8_hub_temporal_v3.py` | 4,637 |
| `newAnno/stage06_malignant_subcluster/scripts/analysis_sc_evolution_v3.py` | 3,660 |
| `newAnno/stage06_malignant_subcluster/scripts/analyze_SC8_CIN_Treat_v3.py` | 4,877 |
| `newAnno/stage06_malignant_subcluster/scripts/analyze_cellchat_hub_cross_v3.py` | 5,982 |
| `newAnno/stage06_malignant_subcluster/scripts/analyze_neural_fullsc_v3.py` | 25,028 |
| `newAnno/stage06_malignant_subcluster/scripts/analyze_senescence_hub_detail_v3.py` | 8,463 |
| `newAnno/stage06_malignant_subcluster/scripts/analyze_subcluster_senescence_v3.py` | 4,359 |
| `newAnno/stage06_malignant_subcluster/scripts/build_cellage_gmt.py` | 2,483 |
| `newAnno/stage06_malignant_subcluster/scripts/build_mouse_gmts_v2.py` | 2,287 |
| `newAnno/stage06_malignant_subcluster/scripts/build_senescence_gmt_v3.py` | 2,687 |
| `newAnno/stage06_malignant_subcluster/scripts/convert_go2000772_mouse.py` | 1,330 |
| `newAnno/stage06_malignant_subcluster/scripts/convert_msigdb_senescence_mouse.py` | 1,626 |
| `newAnno/stage06_malignant_subcluster/scripts/dge_independent_v1.py` | 5,898 |
| `newAnno/stage06_malignant_subcluster/scripts/extract_go_2000772.py` | 1,147 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_44a_gsea_senescence_custom_v3.py` | 6,476 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_44b_senescence_relapse_contribution_v3.py` | 13,473 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_45e_nodes_senescence_gsea_v3.py` | 14,290 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_47d_sc13_reactome_gsea.py` | 11,271 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_47d_sc13_reactome_gsea_v2.py` | 11,334 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_48_sc13_reactome_full_gsea.py` | 12,727 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_48_sc13_reactome_full_gsea_v2.py` | 11,197 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_49_sc13_reactome_std_gsea_v2.py` | 7,156 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_49_sc13_reactome_std_gsea_v3.py` | 6,897 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_56_neural_dev_lineage_shift.py` | 13,523 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_57_neural_dev_heatmap_single.py` | 9,043 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_58_foxp2_targets_outflow.py` | 7,828 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_59_neural_dev_lineage_heatmap_sc12_v1.py` | 16,195 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_59_neural_dev_lineage_heatmap_single.py` | 13,244 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_60_sc13_multidb_ora_dotplot.py` | 13,760 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_60_sc13_perdb_ora_dotplot.py` | 12,101 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_SC8_CIN_Treat_v3.py` | 11,800 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_SC8_hub_temporal_v3.py` | 20,405 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_c349_gsea_heatmap.py` | 12,156 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_c349_neural_heatmap.py` | 13,543 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_c49_gsea_dotplot.py` | 14,595 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_c4_gsea_dotplot.py` | 12,813 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_c4_ora_dotplot.py` | 11,876 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_e_reactome_dotplot.py` | 14,168 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_e_reactome_network.py` | 18,111 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_enrichment_all_v4.py` | 13,268 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_figureya318_adapted.py` | 10,216 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_figureya318_adapted_v2.py` | 11,388 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_group_stacked_v3.py` | 8,258 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_h_cluster4_gsea_volcano.py` | 9,586 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_h_reactome_agg.py` | 8,653 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_neftel_progression_v3.py` | 13,277 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_neural_dev_gsea_v1.py` | 9,878 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_neural_dev_independent_v1.py` | 11,761 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_outflow_enrich_v3.py` | 14,834 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_outflow_multi_db_v2.py` | 10,022 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_outflow_multi_db_v3.py` | 9,776 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_outflow_neural_v4.py` | 18,560 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_progression_panels_standalone_v3.py` | 8,779 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_pseudotime_stage_v3.py` | 10,927 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_pseudotime_violin_by_stage_v3.py` | 12,030 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_pseudotime_violin_stage_only_panelA_v3.py` | 7,051 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_sc12sc8_senescence_gsea_v3.py` | 8,756 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_sc8_flow_and_progression_v3.py` | 15,876 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_sc8_flow_paga_v3.py` | 10,967 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_sc8_full_tree_v3.py` | 12,515 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_sc8_inflow_outflow_tree_v3.py` | 13,649 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_sc8_network_ridge_v3.py` | 7,276 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_sc8_senescence_hub_v3.py` | 11,838 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_sc_evolution_v3.py` | 16,785 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_sc_lineage_transition_v3.py` | 14,294 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_sc_transition_v3.py` | 15,429 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_senescence_v3.py` | 12,796 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_stage_progression_v3.py` | 9,905 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_standard_gsea_v2.py` | 12,641 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_standard_gsea_v3.py` | 12,395 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_trajectory_ridge_v3.py` | 18,002 |
| `newAnno/stage06_malignant_subcluster/scripts/figure_trajectory_v3.py` | 16,907 |
| `newAnno/stage06_malignant_subcluster/scripts/gsea_foxp2_targets_fgsea.R` | 3,803 |
| `newAnno/stage06_malignant_subcluster/scripts/gsea_independent_v1_fgsea.R` | 3,167 |
| `newAnno/stage06_malignant_subcluster/scripts/gsea_independent_v2_fgsea.R` | 4,425 |
| `newAnno/stage06_malignant_subcluster/scripts/neural_dev_independent_v1.py` | 10,080 |
| `newAnno/stage06_malignant_subcluster/scripts/neural_dev_independent_v1_summary.py` | 9,899 |
| `newAnno/stage06_malignant_subcluster/scripts/parse_msigdb_senescence.py` | 1,508 |
| `newAnno/stage06_malignant_subcluster/scripts/parse_msigdb_senescence_full.py` | 1,930 |
| `newAnno/stage06_malignant_subcluster/scripts/run_gsea_c3_markers_v1.py` | 3,582 |
| `newAnno/stage06_malignant_subcluster/scripts/run_gsea_c49_markers_v1.py` | 3,593 |
| `newAnno/stage06_malignant_subcluster/scripts/run_gsea_senescence_custom_v3.py` | 5,764 |
| `newAnno/stage06_malignant_subcluster/scripts/run_gsea_standard_v3.py` | 5,082 |
| `newAnno/stage06_malignant_subcluster/scripts/run_gsea_standard_v4.py` | 4,616 |
| `newAnno/stage06_malignant_subcluster/scripts/run_ora_c4_multidb_v1.py` | 4,147 |
| `newAnno/stage06_malignant_subcluster/scripts/sc8_hub_score.py` | 2,505 |
| `newAnno/stage06_malignant_subcluster/scripts/slingshot_fix_v3.R` | 3,664 |
| `newAnno/stage06_malignant_subcluster/scripts/stage06_panels.py` | 8,675 |
| `newAnno/stage06_malignant_subcluster/scripts/trajectory_analysis_v3.R` | 7,492 |
| `newAnno/stage07_rna_velocity/scripts/batch_split.py` | 1,372 |
| `newAnno/stage07_rna_velocity/scripts/pipeline_worker.py` | 12,413 |
| `newAnno/stage07_rna_velocity/scripts/pipeline_worker_v2.py` | 14,296 |
| `newAnno/stage07_rna_velocity/scripts/pipeline_worker_v3.py` | 15,342 |
| `newAnno/stage07_rna_velocity/scripts/split_bam.py` | 1,869 |
| `newAnno/stage08_grn/README.md` | 15,920 |
| `newAnno/stage08_grn/scripts/00_download_cistarget_dbs.py` | 11,201 |
| `newAnno/stage08_grn/scripts/01_build_grn_input.py` | 9,531 |
| `newAnno/stage08_grn/scripts/02_grn_grnboost2.py` | 10,682 |
| `newAnno/stage08_grn/scripts/03_regulons_rcistarget.R` | 12,923 |
| `newAnno/stage08_grn/scripts/04_aucell_regulon_activity.R` | 7,131 |
| `newAnno/stage08_grn/scripts/05_regulon_downstream.py` | 9,931 |
| `newAnno/stage08_grn/scripts/05b_regulon_depth_sensitivity.py` | 8,098 |
| `newAnno/stage08_grn/scripts/06_fig_scenic_regulons.py` | 8,818 |
| `newAnno/stage09_foxp2/README.md` | 10,802 |
| `newAnno/stage09_foxp2/scripts/01_foxp2_intersection_genes.py` | 8,805 |
| `newAnno/stage09_foxp2/scripts/02_foxp2_function_ora.py` | 11,991 |
| `newAnno/stage09_foxp2/scripts/03_figure_foxp2_function.py` | 9,542 |
| `newAnno/stage09_foxp2/scripts/04_fig5b_venn_3set_reading.R` | 5,659 |
| `newAnno/stage09_foxp2/scripts/05_fig6b_venn_4set_provenance_and_stats.py` | 10,964 |
| `newAnno/stage10_cellline_pseudotime/PSEUDOTIME_PROVENANCE.md` | 8,188 |
| `newAnno/stage10_cellline_pseudotime/README.md` | 4,240 |
| `newAnno/stage10_cellline_pseudotime/scripts/00_probe_cds.R` | 1,849 |
| `newAnno/stage10_cellline_pseudotime/scripts/01_export_cellline_pseudotime.R` | 8,120 |
| `newAnno/stage10_cellline_pseudotime/scripts/01b_verify_depth_gradient.R` | 3,897 |
| `newAnno/stage10_cellline_pseudotime/scripts/01c_export_user_cds_pseudotime.R` | 11,306 |
| `newAnno/stage10_cellline_pseudotime/scripts/02_figures_fig6c_pseudotime.py` | 15,205 |
| `newAnno/stage11_ntrk2_focus/README.md` | 24,129 |
| `newAnno/stage11_ntrk2_focus/scripts/01_ntrk_family_bulk_contrasts.py` | 11,026 |
| `newAnno/stage11_ntrk2_focus/scripts/02_export_ntrk_family_user_cds.R` | 8,767 |
| `newAnno/stage11_ntrk2_focus/scripts/03_mouse_v3_ntrk_family.py` | 13,577 |
| `newAnno/stage11_ntrk2_focus/scripts/04_cellline_receptor_axes.py` | 16,530 |
| `newAnno/stage11_ntrk2_focus/scripts/05_mouse_ntrk2_compartment_depth.py` | 15,597 |
| `newAnno/stage11_ntrk2_focus/scripts/06_ntrk_receptor_scorecard.py` | 17,985 |
| `newAnno/stage11_ntrk2_focus/scripts/07_figures_fig6_ntrk_receptor.py` | 19,419 |
| `newAnno/stage11_ntrk2_focus/scripts/08_human_layer_extract.py` | 19,965 |
| `newAnno/stage11_ntrk2_focus/scripts/09_human_receptor_headtohead.py` | 48,579 |
| `newAnno/stage11_ntrk2_focus/scripts/10_foxp2_receptor_partial.py` | 13,715 |
| `scripts/NoGLIR202603new/01_integrate_copykat_harmony.R` | 27,988 |
| `scripts/NoGLIR202603new/02_annotate_cell_types.R` | 43,593 |
| `scripts/NoGLIR202603new/02a_plot_marker_heatmap.R` | 16,965 |
| `scripts/NoGLIR202603new/02b_plot_compact_dotplot.R` | 11,054 |
| `scripts/NoGLIR202603new/02c_plot_compact_dotplot_mouse.R` | 16,787 |
| `scripts/NoGLIR202603new/03_enrich_cluster_gsea.R` | 32,252 |
| `scripts/NoGLIR202603new/03a_plot_pathway_netplot.R` | 31,584 |
| `scripts/NoGLIR202603new/04_cellchat_communication.R` | 37,674 |
| `scripts/NoGLIR202603new/04a_filter_ntrk.R` | 1,283 |
| `scripts/NoGLIR202603new/05_subtype_malignant_cluster.R` | 71,355 |
| `scripts/NoGLIR202603new/06_senescore_addmodule.R` | 30,723 |
| `scripts/NoGLIR202603new/06_senescore_newanno.R` | 5,971 |
| `scripts/NoGLIR202603new/06_senescore_subtumor.R` | 5,937 |
| `scripts/NoGLIR202603new/06_senescore_subtumor_ucell.R` | 9,642 |
| `scripts/NoGLIR202603new/06_senescore_ucell.R` | 26,288 |
| `scripts/NoGLIR202603new/06a_enrich_subglioma_gsea.R` | 35,553 |
| `scripts/NoGLIR202603new/06b_plot_subglioma_pathway.R` | 17,979 |
| `scripts/NoGLIR202603new/07_monocle_trajectory.R` | 24,761 |
| `scripts/NoGLIR202603new/07_monocle_trajectory_subcluster.R` | 24,727 |
| `scripts/NoGLIR202603new/08_scenic_helper_createRegulons.R` | 14,384 |
| `scripts/NoGLIR202603new/08_scenic_regulon.R` | 24,128 |
| `scripts/NoGLIR202603new/09_scenic_downstream.R` | 25,522 |
| `scripts/NoGLIR202603new/99_util_color.R` | 4,329 |
| `scripts/NoGLIR202603new/99_util_dotplot.R` | 8,641 |
| `scripts/NoGLIR202603new/99_util_heatmap.R` | 9,309 |
| `scripts/NoGLIR202603new/99_util_newanno_color.R` | 4,741 |
