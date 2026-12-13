# Survival and TCGA analyses

**Materials and Methods section:** Statistics and reproducibility; TCGA analyses

**Figures:** Fig. 2o; Extended Data Fig. 2; Extended Data Fig. 3j-k

## What this module does

Survival and TCGA analyses. `scripts/` holds the Kaplan-Meier, log-rank and Cox
models for the institutional and TCGA cohorts (AS, wGII and SenMayo
stratification), including the FOXP2 and NTRK2 prognostic analyses.
`00_scripts/` holds the Harmony integration, CopyKAT and annotation steps that
produce the malignant-cell gene-set scores carried into these models.

`glioma_cin_scores/` holds the three upstream steps that build the TCGA objects
this analysis reads (`00_project_setup.R`, `01_data_preparation.R`,
`02CS_score_calculation.R`).

`fig2o_survival/` holds the published Fig. 2o and Extended Data Fig. 3j,k chain.
Run in order: `_cias_3way_hr_analysis.R` scores SenMayo and CIN70 by ssGSEA;
`who2021_probe.R` attaches the WHO 2021 subtype and survival fields;
`_s23_idhwt.R` fits the Cox models and writes `S23_IDHwt_forest.csv` and
`S23_IDHwt_quartiles.csv`; `_s23a_ggsurvplot.R` draws the Fig. 2o Kaplan-Meier
panel, `_s23_figure.R` draws the Extended Data Fig. 3k forest and quartile
panels, and `_s24_who_box_stats.R` with `_s24_who_boxplot.R` produce the
Extended Data Fig. 3j box comparison. `_s23_scale_check.R` prints the
sensitivity of the reported hazard ratios to the z-standardisation reference,
and `ALL_REVISIONS_SUMMARY.md` records the run order and the numbers each run
produced.

`scripts/` holds the single-gene (FOXP2, NTRK2) and pathway (GLASS senescence)
survival scripts behind the remaining panels.

## Inputs to obtain

Not shipped; the run will stop until these exist (paths as the scripts expect them):

| path | used by |
|---|---|
| `D:/bioinfo数据分析/Aging cell/GliomaCINSene/Glioma_CIN_Senescence_Analysis/data/processed/clinical_with_CSscores.rds` | `fig2o_survival/_cias_3way_hr_analysis.R` (+2 more) |
| `D:/bioinfo数据分析/Aging cell/GliomaCINSene/Glioma_CIN_Senescence_Analysis/data/processed/expression_matrix.rds` | `fig2o_survival/_cias_3way_hr_analysis.R` |
| `D:/bioinfo数据分析/Aging cell/GliomaCINSene/Glioma_CIN_Senescence_Analysis/data/processed/gene_sets.rds` | `fig2o_survival/_cias_3way_hr_analysis.R` |
| `R:/GLASS/outputs/FOXP2_OS_prognosis_final_safe/FOXP2_OS_Cox_results_combined.csv` | `scripts/FOXP2_OS_forest_and_KMplot.R` (+1 more) |
| `R:/GLASS/outputs/FOXP2_OS_prognosis_final_safe/TP_FOXP2_survival_input.csv` | `scripts/FOXP2_OS_forest_and_KMplot.R` (+3 more) |
| `R:/GLASS/outputs/FOXP2_OS_prognosis_final_safe/Treated_first_recurrence_delta_FOXP2_survival_input.csv` | `scripts/FOXP2_OS_forest_and_KMplot.R` (+3 more) |
| `R:/GLASS/resource/OS.csv` | `scripts/FOXP2_OS_PFS_prognosis_integrated.R` (+4 more) |
| `R:/GLASS/resource/clinic_infor.csv` | `scripts/FOXP2_OS_PFS_prognosis_integrated.R` (+12 more) |
| `R:/GLASS/resource/gene_tpm_matrix_all_samples.tsv` | `scripts/FOXP2_OS_PFS_prognosis_integrated.R` (+12 more) |
| `R:/GLASS/resource/geneset.csv` | `scripts/GLASS_senescence_pathway_ssgsea_survival_full.R` |
| `R:/GLASS/resource/tumor_pairs.tsv` | `scripts/FOXP2_OS_PFS_prognosis_integrated.R` (+11 more) |
| `R:/SY_IDHwtScRNA/01_data/clinic.xlsx` | `00_scripts/03C2_malignant_geneset_score_survival_KM.R` |
| `R:/SY_IDHwtScRNA/01_data/geneset.csv` | `00_scripts/03C2_malignant_geneset_score_survival_KM.R` (+1 more) |
| `R:/SY_IDHwtScRNA/01_data/sample_metadata.csv` | `00_scripts/01_load_data_QC.R` |
| `R:/SY_IDHwtScRNA/02_rds/merged_objects/02C_harmony_paramscan_rds/GBM_merged_singlet_after_harmony_base.rds` | `00_scripts/02D_clustree_after_harmony.R` |
| `R:/SY_IDHwtScRNA/02_rds/merged_objects/GBM_merged_singlet_harmony_annotated_clean.rds` | `00_scripts/03C_malignant_recluster.R` |
| `R:/SY_IDHwtScRNA/02_rds/merged_objects/GBM_merged_singlet_harmony_final_d50_res0p4.rds` | `00_scripts/03A_findallmarkers_annotation_prep.R` (+3 more) |
| `R:/SY_IDHwtScRNA/03_results/malignant_analysis/03C2_malignant_geneset_score_survival_KM/tables/sample_level_geneset_scores_with_clinic_for_survival.csv` | `00_scripts/03D_senescence_score_survival_extended_analysis.R` |
| `R:/SY_IDHwtScRNA/03_results/tables/copykat_summary_all_samples.csv` | `00_scripts/02B_singlesample_copykat-1.R` (+4 more) |
| `data/raw/TCGA/TCGA_GBM_clinical.csv` | `glioma_cin_scores/01_data_preparation.R` |
| `data/raw/TCGA/TCGA_GBM_expression_matrix.rds` | `glioma_cin_scores/01_data_preparation.R` |
| `data/raw/TCGA/TCGA_LGG_clinical.csv` | `glioma_cin_scores/01_data_preparation.R` |
| `data/raw/TCGA/TCGA_LGG_expression_matrix.rds` | `glioma_cin_scores/01_data_preparation.R` |
| `data/raw/TCGA/gbm_manifest.txt` | `glioma_cin_scores/01_data_preparation.R` |
| `data/raw/TCGA/lgg_manifest.txt` | `glioma_cin_scores/01_data_preparation.R` |
| `foxp2-ntrk2-glioma-senescence/02_Manuscript_Planning/figs_CIAS/S23_IDHwt_forest.csv` | `fig2o_survival/_s23_scale_check.R` |
| `foxp2-ntrk2-glioma-senescence/02_Manuscript_Planning/figs_CIAS/_s23_idhwt.rds` | `fig2o_survival/_s23_figure.R` (+2 more) |
| `foxp2-ntrk2-glioma-senescence/02_Manuscript_Planning/figs_CIAS/_s24_who_box.rds` | `fig2o_survival/_s24_who_boxplot.R` |
| `foxp2-ntrk2-glioma-senescence/02_Manuscript_Planning/figs_CIAS/_who2021_frame.rds` | `fig2o_survival/_s23_idhwt.R` (+1 more) |
| `resource/gene_tpm_matrix_all_samples.tsv` | `scripts/1.R` |
| `resource/tumor_pairs.tsv` | `scripts/1.R` |

Produced by an earlier step of the same pipeline, so it is rebuilt by running that step rather than obtained:

| path | read by |
|---|---|
| `R:/SY_IDHwtScRNA/03_results/CNV/copykat_progress_part1.txt` | `00_scripts/02B_singlesample_copykat-1.R` |
| `R:/SY_IDHwtScRNA/03_results/malignant_analysis/03C1_malignant_recluster/rds/GBM_malignant_reclustered.rds` | `00_scripts/03C1_malignant_recluster.R` |
| `data/processed/clinical_data.rds` | `glioma_cin_scores/02CS_score_calculation.R` |
| `data/processed/expression_matrix.rds` | `glioma_cin_scores/02CS_score_calculation.R` |
| `data/processed/gene_sets.rds` | `glioma_cin_scores/02CS_score_calculation.R` |
| `foxp2-ntrk2-glioma-senescence/02_Manuscript_Planning/figs_CIAS/CIAS_scores_full.rds` | `fig2o_survival/_cias_3way_hr_analysis.R` |

`INPUTS.csv` at the repository root carries the full list with the exact script that opens each path.

## Files (49)

Paths are relative to this module; `MANIFEST.csv` lists each shipped
file with its size and MD5.

| file | bytes |
|---|---|
| `00_scripts/02C_merge_harmony_paramscan.R` | 12,710 |
| `00_scripts/00_setup.R` | 1,565 |
| `00_scripts/01_load_data_QC.R` | 6,339 |
| `00_scripts/02A_doublet_umap.R` | 11,823 |
| `00_scripts/02B_singlesample_copykat-1.R` | 15,216 |
| `00_scripts/02B_singlesample_copykat-2.R` | 15,223 |
| `00_scripts/02B_singlesample_copykat-3.R` | 15,226 |
| `00_scripts/02B_singlesample_copykat-4.R` | 15,207 |
| `00_scripts/02B_singlesample_copykat-5.R` | 15,210 |
| `00_scripts/02D_clustree_after_harmony.R` | 17,115 |
| `00_scripts/02_doublet_copykat_harmony.R` | 19,143 |
| `00_scripts/03A_findallmarkers_annotation_prep.R` | 19,821 |
| `00_scripts/03B_manual_annotation.R` | 15,517 |
| `00_scripts/03C1_malignant_recluster.R` | 7,837 |
| `00_scripts/03C2_malignant_geneset_score_survival_KM.R` | 33,011 |
| `00_scripts/03C_extract_malignant_and_score_genesets.R` | 16,499 |
| `00_scripts/03C_malignant_recluster.R` | 7,140 |
| `00_scripts/03D_senescence_score_survival_extended_analysis.R` | 44,991 |
| `00_scripts/theme_project.R` | 6,876 |
| `glioma_cin_scores/00_project_setup.R` | 7,799 |
| `glioma_cin_scores/01_data_preparation.R` | 23,635 |
| `glioma_cin_scores/02CS_score_calculation.R` | 7,240 |
| `scripts/1.R` | 792 |
| `scripts/FOXP2_OS_PFS_prognosis_integrated.R` | 19,466 |
| `scripts/FOXP2_OS_forest_and_KMplot.R` | 12,518 |
| `scripts/FOXP2_OS_prognosis_final.R` | 22,093 |
| `scripts/FOXP2_draw_KM_only.R` | 5,295 |
| `scripts/FOXP2_integrated_paired_analysis.R` | 20,121 |
| `scripts/FOXP2_paired_analysis(idh_codel_status分类）.R` | 15,414 |
| `scripts/FOXP2_paired_analysis.R` | 14,665 |
| `scripts/FOXP2_paired_by_IDHstatus_and_stage.R` | 15,657 |
| `scripts/FOXP2_stagewise_expression.R` | 12,283 |
| `scripts/GLASS_senescence_pathway_ssgsea_survival_full.R` | 46,053 |
| `scripts/NTRK2_OS_PFS_prognosis_integrated.R` | 19,466 |
| `scripts/NTRK2_OS_forest_and_KMplot.R` | 12,518 |
| `scripts/NTRK2_OS_prognosis_final.R` | 22,093 |
| `scripts/NTRK2_draw_KM_only.R` | 4,119 |
| `scripts/NTRK2_integrated_paired_analysis.R` | 20,121 |
| `scripts/NTRK2_paired_analysis.R` | 14,665 |
| `scripts/NTRK2_paired_by_IDHstatus_and_stage.R` | 15,657 |
| `fig2o_survival/ALL_REVISIONS_SUMMARY.md` | 5,229 |
| `fig2o_survival/_cias_3way_hr_analysis.R` | 4,259 |
| `fig2o_survival/_s23_figure.R` | 8,049 |
| `fig2o_survival/_s23_idhwt.R` | 3,793 |
| `fig2o_survival/_s23_scale_check.R` | 2,179 |
| `fig2o_survival/_s23a_ggsurvplot.R` | 3,800 |
| `fig2o_survival/_s24_who_box_stats.R` | 1,573 |
| `fig2o_survival/_s24_who_boxplot.R` | 4,061 |
| `fig2o_survival/_who2021_probe.R` | 1,616 |
