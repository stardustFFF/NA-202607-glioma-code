# Cultured-series single-cell: Seurat, Harmony, InferCNV, Monocle3, scVelo, Scanpy

**Materials and Methods section:** Single-cell RNA-seq data processing and trajectory analysis

**Figures:** Fig. 2a-h; Extended Data Fig. 3a-e

## What this module does

Cultured-series single-cell pipeline for the four stages (parental,
CIN-induced, treated, relapsed). `scripts/filter/` holds the quality-control
and filtering steps; `scripts/res0.4/` and `scripts/res0.6/` hold the
clustering branches at the two resolutions. Requires the 10x filtered
feature-barcode matrices as input.

`python_workflow/` is the Python re-implementation of the same series:
`01_preprocess.py` ... `12b_fix_figures.py`, covering the scVelo velocity and
PAGA steps the Methods attribute to Python 3.10.19. Its `01_preprocess.py`
maps the sample identifiers to the four stages (`u251_WT` -> WT, `A251` -> CIN,
`A251_T/A251_R` -> Treat, `A251_Tr/A251_Rr` -> Relapse) and writes
`01_filtered_raw.h5ad` for the downstream steps.

## Inputs to obtain

Not shipped; the run will stop until these exist (paths as the scripts expect them):

| path | used by |
|---|---|
| `author_archive/resource/All251_harmony.rds` | `scripts/cell合并多数据集.R` |
| `author_archive/resource/All251_harmony0.6.rds` | `scripts/cell合并多数据集.R` (+1 more) |
| `author_archive/resource/All251_merge.rds` | `scripts/cell合并多数据集.R` |
| `int/2.5_regulonTargetsInfo.Rds` | `scripts/res0.6/res0.6_SCENIC.R` |
| `int/3.4_regulonAUC.Rds` | `scripts/res0.6/res0.6_SCENIC.R` |
| `outputs/All2510.6Marker.csv` | `scripts/cluster_enrich.R` |
| `outputs/All251_0.4Marker.csv` | `scripts/cluster_enrich.R` |
| `outputs/cluster7diff.csv` | `scripts/cluster_enrich.R` |
| `outputs/res0.4/All2510.4Marker.csv` | `scripts/cell合并多数据集.R` (+1 more) |
| `outputs/res0.6/All2510.6Marker.csv` | `scripts/cell合并多数据集.R` (+4 more) |
| `outputs/res0.6/cluster_enrichment20260507/GSEA/01_tables/Summary/GSEA_summary.csv` | `scripts/res0.6/GSEA_netplot_GO_Reactome_Aging_20260507.R` (+1 more) |
| `resource/All251_harmony0.4.rds` | `scripts/res0.4/res0.4_addmodulescore.R` (+2 more) |
| `resource/All251_harmony0.6.rds` | `scripts/monocle2.R` (+11 more) |
| `resource/all_6148.umi.count.matrix.tsv` | `scripts/yu 2020.R` |
| `resource/geneset/geneset.csv` | `scripts/U251Trend/06_U251_4stage_senescence_program_dynamics.R` (+7 more) |

Produced by an earlier step of the same pipeline, so it is rebuilt by running that step rather than obtained:

| path | read by |
|---|---|
| `outputs/filter/All251_Filter0.2Marker.csv` | `scripts/filter/GSEA_cluster_filter_res0.2.R` |
| `resource/All251_harmony.rds` | `scripts/cell合并多数据集.R` |
| `resource/All251_merge.rds` | `scripts/filter/filter_Res0.2.R` |
| `resource/Filter_Basicinfo.rData` | `scripts/1_data input.R` |

`INPUTS.csv` at the repository root carries the full list with the exact script that opens each path.

## Files (46)

Paths are relative to this module; `MANIFEST.csv` lists each shipped
file with its size and MD5.

| file | bytes |
|---|---|
| `scripts/1_data input.R` | 12,485 |
| `scripts/U251整合.R` | 2,947 |
| `scripts/cell合并多数据集.R` | 30,678 |
| `scripts/cluster_enrich.R` | 20,918 |
| `scripts/filter/GSEA_cluster_filter_res0.2.R` | 30,154 |
| `scripts/filter/filter_Res0.2.R` | 20,717 |
| `scripts/monocle2.R` | 4,387 |
| `scripts/res0.4/res0.4_addmodulescore.R` | 7,307 |
| `scripts/res0.4/res0.4_cluster_enrich.R` | 16,101 |
| `scripts/res0.4/res0.4_monocle3.R` | 17,851 |
| `scripts/res0.4/res0.4_pseudotimeScore.R` | 3,595 |
| `scripts/res0.6/CopyKAT sample analysis for All251_harmony0.6.R` | 15,837 |
| `scripts/res0.6/GSEA_netplot_GO_Reactome_Aging_20260507.R` | 46,500 |
| `scripts/res0.6/res0.6_Neftel 2018 GBM cellular state analysis for U251.R` | 30,939 |
| `scripts/res0.6/res0.6_QC plots by cluster for All251_harmony0.6.R` | 15,987 |
| `scripts/res0.6/res0.6_SCENIC.R` | 9,870 |
| `scripts/res0.6/res0.6_addUcellScore.R` | 6,170 |
| `scripts/res0.6/res0.6_addmodulescore.R` | 13,394 |
| `scripts/res0.6/res0.6_cell_proportion.R` | 5,190 |
| `scripts/res0.6/res0.6_cluster_GSEA 20260507.R` | 46,946 |
| `scripts/res0.6/res0.6_cluster_enrich.R` | 7,994 |
| `scripts/res0.6/res0.6_cluster_enrichGSEA.R` | 32,783 |
| `scripts/res0.6/res0.6_monocle3.R` | 17,877 |
| `scripts/res0.6/res0.6_monocle3_wisp.R` | 8,967 |
| `scripts/res0.6/res0.6_pseudotimeScore.R` | 3,669 |
| `scripts/res0.6/res0.6_transtoPython.R` | 1,405 |
| `scripts/res0.6/res0.6copyKat.R` | 4,162 |
| `scripts/yu 2020.R` | 11,511 |
| `scripts/单基因评分.R` | 499 |
| `scripts/单样本.R` | 4,354 |
| `scripts/过滤分析.R` | 7,924 |
