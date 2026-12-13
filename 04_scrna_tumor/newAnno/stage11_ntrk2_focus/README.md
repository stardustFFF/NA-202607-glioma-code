# stage11_ntrk2_focus

## Purpose

fig6 asks whether the neurotrophic-NTRK programme that the CIN -> IR/entrectinib
-> relapse chain activates can be pinned to a **single receptor, NTRK2 (TrkB)**,
with NTRK1 (TrkA) and NTRK3 (TrkC) being functionally weaker in this system.

This module answers that question receptor by receptor, arm by arm, instead of
by narrative: which receptor is actually detectable, which one moves with the
disease state, whether the movement survives the sequencing-depth and
cell-composition confounders, and whether the receptor even has its cognate
ligand available. The consolidated outcome is
`newAnno/results/tables/ntrk2_focus_v1/ntrk2_single_gene_verdict_v1.md`.

The companion models are fig6b (four-set Venn, stage09) and fig6c (cell-line
monocle3 pseudotime, stage10). **fig6c is frozen and was not re-rendered.**

The module has four arms: tumour-intrinsic bulk cell line, cell-line scRNA,
mouse, and — added 2026-10-01 — a **human bulk-glioma arm** (GLASS paired
primary/relapse, CGGA693 primary/recurrent) that runs the same receptor
head-to-head in patient tissue. `07_figures_fig6_ntrk_receptor.py` is not
affected by this arm. The human arm's report is
`newAnno/results/reports/2026-10-01_human_layer_ntrk_receptor_headtohead_v1.md`.

## Inputs

Tumour-intrinsic cell-line arm
- `R:/smzy_cell_scRNA/resource/All251_CDS0.6/cds_object.rds` (read via
  `load_monocle_objects()`) — the user's own U251 monocle3 object, 48,159 cells,
  4 time points (WT / CIN / Treat / Relapse), 19,062 Relapse cells. `R:` is a
  mounted network drive; the object is not copied into the project.

Cell-line bulk arm (three contrasts supplied by the user)
- `<sequencing data root>\20240410生命知源cell\20250213-F2OE\results\6.Differential\DiffGenes\U251_FOXP2_vs_U251_NC.diffGenes.xlsx` — set B, FOXP2-OE vs NC
- `<sequencing data root>\20240410生命知源cell\CIN induce\0429\6.Differential\DiffGenes\WT251AZ_vs_WT251.diffGenes.xlsx` — set A, CIN vs WT
- `<sequencing data root>\20240410生命知源cell\CIN induce\0429\6.Differential\DiffGenes\CR251_2_vs_WT251.diffGenes.xlsx` — set C, Relapse vs WT

Mouse arm (V3 pipeline)
- `newAnno/stage01_qc_integration/outputs/rds/scvi_gpu_final.h5ad` — 151,363
  cells x 17,434 genes, 14 samples, 4 groups; SHA256-16 recorded in
  `ntrk2_focus_v1/mouse_ntrk_family_meta_v1.json` and
  `mouse_ntrk2_composition_meta_v1.json`.

FOXP2 target library (built in stage09)
- `newAnno/results/tables/foxp2_targets/FOXP2_targets_m*.csv` — 9 curated FOXP2
  ChIP / OE sets used for the receptor-membership test.

Human bulk-glioma arm (added 2026-10-01)
- `R:/GLASS/resource/gene_tpm_matrix_all_samples.tsv` (TPM, 425 samples x 56,638
  genes; SHA256-16 `07d841bc0bd2a5b0`) with `R:/GLASS/resource/clinic_infor.csv`
  and `R:/GLASS/resource/tumor_pairs.tsv` (459 pairs; 373 TP-vs-R, 177 with panel
  on both sides)
- `data/external/CGGA/CGGA/mRNAseq_693_expr/CGGA.mRNAseq_693.RSEM-genes.20200506.txt`
  (693 samples x 23,987 genes; SHA256-16 `ba0d8e759e0b9201`) with
  `mRNAseq_693/CGGA.mRNAseq_693_clinical.20200506.txt`
- Gene sets and their exact versions:
  `R:/REACTOME_SIGNALING_BY_NTRKS.v2026.1.Hs.tsv` (SHA256-16 `e3ebd723d98bc166`)
  and `R:/NERVOUS_SYSTEM_DEVELOPMENT.v2026.1.Hs.txt` (`6f063d247fe29490`)
- **hGBMscRNA is NOT usable locally and is not part of this arm**: GSE131928 is
  present as annotation only (no expression matrix) and GSE305549 has n = 2 here.
  Adding it requires a fresh raw-count download, which is a separate step.

No data from the 87-human sample set enters this module.

## Methods

`01_ntrk_family_bulk_contrasts.py` (bulk U251, three contrasts)
- Reads the DESeq2 tables as supplied; no re-testing. Reports `baseMean`,
  `log2FoldChange`, `padj`, and whether FDR < 0.05 is passed.
- A gene whose `padj` is `NaN` is recorded as *not testable* (DESeq2 independent
  filtering dropped it), never as "unchanged". This distinction decides the
  NTRK1 verdict: baseMean 1.6-7.2 keeps NTRK1 out of every FDR set.
- Adds the FOXP2 target-set membership test over the 9 curated sets.

`02_export_ntrk_family_user_cds.R` (cell-line scRNA, export only)
- Loads the user's monocle3 object, extracts raw counts for NTRK1/2/3, BDNF,
  NGF, NTF3, NTF4, NGFR, SORT1, PCSK5 and FOXP2, plus per-cell
  `nCount_RNA`/`size_factor`/time/cluster/pseudotime, and writes them out.
- Spearman-vs-pseudotime tests and 20 equal-width pseudotime bins are computed
  here. Detection is bimodal (relapse-restricted), so a monotone pseudotime
  correlation is a deliberately weak summary and is scored `null` in the
  scorecard.

`03_mouse_v3_ntrk_family.py` (mouse, first pass)
- Streams the `backed="r"` h5ad for the NTRK family + ligands + Foxp2, records
  gene availability, per-group and per-cell-type and per-malignant-cluster
  detection, sample-level pseudobulk, and same-cell paired Ntrk2-vs-Ntrk3 tests
  (exact McNemar on detection; Wilcoxon on positive cells).

`04_cellline_receptor_axes.py` (cell-line scRNA, receptor axes)
- Depth profile per time point; Relapse-vs-rest Fisher OR for all 11 family
  genes with BH correction.
- Depth control: four `nCount_RNA` quartiles, Mantel-Haenszel pooled OR plus the
  standard MH variance, and a count of strata agreeing in direction.
- Ligand availability: per-cell receptor/ligand co-detection, `%` of receptor+
  cells carrying the cognate ligand, and `%` of cells that are jointly
  receptor+ligand (a receptor with no ligand is not a signalling axis).
- FOXP2 link: co-detection of FOXP2 with each receptor, overall and inside
  Relapse.

`05_mouse_ntrk2_compartment_depth.py` (mouse, second pass, confounder control)
- Group depth profile and malignant fraction per group.
- Malignant-only vs non-malignant vs astrocyte-restricted detection.
- Direct composition standardisation: detection re-weighted to the Wildtype
  cell-type composition, and the delta attributed to composition.
- Depth-stratified Treat-vs-{WT,CIN,Relapse} Mantel-Haenszel ORs.
- Sample-level tests inside the malignant compartment (Mann-Whitney,
  Kruskal-Wallis), because cells from one animal are not independent replicates.

`06_ntrk_receptor_scorecard.py` (no new data)
- Turns every test into one row: arm x axis x receptor x metric x value x
  verdict (`supports` / `against` / `null` / `not_testable`), then counts the
  verdicts per receptor and writes the verdict record.

`08_human_layer_extract.py` (human, extraction only, definition-independent)
- Reads only the shared panel (Reactome NTRK signalling, nervous-system
  development, NTRK receptors, neurotrophin ligands, FOXP2) plus an
  expression-stratified `random_null_pool` from each cohort matrix, collapses
  duplicate symbols, and writes per-cohort panel matrices, sample metadata and
  per-column QC.
- Records the confounders it will need later: a 26-gene neural-content marker
  score and log2 library size. No programme score is defined here, so the
  scoring definition cannot leak into the extraction.
- NTF4 is absent from the CGGA693 matrix (present in GLASS) — the two cohorts do
  not have the same NTRK2 ligand axis.

`09_human_receptor_headtohead.py` (human, the head-to-head; score definition C)
- **Definition A** (primary, non-circular): receptor-stripped mean-z programme
  score. NTRK1/2/3 and NGF/BDNF/NTF3/NTF4 are removed from every set before
  scoring, so the programme cannot contain the genes it is tested against.
  Primary set Reactome `SIGNALING_BY_NTRKS`; sensitivity sets
  nervous-system-development and their union. Tested for recurrence change
  against an **expression-bin-matched random gene-set null** drawn from each
  cohort's own matrix (1000 permutations), and for linkage to each receptor by
  univariate Pearson/Spearman plus a multivariate standardised-beta model.
- **Definition B** (parallel, reported separately, never pooled with A): the
  three ligand-receptor axes, axis score = min(z(receptor), mean z of the
  receptor's cognate ligands); NTRK2 ligand union = BDNF|NTF4. Reported both as
  the continuous min-z score and as a receptor+ligand co-detection rate, because
  the two readings rank the receptors differently.
- Every test is run raw and with neural-content + log2 library size adjusted
  together, and both versions are written out. Receptor detection rate is
  reported so an untestable receptor cannot look negative.
- Verdict rule, two branches, both fixed before the run: winner = largest
  statistic per axis; separation is established by BH-adjusted p < 0.05
  (McNemar / Wilcoxon / Mann-Whitney families within an axis) or, for the
  programme-linkage and FOXP2 axes, by a patient-resampled bootstrap 95% CI on
  the difference that excludes zero. Beating both siblings -> `supports` and
  both siblings `against`; beating one -> `supports` and that sibling `against`.
- 87 data is not read or produced.

Result-changing parameters (human arm): bootstrap 3000 / permutation 1000, seed
20261001; neural-content control set = 26 genes; BH families = the receptor
contrasts within an axis and cohort; detection threshold TPM > 1 (GLASS) and
CPM > 1 (CGGA); GLASS recurrence = paired within patient, CGGA = independent
groups.

Result-changing parameters (earlier arms): BH correction within the 11-gene
family; Fisher
exact tests two-sided; MH strata = `nCount_RNA` quartiles computed on the pooled
48,159 cells; composition standardisation weights = Wildtype cell-type
fractions; sample-level tests need >= 3 samples per group; no random seeds are
used anywhere in this module (all tests are exact/rank-based).

## Software and data sources

- Python 3.11.15 — numpy 2.4.6, pandas 2.3.3, scipy 1.17.1, anndata 0.12.19
- R 4.5.2 (2025-10-31) — monocle3 1.4.26, SummarizedExperiment 1.40.0,
  ggplot2 4.0.3
- Wisp execution context: `local`; model/runtime metadata: unavailable
- `R:` and `D:` sources are the user's own experimental deliverables; the
  access date is the run date recorded in the run ids below

## Commands and scripts

- `python newAnno/stage11_ntrk2_focus/scripts/01_ntrk_family_bulk_contrasts.py`
  (run `23326c7f-5720-45d1-830f-fb1bf4036c36`)
- `Rscript newAnno/stage11_ntrk2_focus/scripts/02_export_ntrk_family_user_cds.R`
- `python newAnno/stage11_ntrk2_focus/scripts/03_mouse_v3_ntrk_family.py`
  (run `ec47750e-5d89-42e4-8ed0-0534732a2d35`)
- `python newAnno/stage11_ntrk2_focus/scripts/04_cellline_receptor_axes.py`
  (run `eede818f-f4f0-488d-aa46-b7826921da1c`)
- `python newAnno/stage11_ntrk2_focus/scripts/05_mouse_ntrk2_compartment_depth.py`
  (runs `0dbac6d6-c5a4-4553-b291-42057c163996`, final
  `52a03ef3-59c9-4b56-9b6f-d023734da5f2`)
- `python newAnno/stage11_ntrk2_focus/scripts/06_ntrk_receptor_scorecard.py`
  (runs `272bf12b-e4fc-4f54-947d-b9cfa1bea82b`, final
  `cab7990a-3994-4667-ae47-3b659ae6f6d9`, which re-scored after the verdict
  vocabulary gained `neutral`)
- `python newAnno/stage11_ntrk2_focus/scripts/07_figures_fig6_ntrk_receptor.py`
  (runs `5687a116-e0fa-4496-a9c0-358ffa075e05`, final
  `147489bc-a50b-4647-ad05-a4e160ff8a3d` — figure closure, see the figure
  verification note below)
- `python newAnno/stage11_ntrk2_focus/scripts/08_human_layer_extract.py`
  (run `270c5422-e856-4240-a264-206e177406b6`, exit 0)
- `python newAnno/stage11_ntrk2_focus/scripts/09_human_receptor_headtohead.py`
  (runs `270c5422-e856-4240-a264-206e177406b6`, then `24620c55-8bb9-4109-9faf-307ef6864201`
  after the `source_table` provenance fix, then `70e13b1d-1cae-4b57-b98a-7a588e48648c`
  after the analysis-meta `verdict_rule` string was aligned with the implemented
  two-branch rule; each rerun changed exactly one file and left the other 15
  byte-identical, verified by SHA256-16 before/after)
- `python newAnno/stage11_ntrk2_focus/scripts/10_foxp2_receptor_partial.py`
  (final run `7b084c76-eeb4-4e66-8ae5-c3eeb6c5b939`; earlier iterations
  `bb7b8a2b-…` added the missing-gene guard, `9c66f3d3-…` split the NTRK2 ligand
  row into per-single-ligand rows with a flagged union, `cfaa4f27-…` fixed the
  `one_per_patient` scale, which had silently mapped a RangeIndex instead of
  sample barcodes). Writes the per-single-ligand gate and the FOXP2 receptor
  attribution, and feeds the logic report in
  `newAnno/results/reports/2026-10-01_ntrk_receptor_attribution_logic_v1.md`.

## Outputs

All tables are under `newAnno/results/tables/ntrk2_focus_v1/`.

Bulk arm
- `ntrk_family_three_contrasts_v1.csv` — the 11 family genes in the three
  DESeq2 contrasts
- `ntrk_family_receptor_fdr_status_v1.csv` — per receptor x contrast: baseMean,
  log2FC, padj, FDR verdict, expression percentile
- `ntrk_family_head_to_head_v1.csv` — receptor ranking per contrast
- `ntrk_family_foxp2_target_membership_v1.csv` — the 9 FOXP2 sets x genes
- `ntrk_family_meta_v1.json` — inputs, SHA256-16, run parameters

Cell-line scRNA arm
- `cellline_ntrk_family_percell_v1.csv` — per-cell counts (48,159 x 17 columns)
- `cellline_ntrk_family_detection_v1.csv`, `..._by_time_v1.csv`,
  `..._by_cluster_v1.csv`, `..._by_pseudotime_bin_v1.csv`,
  `..._trend_tests_v1.csv`, `..._trend_curves_v1.csv`
- `cellline_depth_by_time_v1.csv` — the depth confounder profile
- `cellline_family_relapse_enrichment_v1.csv` — Relapse-vs-rest OR, BH padj
- `cellline_receptor_relapse_depth_stratified_v1.csv` and
  `..._strata_detail_v1.csv` — MH OR per receptor and its four strata
- `cellline_receptor_ligand_codetection_v1.csv` — receptor x ligand x scope
- `cellline_receptor_competence_v1.csv` — the one-line-per-receptor summary
- `cellline_foxp2_receptor_codetection_v1.csv` — FOXP2 x receptor
- `cellline_receptor_axes_meta_v1.json`

Mouse arm
- `mouse_ntrk_family_gene_availability_v1.csv`, `..._by_group_v1.csv`,
  `..._by_sample_v1.csv`, `..._by_celltype_v1.csv`,
  `..._by_malignant_cluster_v1.csv`, `..._group_tests_v1.csv`,
  `..._paired_receptor_tests_v1.csv`, `..._pseudobulk_correlations_v1.csv`,
  `..._meta_v1.json`
- `mouse_ntrk2_depth_by_group_v1.csv`, `..._by_compartment_v1.csv`,
  `..._celltype_stratified_v1.csv`, `..._composition_standardised_v1.csv`
- `mouse_ntrk2_malignant_group_tests_v1.csv`,
  `..._malignant_sample_level_v1.csv`, `..._malignant_sample_tests_v1.csv`
- `mouse_ntrk2_depth_stratified_treat_v1.csv`,
  `..._ligand_codetection_v1.csv`, `mouse_ntrk2_composition_meta_v1.json`

Synthesis
- `ntrk_receptor_axis_evidence_v1.csv` — one row per arm x axis x receptor
- `ntrk_receptor_scorecard_v1.csv`, `..._by_arm_v1.csv`,
  `ntrk_receptor_scorecard_meta_v1.json`
- `ntrk2_single_gene_verdict_v1.md` — the verdict record

Human bulk-glioma arm (added 2026-10-01, 16 products in
`ntrk2_focus_v1/human_layer_v1/`)
- Extraction: `glass_panel_samples_v1.csv` (425 x 2,536),
  `glass_sample_metadata_v1.csv`, `glass_sample_qc_v1.csv`,
  `glass_receptor_pairs_v1.csv` (373 pairs, 177 with the panel on both sides),
  `cgga693_panel_samples_v1.csv` (693 x 2,518) and its metadata/QC,
  `human_panel_genes_v1.csv`, `human_layer_extract_meta_v1.json`
- Scoring: `human_program_definition_v1.csv` (the genes actually scored per
  definition), `human_program_sample_scores_v1.csv` (per sample: programme score,
  receptor/ligand z, raw and neural-adjusted),
  `human_program_null_permutation_v1.csv`
- Head-to-head: `human_ligand_receptor_axes_v1.csv`,
  `human_receptor_headtohead_v1.csv` (90 contrast rows),
  `human_receptor_axis_evidence_rows_v1.csv` (96 scorecard-format evidence rows),
  `human_layer_analysis_meta_v1.json`
- Receptor attribution (step 10): `human_ligand_gate_v1.csv` — per-gene detection
  and per-receptor co-detection with **one row per single ligand**, plus a
  `union_flag=True` row for NTRK2's `BDNF|NTF4` that must not be compared against
  a single-ligand row; `human_foxp2_receptor_partial_v1.csv` — marginal,
  conditional and bootstrap asymmetry rows (92 rows, 2 scales x 2 adjustments);
  `human_foxp2_receptor_partial_meta_v1.json`
- Reports: `newAnno/results/reports/2026-10-01_human_layer_ntrk_receptor_headtohead_v1.md`
  and `newAnno/results/reports/2026-10-01_ntrk_receptor_attribution_logic_v1.md`
  (the NTRK1/2/3 attribution logic that connects the computational layers to the
  wet-lab prediction set)

Figure
- `newAnno/figures/fig6_ntrk_receptor_axes_v1.png` / `.pdf` (1989 x 2270 px at the
  saved DPI) and `newAnno/results/tables/ntrk2_focus_v1/fig6_ntrk_receptor_axes_v1_caption.md`

## Figure verification

Closed on the render `147489bc-a50b-4647-ad05-a4e160ff8a3d` by pixel
inspection of the saved PNG (whole figure plus crops of every panel and of
each text-dense corner), not by the script's collision scan alone:

- Defect found and fixed: in panel e the two-line mouse statistic annotation ran
  up to the `Ntrk2` legend key (the closing bracket touched the marker). The
  annotation is now wrapped over three shorter lines and clears the key.
- The script's `collision scan` is treated as advisory only. Before the fix it
  reported 6 hits that include geometrically impossible pairs (for example
  panel b's x-label against panel f's scorecard cells, which sits about 1,000 px
  away in the image), because it read text extents left over from the layout of
  an earlier draw. It now re-draws (`fig.canvas.draw()`) before measuring, and
  it also scans legend text, so the class of defect found in panel e is no
  longer excluded. It reports `0 text/text or text/spine hits` for this render.
  Panel b's earlier legend-box/label collision was removed by replacing the
  legend with an inline colour key.

## Headline outcome

Scorecard (supports / against / null / not testable; 17-19 axes per receptor):

| receptor | supports | against | null | not_testable | net |
|---|---|---|---|---|---|
| NTRK2 (TrkB) | 10 | 2 | 5 | 0 | +8 |
| NTRK1 (TrkA) | 0 | 5 | 4 | 3 | -5 |
| NTRK3 (TrkC) | 1 | 7 | 5 | 1 | -6 |

The cell-line arm is coherent for NTRK2; the mouse arm is not, and must not be
used to claim a mouse tumour-cell NTRK2 increase (details and numbers in the
verdict record).

Human bulk-glioma arm (GLASS n = 425 / 177 pairs, CGGA693 n = 693). This arm
does **not** reproduce "the NTRK programme lands on NTRK2":

- **NTRK1 is weak — confirmed.** Detectable in only 21.7% (GLASS) / 23.8% (CGGA)
  of samples versus 99.8% / 95.4% for NTRK2 (McNemar p ≈ 1e-97 / 1e-147); lowest
  programme linkage in CGGA; FOXP2 linkage ≈ 0 in GLASS.
- **NTRK3 is not weak — refuted.** NTRK3 carries the **strongest** programme
  linkage in 12/12 set x cohort x adjustment combinations (univariate r, e.g.
  GLASS Reactome raw 0.491 vs NTRK2 0.335; CGGA 0.836 vs 0.787) and in all 12
  multivariate models. NTRK2 ranks first on only 2 of 12 axes per cohort
  (FOXP2 linkage, and IDHwt recurrence change in GLASS only).
- **What does survive for NTRK2:** it is the only receptor whose cognate ligand
  is broadly co-present (receptor+ligand double detection 53.2% / 18.0% versus
  3.6% / 2.3% for the NTRK3-NTF3 axis, because NTF3 is near-absent), and the
  only receptor strongly linked to FOXP2 (rho 0.460 / 0.543).
- **Mechanism of the NTRK3 result:** NTRK2 and NTRK3 are collinear
  (r = 0.50 GLASS, 0.77 CGGA) while NTRK1 is near-orthogonal, so multivariate
  partial betas hand the shared variance to NTRK3. The univariate ordering does
  not depend on that model.
- **GLASS caveat:** after the neural-content adjustment NTRK2's programme
  linkage collapses (0.335 -> -0.046), so in GLASS that linkage is largely normal
  brain content; in CGGA it halves but survives (0.787 -> 0.360).
- **Programme-level recurrence change is cohort-dependent:** the
  receptor-stripped Reactome NTRK programme rises at recurrence in CGGA
  (z = 5.2-6.6, p = 0.001, including after adjustment) but is flat in GLASS IDHwt
  (p = 0.70). What rises in GLASS is the nervous-system-development set
  (z = 2.61, p = 0.004; z = 3.87, p = 0.001 in the R1 stratum).
- Three requested human cohorts were named; only two are delivered, hGBMscRNA is
  not usable locally.

Receptor attribution (step 10, added 2026-10-01). Because the programme score is a
**family-level** readout of a collinear receptor module, it cannot attribute a
single receptor; attribution needs receptor-specific axes. On those:

- **Ligand gate, single-ligand criterion** (the fair comparison — NTRK2's
  `BDNF|NTF4` union is flagged separately and only adds 0.95 pp): among
  receptor-positive samples, cognate ligand is present in 52.4% (GLASS) / 16.2%
  (CGGA) for NTRK2-BDNF, 31.9% / 41.6% for NTRK1-NGF and **3.6% / 2.2% for
  NTRK3-NTF3**. GLASS agrees on both the threshold and the rank criterion
  (NTRK2 37.2 > NTRK1 30.3 > NTRK3 23.6); in CGGA the two criteria disagree
  (rank criterion is a near-tie at 30.7 / 30.0 / 29.9), so the ligand gate is
  GLASS-supported and CGGA-criterion-dependent.
- **FOXP2 attribution** (new): conditioning the two collinear receptors on each
  other, only NTRK2 keeps its FOXP2 link. Asymmetry index
  `r(FOXP2~NTRK2|NTRK3) - r(FOXP2~NTRK3|NTRK2)` is **+0.387 [+0.268, +0.504]**
  (CGGA, neural-adjusted +0.352 [+0.225, +0.480]) but **not separable in GLASS**
  (+0.099 [-0.122, +0.320]; per-patient scale +0.175 [-0.124, +0.458]). NTRK3's
  FOXP2 link vanishes under neural adjustment in CGGA (0.135 -> 0.005).
- Net: NTRK2 is the only receptor passing all three gates — expressed in tumour,
  cognate ligand co-present, and FOXP2-linked beyond neural content. Each leg
  rests mainly on one cohort (ligand gate on GLASS, FOXP2 attribution on CGGA).
  The full logic, its falsifiable wet-lab prediction set and its wording rules are
  in `newAnno/results/reports/2026-10-01_ntrk_receptor_attribution_logic_v1.md`.

## Limitations

- **Mouse arm contradiction.** In the malignant compartment the mouse data point
  to Ntrk3 (CIN and Relapse 2.6x WT; sample-level p = 0.057, n = 3-4 per group),
  while Ntrk2 is flat. The whole-tissue Ntrk2 increase at Treat is driven by
  non-malignant compartments and by composition (about 37% of the rise disappears
  after Wildtype-composition standardisation).
- **Treat group has almost no malignant cells** (77 of 42,113, 0.18%). Any
  Treat-phase malignant-programme statement from the V3 mouse object is
  under-powered; this also affects claims elsewhere in the V3 story that lean on
  the Treat malignant compartment.
- **Mouse depth:** Treat median nCount 3,303 and Relapse 3,352 versus WT 7,053,
  so cross-group abundance comparisons must be reported with the depth controls
  in this module.
- `Ntrk1` is absent from the V3 mouse matrix, so no mouse Ntrk1 statement exists.
- **Pseudoreplication:** cell-level Fisher p values in the mouse arm are inflated
  (thousands of cells from a handful of animals). Only the sample-level tests
  should be quoted as evidence.
- Detection-based tests are dropout-limited (NTRK1 0.23% in the cell line). A
  null result for a low-expression receptor means "not resolvable here", not
  "biologically absent".
- entrectinib is a pan-Trk inhibitor, so receptor specificity cannot come from
  drug selectivity; it rests on expression plus ligand availability.
- Human (GLASS/CGGA/hGBMscRNA) receptor head-to-head: **added 2026-10-01 for
  GLASS and CGGA693 only** (hGBMscRNA not usable locally). It refutes "the
  programme lands on NTRK2": NTRK3 carries the programme linkage in both
  cohorts, while NTRK2's surviving advantages are FOXP2 linkage and being the
  only ligand-competent axis. A fig6 claim of the form "the NTRK programme lands
  on NTRK2, so 1 and 3 are weak" is contradicted at the human bulk layer and
  must be restated as "NTRK2 is the FOXP2-linked, ligand-competent receptor;
  NTRK1 is unexpressed; NTRK3 is expressed and programme-linked but
  ligand-starved".
- The human arm's `human_receptor_headtohead_v1.csv` carries empty `p` and
  `padj_BH` columns for the programme-linkage and FOXP2 axes (those use the
  bootstrap-CI branch by design) and for the CGGA independent-group contrasts
  (no test statistic constructed). The BH-adjusted numbers for the axes that do
  have p values are in the `note` column of
  `human_receptor_axis_evidence_rows_v1.csv`; do not read the empty head-to-head
  cells as "not significant".
