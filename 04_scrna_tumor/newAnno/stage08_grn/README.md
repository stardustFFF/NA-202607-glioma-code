# stage08_grn — GRN / SCENIC (V3)

Closes **gap #1** of the V3-vs-V2 gap list (`results/reports/2026-08-31_session_summary_and_bam_plan.md` §1.3):
the V2 notes claimed a TF-regulatory ("SCENIC / AP-1 hub") layer, but neither V2 nor V3 ever had code or
artifacts for it. This module builds that layer from the V3 annotated object, from scratch, with recorded
provenance — and the claim does not survive the register-level analysis (§6.4).

**Question.** Does the malignant compartment acquire a TF-regulatory programme along
Wildtype → CIN → Treat → Relapse, and is the previously claimed "AP-1 hub" (Fos/Atf3/Jun) supportable?

**Answer (short).** No AP-1 hub: among the 26 AP-1 family TFs, none is in the top decile of *both*
network out-degree and Relapse-vs-Wildtype regulon activity; the strongest AP-1 member by network
out-degree (`Jun`, rank 28/1,225) has a Relapse-vs-Wildtype Cliff's δ of −0.002 (p = 0.67). The
family-wide AP-1 shifts are small and mostly negative. Numbers in §6.

---

## 1. Inputs

| role | path | notes |
|---|---|---|
| annotated object (obs + `layers/counts`) | `newAnno/stage01_qc_integration/outputs/rds/scvi_gpu_final.h5ad` | 151,363 cells × 17,434 genes |
| TF list | `newAnno/stage08_grn/ref/cistarget/allTFs_mm.txt` | 1,390 TFs (from the cisTarget distribution) |
| cisTarget rankings + motif annotations | `newAnno/stage08_grn/ref/cistarget/` | see §3.3, downloaded by `00_download_cistarget_dbs.py` |
| gene order (target panel) | `data/processed/gene_order_mm10.txt` | intersected with the object's var_names → 13,425 targets |

The object is the frozen V3 annotation (`SC_biological_annotation_v3.csv`); no V2 object is read.

## 2. Scripts and commands (project root = `<analysis project root>`)

Python is `python` (3.12.7); R is `Rscript`.

| # | script | command | wall time |
|---|---|---|---|
| 00 | `00_download_cistarget_dbs.py` | `python newAnno\stage08_grn/scripts/00_download_cistarget_dbs.py` | 1× |
| 01 | `01_build_grn_input.py` | `... 01_build_grn_input.py --n-cells 12000` | 1 min |
| 02 | `02_grn_grnboost2.py` | `... 02_grn_grnboost2.py --workers 22 --chunks 13 --seed 777` | 37 min |
| 03 | `03_regulons_rcistarget.R` (×12 shards) | `powershell -File newAnno\stage08_grn/scripts/03_run_cistarget_shards.ps1` (shard *i*/12, `--n-cores 1`), then `--merge-only` | 19.1 min shard wall + 4.5 min merge（12 shards, 1 core each, 2 waves of 7+5; cumulative shard CPU ≈ 114.6 min; shards 20:42:07 → 21:01:13, merge finished 21:05:41） |
| 04 | `04_aucell_regulon_activity.R` | `Rscript newAnno\stage08_grn/scripts/04_aucell_regulon_activity.R` | 126 min |
| 05 | `05_regulon_downstream.py` | `python newAnno\stage08_grn/scripts/05_regulon_downstream.py` | 3.0 min |
| 05b | `05b_regulon_depth_sensitivity.py` | `python newAnno\stage08_grn/scripts/05b_regulon_depth_sensitivity.py` | 0.2 min |
| 06 | `06_fig_scenic_regulons.py` | `python newAnno\stage08_grn/scripts/06_fig_scenic_regulons.py` | <1 min |

Run ids (wisp Runs, harvested): cisTarget 12-shard rerun `cf3f4733-bbc3-4fd6-998e-e600689d5f8d`,
AUCell full `ea4d7a15-eb8e-4e68-adc0-ce7075d1c064`, GRNBoost2 full `c3d50eb5-a8b7-4017-88fb-88a3d29d74bf`,
downstream `272b9293-9394-46c0-a21c-80d42f528e9d` (reproducibility re-run), depth sensitivity
`76e222fa-e8fe-458d-baff-191864bc32df` (reproducibility re-run). The two re-runs reproduced all
seven `outputs/tables/*.csv` **byte-identically** (SHA256), so the figure and the numbers below are
reproducible from the recorded scripts.

## 3. Method

### 3.1 GRN inference (`01` + `02`)
- Subsample of 12,000 cells, allocated **sqrt-proportionally over `cell_type_refined` × `group`**
  strata (48 strata, ≥25 cells per stratum where available) so rare TME types are not crowded out;
  `seed = 777`. Normalisation: `normalize_total(1e4) + log1p` on raw `layers/counts` (float32).
- GRNBoost2 (`arboreto` 0.1.6, local Dask cluster) split into 13 target chunks × 22 workers, run
  per chunk (`adjacencies_partNN.tsv`) and merged → `adjacencies.tsv`.
- Result: **1,169,120 edges** (2,430,284 raw, deduplicated/importance-filtered), 1,225 TFs,
  13,425 targets. Columns: `target`, `TF`, `importance`.

### 3.2 Regulons / cisTarget (`03`)
- One gene set per TF = its **top 100 targets** by GRNBoost2 importance restricted to ranking-DB genes
  (`--max-targets 100`; result-changing parameter, records in `regulon_run_meta.json`).
- `RcisTarget::cisTarget` against `mm10__refseq-r80__10kb_up_and_down_tss.mc9nr` rankings with
  `motifAnnotations_mgi_v9`, **high-confidence categories only** (directAnnotation + inferredBy_Orthology);
  significance: NES ≥ 3, AUC max-rank 5 %, gene ERN max-rank 5,000, min 10 genes.
- Regulons are named after the **annotated** TF (as pySCENIC does), so a gene set named after TF X can
  contribute genes to the regulon of the TF the motif is annotated to.
- Result: 1,419 regulons — 982 named after a TF that is also in the GRNBoost2 panel, the other 437 named
  after TFs that appear only as co-annotations inside a motif string (e.g.
  `Fos (inferredBy_Orthology). Atf3 (directAnnotation).`), median regulon
  size 230, 751,381 TF–target edges inside regulons, 238,353 significant motif rows;
  244 further candidate TFs had fewer than 10 targets and were dropped, so 1,663 TF names entered
  regulon assembly and 1,419 survived it.

### 3.3 AUCell (`04`)
- All 151,363 cells (no subsampling) × 1,419 regulons, `aucMaxRank = 5 % of the ranking`, one core.
- Output parquet is cells × regulons with an explicit `barcode` column, in object `obs` order
  (guarded by `stopifnot` on barcode identity against the h5ad).

### 3.4 Tables (`05`, `05b`) and figure (`06`)
- 05: activity per (cell type × stage); malignant-compartment stage dynamics with
  **Cliff's δ** (Relapse vs Wildtype, tie-corrected) + Mann–Whitney q; TF out-degree hub ranking of the
  network itself; AP-1 verdict table; depth/CNV covariate scan (Spearman per regulon).
- 05b: re-estimates every δ inside depth strata shared by Wildtype and Relapse malignant cells
  (n_genes 10–90 %; n_genes ∧ total_counts; IQR version), no RNG.
- 06: 4-panel figure `fig_GRN1_scenic_regulons.png/.pdf` (figure-style `apply_figure_style(frame="open", sizes=(8,7,6))`).

## 4. Outputs

```
outputs/
  grn_input/     expr_subsample.parquet (12,000 × 17,434), subsample_meta.csv, gene_order.txt,
                 gene_panel.txt (13,425), tf_list.txt (1,390), run_meta.json
  grn/           adjacencies_part00..12.tsv, adjacencies.tsv (1,169,120 rows), grn_run_meta.json
  regulons/      regulons_raw_shard01..12of12.tsv, shard01..12_timing.tsv, motif_enrichment.tsv,
                 regulons.tsv (751,381 rows), regulons_summary.tsv (1,419), regulon_run_meta.json, logs/
  aucell/        aucell_regulon_activity.parquet (151,363 × 1,419 + barcode), regulon_auc_summary.csv,
                 aucell_run_meta.json
  tables/        regulon_activity_by_celltype_stage.csv   (68,112 rows: cell type × stage × regulon)
                 regulon_dynamics_malignant.csv           (1,419 regulons, malignant n = 53,179)
                 tf_network_hubs.csv                      (1,225 TFs)
                 ap1_hub_report.csv                       (26 AP-1 TFs, all columns of both rankings)
                 regulon_activity_depth_covariate.csv     (1,419 × 4 covariates)
                 regulon_depth_matched_sensitivity.csv    (per regulon, 3 strata)
                 regulon_depth_matched_summary.csv        (3 strata)
  figures/       fig_GRN1_scenic_regulons.png / .pdf
ref/cistarget/   mm10 mc9nr rankings (1.0 GB) + v10-clust rankings/scores, motifs-v9/v10 MGI tables,
                 allTFs_mm.txt, SOURCES.txt
```
Smoke/probe directories (`grn_smoke*`, `regulons_smoke`, `regulons_calib`, `aucell_smoke`,
`aucell_probe`) are retained as evidence for the diagnosed defects in §7; they are not analysis inputs.

## 5. Result-changing parameters (for the README/manuscript)

| parameter | value | effect |
|---|---|---|
| subsample size / allocation | 12,000 cells, sqrt over cell type × stage | network prior; larger sizes cost linearly |
| top targets per TF gene set | 100 | sets the regulon size (median 230) and the cisTarget recovery AUC |
| NES threshold | 3.0 | number of regulons (1,419) |
| AUC max-rank (cisTarget) | 5 % | sensitivity of motif recovery |
| AUCell `aucMaxRank` | 5 % | absolute AUC values, not the stage deltas |
| reference group for δ | Wildtype | sign convention (guarded in 05b) |
| depth strata bounds | 10–90 % shared, IQR shared | strictness of the sensitivity check |

## 6. Results

**Network.** Out-degree hubs are neuronal-lineage and RNA-binding/ribosomal TFs — top 10:
Zbtb20 (5,961 targets), Sox6, Nfib, Rps4x, Sox10, Nfia, Rorb, Tcf12, Rbfox2, Mbnl2. No ETS-family
member is in the top 20 (best: `Etv6`, rank 42), so the network is not an ETS-driven artefact.

**Malignant stage dynamics.** No regulon moves more than **4.6 % of the AUC scale**: the maximum
|Δmean AUC| vs Wildtype over all 1,419 regulons is 0.0459, while the 20 largest |δ| regulons stay
within 0.038. The 4.6 % bound is set by `Glyctk` in the 77-cell Treat group (next largest: 0.0419
`Esrp2`/CIN, 0.0383 `H1fx`/Relapse), so it is a conservative upper bound that includes the minority
stage rather than a property of the Relapse compartment. Median |δ| is **0.095** over all 1,419
regulons and the maximum is **0.54** (`Zfp30`, a low-AUC zinc-finger regulon whose δ is inflated by
the small absolute AUC values: 0.0273 → 0.0356).
Depth matching keeps the ranking: under the joint depth stratum (n_genes **and** total_counts inside
the shared 10–90 % range) ρ = 0.975 with **16/20** of the top 20 kept; n_genes alone gives 17/20
(ρ = 0.988) and the tightened IQR stratum 10/20 (ρ = 0.759). The sign is preserved for 20/20 top
regulons in all three strata (relaxed 10–90 % or tightened 25–75 % bounds).
All AUC values correlate with depth (median |ρ| = 0.31 for `n_genes`, 0.31 for `total_counts`,
0.29 for `cnv_score`, 0.18 for `pct_counts_mt`), which is why the depth-matched columns accompany
every stage comparison.

**AP-1 verdict (retraction of the V2 claim).** 26 AP-1 family TFs are present in the network and in
the regulon set. Median percentiles are 0.71 (network out-degree) and 0.72 (|Relapse shift| activity),
but **no AP-1 member reaches the 90th percentile of both** — 5 members sit above the 90th network
percentile (`Jun`, `Jund`, `Junb`, `Mafb`, `Fos`) yet their |Relapse shift| percentiles are only
0.015 / 0.755 / 0.786 / 0.448 / 0.337, and **not one** of the 26 members is above the 90th percentile
of the |Relapse shift| ranking (best: `Maf`, 0.871). The members that are high on network
out-degree have essentially no activity shift (`Jun` δ = −0.002, p = 0.67; `Jund` δ = −0.16;
`Junb` δ = −0.17), and the members with the largest |δ| are negative (`Maf` δ = −0.218,
`Batf3` δ = −0.216, `Fosb` δ = −0.203). Sign is preserved for all 26 under depth matching.
AP-1 is therefore a generalist network hub of the V3 object, not a Relapse-acquired programme.

## 7. Limitations

1. **Treat malignant cells are 77** (Wildtype 24,719 / CIN 9,837 / Relapse 18,546). Every Treat cell
   statistic in panel b and in `regulon_dynamics_malignant.csv` is shown but cannot carry a claim.
2. The GRN is inferred on 12,000 cells, not the full object; regulons are a *prior* — per-cell
   activity (AUCell) is on all cells, but network structure is subsample-dependent.
3. Absolute AUC values are small (0.01–0.35), so rank effect sizes (δ) are much more sensitive than
   the AUC differences they summarise; both are therefore reported together.
4. Depth is confounded with stage in the malignant compartment (see §6), and the AUC↔depth coupling
   is regulon-specific (median |ρ| ≈ 0.3, 90th percentile ≈ 0.58).
5. cisTarget sharding has **no automatic completeness check**: the merge prints only
   "merging N shard file(s)". After any (re-)run, assert that
   `regulons_raw_shard*` = 12 and `adjacencies_part*` = 13 files exist before trusting the merge —
   the failure mode that silently dropped 5/12 shards on 2026-09-30 (§7.1).
6. The figure's panel b shows the top 20 regulons by |δ|, a selection made on the same statistic that
   is then tested for depth robustness; the depth-matched columns are the guard, not an independent
   replication.

### 7.1 Provenance notes and corrections (read before quoting numbers)

- **cisTarget lost 5/12 shards (2026-09-30), silently.** Root cause: `RcisTarget::addMotifAnnotation()`
  calls `bplapply()` without passing `BPPARAM`, so each concurrently launched shard used the registered
  default (a `SnowParam` polling a random port); port collisions (11218/11220/11221) killed
  shards 02, 03, 05, 10, 11. Fix (in `03_regulons_rcistarget.R`): register an explicit default
  backend before any cisTarget call — `BiocParallel::SerialParam(progressbar = FALSE)` for the
  single-core production shards, `SnowParam(workers = N_CORES, type = "SOCK", progressbar = FALSE)`
  when `N_CORES > 1` — so `addMotifAnnotation()` inherits a known backend instead of the Windows default.
  The whole 12-shard stage was re-run as run `cf3f4733-bbc3-4fd6-998e-e600689d5f8d`; the earlier run
  `0643bb00-8594-4865-bff0-53df7a8aebf3` is **superseded and must not be quoted**.
- **AUCell wrote an empty barcode column in its first revision** (smoke and full runs alike) while the
  R process still exited 0. Cause: the AUC matrix was built with `Matrix::%*%` against a `Diagonal`
  argument, which drops `dimnames`. Fixed in `04_aucell_regulon_activity.R` and verified afterwards
  (`04` now carries a `stopifnot` on barcode identity). The shipped parquet has 151,363 non-null,
  unique barcodes; run `ea4d7a15-eb8e-4e68-adc0-ce7075d1c064` (126 min, started after the fix)
  produced it, and the downstream tables join on those barcodes in `obs` order.
- **`outputs/grn/grn_run_meta.json` recorded `n_cells = 25000`.** That value was a hard-coded default
  in the revision running at 20:05 (the script was edited at 20:12, mid-run). Corrected to **12,000**
  on 2026-10-01; evidence: the GRNBoost2 stdout of run `c3d50eb5-…`
  ("matrix: 12,000 cells x 13,425 genes"), `grn_input/run_meta.json` (`n_cells_subsample = 12000`) and
  the input parquet itself (12,000 rows). The correction is recorded in the file as `n_cells_note`.
- `03` merge-time provenance now reads `n_cores` per shard from `shardNN_timing.tsv`
  (`n_cores_per_shard = 1`) instead of the merge invocation's default.
- All 13 GRN chunk files (`adjacencies_part00..12`) and all 12 shard files are present; the merge
  windows are contiguous with no gaps (parts 20:05:56 → 20:41:31, shards 20:52 → 21:01).

## 8. Environment (observed, not inferred)

Python 3.12.7 — arboreto 0.1.6, dask 2026.7.1, distributed 2026.7.1, pandas 2.3.3, numpy 2.4.4,
scipy 1.16.3, pyarrow 25.0.0, anndata 0.13.2, h5py 3.16.0, matplotlib 3.11.1.
R 4.5.2 — RcisTarget 1.29.0, AUCell 1.32.0, BiocParallel 1.44.0, data.table 1.18.4, jsonlite 2.0.0,
hdf5r 1.3.12, arrow 24.0.0, Matrix 1.7.5.
Figure style: `figure-style` skill (`kernel.py` + `runtime.py`, loaded with `exec(..., globals())`).

## 9. Figure contract

`fig_GRN1_scenic_regulons` — (a) top-20 network out-degree hubs with the AP-1 family marked and the
best AP-1 rank annotated; (b) heatmap of Δmean AUC vs Wildtype for the 20 largest |δ| malignant
regulons, row labels carrying δ, with the depth-matched overlap in the title; (c) distribution of δ over
all 1,419 regulons with the 26 AP-1 δ values marked as ticks and the largest AP-1 shift annotated;
(d) per-AP-1-member paired percentiles (network out-degree vs |δ| activity), one row per member, with
the "needs a high percentile on both axes" reading.
Titles state the two retractions needed for honest reading: no ETS dominance, no AP-1 hub.
