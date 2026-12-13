# stage06 — malignant subcluster (V3)

Malignant-cell subclustering, trajectory (slingshot + monocle3), stage progression,
senescence/neural enrichment, and the figures built from them.

## Inputs (read-only)

| Path | Role |
|---|---|
| `newAnno/stage01_qc_integration/outputs/rds/malignant_subset_v3.h5ad` | malignant subset, 53,265 cells |
| `newAnno/results/tables/pseudotime_violin_stage_v3/` | figure 31's own tables (written by the script) |

`outputs/rds/` and the top-level `outputs/*.csv` are the cached intermediates
(`malig_v3_meta.csv`, `malig_v3_monocle3_pt.csv`, `malig_v3_slingshot_pt*.csv`,
`malig_v3_cds.rds`, `malig_v3_diffmap.csv`, `malig_v3_hvg*`). Everything downstream
reads these rather than recomputing R trajectories.

Figure 31 writes its tables to `results/tables/pseudotime_violin_stage_v3/` (project
layout rule), not to `outputs/tables/`; that directory holds only the older V3 analysis
CSVs (`SC8_*`, `subcluster_senescence_*`, `sc_evolution_v3`, …).

## Key facts about the trajectory

- Pseudotime is **WT-rooted**, from `monocle3`. `monocle3_pseudotime` is defined on the
  learnt principal graph, so 1,277 of 53,265 cells are `NaN` (graph nodes not reached
  from the WT root — 1,267 of those are in Relapse). Any figure using pseudotime must
  state `cells_used` against `cells_total`.
- The replication unit is the **mouse**, not the cell. Per stage there are 4 WT, 3 CIN,
  4 Treat and 3 Relapse mice, and Treat has only 80 cells across 4 mice (AZIR_4 = 2).
  Cell-level Mann–Whitney p-values are therefore anti-conservative and are reported as
  descriptive only; per-mouse medians are the honest comparison.
- `Treat` is not a lower-pseudotime version of `CIN`: per-mouse medians are Treat 0.23 vs
  CIN 0.43, and the pooled cell-level comparison (CIN > Treat, p=9.6e-14) is driven by
  AZ_1 (2.19, 70% of CIN cells) versus all four Treat mice sitting near zero.

## Figure 31 — pseudotime violin by stage (requests: panel-d style, "分阶段的拟时序图")

`scripts/figure_pseudotime_violin_by_stage_v3.py`

- **Input**: `stage01_qc_integration/outputs/rds/malignant_subset_v3.h5ad`, obs column
  `monocle3_pseudotime`; stage from `progression_stage_v4`; mouse from `sample`.
- **Method**: panel A = cell-level violins per stage (trim=False, inner boxplot), the
  reference panel's form. Panel B = one row per mouse (median pseudotime, dot size ∝
  cells) with a heavy tick at the median of mice per stage — the replication-aware view.
- **Result-changing parameters**: stage order fixed to `WT, CIN, Treat, Relapse`;
  `NaN` pseudotime dropped (never imputed); dot size `clip(n/5, 26, 170)`; Mann–Whitney
  two-sided with `cliffs_delta = 2U/(n1*n2) - 1` (positive = stage_b higher).
- **Outputs**: `figures/31_pseudotime_violin_stage_v3.{png,pdf}` (also copied to
  `newAnno/figures/` as PNG), `results/tables/pseudotime_violin_stage_v3/`
  `{meta.json, stage_summary.csv, sample_summary.csv, stage_pairwise_tests.csv}`.
- **Gotcha**: `bbox_inches="tight"` re-fits the canvas to every text artist, so any long
  caption stretches the whole figure and shrinks the panels. The bottom caption is
  wrapped with `textwrap.fill(..., 150)` for this reason — keep it wrapped.

Numbers in the delivered figure: stage medians WT 0.32 (n=24,723) / CIN 1.09 (9,859) /
Treat 0.26 (80) / Relapse 4.38 (17,326); per-mouse medians of mice WT 0.32, CIN 0.43,
Treat 0.23, Relapse 4.55.

## Figure 30 and its standalone panels (A, B)

`scripts/figure_stage_progression_v3.py` builds the 4-panel figure 30 (A composition,
B density, C UMAP path, D timeline). Panels A and B are also published alone as
**two independent single-panel figures** — same data, same fonts, same call:

| Script | Figures | Tables |
|---|---|---|
| `scripts/figure_stage_progression_v3.py` | `30_stage_progression_v3.{png,pdf}` | — |
| `scripts/figure_progression_panels_standalone_v3.py` | `30A_stage_composition_v3.{png,pdf}`, `30B_stage_pseudotime_density_v3.{png,pdf}` | `results/tables/stage_progression_panels_v3/{stage_composition_by_pt_bin.csv, stage_density_summary.csv, meta.json}` |
| `scripts/figure_pseudotime_violin_stage_only_panelA_v3.py` | `31A_pseudotime_violin_stage_v3.{png,pdf}` (fig 31 panel A alone) | reads `results/tables/pseudotime_violin_stage_v3/` |

**The drawing code is shared, not copied.** `scripts/stage06_panels.py` holds
`draw_stage_composition`, `draw_pseudotime_density` and `draw_pseudotime_violin`; every
script above imports it. A panel therefore cannot drift from its appearance inside the
combined figure — change `stage06_panels.py` once and all four figures move together.
Any future panel addition belongs there too.

`stage06_panels.assert_no_text_collisions(fig)` is called by every `save_fig` in this
module: it draws the canvas, collects every visible text extent plus every visible
spine, and raises before saving if two texts overlap or a text crosses a foreign axes
spine. It does **not** enforce canvas bounds, because all four figures save with
`bbox_inches="tight"`, which grows the canvas to fit the text. Treat a raised
`AssertionError: text collisions` as a real layout defect to fix, not as a test to relax.

### Panel-defect fixes applied to the shared code

Three real defects were found by inspecting the rendered single panels and are now
fixed at the source (they had also been present in the combined figure 30):

1. **Stage label in the wrong band (panel A).** Peak labels used the cumulative
   `bottom` of the whole stack, so `CIN 42%` was written inside the *Relapse* band
   (green) instead of its own red band. The label is now placed at
   `lower[peak, stage] + band/2`, i.e. the centre of that stage's own band.
2. **Legend on the data / right-edge clipping (panel A).** The 4-entry legend sat on
   the coloured bands and `Relapse 99%` was cut by the axes edge. The y-limit now
   leaves headroom (`ylim 0–112`), the legend sits above the bars with `pad=24`, and
   peak labels in the first/last bin are clamped `left`/`right` so they stay inside.
3. **Summary box crossing the median rules (panel B).** The floating "n / median" box
   in the upper right was crossed by the Relapse median rule and hid it. Each stage's
   median is now carried in its own legend entry (`WT (n=24,723, med 0.32)`), and no
   floating box remains.

A stage whose peak band is thinner than 8% of a bin cannot hold legible white text
(Treat peaks at 0.6%), so instead of a clipped sliver inside the bar its peak value
goes into its legend entry — the stage is never dropped silently.

### Figure hashes (PNG, SHA256-16, at 300 dpi, `bbox_inches="tight"`)

| Figure | Hash | Size (px) |
|---|---|---|
| `30_stage_progression_v3.png` | `5193580448E8874A` | 4874×3975 |
| `30A_stage_composition_v3.png` | `8E160317721137F4` | 1890×1503 |
| `30B_stage_pseudotime_density_v3.png` | `A48914DAE07428D2` | 1752×1397 |
| `31_pseudotime_violin_stage_v3.png` | `C6C160C5D050D1D9` | 2843×1462 |
| `31A_pseudotime_violin_stage_v3.png` | `6AC0371672A2E6F0` | 1501×1449 |

**Why figure 30's hash moved** (`1B18F9DF87E4F7E7` → `32348E41D9E896E2` → `5193580448E8874A`).
Both moves are explained code changes, not render nondeterminism:

- `1B18F9DF` → `32348E41`: the refactor that lifted panels A/B out of the script into
  `stage06_panels.py`, which also changed drawing (ylim, legend placement, the
  below-axis progression arrow). The **data** were proven unchanged rather than assumed:
  bin indices, the full 20×4 fraction matrix (`max|diff| = 0.0`) and all four 80-bin
  density histograms with their edges were identical old-vs-new (run
  `86aa3f2b-6d62-4ffd-8186-7872d714c368`). So that hash move is cosmetic only.
- `32348E41` → `5193580448E8874A`: the three defect fixes listed above.

Repeat-render determinism was checked, not assumed: rendering all four scripts twice in
a row reproduces `5193580448E8874A`, `8E160317721137F4`, `A48914DAE07428D2` and
`6AC0371672A2E6F0` **byte-identically** (run
`481dd7b9-76aa-4f8d-84a3-67ae3e12d953`). Should the combined figure and the single
panels ever disagree, compare the PNG hashes above first: identical per-panel geometry
means the shared drawing code did its job.

## Related existing figures (do not duplicate)

- `28_monocle3_pseudotime_ridge_v3`, `29_monocle3_pseudotime_ridge_by_pt_v3` — monocle3
  ridge, overall and by pseudotime bin.
- `27_pseudotime_stage_comparison_v3`, `27_slingshot_pseudotime_ridge_v3`,
  `25_cluster_slingshot_pseudotime_ridge_v3` — slingshot equivalents.
- `30_stage_progression_v3` — panel B is the same stage-vs-pseudotime question as a
  density plot; figure 31 is the violin/inner-boxplot form.

## Environment

Python 3.12.7, pandas 2.3.3, numpy 2.4.4, scipy 1.16.3 (recorded in the run meta).
matplotlib + scanpy available in the same interpreter. R trajectories use
`Rscript` with monocle3 / slingshot (`trajectory_analysis_v3.R`,
`slingshot_fix_v3.R`).
