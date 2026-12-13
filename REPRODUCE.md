# Reproducing the figures and statistics of NA-202607

This file describes what each module needs in order to run, what has to be
edited before it will run elsewhere, and how to verify a run. Repository root
is this directory.

---

## 1. Environment

| item | value |
| --- | --- |
| R | 4.5.2 |
| Python (scRNA modules) | 3.12 (velocity/PAGA workflow: 3.10.19) |

Exact package versions per module are recorded in `ENVIRONMENT_versions.md`;
they are the versions cited in the Materials and Methods.

**One environment variable changes behaviour:**

| variable | effect |
| --- | --- |
| `FIGURE_STYLE_RUNTIME` | path to the `figure-style` runtime module (see §5). Without it, scripts run with matplotlib defaults and print one warning. |

---

## 2. Module order

The modules are independent. Run each from its own directory.

| # | module | panels | needs |
| --- | --- | --- | --- |
| 1 | `01_as_wgii/` | Fig. 1; Ext. Fig. 2a-e | vendor AS/wGII outputs and Sclust segmentations (§3.1) |
| 2 | `02_bulk_rnaseq/` | Fig. 5; Ext. Fig. 5 | inputs named by `00_config.R` (§3.5) |
| 3 | `03_scrna_cultured/` | Fig. 2a-h; Ext. Fig. 3a-e | Seurat objects (§3.2) |
| 4 | `04_scrna_tumor/` | Fig. 2i-n; Fig. 4; Fig. 6; Ext. Fig. 3f-i | integrated `.h5ad` (§3.3) |
| 5 | `05_survival_tcga/` | Fig. 2o; Ext. Fig. 2; Ext. Fig. 3j-k | TCGA files and derived scores (§3.4) |

Every module's `00_MODULE_README.md` carries the same list in full, generated
from `INPUTS.csv`, so each module states exactly what has to be supplied
before it will run.

`supplementary/figure_export/` holds export and QA tooling for the 13 final
figures; it consumes exported PDF/JPG pairs rather than raw data.

---

## 3. Inputs required

### 3.1 `01_as_wgii` — Fig. 1, Ext. Fig. 2a-e

Allelic-symmetry and wGII calls come from vendor software delivered with the
sequencing service. To reproduce, provide the Sclust copy-number
segmentations for the 76 institutional samples and the vendor AS/wGII output
tables.

The arm-level rule for the institutional cohort (p > 0.8 arm gained, q > 0.8
arm lost, AS = number of altered arms, WGD when > 50 % of autosomes are
gained) is the vendor's, and is described in Methods ¶88-89. TCGA uses its own
segment profiles and the literature wGII definition (Nature 2013;494:492-496).

### 3.2 `03_scrna_cultured` — Fig. 2a-h, Ext. Fig. 3a-e

The scripts reference a set of `.rds` objects, none of them shipped. Three are
entry points:

| object | role |
| --- | --- |
| `resource/All251_merge.rds` | unintegrated merged Seurat object |
| `resource/All251_harmony.rds` | default-resolution harmony embedding |
| `resource/All251_harmony0.6.rds` | resolution-0.6 embedding (`res0.6_*` scripts) |

The rest are derived objects built by earlier scripts in the same tree
(`All251_harmony0.4.rds`, `2.5_regulonTargetsInfo.Rds`, …), so producing them
requires the same raw counts. Two are written by the R scripts in this module,
so a full run creates them where they are expected:
`All251_harmony0.6_with_QC_metrics.rds` (QC-plots script) and
`All251_harmony0.6_with_copykat.rds` (CopyKAT script).
`scripts/res0.6/res0.6_monocle3_wisp.R` documents the expected directory
layout. Relative paths (`resource/…`, `outputs/…`) are resolved against the run
directory, so the objects must be placed there.

### 3.3 `04_scrna_tumor` — Fig. 2i-n, Fig. 4, Fig. 6, Ext. Fig. 3f-i

Needs the integrated AnnData object
`stage01_qc_integration/outputs/rds/scvi_gpu_final.h5ad` (151,363 cells) and,
for several stage06 scripts, `malignant_subset_v3.h5ad`.

### 3.4 `05_survival_tcga` — Fig. 2o, Ext. Fig. 2, Ext. Fig. 3j-k

Needs four TCGA files, named at `glioma_cin_scores/01_data_preparation.R:22-27`:

| path (relative to the run directory) | needed by |
| --- | --- |
| `data/raw/TCGA/TCGA_LGG_expression_matrix.rds` | `01_data_preparation.R` |
| `data/raw/TCGA/TCGA_GBM_expression_matrix.rds` | `01_data_preparation.R` |
| `data/raw/TCGA/TCGA_LGG_clinical.csv` | `01_data_preparation.R` |
| `data/raw/TCGA/TCGA_GBM_clinical.csv` | `01_data_preparation.R` |

TCGA is public and can be rebuilt from UCSC Xena. The scripts then derive the
score table and clinical file that `fig2o_survival/` reads.

### 3.5 `02_bulk_rnaseq`

`00_config.R` is the only file to edit: every path is a variable at its top,
and the rest of the pipeline reads those variables. The inputs the scripts
open are listed per module in `INPUTS.csv`; the counts are stated there rather
than here so they cannot drift from the scripts.

---

## 4. Paths to edit before running

| what | where | effect |
| --- | --- | --- |
| data roots | the path block at the top of each script | the scripts name the drive and directory the data sat on when the analysis ran. Point each root at your own copy; the variable names do not change. |
| absolute output directories | `04_scrna_tumor` stage scripts | results are written under an absolute root; those directories must exist, or the root variable at the top of the script must be changed |
| analysis-server paths | `01_as_wgii/panel_scripts/`, parts of `03_scrna_cultured` | `~/` and `/home/...` paths refer to the server the analysis ran on; edit before running locally |

`INPUTS.csv` gives the exact path each script opens, so the edit list is the
set of rows there rather than a count stated in this file.

Three kinds of path recur, and each has one mechanical fix:

| what you will see | how the scripts carry it | fix |
| --- | --- | --- |
| a drive letter of the workstation the analysis ran on | `R:/GLASS/...`, `D:/bioinfo.../...` | replace the root, keep the tail |
| the analysis server's home directory | `~/smzy_cell_scRNA/...`, `/home/.../WGS/...` | replace the home and project prefix |
| the long-path prefix Windows adds | a leading `\\?\` before the drive | drop the prefix and the drive, keep the tail |

`author_archive/` in `INPUTS.csv` marks the second kind after neutralisation:
it is the directory the analysis ran in, reached as `~/<project>` on the
server or a drive letter on the workstation.

---

## 5. Figure style

Several plotting scripts resolve their style module at run time rather than
importing it, because the original scripts referenced it by absolute path.
Resolution order is: `$FIGURE_STYLE_RUNTIME`, then a `figure-style/runtime.py`
or `figure-style/kernel.py` inside this repository, then a copy installed
alongside the analysis toolchain. If none is found the script still runs,
prints one warning, and uses matplotlib defaults — the same fallback the
original `try/except` performed.

Consequence: colour, font and sizing of regenerated panels match the published
figures only when the style module is available. The published figure files
themselves are not regenerated by this repository.

---

## 6. How to check a run

| module | check file | proves |
| --- | --- | --- |
| `02_bulk_rnaseq` | `tables/08_reproduction_summary.csv` | per-panel pass/fail |
| `02_bulk_rnaseq` | `MANIFEST_sha256.csv` | SHA-256 of every input and output, unioned from each script's own manifest table |
| `05_survival_tcga` | `figs_CIAS/S23_IDHwt_forest.csv` | hazard ratios as plotted |
| `05_survival_tcga` | `figs_CIAS/S23_IDHwt_quartiles.csv` | quartile survival estimates |

The pipeline in `02_bulk_rnaseq/scripts/NA_Fig5_6_repro/` is the one module
that runs end to end from shipped inputs plus a single edited config; its eight
scripts write a per-run SHA-256 ledger and a reproduction summary, so a rerun
can be compared against them directly.

`MANIFEST.csv` records, for every shipped file, its path in this package, its
size and its MD5.

---

## 7. Deliberately absent

* the vendor AS/wGII software and the vendor WGCNA deliverable (power 11,
  MEbrown); the repository contains no network-construction code
* the published figure files themselves
* raw sequencing data and intermediate objects (see README)
