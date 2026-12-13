# Aneuploidy score (AS) and weighted genome instability index (wGII)

**Materials and Methods section:** Calculation of aneuploidy score and weighted genome instability index

**Figures:** Fig. 1; Extended Data Fig. 2a-e

## What this module does

This module consumes, rather than computes, the aneuploidy score (AS) and the
weighted genome instability index (wGII). Both metrics, and the Sclust 2.0
copy-number segmentation they rest on, form part of the sequencing provider's
deliverable for the institutional cohort; they are read here as delivered
values (Methods ¶88-89).

`panel_scripts/` holds the Fig. 1 panel scripts: `case_molecular_panel_v5.R`
(case molecular panel), `multivariable_cox_v3.R` (multivariable Cox panel) and
`panel_a_v4.R` (the OS/AS/wGII bar block).

`arm_survival/Armsurvival.R` runs arm-level Kaplan-Meier analyses (`SurvArm()`
over `Chr1p`, `Chr1q`, `Chr7p`, `Chr19q`, …, calling `survfit` and `ggsurvplot`
per arm) for the institutional cohort. It reads `rawdata/Southwest_AS.xlsx`
from the run directory; rename the worksheet that holds the cohort table to
`cohort_GBM` (or change the `sheet =` argument to match your file).

## Inputs to obtain

Not shipped; the run will stop until these exist (paths as the scripts expect them):

| path | used by |
|---|---|
| `author_archive/CIN-COX/data/TCGA.csv` | `panel_scripts/multivariable_cox_v3.R` |
| `author_archive/WGS/clinical/clinical_enriched.tsv` | `panel_scripts/case_molecular_panel_v5.R` (+1 more) |
| `rawdata/Southwest_AS.xlsx` | `arm_survival/Armsurvival.R` |

`INPUTS.csv` at the repository root carries the full list with the exact script that opens each path.

## Files (5)

Paths are relative to this module; `MANIFEST.csv` lists each shipped
file with its size and MD5.

| file | bytes |
|---|---|
