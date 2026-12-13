# NA-202607 — data reproduction for Fig. 5a–e and Fig. 6a–c

Everything in this folder regenerates the **computational** panels of Fig. 5 and
Fig. 6 from the analysis outputs that already exist in `R:\BulkSeq`,
`<upstream analysis tree>` and the vendor delivery. No analysis is redone: no
trajectory, no clustering, no differential expression, no gene-set derivation.
The scripts read stored results and redraw them.

Panels out of scope: 5f–p, 6d onward (wet lab).

## Run order

Serial, from this directory. Each script sources `00_config.R` and flushes its
own `<stem>_manifest.csv`.

```
Rscript --vanilla 01_fig5a_retained_heatmap.R
Rscript --vanilla 02_fig5b_venn.R
Rscript --vanilla 03_fig5c_senmayo_correlation.R
Rscript --vanilla 04_fig5de_singlecell_expression.R
Rscript --vanilla 05_fig6c_pseudotime_ntrk2.R
Rscript --vanilla 06_fig6a_go.R
Rscript --vanilla 07_fig6b_venn.R
Rscript --vanilla 08_export.R          # must run last
```

`08_export.R` writes the Source Data workbooks, `sessionInfo.txt`, and unions
all eight ledgers into `MANIFEST_sha256.csv`. It is idempotent; re-run it after
any upstream script changes.

Every figure is written twice, `.pdf` (cairo) and `.jpg` (600 dpi), by
`save_fig()` in `00_config.R`.

## Outputs

`R:\BulkSeq\outputs\NA_Fig5_6_repro\`

| path | contents |
| --- | --- |
| `figures/` | 7 panels × `.pdf` + `.jpg` (plus one `_diverging_variant` of 5a, kept for comparison only) |
| `tables/` | per-panel check, drawn-value and audit tables, plus the per-script manifests |
| `SourceData_Fig5.xlsx` | 17 sheets |
| `SourceData_Fig6.xlsx` | 11 sheets |
| `MANIFEST_sha256.csv` | 50 unique entries, all 8 ledgers, de-duplicated on `kind/label/path` |
| `sessionInfo.txt` | R version and direct package versions |
| `08_reproduction_summary.csv` | one row per panel |

---

## Panel-by-panel: input → rule → output

### Fig. 5a — retained-trace heatmap

| | |
| --- | --- |
| input | `R:\BulkSeq\outputs\senescence\251_4stage_gene_trace_v3_WT0\tables\07_WT_based_retained_trace_strict_genes.csv` — the strict WT-baseline programme, **68 genes** |
| rule | per-stage mean of the retained-trace statistic; cell colour = signed difference from the WT stage, `Δlog2 vs WT`, diverging blue→white→red, symmetric limits ±5.5 |
| drawn | **40 of 68** genes, in the order read off the published panel (`01_fig5a_gene_order_provenance.csv`) |
| outputs | `01_fig5a_stage_means`, `_retained68_stage_means`, `_gene_order_provenance`, `_gene_annotation`, `_heatmap_matrix`, `_column_order_check`, `_stage_mean_check` |

Checks: the 68-gene stage means reproduce the stored source to `max |Δ| = 4.97e-14`
(68/68 genes identical) and the WT anchor is exactly 0.

**Colour-rule caveat.** The published panel is sequentially white→red, which
cannot encode a signed quantity. A probe over the 160 published heatmap cells
(`f5a_cells.csv`) gives the best agreement for **`delta_raw`** — Pearson 0.762,
Spearman 0.694 — ahead of `z_reference` (0.456/0.495), `z_raw` (0.399/0.447) and
`z_delta` (0.399/0.447). The reproduction therefore draws `delta_raw` on a
diverging scale so the sign is visible; `Fig5a_retained_heatmap_diverging_variant`
is retained for comparison.

**Per-stage redness** in the *published* panel (mean over its 40 drawn cells x 4 stages, measured from the RGB samples in `f5a_cells.csv`): WT 29.2, CIN 69.2, Treat 74.1,
**Relapse 57.1**. Relapse reverts relative to Treat. This is in the data and must
be stated, not smoothed over.

### Fig. 5b — retained programme vs tissue senescence DEGs

| | |
| --- | --- |
| input | set A = the same 68-gene file; set B = `<sequencing data root>\202404TIssue-Seq\6.Differential\DiffGenes\WT_High_vs_WT_Low.diffGenes.xlsx` |
| rule | B = `protein_coding & log2FC > 1 & p < 0.05` → **n = 836** |
| outputs | `02_fig5b_sets`, `_regions`, `_consistency`, `_setC_audit` |

Regions reproduce as **64 / 4 / 832** (68 and 836 total). The 4 shared genes are
**ANK3, FOXP2, PDK4, TMEM200A**.

n = 836 is the number behind the manuscript. Methods line 103 currently says
"fold change above 1"; because the rule is `log2FC > 1` it must read **above 2
(log2FC > 1)**.

Open items, recorded as open rather than closed:
- The published panel additionally intersects a declared nervous-system-development
  set (`n = 384`). That set is vendor-internal and is **not regenerable**
  (`02_fig5b_setC_audit.csv`: eleven reconstructions, none reproduces 384 with
  the 3/29/351 split). The figure draws set A vs B only, and the footnote says so.
- Column order of the published 5b has not been confirmed as a dendrogram.
- The tissue p for FOXP2 is 5.14e-04 but padj = 0.106, i.e. the
  4-gene intersection rests on **unadjusted p**. Same issue as 6b.

### Fig. 5c — FOXP2 vs SenMayo score

| | |
| --- | --- |
| input | `R:\BulkSeq\data\processed\{sample_metadata_251_4groups.csv, vst_matrix_251_4groups.csv}` |
| rule | from `R:\BulkSeq\scripts\U251Trend\08_U251_FOXP2_priority_analysis.R`: SenMayo mean VST z-score per sample vs FOXP2 VST |
| outputs | `03_fig5c_senmayo_scores`, `_correlation`, `_reported_check` |

Reproduces **Spearman rho = 0.671, P = 0.0204** (12 samples). The published panel
prints "R = 0.671", so the statistic is Spearman and the label says `R`; the
Pearson value for the same data is 0.714 and does **not** match. Noted, not changed.

### Fig. 5d — FOXP2 by Seurat cluster

| | |
| --- | --- |
| input | `cellline_user_cds_percell_v1.csv` (48,159 cells) |
| rule | Seurat `LogNormalize` = `log1p(FOXP2_counts / nCount_RNA * 1e4)`; x = `seurat_clusters` 0–9; every cell kept, no cluster merged |
| drawing | the published call is `VlnPlot(All251_harmony0.6, features="FOXP2", cols = named_colors_1)`, i.e. violins **filled per cluster** with ColorBrewer **Paired** (`named_colors_1` in `<upstream analysis tree>\scripts\cell合并多数据集.R`), black jitter + thin same-colour whisker overlaid |
| outputs | `04_fig5d_cluster_summary`, `04_fig5de_reproduction_check` |

Cluster y-maxima reproduce the printed peaks: 4.70 (cluster 8), 4.25 (cluster 0),
3.46 (cluster 4). Expression is low overall — median 0 in every cluster, and the
fraction of cells expressing FOXP2 ranges from 0.35 % (cluster 0) to 26.7 %
(cluster 4). The panel is therefore dominated by the jitter cloud; that is the
data, not a rendering fault.

**Colouring rule.** Cells are coloured by **cluster identity**, not by the six
sample groups and not by their four-stage collapse. An earlier version coloured
by the 4-level stage factor and failed (`No shared levels found…`).

### Fig. 5e — FOXP2 along pseudotime

| | |
| --- | --- |
| input | `cellline_user_cds_percell_v1.csv` + `All251_CDS0.6/cds_object.rds` + `cellline_user_cds_reference_plot_values_v1.csv` |
| rule | monocle3 `plot_genes_in_pseudotime(cds["FOXP2"], color_cells_by="pseudotime")`; the plotted layer is taken from monocle3 through `ggplot_build()` so the normalisation is monocle3's own |
| outputs | `04_fig5e_drawn_values` (2,944 visible points), `_trend` (36,348-point loess grid), `_pseudotime_bins` |

36,348 of 48,159 cells are on the principal graph; the other 11,811 have no
finite pseudotime and are absent from the published panel too. Their number is
written to the check table rather than dropped silently. 33,404 of the 36,348 sit
at or below `min_expr`, which is why only 2,944 points are visible — and the
published panel has the same 2,944.

Fidelity: `max |Δpseudotime|` between the trajectory and the stored published
layer is **7.95e-09**; recompute drift median 2.7e-04 / max 1.5e-02 log10.

Colour = viridis **plasma** keyed on pseudotime (0–18; 99th percentile 18.23),
not the four-stage palette. The y axis is log10 starting at `min_expr`, so it
does not reach 0; the U-shaped black curve below 0.1 is the stored loess trend
and is drawn as published.

### Fig. 6a — GO enrichment, FOXP2-OE vs NC

| | |
| --- | --- |
| input | `<sequencing data root>\20240410生命知源cell\20250213-F2OE\results\7.Enrichment\GO\U251_FOXP2_vs_U251_NC.up\U251_FOXP2_vs_U251_NC.goEnrich.xlsx` (1,580 rows) |
| rule | top 10 terms by `p.adjust`; bar length = gene `Count` |
| outputs | `06_fig6a_check`, `_go_plotted`, `_go_plotted_final`, `_go_redundancy`, `_go_independent_themes` |

All ten bar lengths and the linear Count axis reproduce: system development
242 (8.91e-11), response to external stimulus 162 (1.23e-10), synapse 95
(4.91e-10), cell junction 128 (6.59e-10), extracellular matrix 54 (6.59e-10),
external encapsulating structure 54 (6.59e-10), plasma membrane region 89
(6.59e-10), reg. of multicellular organismal process 155 (2.61e-09), regulation
of biological quality 195 (3.17e-09), regulation of signaling 177 (8.71e-09).

Three things the vendor figure got wrong and this reproduction fixes:
1. **Colour bar.** The vendor scale spans 2.5e-08–1.0e-07 while every plotted
   term is ≤ 8.71e-09, so all ten bars render the same flat red. Here the fill
   encodes `−log10(p.adjust)` over the plotted range (8.5–10.0).
2. **Redundancy.** *extracellular matrix* ≡ *external encapsulating structure*
   (54/54 identical genes, Jaccard 1.00) and *synapse* ⊂ *cell junction*
   (95/95 shared, Jaccard 0.742). The ten bars carry only **8 independent
   themes** (`_go_independent_themes.csv`); `clusterProfiler::simplify()` is the
   recommended fix if the panel is redrawn.
3. **Vendor title fragment** "…iched GO Terms in U251_FOXP2_vs_U251_NC" is
   removed.

Disclosures to carry into Methods, because they are not currently there:
- **Mixed ontology.** The ten terms are 5 BP + 5 CC, while Methods line 106
  describes "GO biological-process" only.
- There is no FOXP2-OE RNA-seq / GO paragraph in Methods at all.
- The ORA rests on an **unadjusted-P** threshold (`|log2FC| > 1 & p < 0.05`,
  background 18,723, clusterProfiler 4.x + BH).
- The vendor's ORA input is not its own up table: 445 symbols, of which 4 are
  not up in its own DE table (Ensembl drift).
- DE table: 973 up / 319 down by all biotypes; 671 up if restricted to
  protein_coding.

### Fig. 6b — four-set intersection

| | |
| --- | --- |
| input | `<analysis project root>\newAnno\results\tables\fig6b_venn_v1\*` and `…\foxp2_intersection_v1\*` |
| sets | A CIN vs WT 647 · B FOXP2-OE vs NC 671 · C Relapse vs WT 1,461 · D NTRKs 134 |
| outputs | `07_fig6b_sets`, `_regions`, `_centre_genes`, `_check` |

Reproduces 5/5: exclusive lobes **419 / 447 / 1209 / 120**, union **2,523**,
centre = 2 genes, **NTRK2 + PCSK5**.

Caveats that must accompany the panel:
- **Set C is `C251r-2`** (reversine arm), not the `C251r-1` referred to in the
  main text.
- **Biotype filtering is not uniform**: A and C include all biotypes, B is
  restricted to `protein_coding`.
- The centre genes rest on **unadjusted P**. With a uniform `padj < 0.05` the
  intersection is empty; pooling and BH gives q = 0.047. NTRK2 padj is 0.104 in
  A and 1.05e-05 in C; PCSK5 padj is 0.291 in A and 0.471 in C.
- `R:\NTRKs.txt` holds 134 symbols; current Reactome R-HSA-166520 holds 132. The
  centre is identical either way.
- Percentages are of the 2,523 union, so they sum to **87 %**, not 100 %.
- The published label `FOXP2  OE vs. NC` contains a **double space**.

### Fig. 6c — NTRK2 along pseudotime

Same inputs and machinery as 5e, gene `NTRK2`. 36,348 cells on trajectory, 866
visible points (4.15 % expressing). Reproduces the published curve. Outputs
`05_fig6c_check`, `_drawn_values`, `_trend`.

---

## Caveat block (short form, for the manuscript)

- 5a cell colour follows `Δlog2 vs WT`; the published panel's sequential ramp
  cannot carry the sign. Relapse reverts (mean redness 57.1 vs Treat 74.1).
- 5c prints "R" but the statistic is Spearman (rho 0.671); Pearson is 0.714.
- 5d/5e colour by Seurat cluster identity and by pseudotime respectively — the
  six sample groups are not the colour variable of either panel.
- 5e/6c draw only cells with finite pseudotime (36,348 / 48,159) and only points
  above `min_expr` (2,944 and 866); the axes are log10 from `min_expr`.
- 6a mixes BP and CC terms, uses an unadjusted-P ORA threshold, and contains
  only 8 independent themes among its 10 bars.
- 6b uses the reversine-arm `C251r-2` for set C, a non-uniform biotype filter,
  and unadjusted-P centre genes; its percentages are of the union and sum to 87 %.
- 5b set C (n = 384) is vendor-internal and cannot be regenerated; the panel
  draws A vs B only.

## Reproducibility notes

- Scripts are UTF-8 without BOM. Files under `R:` were patched in place with
  `[System.IO.File]::WriteAllText` to preserve that.
- `Rscript` warnings from monocle3/ggplot2 deprecations are expected and do not
  affect output.
- `sessionInfo.txt` records exact versions; nothing here asserts a version that
  was not read from the runtime.
