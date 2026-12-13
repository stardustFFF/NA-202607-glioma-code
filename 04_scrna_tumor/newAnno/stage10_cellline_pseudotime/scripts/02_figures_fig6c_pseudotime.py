#!/usr/bin/env python
"""Figure 6c of the reference deck: NTRK2 along the cell-line monocle3 pseudotime.

The panel is reproduced from the object that actually produced the deck's panel c,
the user's own monocle3 trajectory:

  R:/smzy_cell_scRNA/resource/All251_CDS0.6
    -> R:/smzy_cell_scRNA/outputs/res0.6/monocle3/N2_pseudotime.pdf
    = plot_genes_in_pseudotime(cds["NTRK2"], color_cells_by = "pseudotime")

Inputs (all produced by 01c_export_user_cds_pseudotime.R):
  newAnno/results/tables/cellline_pseudotime_user_cds_v1/
    cellline_user_cds_percell_v1.csv
    cellline_user_cds_pseudotime_bins_v1.csv
    cellline_user_cds_gene_by_time_v1.csv
    cellline_user_cds_reference_trend_v1.csv      (monocle3 trend layer, for fidelity)

Outputs:
  newAnno/figures/fig6c_ntrk2_pseudotime_v1.png / .pdf
      the panel the deck shows (single panel, letter c)
  newAnno/figures/fig6c_ntrk2_pseudotime_diagnostics_v1.png / .pdf
      the four checks that decide how panel c may be read
  newAnno/results/tables/cellline_pseudotime_user_cds_v1/
      cellline_user_cds_ntrk2_by_cluster_time_v1.csv   (behind diagnostic panel c)

The plotted y value is exactly what monocle3::plot_genes_in_pseudotime draws:
round(counts / size_factor), floored at min_expr = 0.1.
"""
import json
import pathlib
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# ---------------------------------------------------------------- paths
TAB = pathlib.Path("newAnno/results/tables/cellline_pseudotime_user_cds_v1")
FIG = pathlib.Path("newAnno/figures")
PAN = FIG / "_panels_stage10"
PAN.mkdir(parents=True, exist_ok=True)
OUT = pathlib.Path("newAnno/stage10_cellline_pseudotime/outputs")
OUT.mkdir(parents=True, exist_ok=True)

DPI = 300
BASE, SMALL, TINY = 8, 7, 6
GUTTER_MM = 4

COND = ["WT", "CIN", "Treat", "Relapse"]
COND_COLOR = {"WT": "#b4bcc4", "CIN": "#8aa9c2", "Treat": "#d9a463", "Relapse": "#b03a2e"}
INK = "#22262b"
RED = "#b03a2e"
GREY = "#6b7480"

# ---------------------------------------------------------------- data
per = pd.read_csv(TAB / "cellline_user_cds_percell_v1.csv")
fin = per[np.isfinite(per.pseudotime)].copy()          # monocle3 returned Inf -> NA
unord = per[~np.isfinite(per.pseudotime)]
fin["plot_val"] = np.round(fin.NTRK2_counts / fin.size_factor)
pos = fin[fin.NTRK2_counts > 0].copy()
n_pos_all = int((per.NTRK2_counts > 0).sum())

bins = pd.read_csv(TAB / "cellline_user_cds_pseudotime_bins_v1.csv")
by_time = pd.read_csv(TAB / "cellline_user_cds_gene_by_time_v1.csv")
trend = pd.read_csv(TAB / "cellline_user_cds_reference_trend_v1.csv")
nb = bins.copy()
nb["mid"] = (nb.bin_lo + nb.bin_hi) / 2
nt = by_time[by_time.gene == "NTRK2"].copy()
trend = trend[trend.gene == "NTRK2"].sort_values("pseudotime")
trend_val = 10 ** trend.trend.values

PT_MAX = float(fin.pseudotime.max())
PT_CEIL = int(np.ceil(PT_MAX))                        # 19

# cluster-stratified evidence table (behind diagnostic panel c)
rows = []
for c, g in fin.groupby("seurat_clusters"):
    w, r = g[g.time == "WT"], g[g.time == "Relapse"]
    if len(w) >= 100 and len(r) >= 100:
        rows.append(dict(cluster=int(c), n_WT=len(w), n_Relapse=len(r),
                         pct_NTRK2pos_WT=round(100 * (w.NTRK2_counts > 0).mean(), 3),
                         pct_NTRK2pos_Relapse=round(100 * (r.NTRK2_counts > 0).mean(), 3),
                         delta_pp=round(100 * (r.NTRK2_counts > 0).mean()
                                        - 100 * (w.NTRK2_counts > 0).mean(), 3),
                         median_UMI_WT=int(w.nCount_RNA.median()),
                         median_UMI_Relapse=int(r.nCount_RNA.median())))
strat = pd.DataFrame(rows).sort_values("cluster")
strat.to_csv(TAB / "cellline_user_cds_ntrk2_by_cluster_time_v1.csv", index=False)
n_up = int((strat.delta_pp > 0).sum())

rho_depth = float(pd.Series(fin.pseudotime).corr(
    pd.Series(fin.nCount_RNA.values, index=fin.index), method="spearman"))
rho_val_umi = float(pos.plot_val.corr(pos.nCount_RNA, method="spearman"))
pct_ordered = 100 * len(fin) / len(per)

# ---------------------------------------------------------------- style
exec(compile(open(pathlib.Path("S:/wisp-science/skills/figure-style/runtime.py"),
                 encoding="utf-8").read(), "figure_style_runtime.py", "exec"))
exec(compile(open(pathlib.Path("S:/wisp-science/skills/figure-composer/runtime.py"),
                 encoding="utf-8").read(), "figure_composer_runtime.py", "exec"))


def axes_at(fig, rect):
    return fig.add_axes(rect)


def title(ax, text, wrap=30):
    ax.set_title("\n".join(textwrap.wrap(text, wrap)), loc="left",
                 fontsize=BASE, color=INK, pad=4)


PANEL_TAG = {"v": "fig6c"}   # panels of the two composites share letter names


def save_panel(fig, letter, w_px, h_px):
    fig.set_size_inches(w_px / DPI, h_px / DPI)
    path = PAN / f"{PANEL_TAG['v']}_{letter}.png"
    fig.savefig(path, dpi=DPI, facecolor="white")
    plt.close(fig)
    return path


# ================================================================ panel c
FIGC = {
    "claim": ("In the U251 cell line NTRK2 is detected in 3.2% of cells and rises "
              "only weakly along the monocle3 pseudotime."),
    "width_mm": 110, "ncol": 1, "row_heights_mm": [62],
    "panels": [{"letter": "c", "row": 0, "col": 0, "colspan": 1,
                "role": "primary", "chart_family": "scatter"}],
}
w_px, h_px = panel_px(FIGC, "c", DPI, GUTTER_MM)
apply_figure_style(frame="open", sizes=(BASE, SMALL, TINY), grid=False)
fig = plt.figure()
ax = axes_at(fig, [0.125, 0.175, 0.835, 0.575])
cmap = plt.get_cmap("plasma")
norm = matplotlib.colors.Normalize(0, PT_CEIL - 1)

zero = fin[fin.NTRK2_counts == 0]
ax.scatter(zero.pseudotime, np.full(len(zero), 0.1), c=zero.pseudotime, cmap=cmap,
           norm=norm, s=0.6, alpha=0.30, linewidths=0, rasterized=True)
sc = ax.scatter(pos.pseudotime, pos.plot_val, c=pos.pseudotime, cmap=cmap,
                norm=norm, s=4.0, alpha=0.85, linewidths=0, rasterized=True)
ax.plot(trend.pseudotime, trend_val, color=INK, lw=1.0, zorder=4)
ax.set_yscale("log")
ax.set_ylim(0.015, 34)
ax.set_xlim(-1.0, PT_CEIL)
ax.set_yticks([0.1, 1, 10])
ax.set_yticklabels(["0.1", "1", "10"])
ax.set_yticks([], minor=True)
ax.set_xticks([0, 5, 10, 15])
ax.set_xlabel("pseudotime", fontsize=SMALL)
ax.set_ylabel("NTRK2 expression\n(UMI / size factor)", fontsize=SMALL)
ax.tick_params(labelsize=TINY)
ax.text(0.02, 0.97, f"NTRK2+  {len(pos):,} of {len(fin):,} ordered cells "
                    f"({100 * len(pos) / len(fin):.1f}%)",
        transform=ax.transAxes, ha="left", va="top", fontsize=TINY, color=INK)
ax.text(0.985, 0.895, f"not drawn: {len(unord):,} cells ({100 - pct_ordered:.1f}%)",
        transform=ax.transAxes, ha="right", va="top", fontsize=TINY, color=GREY)
fig.text(0.055, 0.985, "NTRK2 along the U251 cell-line pseudotime",
         ha="left", va="top", fontsize=BASE, color=INK)
cax = fig.add_axes([0.36, 0.845, 0.50, 0.020])
cb = fig.colorbar(sc, cax=cax, orientation="horizontal")
cb.set_ticks([0, 5, 10, 15])
cb.ax.tick_params(labelsize=TINY, length=2, pad=1)
cb.outline.set_visible(False)
fig.text(0.345, 0.855, "pseudotime", ha="right", va="center", fontsize=TINY, color=INK)
fig.text(0.125, 0.935, f"fitted trend {trend_val.min():.3f} \u2192 {trend_val.max():.3f} "
                       f"UMI per cell", ha="left", va="top", fontsize=TINY, color=RED)
save_panel(fig, "c", w_px, h_px)

# ================================================================ diagnostics
DIAG = {
    "claim": ("The pseudotime axis is only weakly depth-coupled and leaves a quarter "
              "of the cells unordered; the relapse contrast survives both."),
    "width_mm": 170, "ncol": 2, "row_heights_mm": [54, 54],
    "panels": [{"letter": "a", "row": 0, "col": 0, "colspan": 1, "role": "primary",
                "chart_family": "line"},
               {"letter": "b", "row": 0, "col": 1, "colspan": 1, "role": "support",
                "chart_family": "line"},
               {"letter": "c", "row": 1, "col": 0, "colspan": 1, "role": "primary",
                "chart_family": "lollipop"},
               {"letter": "d", "row": 1, "col": 1, "colspan": 1, "role": "diagnostic",
                "chart_family": "bar"}],
}
paths = {}
PANEL_TAG["v"] = "diag"
AX = [0.235, 0.215, 0.715, 0.60]

# --- panel a : detection per pseudotime bin
w_px, h_px = panel_px(DIAG, "a", DPI, GUTTER_MM)
apply_figure_style(frame="open", sizes=(BASE, SMALL, TINY), grid=False)
fig = plt.figure()
ax = axes_at(fig, AX)
ax.plot(nb.mid, nb.pct_detected_NTRK2, "-", color=INK, lw=0.8, zorder=2)
ax.scatter(nb.mid, nb.pct_detected_NTRK2, s=12, color=INK, linewidths=0, zorder=3)
ax.set_xlim(-1, PT_CEIL)
ax.set_ylim(-0.35, 9.2)
ax.set_yticks([0, 2, 4, 6, 8])
ax.set_xticks([0, 5, 10, 15])
ax.set_xlabel("pseudotime", fontsize=SMALL)
ax.set_ylabel("NTRK2+ cells (%)", fontsize=SMALL)
ax.tick_params(labelsize=TINY)
med = float(nb.pct_detected_NTRK2.iloc[:-2].median())
pk = nb.loc[nb.pct_detected_NTRK2.idxmax()]
ax.axhline(med, color=GREY, lw=0.6, ls=(0, (3, 2)), zorder=1)
ax.text(PT_CEIL - 0.3, med - 1.8, f"median {med:.1f}%", ha="right", va="top",
        fontsize=TINY, color=GREY)
ax.annotate(f"tip bins {pk.pct_detected_NTRK2:.1f}%",
            xy=(pk.mid, pk.pct_detected_NTRK2), xytext=(11.4, 8.3), fontsize=TINY,
            color=INK, arrowprops=dict(arrowstyle="-", color=GREY, lw=0.5))
title(ax, "detection does not fall along pseudotime", 26)
paths["a"] = save_panel(fig, "a", w_px, h_px)

# --- panel b : library depth per bin
w_px, h_px = panel_px(DIAG, "b", DPI, GUTTER_MM)
apply_figure_style(frame="open", sizes=(BASE, SMALL, TINY), grid=False)
fig = plt.figure()
ax = axes_at(fig, AX)
ax.plot(nb.mid, nb.median_nCount, "-", color=INK, lw=0.8, zorder=2)
ax.scatter(nb.mid, nb.median_nCount, s=12, color=INK, linewidths=0, zorder=3)
ax.set_yscale("log")
ax.set_xlim(-1, PT_CEIL)
ax.set_ylim(2500, 30000)
ax.set_yticks([3000, 10000, 30000])
ax.set_yticklabels(["3k", "10k", "30k"])
ax.set_yticks([], minor=True)
ax.set_xticks([0, 5, 10, 15])
ax.set_xlabel("pseudotime", fontsize=SMALL)
ax.set_ylabel("median library size (UMI)", fontsize=SMALL)
ax.tick_params(labelsize=TINY)
ax.text(0.03, 0.06, f"Spearman's rho = {rho_depth:+.2f}\n(pseudotime vs depth, "
                    f"ordered cells)", transform=ax.transAxes, fontsize=TINY,
        color=RED, va="bottom", ha="left")
title(ax, "depth drops in the last quarter of the axis", 26)
paths["b"] = save_panel(fig, "b", w_px, h_px)

# --- panel c : detection by condition
w_px, h_px = panel_px(DIAG, "c", DPI, GUTTER_MM)
apply_figure_style(frame="open", sizes=(BASE, SMALL, TINY), grid=False)
fig = plt.figure()
ax = axes_at(fig, AX)
xs = np.arange(len(COND))
vals = [float(nt.loc[nt.time == t, "pct_detected"].iloc[0]) for t in COND]
ns = [int(nt.loc[nt.time == t, "n_cells"].iloc[0]) for t in COND]
for x, v, t in zip(xs, vals, COND):
    ax.vlines(x, 0, v, color=COND_COLOR[t], lw=1.4, zorder=2)
    ax.scatter([x], [v], s=32, color=COND_COLOR[t], linewidths=0, zorder=3)
    ax.text(x, v + 0.28, f"{v:.2f}%", ha="center", va="bottom", fontsize=TINY, color=INK)
ax.set_xticks(xs)
ax.set_xticklabels([f"{t}\nn = {n:,}" for t, n in zip(COND, ns)], fontsize=TINY)
ax.set_xlim(-0.55, 3.55)
ax.set_ylim(0, 9.2)
ax.set_yticks([0, 2, 4, 6, 8])
ax.set_ylabel("NTRK2+ cells (%)", fontsize=SMALL)
ax.tick_params(axis="x", length=0)
ax.tick_params(axis="y", labelsize=TINY)
ax.text(0.02, 0.96, f"Relapse > WT in {n_up}/{len(strat)} clusters\n"
                    f"({strat.delta_pp.min():+.1f} to {strat.delta_pp.max():+.1f} pp)",
        transform=ax.transAxes, ha="left", va="top", fontsize=TINY, color=RED)
title(ax, "detection is higher after relapse", 26)
paths["c"] = save_panel(fig, "c", w_px, h_px)

# --- panel d : cells the axis cannot order
w_px, h_px = panel_px(DIAG, "d", DPI, GUTTER_MM)
apply_figure_style(frame="open", sizes=(BASE, SMALL, TINY), grid=False)
fig = plt.figure()
ax = axes_at(fig, AX)
share = [100 * (~np.isfinite(per.loc[per.time == t, "pseudotime"])).mean() for t in COND]
ax.bar(xs, share, width=0.55, color=[COND_COLOR[t] for t in COND], linewidth=0, zorder=2)
for x, v in zip(xs, share):
    ax.text(x, v + 1.2, f"{v:.0f}%", ha="center", va="bottom", fontsize=TINY, color=INK)
ax.axhline(100 - pct_ordered, color=RED, lw=0.6, ls=(0, (3, 2)), zorder=1)
ax.text(3.45, 100 - pct_ordered + 1.2, f"all cells {100 - pct_ordered:.1f}%",
        ha="right", va="bottom", fontsize=TINY, color=RED)
ax.set_xticks(xs)
ax.set_xticklabels(COND, fontsize=TINY)
ax.set_xlim(-0.55, 3.55)
ax.set_ylim(0, 58)
ax.set_yticks([0, 20, 40])
ax.set_ylabel("cells with no\nfinite pseudotime (%)", fontsize=SMALL)
ax.tick_params(axis="x", length=0)
ax.tick_params(axis="y", labelsize=TINY)
ax.text(0.02, 0.96, f"ordered {fin.nCount_RNA.median():,.0f} UMI vs "
                    f"unordered {unord.nCount_RNA.median():,.0f} UMI",
        transform=ax.transAxes, ha="left", va="top", fontsize=TINY, color=GREY)
title(ax, "a quarter of the cells is unordered", 26)
paths["d"] = save_panel(fig, "d", w_px, h_px)

# ================================================================ compose
compose_figure(FIGC, {"c": str(PAN / "fig6c_c.png")}, str(FIG / "fig6c_ntrk2_pseudotime_v1.png"),
               dpi=DPI, gutter_mm=GUTTER_MM, letter_case="lower")
compose_figure(DIAG, paths, str(FIG / "fig6c_ntrk2_pseudotime_diagnostics_v1.png"),
               dpi=DPI, gutter_mm=GUTTER_MM, letter_case="lower")

# PDF next to each PNG
from PIL import Image
for name in ["fig6c_ntrk2_pseudotime_v1", "fig6c_ntrk2_pseudotime_diagnostics_v1"]:
    im = Image.open(FIG / f"{name}.png").convert("RGB")
    im.save(FIG / f"{name}.pdf", "PDF", resolution=DPI)

# crops for inspection
boxes = compose_crops(FIGC, DPI, GUTTER_MM)
im = Image.open(FIG / "fig6c_ntrk2_pseudotime_v1.png")
im.crop(boxes["c"]).save(PAN / "_qa_fig6c_c.png")
boxes = compose_crops(DIAG, DPI, GUTTER_MM)
im = Image.open(FIG / "fig6c_ntrk2_pseudotime_diagnostics_v1.png")
for L, b in boxes.items():
    im.crop(b).save(PAN / f"_qa_diag_{L}.png")

json.dump({"fig6c": FIGC, "diagnostics": DIAG,
           "source_cds": "R:/smzy_cell_scRNA/resource/All251_CDS0.6",
           "reference_panel": "R:/smzy_cell_scRNA/outputs/res0.6/monocle3/N2_pseudotime.pdf",
           "n_cells": int(len(per)), "n_ordered": int(len(fin)),
           "n_ntrk2_pos_ordered": int(len(pos)), "n_ntrk2_pos_all": int(n_pos_all),
           "n_unordered": int(len(unord)),
           "trend_min": float(trend_val.min()), "trend_max": float(trend_val.max()),
           "rho_pseudotime_depth_ordered": round(rho_depth, 3),
           "rho_plotval_umi_pos": round(rho_val_umi, 3),
           "clusters_relapse_gt_wt": [n_up, int(len(strat))]},
          open(OUT / "figure_outline_fig6c_v1.json", "w"), indent=2)
print("fig6c:", (FIG / "fig6c_ntrk2_pseudotime_v1.png").resolve())
print("diag :", (FIG / "fig6c_ntrk2_pseudotime_diagnostics_v1.png").resolve())
print(f"ordered {len(fin)}/{len(per)} ; NTRK2+ ordered {len(pos)} ; trend "
      f"{trend_val.min():.3f}-{trend_val.max():.3f} ; rho {rho_depth:+.3f} ; "
      f"Relapse>WT {n_up}/{len(strat)}")
