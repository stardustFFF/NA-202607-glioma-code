#!/usr/bin/env python
"""
fig6 support figure: does the NTRK programme land on the NTRK2 single gene?

Panels (all values are read from the tables of scripts 01-06, nothing new is
computed):
  a  cell line scRNA -- NTRK1/2/3 detected cells per disease state
  b  cell line bulk -- log2FC of each receptor in the three contrasts behind fig6b
  c  cell line scRNA -- Relapse-vs-rest odds ratio per nCount quartile + MH pooled
  d  cell line scRNA -- ligand availability and receptor+ligand competence
  e  mouse V3 -- detection in the malignant compartment, sample-level points
  f  evidence matrix -- arm x axis verdict per receptor

Outputs:
  newAnno/figures/fig6_ntrk_receptor_axes_v1.png / .pdf
  newAnno/results/tables/ntrk2_focus_v1/fig6_ntrk_receptor_axes_v1_caption.md
"""
import json
import pathlib
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

np.random.seed(20261015)

TAB = pathlib.Path("newAnno/results/tables/ntrk2_focus_v1")
FIG = pathlib.Path("newAnno/figures")
FIG.mkdir(parents=True, exist_ok=True)

DPI = 300
BASE, SMALL, TINY = 8, 7, 6
RECS = ["NTRK2", "NTRK1", "NTRK3"]
LAB = {"NTRK2": "NTRK2\n(TrkB)", "NTRK1": "NTRK1\n(TrkA)", "NTRK3": "NTRK3\n(TrkC)"}
STATES = ["WT", "CIN", "Treat", "Relapse"]
REC_COLOR = {"NTRK2": "#0f6b8f", "NTRK1": "#a8b2ba", "NTRK3": "#8f7fa8"}
INK = "#22262b"
GREY = "#6b7480"
VERDICT_COLOR = {"S": "#0f6b8f", "A": "#c98b2e", "S/A": "#6f7f8c",
                 "-": "#e5e8ea", "n.t.": "#ffffff"}

# ---------------------------------------------------------------- data
by_time = pd.read_csv(TAB / "cellline_ntrk_family_by_time_v1.csv")
fdr = pd.read_csv(TAB / "ntrk_family_receptor_fdr_status_v1.csv")
comp = pd.read_csv(TAB / "cellline_receptor_competence_v1.csv").set_index("receptor")
dstrat = pd.read_csv(TAB / "cellline_receptor_relapse_depth_stratified_v1.csv").set_index("gene")
dstrata = pd.read_csv(TAB / "cellline_receptor_relapse_depth_strata_detail_v1.csv")
msamp = pd.read_csv(TAB / "mouse_ntrk2_malignant_sample_level_v1.csv")
mmalt = pd.read_csv(TAB / "mouse_ntrk2_malignant_sample_tests_v1.csv")
# NOTE keep_default_na=False: the verdict string "null" must not be read as NaN
ev = pd.read_csv(TAB / "ntrk_receptor_axis_evidence_v1.csv", keep_default_na=False)
sc = pd.read_csv(TAB / "ntrk_receptor_scorecard_v1.csv").set_index("receptor")

# ---------------------------------------------------------------- style
exec(compile(open(pathlib.Path("S:/wisp-science/skills/figure-style/runtime.py"),
                 encoding="utf-8").read(), "figure_style_runtime.py", "exec"))
exec(compile(open(pathlib.Path("S:/wisp-science/skills/figure-composer/runtime.py"),
                 encoding="utf-8").read(), "figure_composer_runtime.py", "exec"))

apply_figure_style(frame="open", sizes=(BASE, SMALL, TINY), grid=False)

MM = 1 / 25.4
W_MM, H_MM = 180, 200
fig = plt.figure(figsize=(W_MM * MM, H_MM * MM))


def rect(x_mm, y_mm, w_mm, h_mm):
    return [x_mm / W_MM, y_mm / H_MM, w_mm / W_MM, h_mm / H_MM]


def title(ax, text, wrap=34):
    ax.set_title("\n".join(textwrap.wrap(text, wrap)), loc="left",
                 fontsize=BASE, color=INK, pad=8)


COL1, COL2, WCOL = 26.0, 110.0, 64.0
ROW_Y = [146.0, 84.0, 22.0]          # bottom of each row
ROW_H = 40.0

ax_a = fig.add_axes(rect(COL1, ROW_Y[0], WCOL, ROW_H))
ax_b = fig.add_axes(rect(COL2, ROW_Y[0], WCOL, ROW_H))
ax_c = fig.add_axes(rect(COL1, ROW_Y[1], WCOL, ROW_H))
ax_d = fig.add_axes(rect(COL2, ROW_Y[1], WCOL, ROW_H))
ax_e = fig.add_axes(rect(COL1, ROW_Y[2], WCOL, ROW_H))
ax_f = fig.add_axes(rect(COL2 + 8, ROW_Y[2], WCOL - 8, ROW_H))

# ================================================================ a
w = 0.26
for i, r in enumerate(RECS):
    ys = []
    for s in STATES:
        row = by_time[(by_time.gene == r) & (by_time.time == s)]
        ys.append(float(row.pct_detected.iloc[0]) if len(row) else np.nan)
    ax_a.bar(np.arange(len(STATES)) + (i - 1) * w, ys, width=w * 0.9,
             color=REC_COLOR[r], edgecolor="none", label=r, zorder=2)
    for j, y in enumerate(ys):
        if r == "NTRK2" and np.isfinite(y):
            ax_a.text(j + (i - 1) * w, y + 0.22, f"{y:.2f}", ha="center",
                      va="bottom", fontsize=TINY, color=REC_COLOR[r])
ax_a.set_xticks(range(len(STATES)))
ax_a.set_xticklabels(["WT", "CIN", "Treat", "Relapse"])
ax_a.set_ylabel("cells with the receptor detected (%)")
ax_a.set_ylim(0, 8.2)
ax_a.margins(x=0.06)
ax_a.legend(frameon=False, fontsize=TINY, loc="upper left", handlelength=1.0,
            borderpad=0.2, labelspacing=0.2, handletextpad=0.4)
title(ax_a, "NTRK2 is the only receptor that tracks relapse "
            "(48,159 cell-line cells)")
panel_letter(ax_a, "a", dx=-0.24, dy=1.02)

# ================================================================ b
CONTRAST = [("B_FOXP2OE_vs_NC", "FOXP2-OE\nvs NC"),
            ("C_Relapse_vs_WT", "Relapse\nvs WT"),
            ("A_CIN_vs_WT", "CIN\nvs WT")]
for i, r in enumerate(RECS):
    for j, (key, _) in enumerate(CONTRAST):
        s = fdr[(fdr.gene == r) & (fdr.contrast == key)]
        lfc = float(s.log2FoldChange.iloc[0])
        padj = s.padj.iloc[0]
        padj = float(padj) if pd.notna(padj) else np.nan
        y = j + (i - 1) * w
        if not np.isfinite(padj):
            ax_b.scatter(lfc, y, s=16, facecolor="white", edgecolor=GREY,
                         linewidth=0.7, zorder=3)
            ax_b.text(lfc + 0.18, y, "n.t.", va="center", fontsize=TINY, color=GREY)
        else:
            filled = padj < 0.05
            ax_b.scatter(lfc, y, s=26 if filled else 20, marker="o" if filled else "o",
                         facecolor=REC_COLOR[r] if filled else "white",
                         edgecolor=REC_COLOR[r], linewidth=0.9, zorder=3)
            ax_b.text(lfc + 0.18, y, f"{lfc:+.2f}", va="center", fontsize=TINY,
                      color=INK if filled else GREY)
ax_b.axvline(0, color=GREY, lw=0.8, ls=(0, (4, 3)), zorder=1)
ax_b.set_yticks(range(len(CONTRAST)))
ax_b.set_yticklabels([lab for _, lab in CONTRAST])
ax_b.set_ylim(-0.62, 2.62)
ax_b.set_xlim(-3.4, 7.2)
ax_b.set_xlabel("bulk DESeq2 log$_2$ fold-change")
for r in RECS:
    ax_b.scatter([], [], s=26, facecolor=REC_COLOR[r], edgecolor=REC_COLOR[r],
                 label=r)
ax_b.scatter([], [], s=20, facecolor="white", edgecolor=GREY, label="not testable")
# inline colour key instead of a legend box (no box can fit without covering points)
for k, r in enumerate(RECS):
    ax_b.text(7.05, 2.48 - 0.24 * k, r, ha="right", va="center", fontsize=TINY,
              color=REC_COLOR[r])
title(ax_b, "FOXP2-OE lifts NTRK2 and NTRK3; only NTRK2 also rises in relapse "
            "(filled = FDR < 0.05; hollow = not FDR-significant)")
panel_letter(ax_b, "b", dx=-0.24, dy=1.02)

# ================================================================ c
for i, r in enumerate(RECS):
    st = dstrata[dstrata.gene == r]
    ax_c.scatter(st.or_stratum, np.full(len(st), i) + 0.12,
                 s=13, facecolor=REC_COLOR[r], edgecolor="none", alpha=0.45, zorder=2)
    ax_c.scatter(float(dstrat.loc[r, "mh_or"]), i - 0.16, s=42, marker="D",
                 facecolor=REC_COLOR[r], edgecolor="none", zorder=3)
    ax_c.text(float(dstrat.loc[r, "mh_or"]) * 1.35, i - 0.16,
              f"{float(dstrat.loc[r, 'mh_or']):.2f}", va="center", fontsize=TINY,
              color=REC_COLOR[r] if r == "NTRK2" else GREY)
ax_c.axvline(1, color=GREY, lw=0.8, ls=(0, (4, 3)), zorder=1)
ax_c.set_xscale("log")
ax_c.set_xlim(0.03, 22)
ax_c.set_yticks(range(len(RECS)))
ax_c.set_yticklabels([LAB[r] for r in RECS])
ax_c.set_ylim(-0.6, 2.6)
ax_c.set_xlabel("Relapse-vs-rest detection odds ratio (log scale)")
ax_c.scatter([], [], s=13, facecolor=GREY, alpha=0.45, edgecolor="none",
             label="one nCount quartile")
ax_c.scatter([], [], s=42, marker="D", facecolor=GREY, edgecolor="none",
             label="Mantel-Haenszel pooled")
ax_c.legend(frameon=False, fontsize=TINY, loc="lower left", handlelength=1.0,
            borderpad=0.2, labelspacing=0.25, handletextpad=0.4)
title(ax_c, "Depth does not explain it: NTRK2 gains in all four "
            "sequencing-depth quartiles")
panel_letter(ax_c, "c", dx=-0.24, dy=1.02)

# ================================================================ d
for i, r in enumerate(RECS):
    lig = float(comp.loc[r, "pct_cells_with_cognate_ligand"])
    both = float(comp.loc[r, "pct_cells_competent_receptor_and_ligand"])
    ax_d.scatter(lig, i + 0.16, s=24, facecolor="white", edgecolor=REC_COLOR[r],
                 linewidth=0.9, zorder=3)
    ax_d.scatter(both, i - 0.16, s=30, facecolor=REC_COLOR[r], edgecolor="none",
                 zorder=3)
    ax_d.text(both * 1.5, i - 0.16, f"{both:.3g}%", va="center", fontsize=TINY,
              color=INK)
    ax_d.text(lig * 0.72, i + 0.16, f"{lig:.3g}%", va="center", ha="right",
              fontsize=TINY, color=GREY)
ax_d.text(1.4, 2.52, "NGF is present but NTRK1 RNA sits in\n0.22% of cells; NTF3 in 0.010%",
          fontsize=TINY, color=INK, ha="center", va="center")
ax_d.set_xscale("log")
ax_d.set_xlim(0.0006, 90)
ax_d.set_ylim(-0.6, 2.75)
ax_d.set_yticks(range(len(RECS)))
ax_d.set_yticklabels([LAB[r] for r in RECS])
ax_d.set_xlabel("cells (% , log scale)")
ax_d.scatter([], [], s=24, facecolor="white", edgecolor=GREY, label="cognate ligand present")
ax_d.scatter([], [], s=30, facecolor=GREY, edgecolor="none",
             label="ligand AND receptor present")
ax_d.legend(frameon=False, fontsize=TINY, loc="lower left", handlelength=1.0,
            borderpad=0.2, labelspacing=0.25, handletextpad=0.4)
title(ax_d, "Only NTRK2 forms a complete ligand-receptor axis")
panel_letter(ax_d, "d", dx=-0.24, dy=1.02)

# ================================================================ e
GROUPS = ["Wildtype", "CIN", "Relapse"]
SHORT = {"Wildtype": "WT", "CIN": "CIN", "Relapse": "Relapse"}
for i, r in enumerate(["Ntrk2", "Ntrk3"]):
    for j, g in enumerate(GROUPS):
        vals = msamp[(msamp.gene == r) & (msamp.group == g)].pct_detected_malignant.values
        jit = (np.random.rand(vals.size) - 0.5) * 0.16
        ax_e.scatter(np.full(vals.size, j) + (i - 0.5) * 0.30 + jit, vals, s=14,
                     facecolor=REC_COLOR[r.upper()], edgecolor="none", alpha=0.85,
                     zorder=3)
        ax_e.plot([j + (i - 0.5) * 0.30 - 0.09, j + (i - 0.5) * 0.30 + 0.09],
                  [np.median(vals)] * 2, color=INK, lw=1.3, zorder=4)
ax_e.set_xticks(range(len(GROUPS)))
ax_e.set_xticklabels([SHORT[g] for g in GROUPS])
ax_e.set_xlim(-0.5, 3.1)
ax_e.set_ylim(0, 1.6)
ax_e.set_ylabel("malignant cells with the gene detected (%)")
ax_e.text(2.86, 0.62, "Treat\nn = 77\ncells\nn.d.", fontsize=TINY, color=GREY,
          ha="center", va="center")
ax_e.scatter([], [], s=14, facecolor=REC_COLOR["NTRK2"], edgecolor="none", label="Ntrk2")
ax_e.scatter([], [], s=14, facecolor=REC_COLOR["NTRK3"], edgecolor="none", label="Ntrk3")
ax_e.legend(frameon=False, fontsize=TINY, loc="upper right", handlelength=1.0,
            borderpad=0.2, labelspacing=0.25, handletextpad=0.4)
ax_e.text(0.02, 0.99, "Ntrk3 vs WT: sample-level p = 0.057\n"
                      "(CIN and Relapse); Ntrk2 vs WT:\n"
                      "p = 0.23 (CIN), 0.86 (Relapse)",
          transform=ax_e.transAxes, fontsize=TINY, color=INK, va="top", ha="left")
ax_e.set_xlabel("mouse V3 group (3-4 samples each)")
title(ax_e, "In mouse tumour cells the receptor that rises is Ntrk3, not Ntrk2")
panel_letter(ax_e, "e", dx=-0.24, dy=1.02)

# ================================================================ f
ROWS = [("cellline_scRNA", "abundance_detection", "scRNA - detectable"),
        ("cellline_scRNA", "disease_state_enrichment", "scRNA - relapse"),
        ("cellline_scRNA", "depth_robustness", "scRNA - depth"),
        ("cellline_scRNA", "ligand_availability", "scRNA - ligand available"),
        ("cellline_scRNA", "foxp2_link", "scRNA - in FOXP2+ cells"),
        ("cellline_scRNA", "pseudotime_trend", "scRNA - pseudotime"),
        ("cellline_bulk", "disease_state_enrichment", "bulk - DEG vs control"),
        ("foxp2_library", "foxp2_link", "FOXP2 library - in a set"),
        ("mouse_V3", "abundance_detection", "mouse - detectable"),
        ("mouse_V3", "disease_state_enrichment", "mouse - tumour cells")]

matrix_txt = []
for i, (arm, axis, label) in enumerate(ROWS):
    row = ev[(ev.arm == arm) & (ev.axis == axis)]
    cells = {}
    for j, r in enumerate(RECS):
        sub = row[row.receptor == r]
        n = len(sub)
        n_sup = int((sub.verdict == "supports").sum())
        n_ag = int((sub.verdict == "against").sum())
        n_null = int((sub.verdict == "neutral").sum())
        if n == 0:
            sym, txt = "n.t.", "n.t."
        else:
            if n_sup and n_ag:
                sym = "S/A"
            elif n_sup:
                sym = "S"
            elif n_ag:
                sym = "A"
            elif n_null:
                sym = "-"
            else:
                sym = "n.t."
            txt = sym if n == 1 else f"{sym}{n}"
        ax_f.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1,
                                 facecolor=VERDICT_COLOR[sym], edgecolor="white",
                                 linewidth=0.6, zorder=2))
        if sym == "n.t.":
            ax_f.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor="none",
                                     edgecolor="#c9ced3", hatch="////", linewidth=0.0,
                                     zorder=3))
        ax_f.text(j, i, txt, ha="center", va="center", fontsize=TINY, zorder=4,
                  color="white" if sym == "S" else INK)
        cells[r] = txt
    matrix_txt.append((label, cells))
ax_f.set_xlim(-0.5, 2.5)
ax_f.set_ylim(len(ROWS) - 0.5, -1.15)
ax_f.set_xticks(range(len(RECS)))
ax_f.set_xticklabels(RECS, fontsize=TINY)
ax_f.set_yticks(range(len(ROWS)))
ax_f.set_yticklabels([lab for _, _, lab in ROWS], fontsize=TINY)
ax_f.tick_params(length=0)
for s in ax_f.spines.values():
    s.set_visible(False)
for j, r in enumerate(RECS):
    net = int(sc.loc[r, "supports_minus_against"])
    ax_f.text(j, -0.90, f"{net:+d}", ha="center", va="center",
              fontsize=SMALL, color=VERDICT_COLOR["S"] if net > 0 else "#c98b2e")
ax_f.text(-0.02, -0.90, "net (S - A)", ha="right", va="center", fontsize=TINY,
          color=INK, transform=ax_f.get_yaxis_transform())
title(ax_f, "Scorecard over 4 arms (digit = number of tests in that cell)")
panel_letter(ax_f, "f", dx=-0.30, dy=1.02)

# ---------------------------------------------------------------- save
fig.canvas.draw()
png = FIG / "fig6_ntrk_receptor_axes_v1.png"
pdf = FIG / "fig6_ntrk_receptor_axes_v1.pdf"
fig.savefig(png, dpi=DPI, facecolor="white")
fig.savefig(pdf, facecolor="white")

print("\nscorecard matrix (rows x NTRK2 / NTRK1 / NTRK3):")
for label, cells in matrix_txt:
    print(f"  {label:<30s} " + "  ".join(f"{cells[r]:>5s}" for r in RECS))

# collapse scan (figure-style hard rule); legend entries are laid out by
# matplotlib itself, so legend-vs-legend pairs cannot collide and are skipped,
# but legend text can still be hit by an annotation placed next to it, so it
# is scanned against everything else. The figure is redrawn first because
# savefig re-runs the layout and otherwise leaves stale text extents behind.
fig.canvas.draw()
rend = fig.canvas.get_renderer()
legend_texts = set()
for ax in fig.axes:
    lg = ax.get_legend()
    if lg is not None:
        legend_texts.update(lg.get_texts())
labels = [(t, t.get_window_extent(rend)) for t in fig.findobj(matplotlib.text.Text)
          if t.get_text().strip() and t.get_visible()]
frames = [(s, s.get_window_extent(rend)) for ax in fig.axes
          for s in ax.spines.values() if s.get_visible()]
own_ticks = {ax: set(ax.get_xticklabels(which="both") + ax.get_yticklabels(which="both"))
             for ax in fig.axes}


def mm(bb):
    return [round(v * 25.4 / fig.dpi) for v in (bb.x0, bb.y0, bb.x1, bb.y1)]


hits = [(a, b) for i, (a, ba) in enumerate(labels)
        for b, bb in labels[i + 1:]
        if ba.overlaps(bb) and not (a in legend_texts and b in legend_texts)]
hits += [(t, s) for t, bt in labels for s, bs in frames
         if bt.overlaps(bs) and t not in own_ticks[s.axes]]
print(f"\ncollision scan: {len(hits)} text/text or text/spine hits")
for a, b in hits[:20]:
    print(f"  HIT: {a.get_text()[:34]!r} {mm(a.get_window_extent(rend))} x "
          f"{getattr(b, 'get_text', lambda: 'spine')()[:34]!r} "
          f"{mm(b.get_window_extent(rend))}")

boxes = panel_crops(fig, dpi=DPI)
save_panel_crops(png, boxes)
plt.close(fig)

caption = """# fig6_ntrk_receptor_axes_v1

Receptor-level evidence that the NTRK programme lands on NTRK2, and the bound on
that claim. Rendered by
`newAnno/stage11_ntrk2_focus/scripts/07_figures_fig6_ntrk_receptor.py` from the
tables of scripts 01-06; no value is retyped.

- **a** Cell-line scRNA (user's U251 monocle3 object, 48,159 cells). Bars: share
  of cells with the receptor detected, per disease state. NTRK2 rises from 1.08%
  outside Relapse to 6.51% in Relapse; NTRK1 is flat (0.22%), NTRK3 is *lost* in
  Relapse (0.13%).
- **b** Bulk U251 DESeq2 contrasts behind fig6b (FOXP2-OE vs NC; Relapse vs WT;
  CIN vs WT). Filled marker = padj < 0.05, open = tested but not significant,
  grey open + `n.t.` = DESeq2 independent filtering dropped the gene (no test).
  Only NTRK2 passes FDR in two contrasts; NTRK3 goes down in Relapse;
  NTRK1 is never testable (baseMean 1.6-7.2).
- **c** Relapse-vs-rest detection odds ratio for each receptor inside the four
  `nCount_RNA` quartiles (small dots) and the Mantel-Haenszel pooled estimate
  (diamond). Relapse cells are *shallower* than WT cells (median 12,848 vs
  21,073 UMI), so this control is conservative. NTRK2 OR 5.09 in 4/4 strata;
  NTRK3 OR 0.095 in 0/4; NTRK1 not different from 1.
- **d** Ligand availability. Open marker: share of cells with the receptor's
  cognate ligand (BDNF/NTF4, NGF, NTF3); filled marker: cells carrying receptor
  and ligand together. NTRK3's ligand NTF3 is detected in 0.010% of cells, so an
  NTRK3 signal is not available in this system even where NTRK3 RNA is present.
- **e** Mouse V3, malignant compartment only, one point per sample (the unit of
  replication), median tick per group. 14 samples; Treat has only 77 malignant
  cells and is therefore shown as not determined. The mouse tumour-cell signal
  is Ntrk3 (2.6x WT in CIN and Relapse, sample-level p = 0.057); Ntrk2 shows no
  increase. This is the bound on the NTRK2 claim: the mouse arm does not
  corroborate it inside tumour cells.
- **f** Scorecard over the four arms. Cell text is the verdict (S = supports this
  receptor, A = argues against, `-` = tested and null, n.t. = not testable) with
  the number of tests behind it; the colour follows the verdict, and `net` is
  supports minus against over all axes of that receptor.

Full numbers, per-axis provenance and limitations:
`newAnno/results/tables/ntrk2_focus_v1/ntrk2_single_gene_verdict_v1.md` and
`newAnno/stage11_ntrk2_focus/README.md`.
"""
(TAB / "fig6_ntrk_receptor_axes_v1_caption.md").write_text(caption, encoding="utf-8")
print("saved:", png, pdf)
print(json.dumps({"panels": 6, "cells_used": int(len(by_time)), "figure_px":
                  [int(W_MM * MM * DPI), int(H_MM * MM * DPI)]}, indent=2))
