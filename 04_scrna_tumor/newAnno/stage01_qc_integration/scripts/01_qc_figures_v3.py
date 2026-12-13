#!/usr/bin/env python3
"""
stage01 QC deliverables — V3 (gap #4 closure)

Problem
-------
`newAnno/stage01_qc_integration/outputs/` contained only `rds/`. `figures/`, `tables/` were empty,
so the V3 pipeline had no QC evidence on disk.

Inputs
------
  outputs/rds/scvi_gpu_final.h5ad                      final integrated V3 object (151,363 cells)
  ../../wisp_analysis/data/processed/no_glir_samples/<sample>.h5ad
                                                       14 per-sample inputs — opened read-only, only
                                                       for pre-QC barcode counts (see METHOD NOTE)

Outputs
-------
  outputs/tables/qc_summary.csv
  outputs/tables/cluster_sample_counts.csv
  outputs/tables/group_cell_counts.csv
  outputs/figures/{qc_attrition, doublet_score, qc_violins, umap_by_sample,
                   umap_by_cluster, umap_by_group, cluster_sample_heatmap}.{png,pdf}
  <newAnno>/figures/01_qc_*.png                        preview copies

METHOD NOTE — why per-sample pre-QC counts are trustworthy
----------------------------------------------------------
Every cell of the V3 object is present in the corresponding per-sample input file, for all 14 samples
(100% barcode containment), and the per-sample input barcode totals reproduce the `n_raw` column of
`wisp_analysis/stage01_qc_integration/outputs/tables/qc_summary.csv` exactly. The script asserts this
containment at runtime and aborts otherwise, so the derived attrition cannot silently be wrong.
Attrition is therefore reported as `n_removed` = input barcodes - surviving cells, which combines
gene/mito filtering and doublet removal. The split between the two is NOT recoverable: no V3 stage01
QC script or log survives, and `predicted_doublet` is False for every surviving cell, so the removed
doublets are gone. Hence this script ships `qc_attrition` + `doublet_score` instead of V2's
`doublet_rate`, which cannot be reconstructed honestly.

Palette: analysis/scripts/unified_palette.py  ·  Style: figure-style kernel
"""

from __future__ import annotations

import os
from pathlib import Path

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import to_rgba

HERE = Path(__file__).resolve()
NEWANNO = HERE.parents[2]
PROJECT = HERE.parents[3]
OUT = NEWANNO / "stage01_qc_integration" / "outputs"
FIGDIR = OUT / "figures"
TABDIR = OUT / "tables"
PREVIEW = NEWANNO / "figures"

exec(compile(open(NEWANNO / "analysis" / "scripts" / "unified_palette.py", encoding="utf-8").read(),
             "unified_palette.py", "exec"))
# --- figure style (portable path) ---
# Resolved at run time instead of being pinned to one machine. The
# variable keeps its original name so the surrounding code is untouched.
def _resolve_figure_style():
    import os
    from pathlib import Path

    env = os.environ.get("FIGURE_STYLE_RUNTIME")
    if env and Path(env).is_file():
        return Path(env)
    here = Path(__file__).resolve()
    for up in here.parents:
        for name in ("runtime.py", "kernel.py"):
            c = up / "figure-style" / name
            if c.is_file():
                return c
        if up.name == "NA202607_code":
            break
    c = (Path.home() / "wisp-science" / "skills" / "figure-style"
         / "runtime.py")
    return c
FIGSTYLE_RUNTIME = _resolve_figure_style()
try:
    exec(compile(FIGSTYLE_RUNTIME.read_text(encoding="utf-8"), "runtime.py", "exec"))
    apply_figure_style()
    HAVE_STYLE = True
except Exception as exc:  # pragma: no cover
    print(f"figure-style runtime not loaded ({exc}); proceeding with defaults.")
    HAVE_STYLE = False
print(f"figure-style: {'applied from ' + str(FIGSTYLE_RUNTIME) if HAVE_STYLE else 'DEFAULTS'}")

RC = {"savefig.bbox": None}  # figure-style sets global bbox=tight; restore exact figsize for PDF pages
SAMPLE_ORDER = ["GL_1", "GL_2", "GL_3", "GL_4",
                "AZ_1", "AZ_2", "AZ_3",
                "AZIR_1", "AZIR_2", "AZIR_3", "AZIR_4",
                "AZIRre_1", "AZIRre_2", "AZIRre_3"]
RAW = PROJECT / "wisp_analysis" / "data" / "processed" / "no_glir_samples"


def save(fig, name: str) -> None:
    for d in (FIGDIR, PREVIEW):
        d.mkdir(parents=True, exist_ok=True)
    stem = name[3:] if name.startswith("qc_") else name
    with plt.rc_context(RC):
        for ext in ("png", "pdf"):
            fig.savefig(FIGDIR / f"{name}.{ext}", dpi=300, facecolor="white")
        fig.savefig(PREVIEW / f"01_qc_{stem}.png", dpi=300, facecolor="white")
    plt.close(fig)
    png = FIGDIR / f"{name}.png"
    print(f"  wrote {name}.png/.pdf  ({png.stat().st_size:,} B png)")


# ── load ──────────────────────────────────────────────────────────────────────
print("Loading V3 object ...")
adata = ad.read_h5ad(OUT / "rds" / "scvi_gpu_final.h5ad", backed="r")
obs = adata.obs.copy()
umap = np.asarray(adata.obsm["X_umap"])
n_total = adata.n_obs
print(f"  {n_total:,} cells x {adata.n_vars:,} genes")
print(f"  obs columns: {obs.shape[1]}")

samples = [s for s in SAMPLE_ORDER if s in set(obs["sample"])]
missing = set(obs["sample"]) - set(samples)
assert not missing, f"unexpected samples in V3 object: {missing}"

# ── per-sample pre-QC counts (read-only, verified) ────────────────────────────
print("Verifying barcode containment against the per-sample inputs ...")
raw_counts, sub_ok = {}, []
for s in samples:
    f = RAW / f"{s}.h5ad"
    assert f.exists(), f"missing per-sample input for containment check: {f}"
    raw = ad.read_h5ad(f, backed="r")
    raw_bc = raw.obs_names
    raw.file.close()
    v3_bc = obs.index[obs["sample"] == s]
    shared = len(set(raw_bc) & set(v3_bc))
    raw_counts[s] = len(raw_bc)
    sub_ok.append(shared == len(v3_bc))
assert all(sub_ok), "V3 cells are not a barcode subset of the per-sample inputs — aborting"
print("  containment verified for all 14 samples: V3 cells <= input barcodes")

# ── tables ────────────────────────────────────────────────────────────────────
TABDIR.mkdir(parents=True, exist_ok=True)
grp_of = dict(zip(obs["sample"].astype(str), obs["group"].astype(str)))

qc = []
for s in samples:
    m = obs["sample"].astype(str) == s
    sub = obs[m]
    n_final = int(m.sum())
    n_raw = raw_counts[s]
    qc.append(dict(
        sample=s, group=grp_of[s],
        n_cells_input=n_raw, n_cells_final=n_final,
        n_removed=n_raw - n_final,
        pct_removed=round((n_raw - n_final) / n_raw * 100, 2),
        median_n_genes=float(sub["n_genes"].median()),
        median_total_counts=float(sub["total_counts"].median()),
        median_pct_mt=round(float(sub["pct_counts_mt"].median()), 3),
        median_pct_ribo=round(float(sub["pct_counts_ribo"].median()), 3),
        median_doublet_score=round(float(sub["doublet_score"].median()), 4),
        max_doublet_score=round(float(sub["doublet_score"].max()), 4),
        n_doublet_flagged=int(sub["predicted_doublet"].astype(bool).sum()),
        n_leiden_clusters=int(sub["leiden"].nunique()),
    ))
qc = pd.DataFrame(qc)
qc.to_csv(TABDIR / "qc_summary.csv", index=False)
print(f"  qc_summary.csv  ({len(qc)} samples, {qc.n_cells_final.sum():,} cells)")

ct = pd.crosstab(obs["leiden"].astype(str), obs["sample"].astype(str))
ct = ct.reindex(columns=samples, fill_value=0).sort_index(key=lambda i: i.astype(int))
ct.to_csv(TABDIR / "cluster_sample_counts.csv")
print(f"  cluster_sample_counts.csv  ({ct.shape[0]} clusters x {ct.shape[1]} samples)")

gc = (obs.groupby("group", observed=True).size().rename("n_cells").reset_index())
gc["pct_of_total"] = (gc["n_cells"] / n_total * 100).round(2)
gc["n_samples"] = gc["group"].map(obs.groupby("group", observed=True)["sample"].nunique())
gc = gc.set_index("group").reindex(GROUP_ORDER).reset_index()
gc.to_csv(TABDIR / "group_cell_counts.csv", index=False)
print(f"  group_cell_counts.csv  ({len(gc)} groups)")

# ── figure 1: QC attrition ────────────────────────────────────────────────────
print("Figures ...")
xs = np.arange(len(samples))
n_final_s = np.array([int((obs["sample"].astype(str) == s).sum()) for s in samples], float)
ret = np.array([n_final_s[i] / raw_counts[s] * 100 for i, s in enumerate(samples)], float)
lo = ret.min()
fig, ax = plt.subplots(figsize=(9.0, 4.8))
ax.axhline(100, color="#CCCCCC", lw=0.9, zorder=0)
for i, s in enumerate(samples):
    ax.plot([i, i], [ret[i], 100], color="#CFCFCF", lw=2.2, solid_capstyle="round", zorder=1)
for i, s in enumerate(samples):
    ax.scatter(i, ret[i], s=58, c=GROUP_COLORS[grp_of[s]], edgecolors="white", linewidths=0.9,
               zorder=3)
    ax.text(i + 0.14, ret[i], f"{ret[i]:.1f}%", ha="left", va="center", fontsize=6.5,
            color="#3A3A3A", zorder=4)
ax.set_xticks(xs)
ax.set_xticklabels([f"{s}\n{int(n_final_s[i]):,}" for i, s in enumerate(samples)], rotation=90)
ax.set_ylabel("Retained (% of input barcodes)")
ax.set_ylim(lo - 2.2, 101.0)
ax.set_xlim(-0.7, len(samples) - 0.3)
ax.set_title(f"Per-sample QC retention, V3  (input {sum(raw_counts.values()):,} → "
             f"{n_total:,} cells retained, {n_total / sum(raw_counts.values()) * 100:.1f}%)")
ax.annotate("dot = retained cells, grey bar spans the removed fraction; label = % retained; "
            "cell count under each sample name\nremoval combines gene/mitochondrial filtering "
            "and doublet calls and the two are not separable",
            xy=(0.5, 0.015), xycoords="axes fraction", ha="center", va="bottom", fontsize=6.5,
            color="#3A3A3A")
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
save(fig, "qc_attrition")

# ── figure 2: scrublet doublet score of retained cells ────────────────────────
fig, ax = plt.subplots(figsize=(9.0, 4.2))
data = [obs.loc[obs["sample"].astype(str) == s, "doublet_score"].to_numpy() for s in samples]
parts = ax.violinplot(data, positions=xs, widths=0.82, showextrema=False)
for b, s in zip(parts["bodies"], samples):
    b.set_facecolor(to_rgba(GROUP_COLORS[grp_of[s]], 0.55))
    b.set_edgecolor(GROUP_COLORS[grp_of[s]])
    b.set_linewidth(0.8)
for i, (s, d) in enumerate(zip(samples, data)):
    ax.plot([i - 0.30, i + 0.30], [np.median(d)] * 2, color="#1A1A1A", lw=1.5, zorder=4)
    ax.scatter(i, d.max(), s=9, c="#1A1A1A", zorder=4, marker="D")
ax.set_xticks(xs)
ax.set_xticklabels(samples, rotation=90)
ax.set_ylabel("Scrublet doublet score")
ax.set_title("Scrublet score of retained cells — every retained cell is a predicted singlet")
ax.annotate("black tick = median, diamond = per-sample maximum\nflagged doublets had already been "
            "removed, so the removal rate is not recoverable",
            xy=(0.015, 0.98), xycoords="axes fraction", ha="left", va="top", fontsize=6.5,
            color="#3A3A3A")
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
save(fig, "doublet_score")

# ── figure 3: QC metric violins ───────────────────────────────────────────────
METRICS = [("n_genes", "Genes per cell"), ("total_counts", "UMI per cell"),
           ("pct_counts_mt", "Mitochondrial UMI (%)"), ("pct_counts_ribo", "Ribosomal UMI (%)")]
fig, axes = plt.subplots(4, 1, figsize=(9.0, 10.4), sharex=True)
for ax, (col, lab) in zip(axes, METRICS):
    vals = [obs.loc[obs["sample"].astype(str) == s, col].to_numpy() for s in samples]
    parts = ax.violinplot(vals, positions=xs, widths=0.82, showextrema=False)
    for b, s in zip(parts["bodies"], samples):
        b.set_facecolor(to_rgba(GROUP_COLORS[grp_of[s]], 0.55))
        b.set_edgecolor(GROUP_COLORS[grp_of[s]])
        b.set_linewidth(0.8)
    for i, v in enumerate(vals):
        ax.plot([i - 0.30, i + 0.30], [np.median(v)] * 2, color="#1A1A1A", lw=1.5, zorder=4)
    ax.set_ylabel(lab)
    if col in ("n_genes", "total_counts"):
        ax.set_yscale("log")
axes[-1].set_xticks(xs)
axes[-1].set_xticklabels(samples, rotation=90)
handles = [mpatches.Patch(color=GROUP_COLORS[g], label=g) for g in GROUP_ORDER]
axes[0].legend(handles=handles, loc="upper right", ncol=4, frameon=False, fontsize=7)
axes[0].set_title("Per-cell QC metrics by sample, V3  (black tick = median)")
save(fig, "qc_violins")

# ── figure 4: UMAP by sample (small multiples) ────────────────────────────────
ncol, nrow = 4, 4
fig, axes = plt.subplots(nrow, ncol, figsize=(9.6, 9.6), sharex=True, sharey=True)
for k, ax in enumerate(axes.ravel()):
    ax.set_facecolor("white")
    if k >= len(samples):
        ax.axis("off")
        continue
    s = samples[k]
    ax.scatter(umap[:, 0], umap[:, 1], s=0.35, c="#E4E4E4", rasterized=True, linewidths=0)
    m = (obs["sample"].astype(str) == s).to_numpy()
    ax.scatter(umap[m, 0], umap[m, 1], s=0.5, c=GROUP_COLORS[grp_of[s]], rasterized=True,
               linewidths=0)
    ax.set_title(f"{s}  (n={m.sum():,})", fontsize=7.5)
    # shared axes: keep one tick pair per row/column only
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ("top", "right", "left", "bottom"):
        ax.spines[sp].set_visible(True)
        ax.spines[sp].set_linewidth(0.5)
        ax.spines[sp].set_color("#C8C8C8")
fig.suptitle("V3 integrated UMAP by sample (n=151,363)", y=0.965, fontsize=10)
fig.tight_layout(rect=(0, 0, 1, 0.955))
save(fig, "umap_by_sample")

# ── figure 5: UMAP by cluster (leiden, 18) ────────────────────────────────────
lev = sorted(obs["leiden"].astype(str).unique(), key=int)
# tab20 slots 14/15 are grey; they read as "unassigned", so skip them
_tab20 = plt.get_cmap("tab20")
_slots = [i for i in range(20) if i not in (14, 15)]
ccol = {c: _tab20(_slots[i]) for i, c in enumerate(lev)}
fig, ax = plt.subplots(figsize=(8.2, 6.6))
for c in lev:
    m = (obs["leiden"].astype(str) == c).to_numpy()
    ax.scatter(umap[m, 0], umap[m, 1], s=0.7, c=[ccol[c]], rasterized=True, linewidths=0)
for c in lev:
    m = (obs["leiden"].astype(str) == c).to_numpy()
    ax.text(np.median(umap[m, 0]), np.median(umap[m, 1]), c, fontsize=8.5, fontweight="bold",
            ha="center", va="center", color="#111111", zorder=5,
            bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="none", alpha=0.72))
ax.set_title(f"V3 integrated UMAP by Leiden cluster (k=18), n={n_total:,}")
ax.set_xticks([])
ax.set_yticks([])
ax.annotate("", xy=(0.075, 0.045), xytext=(0.075, 0.145), xycoords="axes fraction",
            arrowprops=dict(arrowstyle="-|>", color="#333333", lw=0.8))
ax.annotate("", xy=(0.155, 0.045), xytext=(0.075, 0.045), xycoords="axes fraction",
            arrowprops=dict(arrowstyle="-|>", color="#333333", lw=0.8))
ax.text(0.075, 0.155, "UMAP2", transform=ax.transAxes, fontsize=6.5, ha="center")
ax.text(0.163, 0.045, "UMAP1", transform=ax.transAxes, fontsize=6.5, va="center")
for sp in ax.spines.values():
    sp.set_visible(False)
save(fig, "umap_by_cluster")

# ── figure 6: UMAP by group ───────────────────────────────────────────────────
gcount = obs["group"].astype(str).value_counts()
fig, axes = plt.subplots(1, len(GROUP_ORDER), figsize=(11.0, 3.4), sharex=True, sharey=True)
for ax, g in zip(axes, GROUP_ORDER):
    ax.scatter(umap[:, 0], umap[:, 1], s=0.35, c="#E8E8E8", rasterized=True, linewidths=0)
    m = (obs["group"].astype(str) == g).to_numpy()
    ax.scatter(umap[m, 0], umap[m, 1], s=0.6, c=GROUP_COLORS[g], rasterized=True, linewidths=0)
    ax.set_title(f"{g}\nn={m.sum():,} ({m.sum() / n_total * 100:.1f}%)", fontsize=8)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
fig.suptitle(f"V3 integrated UMAP by experimental group (n={n_total:,})", y=1.0, fontsize=10)
fig.tight_layout()
save(fig, "umap_by_group")

# ── figure 7: cluster x sample composition heatmap ───────────────────────────
pct = ct.div(ct.sum(axis=1), axis=0) * 100.0
fig, ax = plt.subplots(figsize=(8.4, 6.2))
im = ax.imshow(pct.to_numpy(), aspect="auto", cmap="YlOrRd", vmin=0, vmax=float(pct.to_numpy().max()))
ax.set_xticks(np.arange(len(samples)))
ax.set_xticklabels(samples, rotation=90)
ax.set_yticks(np.arange(len(pct)))
ax.set_yticklabels([f"C{i}" for i in pct.index])
# group strip above the columns (drawn outside the axes); names go in a legend below
G_TOP, G_BOT = -1.66, -1.00
for i, s in enumerate(samples):
    ax.add_patch(mpatches.Rectangle((i - 0.5, G_TOP), 1.0, G_BOT - G_TOP,
                                    facecolor=GROUP_COLORS[grp_of[s]], edgecolor="white",
                                    linewidth=0.6, clip_on=False))
ax.set_title("Cluster x sample composition, V3 — value = % of a cluster's cells from each sample",
             pad=26)
ax.legend(handles=[mpatches.Patch(color=GROUP_COLORS[g], label=g) for g in GROUP_ORDER],
          loc="upper center", bbox_to_anchor=(0.5, -0.30), ncol=4, frameon=False, fontsize=7.5,
          handlelength=1.1, columnspacing=1.2, title="top strip = experimental group",
          title_fontsize=7)
ax.set_ylabel("Leiden cluster")
cb = fig.colorbar(im, ax=ax, fraction=0.030, pad=0.015)
cb.set_label("Share of cluster (%)")
cb.outline.set_linewidth(0.5)
for sp in ax.spines.values():
    sp.set_linewidth(0.5)
fig.subplots_adjust(top=0.90, bottom=0.34)
save(fig, "cluster_sample_heatmap")

print("Done.")
