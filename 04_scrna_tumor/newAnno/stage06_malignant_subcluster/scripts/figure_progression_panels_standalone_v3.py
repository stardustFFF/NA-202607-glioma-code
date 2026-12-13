"""
figure_progression_panels_standalone_v3.py
==========================================
Fig 30 panels A and B published as two independent single-panel figures.
Geometry, fonts and data are taken from figure_stage_progression_v3.py via
stage06_panels.py, so a panel cannot drift from its appearance inside fig 30.

Panels
  A  stacked stage composition along monocle3 pseudotime (20 quantile bins)
  B  per-stage pseudotime density histograms with per-stage median rules

Input : stage01_qc_integration/outputs/rds/malignant_subset_v3.h5ad
Output: stage06_malignant_subcluster/outputs/figures/
            30A_stage_composition_v3.{png,pdf}
            30B_stage_pseudotime_density_v3.{png,pdf}
        newAnno/figures/30A_stage_composition_v3.png
        newAnno/figures/30B_stage_pseudotime_density_v3.png
        results/tables/stage_progression_panels_v3/
            stage_composition_by_pt_bin.csv   (the exact values plotted in A)
            stage_density_summary.csv         (n + median per stage, as in B)
            meta.json
"""
import hashlib
import json
import os
import platform
import sys
import textwrap
import warnings

import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")

PROJECT = r"D:\wisp-sci\ScMice\newAnno"
sys.path.insert(0, os.path.join(PROJECT, "stage06_malignant_subcluster", "scripts"))
from stage06_panels import (draw_stage_composition, draw_pseudotime_density,
                            assert_no_text_collisions)

exec(open(os.path.join(PROJECT, "analysis", "scripts", "unified_palette.py"),
          encoding="utf-8").read())

H5AD = os.path.join(PROJECT, "stage01_qc_integration", "outputs", "rds",
                    "malignant_subset_v3.h5ad")
FIG = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "figures")
FIG_TOP = os.path.join(PROJECT, "figures")
TAB = os.path.join(PROJECT, "results", "tables", "stage_progression_panels_v3")
for d in (FIG, FIG_TOP, TAB):
    os.makedirs(d, exist_ok=True)

try:
    # --- figure style (portable) ---
    # The published style module is resolved at run time instead of being
    # pinned to one machine: $FIGURE_STYLE_RUNTIME, then a runtime.py or
    # kernel.py shipped inside this repository, then the Wisp skills
    # toolchain if installed. When none is found the script still runs,
    # with a warning and matplotlib defaults, exactly as the original
    # try/except fallback did.
    def _load_figure_style():
        import os
        from pathlib import Path

        cands = []
        env = os.environ.get("FIGURE_STYLE_RUNTIME")
        if env:
            cands.append(Path(env))
        here = Path(__file__).resolve()
        for up in here.parents:
            cands.append(up / "figure-style" / "runtime.py")
            cands.append(up / "figure-style" / "kernel.py")
            if up.name == "NA202607_code":
                break
        cands.append(Path.home() / "wisp-science" / "skills"
                     / "figure-style" / "runtime.py")
        for c in cands:
            if c.is_file():
                g = {"__name__": "_figure_style"}
                exec(compile(c.read_text(encoding="utf-8"), str(c), "exec"), g)
                if "apply_figure_style" in g:
                    return g["apply_figure_style"]
        return None


    _style = _load_figure_style()
    if _style is None:
        import sys as _sys
        print("[figure-style] style module not found; matplotlib defaults. "
              "Set FIGURE_STYLE_RUNTIME to reproduce the published look.",
              file=_sys.stderr)

        def apply_figure_style(*a, **k):
            return None
    else:
        apply_figure_style = _style
    apply_figure_style()
except Exception:
    pass

STAGE_ORDER = ["WT", "CIN", "Treat", "Relapse"]
STAGE_COLORS = {
    "WT": GROUP_COLORS["Wildtype"], "CIN": GROUP_COLORS["CIN"],
    "Treat": GROUP_COLORS["Treat"], "Relapse": GROUP_COLORS["Relapse"],
}
N_BINS = 20


def save_fig(fig, name):
    assert_no_text_collisions(fig)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG, f"{name}.{ext}"), dpi=300,
                    bbox_inches="tight", facecolor="white", edgecolor="none")
    fig.savefig(os.path.join(FIG_TOP, f"{name}.png"), dpi=300,
                bbox_inches="tight", facecolor="white", edgecolor="none")
    plt.close(fig)
    print(f"  saved {name}")


def _sha16(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()[:16].upper()


print("Loading ...")
malig = sc.read_h5ad(H5AD)
obs = malig.obs.copy()
pt = pd.to_numeric(obs["monocle3_pseudotime"], errors="coerce")
keep = pt.notna()
n_total = len(obs)
print(f"cells with pseudotime: {int(keep.sum())}/{n_total}")

# ── panel A: same call the combined figure makes ───────────────────────────────
fig = plt.figure(figsize=(6.2, 4.4))
axa = fig.add_subplot(111)
frac = draw_stage_composition(axa, obs, pt, keep, STAGE_ORDER, STAGE_COLORS,
                             N_BINS)
fig.text(0.01, -0.04,
         textwrap.fill(
             "Monocle3 pseudotime quantile bins over the V3 malignant subset "
             f"({int(keep.sum()):,} of {n_total:,} cells have a pseudotime). "
             "Each bar is 100% of the cells in that bin; a label marks each stage's "
             "peak bin and sits inside that stage's own band. Treat peaks at only "
             f"{frac[:, STAGE_ORDER.index('Treat')].max():.1f}% of a bin, far too "
             "thin to letter, so its peak value is in the key instead.", 118),
         fontsize=6.2, color="#555555", va="top", ha="left")
save_fig(fig, "30A_stage_composition_v3")

comp = pd.DataFrame(frac, columns=STAGE_ORDER)
comp.insert(0, "pt_bin", np.arange(N_BINS))
comp.to_csv(os.path.join(TAB, "stage_composition_by_pt_bin.csv"), index=False)

# ── panel B: same call the combined figure makes ───────────────────────────────
fig = plt.figure(figsize=(6.2, 4.4))
axb = fig.add_subplot(111)
draw_pseudotime_density(axb, obs, pt, keep, STAGE_ORDER, STAGE_COLORS, bins=80)
fig.text(0.01, -0.04,
         textwrap.fill(
             "Per-stage pseudotime density (80 bins); each stage's median is a "
             "dashed rule and is printed in its key entry. Treat = 80 cells from "
             f"4 mice. {int((~keep).sum())} cells have no pseudotime and are "
             "absent here.", 118),
         fontsize=6.2, color="#555555", va="top", ha="left")
save_fig(fig, "30B_stage_pseudotime_density_v3")

dens = (obs.loc[keep].assign(_st=obs.loc[keep, "progression_stage_v4"])
           .groupby("_st")["monocle3_pseudotime"]
           .agg(n="size", median="median", mean="mean")
           .reindex(STAGE_ORDER))
dens.to_csv(os.path.join(TAB, "stage_density_summary.csv"))

meta = {
    "module": "stage06_malignant_subcluster/fig30 standalone panels",
    "source_script": "newAnno/stage06_malignant_subcluster/scripts/"
                     "figure_progression_panels_standalone_v3.py",
    "drawing_code": "newAnno/stage06_malignant_subcluster/scripts/"
                    "stage06_panels.py (shared with figure_stage_progression_v3.py)",
    "input": "newAnno/stage01_qc_integration/outputs/rds/malignant_subset_v3.h5ad",
    "figures": {"30A": "30A_stage_composition_v3",
                "30B": "30B_stage_pseudotime_density_v3"},
    "fig_png_sha256_16": {
        "30A_stage_composition_v3.png": _sha16(
            os.path.join(FIG, "30A_stage_composition_v3.png")),
        "30B_stage_pseudotime_density_v3.png": _sha16(
            os.path.join(FIG, "30B_stage_pseudotime_density_v3.png")),
    },
    "figsize": [6.2, 4.4],
    "params": {"n_bins_A": N_BINS, "hist_bins_B": 80,
               "binning": "quantile bins of monocle3_pseudotime over cells with a value",
               "stage_order": STAGE_ORDER},
    "counts": {"cells_total": int(n_total),
               "cells_with_pseudotime": int(keep.sum()),
               "cells_without_pseudotime": int((~keep).sum())},
    "env": {"python": platform.python_version(), "pandas": pd.__version__,
            "numpy": np.__version__, "scanpy": sc.__version__,
            "matplotlib": matplotlib.__version__},
}
with open(os.path.join(TAB, "meta.json"), "w", encoding="utf-8") as fh:
    json.dump(meta, fh, indent=1, ensure_ascii=False)

print("\nSTAGE DENSITY SUMMARY")
print(dens.to_string())
print("\nDONE -> 30A / 30B in", FIG)
