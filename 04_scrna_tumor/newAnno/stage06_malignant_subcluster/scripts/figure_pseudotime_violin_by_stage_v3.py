"""
figure_pseudotime_violin_by_stage_v3.py
=======================================
Panel-d style pseudotime violin, per progression stage (V3 malignant subset,
C0+C6+C7, 53,265 cells), monocle3 WT-rooted pseudotime.

Panel A: violin + inner boxplot of monocle3 pseudotime for each stage
         (reference style: grey grid, stage colours, no jittered points)
Panel B: per-sample median pseudotime (the honest view behind the violins —
         cells are not independent replicates; Treat has 2 contributing mice
         and Relapse is dominated by one mouse)

Input : stage01_qc_integration/outputs/rds/malignant_subset_v3.h5ad
Output: stage06_malignant_subcluster/outputs/figures/31_pseudotime_violin_stage_v3.{png,pdf}
        newAnno/figures/31_pseudotime_violin_stage_v3.png
        results/tables/pseudotime_violin_stage_v3/{stage_summary,sample_summary,
                                                   stage_pairwise_tests}.csv
        results/tables/pseudotime_violin_stage_v3/meta.json
"""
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
from matplotlib.patches import Patch
from scipy import stats

warnings.filterwarnings("ignore")

PROJECT = r"D:\wisp-sci\ScMice\newAnno"
sys.path.insert(0, os.path.join(PROJECT, "stage06_malignant_subcluster", "scripts"))
from stage06_panels import draw_pseudotime_violin
exec(open(os.path.join(PROJECT, "analysis", "scripts", "unified_palette.py"),
          encoding="utf-8").read())

H5AD = os.path.join(PROJECT, "stage01_qc_integration", "outputs", "rds",
                    "malignant_subset_v3.h5ad")
FIG = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "figures")
FIG_TOP = os.path.join(PROJECT, "figures")
TAB = os.path.join(PROJECT, "results", "tables", "pseudotime_violin_stage_v3")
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
STAGE_LABEL = {"WT": "WT/Parent", "CIN": "CIN", "Treat": "Treat", "Relapse": "Relapse"}
PT_COL = "monocle3_pseudotime"
NAME = "31_pseudotime_violin_stage_v3"


def save_fig(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG, f"{name}.{ext}"), dpi=300,
                    bbox_inches="tight", facecolor="white", edgecolor="none")
    fig.savefig(os.path.join(FIG_TOP, f"{name}.png"), dpi=300,
                bbox_inches="tight", facecolor="white", edgecolor="none")
    plt.close(fig)
    print(f"  saved {name}")


print("Loading ...")
ad = sc.read_h5ad(H5AD)
obs = ad.obs.copy()
n_total = len(obs)

# ---- pseudotime availability (unreached graph nodes are NaN by construction) ----
pt = pd.to_numeric(obs[PT_COL], errors="coerce")
na_by_stage = (obs.assign(_na=pt.isna())
                  .groupby("progression_stage_v4")["_na"].sum()
                  .reindex(STAGE_ORDER).fillna(0).astype(int))
keep = pt.notna()
print(f"cells with pseudotime: {int(keep.sum())}/{n_total} "
      f"(dropped {int((~keep).sum())} unreached graph nodes)")

df = pd.DataFrame({
    "stage": obs.loc[keep, "progression_stage_v4"].astype(str),
    "sample": obs.loc[keep, "sample"].astype(str),
    "pt": pt[keep].values,
})
df = df[df["stage"].isin(STAGE_ORDER)]

# ---- tables ----
stage_summary = (df.groupby("stage")["pt"]
                   .agg(n="size", median="median", mean="mean",
                        q25=lambda s: s.quantile(.25),
                        q75=lambda s: s.quantile(.75),
                        q05=lambda s: s.quantile(.05),
                        q95=lambda s: s.quantile(.95))
                   .reindex(STAGE_ORDER))
stage_summary.insert(0, "n_dropped_nan", na_by_stage.values)
stage_summary.to_csv(os.path.join(TAB, "stage_summary.csv"))

sample_summary = (df.groupby(["stage", "sample"])["pt"]
                    .agg(n="size", median="median", mean="mean")
                    .reset_index()
                    .sort_values(["stage", "sample"],
                                 key=lambda c: c.map({s: i for i, s in enumerate(STAGE_ORDER)})
                                 if c.name == "stage" else c))
sample_summary.to_csv(os.path.join(TAB, "sample_summary.csv"), index=False)

rows = []
for i, a in enumerate(STAGE_ORDER):
    for b in STAGE_ORDER[i + 1:]:
        xa = df.loc[df.stage == a, "pt"].values
        xb = df.loc[df.stage == b, "pt"].values
        if len(xa) < 3 or len(xb) < 3:
            continue
        u, p = stats.mannwhitneyu(xa, xb, alternative="two-sided")
        # rank-biserial effect size (0.5 = stochastic equality)
        rbc = 2 * u / (len(xa) * len(xb)) - 1
        rows.append({"stage_a": a, "stage_b": b, "n_a": len(xa), "n_b": len(xb),
                     "median_a": float(np.median(xa)), "median_b": float(np.median(xb)),
                     "delta_median": float(np.median(xb) - np.median(xa)),
                     "cliffs_delta": float(rbc), "p_mannwhitney": float(p),
                     "test_scale": "cell (anti-conservative: cells are not replicates)"})
pair = pd.DataFrame(rows)
pair.to_csv(os.path.join(TAB, "stage_pairwise_tests.csv"), index=False)
print(pair.to_string(index=False))

# ---- figure ----
fig = plt.figure(figsize=(10.4, 4.5))
gs = fig.add_gridspec(1, 2, width_ratios=[1.05, 1.0], wspace=0.28)

# Panel A: reference-style violin + inner box
ax = fig.add_subplot(gs[0, 0])
draw_pseudotime_violin(ax, df, stage_summary, STAGE_ORDER, STAGE_COLORS,
                       STAGE_LABEL)

# Panel B: per-mouse medians (the replication unit).
# One row per mouse, so nothing overlaps: names are y-tick labels (outside the
# axes), the stage's median-of-mice is a heavy tick over its own block, and the
# stage name and median value are written in the empty right-hand region.
axb = fig.add_subplot(gs[0, 1])
sm = pd.concat([sample_summary[sample_summary.stage == s].sort_values("median")
                for s in STAGE_ORDER
                if not sample_summary[sample_summary.stage == s].empty]).reset_index(drop=True)
n_s = len(sm)
ypos = np.arange(n_s)[::-1]
axb.set_yticks(ypos)
axb.set_yticklabels(["{}  ({:,})".format(r["sample"], int(r["n"]))
                     for _, r in sm.iterrows()], fontsize=6.5)

for y, (_, r) in zip(ypos, sm.iterrows()):
    axb.plot([0, r["median"]], [y, y], color=STAGE_COLORS[r["stage"]],
             lw=1.0, alpha=0.5, solid_capstyle="butt", zorder=1)
    axb.scatter(r["median"], y, s=float(np.clip(r["n"] / 5.0, 26, 170)),
                facecolor=STAGE_COLORS[r["stage"]], edgecolor="#333333",
                lw=0.8, alpha=0.92, zorder=3)

axb.set_ylim(-1.15, n_s + 0.35)
axb.set_xlim(-0.05, float(df.pt.max()) * 1.06)
x_right = float(df.pt.max()) * 1.05
for s in STAGE_ORDER:
    sel = (sm.stage == s).to_numpy()
    if not sel.any():
        continue
    med = float(sm.loc[sel, "median"].median())
    y_mid = float(np.mean(ypos[sel]))
    axb.plot([med, med], [ypos[sel].min() - 0.42, ypos[sel].max() + 0.42],
             color="#111111", lw=2.0, solid_capstyle="butt", zorder=4)
    # Stage name and its median-of-mice go together in the empty right margin,
    # so the value can never land on another block's points.
    axb.text(x_right, y_mid, "{}  {:.2f}".format(s, med), fontsize=7.6,
             color=STAGE_COLORS[s], ha="right", va="center",
             fontweight="bold", zorder=5)

axb.set_xlabel("Per-mouse median pseudotime", fontsize=9.5)
axb.set_title("Per-mouse medians (replication unit)", fontsize=10.5, pad=7)
axb.grid(True, axis="x", color="#E6E6E6", lw=0.7, zorder=0)
axb.set_axisbelow(True)
axb.tick_params(axis="y", length=0, pad=2)
for sp in ("top", "right", "left"):
    axb.spines[sp].set_visible(False)
CAPTION = (
    f"V3 malignant subset (C0+C6/C7), {n_total:,} cells; monocle3 WT-rooted pseudotime. "
    f"{int((~keep).sum())} cells dropped (graph nodes not reached from the WT root — "
    f"{int(na_by_stage['Relapse'])} of them in Relapse). "
    "Panel A pools cells, so its n is cell count, not mouse count; Treat = 80 cells from 4 mice, "
    "and the pooled Relapse median (4.38) sits between AZIRre_1 (4.55, 62% of Relapse cells) and "
    "AZIRre_3 (2.73), not at AZIRre_2 (8.60). "
    "Panel B is the replication-aware view — with 2–4 mice per stage the stage ordering is "
    "descriptive, not a tested effect."
)
fig.text(0.008, -0.02, textwrap.fill(CAPTION, 150),
         fontsize=6.2, color="#555555", va="top", ha="left")

save_fig(fig, NAME)

meta = {
    "script": "newAnno/stage06_malignant_subcluster/scripts/"
              "figure_pseudotime_violin_by_stage_v3.py",
    "input": H5AD,
    "pseudotime_column": PT_COL,
    "cells_total": int(n_total),
    "cells_used": int(len(df)),
    "cells_dropped_nan": int((~keep).sum()),
    "dropped_by_stage": {k: int(v) for k, v in na_by_stage.items()},
    "stage_order": STAGE_ORDER,
    "statistics": "Mann-Whitney U, cell-level, two-sided; cliffs_delta = "
                  "2U/(n1*n2)-1 (positive = stage_b higher). Cell-level p is "
                  "anti-conservative and is reported as descriptive only.",
    "env": {"python": platform.python_version(),
            "pandas": pd.__version__, "numpy": np.__version__,
            "scipy": stats.__name__ and __import__("scipy").__version__},
    "outputs": [f"figures/{NAME}.png", f"figures/{NAME}.pdf",
                "results/tables/pseudotime_violin_stage_v3/stage_summary.csv",
                "results/tables/pseudotime_violin_stage_v3/sample_summary.csv",
                "results/tables/pseudotime_violin_stage_v3/stage_pairwise_tests.csv"],
}
with open(os.path.join(TAB, "meta.json"), "w", encoding="utf-8") as fh:
    json.dump(meta, fh, indent=1, ensure_ascii=False)

print("\nSTAGE SUMMARY")
print(stage_summary.to_string())
print(f"\nDONE -> {FIG}\\{NAME}.png")
