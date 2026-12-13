"""
figure_pseudotime_violin_stage_only_panelA_v3.py
================================================
Standalone panel-A-only version of fig 31: the reference panel-d style pseudotime
violin, no per-mouse panel. Same data, same binning and same drawing code as
fig 31, imported from stage06_panels so the two cannot drift apart.

Panel: violin + inner boxplot of monocle3 WT-rooted pseudotime per progression
       stage (WT/Parent, CIN, Treat, Relapse).

Input : stage01_qc_integration/outputs/rds/malignant_subset_v3.h5ad
Output: stage06_malignant_subcluster/outputs/figures/
            31A_pseudotime_violin_stage_v3.{png,pdf}
        newAnno/figures/31A_pseudotime_violin_stage_v3.png
        results/tables/pseudotime_violin_stage_v3/stage_summary.csv (shared,
            rewritten byte-identically)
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

warnings.filterwarnings("ignore")

PROJECT = r"D:\wisp-sci\ScMice\newAnno"
sys.path.insert(0, os.path.join(PROJECT, "stage06_malignant_subcluster", "scripts"))
from stage06_panels import draw_pseudotime_violin, assert_no_text_collisions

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
NAME = "31A_pseudotime_violin_stage_v3"


def save_fig(fig, name):
    assert_no_text_collisions(fig)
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

pt = pd.to_numeric(obs[PT_COL], errors="coerce")
na_by_stage = (obs.assign(_na=pt.isna())
                  .groupby("progression_stage_v4")["_na"].sum()
                  .reindex(STAGE_ORDER).fillna(0).astype(int))
keep = pt.notna()
print(f"cells with pseudotime: {int(keep.sum())}/{n_total}")

df = pd.DataFrame({
    "stage": obs.loc[keep, "progression_stage_v4"].astype(str),
    "pt": pt[keep].values,
})
df = df[df["stage"].isin(STAGE_ORDER)]

stage_summary = (df.groupby("stage")["pt"]
                   .agg(n="size", median="median", mean="mean",
                        q25=lambda s: s.quantile(.25),
                        q75=lambda s: s.quantile(.75),
                        q05=lambda s: s.quantile(.05),
                        q95=lambda s: s.quantile(.95))
                   .reindex(STAGE_ORDER))
stage_summary.insert(0, "n_dropped_nan", na_by_stage.values)
stage_summary.to_csv(os.path.join(TAB, "stage_summary.csv"))

# Single panel, at the same physical size the panel occupied in fig 31 so the
# violin geometry and font sizes are unchanged.
fig = plt.figure(figsize=(5.4, 4.4))
ax = fig.add_subplot(111)
draw_pseudotime_violin(ax, df, stage_summary, STAGE_ORDER, STAGE_COLORS,
                       STAGE_LABEL)

CAPTION = (
    f"V3 malignant subset (C0+C6/C7), {n_total:,} cells; monocle3 WT-rooted pseudotime. "
    f"{int((~keep).sum())} cells dropped (graph nodes not reached from the WT root — "
    f"{int(na_by_stage['Relapse'])} of them in Relapse). "
    "This panel pools cells, so n is cell count, not mouse count: Treat = 80 cells "
    "from 4 mice. With 2-4 mice per stage the ordering is descriptive, not a tested "
    "effect; the per-mouse view is in fig 31 panel B."
)
fig.text(0.01, -0.03, textwrap.fill(CAPTION, 96), fontsize=6.2, color="#555555",
         va="top", ha="left")

save_fig(fig, NAME)

meta = json.load(open(os.path.join(TAB, "meta.json"), encoding="utf-8"))
meta["standalone_panel_a"] = {
    "script": "newAnno/stage06_malignant_subcluster/scripts/"
              "figure_pseudotime_violin_stage_only_panelA_v3.py",
    "figure": NAME, "figsize": [5.4, 4.4],
    "env": {"python": platform.python_version(), "pandas": pd.__version__,
            "numpy": np.__version__, "scanpy": sc.__version__},
}
with open(os.path.join(TAB, "meta.json"), "w", encoding="utf-8") as fh:
    json.dump(meta, fh, indent=1, ensure_ascii=False)

print(f"\nSTAGE SUMMARY\n{stage_summary.to_string()}")
print(f"\nDONE -> {FIG}\\{NAME}.png")
