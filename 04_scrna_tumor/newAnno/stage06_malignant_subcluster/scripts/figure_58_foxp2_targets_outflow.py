# -*- coding: utf-8 -*-
"""
figure_58_foxp2_targets_outflow.py  (2026-08-28)
================================================
FOXP2 靶基因集 GSEA 展示图（独立管线，fgsea v2 引擎 + van der Waerden 得分）。

行 = 8 个 FOXP2 靶基因集（ChEA NEURO2A-MOUSE ChIP 直接；human 集经 MGI
     HomoloGene HOM_MouseHumanSequence.rpt 映射为 mouse 同源符号；TRRUST 7 基因
     集因与全基因组交集 < minSize=5 被 fgsea 过滤，未显示）
列 = SC8 outflow lineage 8 SC（PAGA 顺序 SC8→SC15→SC3→SC14→SC10→SC11→SC7→SC13）
值 = fgsea NES（RdBu_r：正红负蓝，与 52b/56/57 一致）
显著性 = 白框 + *（FDR<0.05，与 57 风格一致）
SC 标签字体颜色 = 复发阶段（绿<20% / 紫20-60% / 红>=60%，同 57）

输入: results/tables/gsea_independent_v2/foxp2_targets/foxp2_targets_all_results.csv
      results/tables/cluster_stage_v4_independent_v1.csv
输出: figures/58_foxp2_targets_outflow_v1.png + stage06 png/pdf
"""
import sys
sys.stdout.reconfigure(encoding="utf-8")
import re
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(r"D:\wisp-sci\ScMice\newAnno")
TBL = ROOT / "results" / "tables"
FIG = ROOT / "figures"
STAGE = ROOT / "stage06_malignant_subcluster" / "outputs" / "figures" / "enrichment"
FIG.mkdir(exist_ok=True)
STAGE.mkdir(parents=True, exist_ok=True)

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
    apply_figure_style(sizes=(8, 7, 6))
    print("figure-style kernel applied", flush=True)
except Exception as e:
    print("figure-style kernel unavailable:", e, flush=True)
    plt.rcParams.update({"font.size": 7, "axes.titlesize": 8,
                         "axes.labelsize": 7, "xtick.labelsize": 6,
                         "ytick.labelsize": 6, "figure.dpi": 100})

CMAP = "RdBu_r"
STAGE_COLORS = {0: "#1B7837", 1: "#984EA3", 2: "#D73027"}
STAGE_NAMES = {0: "low (<20%)", 1: "mid (20-60%)", 2: "high (>=60%)"}

# 行标签美化：显示原始来源规模
ROW_LABELS = {
    "FOXP2_ChIP_NEURO2A_MOUSE_ChEA2016": "ChIP NEURO2A-MOUSE (ChEA2016, 1164)",
    "FOXP2_ChIP_ENCODE_HUMAN":           "ChIP ENCODE (178)",
    "FOXP2_ChIP_PFSK1_HUMAN":            "ChIP PFSK-1 (ENCODE, 163)",
    "FOXP2_ChIP_SKNMC_HUMAN":            "ChIP SK-N-MC (ENCODE, 423)",
    "FOXP2_ChIP_PFSK1_SKNMC_HUMAN":      "ChIP PFSK-1+SK-N-MC (ChEA2016, 863)",
    "FOXP2_OE_SHSY5Y_UP_HUMAN":          "OE SHSY5Y UP (360)",
    "FOXP2_OE_SHSY5Y_DOWN_HUMAN":        "OE SHSY5Y DOWN (240)",
    "FOXP2_Oswald80_HUMAN":              "Oswald-80 neuronal (80)",
}

res = pd.read_csv(TBL / "gsea_independent_v2" / "foxp2_targets" / "foxp2_targets_all_results.csv")
cs = pd.read_csv(TBL / "cluster_stage_v4_independent_v1.csv")
frac = dict(zip(cs.cluster, cs.relapse_frac))

OUTFLOW_ORDER = ["SC8", "SC15", "SC3", "SC14", "SC10", "SC11", "SC7", "SC13"]


def stage_of(sc):
    f = frac[sc]
    return 0 if f < 0.2 else (1 if f < 0.6 else 2)


piv = res.pivot_table(index="pathway", columns="cluster", values="NES")
psig = res.pivot_table(index="pathway", columns="cluster", values="padj")
rows = [p for p in piv.index if p in ROW_LABELS]
# 行排序：SC8（outflow 根）NES 降序，其次按最大 |NES|
piv["_sc8"] = piv["SC8"].fillna(-9)
piv["_mx"] = piv.abs().max(axis=1)
piv = piv.sort_values(["_sc8", "_mx"], ascending=[False, False]).drop(columns=["_sc8", "_mx"])
rows = [p for p in piv.index if p in ROW_LABELS]
mat = piv.loc[rows, OUTFLOW_ORDER].values
sigmat = (psig.loc[rows, OUTFLOW_ORDER] < 0.05).values
vmax = float(np.nanmax(np.abs(mat)))
print("58 rows:", len(rows), "vmax:", round(vmax, 2), flush=True)

n_r, n_c = mat.shape
fig, ax = plt.subplots(figsize=(8.6, 3.4))
im = ax.imshow(mat, cmap=CMAP, vmin=-vmax, vmax=vmax, aspect="auto")

for i in range(n_r):
    for j in range(n_c):
        v = mat[i, j]
        if np.isnan(v):
            continue
        star = "*" if sigmat[i, j] else ""
        txt = ax.text(j, i, f"{v:+.1f}{star}", ha="center", va="center", fontsize=7,
                      fontweight="bold" if sigmat[i, j] else "normal",
                      color="white" if abs(v) > 0.72 * vmax else "black")
        if sigmat[i, j]:
            ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False,
                                       edgecolor="white", lw=1.2, zorder=5))

ax.set_xticks(range(n_c))
xtl = ax.set_xticklabels([f"{s}\n{frac[s]*100:.0f}%" for s in OUTFLOW_ORDER], fontsize=6.5)
for lbl, s in zip(xtl, OUTFLOW_ORDER):
    lbl.set_color(STAGE_COLORS[stage_of(s)])
    lbl.set_fontweight("bold")
ax.tick_params(axis="x", length=0)

ax.set_yticks(range(n_r))
ax.set_yticklabels([ROW_LABELS[p] for p in rows], fontsize=6.5)
ax.tick_params(axis="y", length=0)
ax.set_ylim(n_r - 0.5, -0.5)

ax.set_title("FOXP2 target-gene programs along the SC8 outflow — "
             "white box + * = FDR<0.05",
             fontsize=8, loc="left")

cax = fig.add_axes([0.92, 0.12, 0.015, 0.30])
cb = fig.colorbar(im, cax=cax)
cb.set_label("GSEA NES", fontsize=7)
cb.ax.tick_params(labelsize=6)

from matplotlib.patches import Patch
leg_handles = [Patch(facecolor=STAGE_COLORS[k], label=f"SC stage: {v}")
               for k, v in STAGE_NAMES.items()]
fig.legend(handles=leg_handles, loc="lower center", ncol=3, frameon=False, fontsize=6.5)

fig.suptitle("Active in the quiescent root (SC8) -> suppressed through relapse transition (SC15/SC3/SC0) -> "
             "reactivated at relapse terminals (SC13/SC14)",
             fontsize=8.5, y=0.995)
plt.subplots_adjust(left=0.27, right=0.90, top=0.88, bottom=0.20)

fig.savefig(FIG / "58_foxp2_targets_outflow_v1.png", dpi=300,
            bbox_inches="tight", facecolor="white")
fig.savefig(STAGE / "58_foxp2_targets_outflow_v1.png", dpi=300,
            bbox_inches="tight", facecolor="white")
fig.savefig(STAGE / "58_foxp2_targets_outflow_v1.pdf",
            bbox_inches="tight", facecolor="white")
print("58 saved", flush=True)
