# -*- coding: utf-8 -*-
"""
figure_57_neural_dev_heatmap_single.py  (2026-08-28)
=====================================================
52b 的单面板热图重做版（仅热图一图）。

相对 52b 的改动：
  1. 单面板大图（不再与 52a/52c 共享系列布局），自适应行高。
  2. SC（列）标签字体颜色表示复发阶段：绿=低(<20%) / 紫=中(20-60%) / 红=高(>=60%)，
     并在顶部加同色阶段色带；图例说明。
  3. p 值标注更明显：显著 cell（padj<0.05）画白色粗边框 + 中央白色粗体星号，
     不再依赖单元格内的细 '*'.
  4. 不标注 NES 具体数值（颜色 + colorbar 已表达幅度，图面更干净）。

输入: results/tables/gsea_independent_v2/gsea_independent_v2_all_results.csv
      results/tables/neural_dev_independent_v1_curated_terms.csv
      results/tables/cluster_stage_v4_independent_v1.csv
输出: figures/57_neural_dev_heatmap_single_v1.png
      + stage06_malignant_subcluster/outputs/figures/enrichment/ png+pdf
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
_GO_SUFFIX = re.compile(r"\s*\(GO:\d+\)$")

ROOT = Path(r"D:\wisp-sci\ScMice\newAnno")
TBL = ROOT / "results" / "tables"
FIG = ROOT / "figures"
STAGE = ROOT / "stage06_malignant_subcluster" / "outputs" / "figures" / "enrichment"
FIG.mkdir(exist_ok=True)
STAGE.mkdir(parents=True, exist_ok=True)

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

CMAP = "RdBu_r"   # 与 52b 一致
STAGE_COLORS = {0: "#1B7837", 1: "#984EA3", 2: "#D73027"}  # 低 / 中 / 高复发
STAGE_NAMES = {0: "low (<20%)", 1: "mid (20-60%)", 2: "high (>=60%)"}
POS = "#2166AC"
NEG = "#B2182B"

df = pd.read_csv(TBL / "gsea_independent_v2" / "gsea_independent_v2_all_results.csv")
cur = pd.read_csv(TBL / "neural_dev_independent_v1_curated_terms.csv")
cur_map = {(r.db, r.pathway): r.group for _, r in cur.iterrows()}
df["group"] = [cur_map.get((d, p)) for d, p in zip(df.db, df.pathway)]
dev = df[df.group == "development"].copy()
dev["sig"] = (dev.padj < 0.05) & dev.padj.notna()
sig_any = dev.groupby(["db", "pathway"])["sig"].any()

cs = pd.read_csv(TBL / "cluster_stage_v4_independent_v1.csv")
cs["frac"] = cs["relapse_frac"]
order = cs.sort_values("frac")["cluster"].tolist()
frac = dict(zip(cs.cluster, cs.frac))
OUTFLOW = ["SC8", "SC15", "SC3", "SC14", "SC10", "SC11", "SC7", "SC13"]


def stage_of(sc):
    f = frac[sc]
    return 0 if f < 0.2 else (1 if f < 0.6 else 2)


def collision_scan(fig):
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    labels = [(t, t.get_window_extent(rend)) for t in fig.findobj(matplotlib.text.Text)
              if t.get_text().strip() and t.get_visible()]
    frames = [(s, s.get_window_extent(rend)) for ax in fig.axes
              for s in ax.spines.values() if s.get_visible()]
    own_ticks = {ax: set(ax.get_xticklabels(which="both") + ax.get_yticklabels(which="both"))
                 for ax in fig.axes}
    hits = [(a, b) for i, (a, ba) in enumerate(labels)
            for b, bb in labels[i + 1:] if ba.overlaps(bb)]
    hits += [(t, s) for t, bt in labels for s, bs in frames
             if bt.overlaps(bs) and t not in own_ticks[s.axes]]
    assert not hits, f"collision scan FAILED: {hits}"
    print("collision scan clean", flush=True)


# ── 数据（与 52b 相同的 79 行 sig_any × 16 SC）─────────────────────────────
piv = dev.pivot_table(index=["db", "pathway"], columns="cluster", values="NES")
piv_sig = dev.pivot_table(index=["db", "pathway"], columns="cluster", values="sig").fillna(False)
rows = piv.loc[sig_any[sig_any].index].copy()
rows_sig = piv_sig.loc[sig_any[sig_any].index].copy()
rows["_sc8"] = rows["SC8"].fillna(-9)
rows["_mx"] = rows.abs().max(axis=1)
rows = rows.sort_values(["_sc8", "_mx"], ascending=[False, False]).drop(columns=["_sc8", "_mx"])
rows_sig = rows_sig.loc[rows.index]
mat = rows[order].values
sigmat = rows_sig[order].values
vmax = float(np.nanmax(np.abs(mat)))
print("57 rows:", len(rows), "vmax:", round(vmax, 2), flush=True)

n_r, n_c = mat.shape
lab_fs = 6 if n_r <= 40 else 5.2
fig_h = max(7.2, 1.6 + n_r * 0.16)
fig, ax = plt.subplots(figsize=(9.8, fig_h))
im = ax.imshow(mat, cmap=CMAP, vmin=-vmax, vmax=vmax, aspect="auto")

# 单元格：只着色不写数值；显著 cell = 白色粗边框 + 白色粗体星号
for i in range(n_r):
    for j in range(n_c):
        if sigmat[i, j]:
            rect = plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False,
                                 edgecolor="white", lw=1.6, zorder=5)
            ax.add_patch(rect)
            ax.text(j, i, "*", ha="center", va="center", fontsize=lab_fs + 3,
                    fontweight="bold", color="white", zorder=6)

# 列标签：SC 字体颜色 = 复发阶段
ax.set_xticks(range(n_c))
xtl = ax.set_xticklabels([f"{s}\n{frac[s]*100:.0f}%" for s in order], fontsize=6.5)
for lbl, s in zip(xtl, order):
    lbl.set_color(STAGE_COLORS[stage_of(s)])
    if s in OUTFLOW:
        lbl.set_fontweight("bold")
ax.tick_params(axis="x", length=0)

# SC 字体颜色 = 复发阶段（用户要求；色带不加，避免与标题争空间）
ax.set_ylim(n_r - 0.5, -0.5)

ax.set_yticks(range(n_r))
ax.set_yticklabels([f"[{db}] {_GO_SUFFIX.sub('', p.split(' R-HSA-')[0].strip())}"
                    for db, p in rows.index], fontsize=lab_fs)
ax.tick_params(axis="y", length=0)

dev_total = dev[["db", "pathway"]].drop_duplicates().shape[0]
ax.set_title(f"Development-group neural-dev pathways ({n_r} of {dev_total} curated terms, FDR<0.05 in ≥1 SC) — "
             "white box + * = FDR<0.05 in that SC",
             fontsize=8, loc="left")

cax = fig.add_axes([0.92, 0.10, 0.015, 0.24])
cb = fig.colorbar(im, cax=cax)
cb.set_label("GSEA NES", fontsize=7)
cb.ax.tick_params(labelsize=6)

# 图例：阶段颜色 + 显著性（放图下方，不占轴空间）
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
leg_handles = [Patch(facecolor=STAGE_COLORS[k], label=f"SC stage: {v}")
               for k, v in STAGE_NAMES.items()]
leg_handles += [Line2D([0], [0], marker="*", color="w", markerfacecolor="w",
                       markersize=11, label="FDR<0.05 (white box + *)")]
fig.legend(handles=leg_handles, loc="lower center", ncol=4, frameon=False,
           fontsize=6.5)

fig.suptitle("Neural-development NES across subclusters (independent fgsea v2 · normal-score ranked MWU z · "
             "nperm 10000 · seed 2026) — columns sorted by relapse fraction; "
             "SC label color = relapse stage; bold = SC8 outflow lineage",
             fontsize=8.5, y=0.995)
plt.subplots_adjust(left=0.20, right=0.90, top=0.955, bottom=0.075)
collision_scan(fig)

fig.savefig(FIG / "57_neural_dev_heatmap_single_v1.png", dpi=300,
            bbox_inches="tight", facecolor="white")
fig.savefig(STAGE / "57_neural_dev_heatmap_single_v1.png", dpi=300,
            bbox_inches="tight", facecolor="white")
fig.savefig(STAGE / "57_neural_dev_heatmap_single_v1.pdf",
            bbox_inches="tight", facecolor="white")
collision_scan(fig)
print("57 saved", flush=True)
