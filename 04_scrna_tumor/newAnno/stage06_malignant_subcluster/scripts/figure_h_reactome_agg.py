# -*- coding: utf-8 -*-
"""
figure_h_reactome_agg.py  (2026-08-28, v1)
==========================================
smzy_202404 h 图改造：cluster4 Reactome ORA（426 个显著术语、top20 内 Jaccard 0.88 的
翻译机器高冗余块，但全量 Jaccard 仅 0.10）→ 按 Reactome **顶层父通路**聚合为 22 组，
每组取 p.adjust 最小者为代表。横向条形图：
  x = 代表术语的 -log10(p.adjust)，条色红→紫→蓝（同 59/60 CMAP_REF），
  条右侧灰字 n = 该父通路下折叠的显著术语数（体现 "426 → 22" 的聚合），
  y = 顶层父通路短名（自动换行），灰色虚线 = FDR=0.05 阈值线，
  第 6/7 行之间灰色分隔线 = 强度断崖（top-6 -log10FDR>60，其余 <9）。

聚合层级来源：Reactome 官方 ReactomePathwaysRelation.txt（2026-08-28 下载，
存于 data/raw/smzy_202404/reactome_hierarchy/）；顶层父通路 = 物种根节点的直接子节点
（当前版本共 22 个含显著术语的顶层通路）。4 个术语（R-HSA-69610 / 163200 / 400253 /
1368082，即 p53-Independent DDR、呼吸链、昼夜节律、RORA 激活）不在当前层级（已废弃/
合并），未参与聚合，记录于结果表与 README。

输入: results/tables/smzy_202404/ora_cluster4_reactome_top22_agg.csv
输出: figures/smzy_202404/h_reactome_agg_top22_v1.png（buffer @300dpi, 100 mm 宽）
      figures/smzy_202404/h_reactome_agg_top22_v1.pdf（矢量可编辑,
      savefig.bbox=None 覆盖 figure-style kernel 的 tight bbox）
"""
import sys
sys.stdout.reconfigure(encoding="utf-8")
import textwrap
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from PIL import Image

ROOT = Path(r"D:\wisp-sci\ScMice\newAnno")
TBL = ROOT / "results" / "tables" / "smzy_202404"
FIG = ROOT / "figures" / "smzy_202404"
TBL.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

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
    apply_figure_style(sizes=(9, 8, 7))
    print("figure-style kernel applied", flush=True)
except Exception as e:
    print("figure-style kernel unavailable:", e, flush=True)
    plt.rcParams.update({"font.size": 8, "axes.titlesize": 9,
                         "axes.labelsize": 8, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "figure.dpi": 100})

plt.rcParams["font.family"] = "Arial"
plt.rcParams["font.sans-serif"] = ["Arial"]
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42

CMAP_REF = LinearSegmentedColormap.from_list(
    "ref", ["#D73027", "#7A3B8E", "#4575B4"])
GAP_N = 6          # 前 6 组 -log10FDR > 60（翻译机器），其余 < 9
FDR_05 = -np.log10(0.05)

agg = pd.read_csv(TBL / "ora_cluster4_reactome_top22_agg.csv")
agg = agg.sort_values("neglog10_padj", ascending=False).reset_index(drop=True)
n_row = len(agg)
n_mapped = int(agg.n_sig.sum())
print(f"聚合组数: {n_row}, 映射显著术语: {n_mapped}/426", flush=True)


def wrap(s, width=21):
    return "\n".join(textwrap.wrap(s, width)) if len(s) > width else s


def collision_scan(fig):
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    seen = set()
    labels = []
    for t in fig.findobj(matplotlib.text.Text):
        if id(t) in seen:
            continue
        seen.add(id(t))
        if t.get_text().strip() and t.get_visible():
            labels.append((t, t.get_window_extent(rend)))
    hits = [(a, b) for i, (a, ba) in enumerate(labels)
            for b, bb in labels[i + 1:] if ba.overlaps(bb)]
    assert not hits, f"collision scan FAILED: {hits}"
    print("collision scan clean", flush=True)


ys = np.arange(n_row)[::-1]          # 最强在顶部
vals = agg.neglog10_padj.values
ns = agg.n_sig.values.astype(int)
vmax = 80.0

fig, ax = plt.subplots(figsize=(100 / 25.4, 160 / 25.4))
colors = CMAP_REF(vals / vmax)
ax.barh(ys, vals, height=0.62, color=colors, edgecolor="none", alpha=0.92, zorder=3)

# n 注释（聚合折叠的术语数）
for y, v, n in zip(ys, vals, ns):
    ax.text(v + 1.0, y, f"n={n}", va="center", ha="left", fontsize=6,
            color="#555555", zorder=4)

ax.axvline(FDR_05, color="#999999", ls="--", lw=0.7, zorder=1)
ax.axhline(n_row - GAP_N - 0.5, color="#555555", lw=0.8, zorder=2)

ax.set_yticks(ys)
ax.set_yticklabels([wrap(s) for s in agg.parent_name], fontsize=6.2)
ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.55, n_row - 0.45)
ax.set_xlim(0, 88)
ax.set_xticks([0, 20, 40, 60, 80])
ax.set_xticklabels(["0", "20", "40", "60", "80"], fontsize=6.5)
ax.set_xlabel("-log10(p.adjust) of representative term", fontsize=7.5)
ax.tick_params(axis="x", length=3)

fig.text(
    0.02, 0.965,
    f"cluster4 Reactome ORA — {n_mapped}/426 significant terms "
    f"aggregated to {n_row} top-level pathways\n"
    "bar = representative (min FDR) per parent · color = -log10(p.adjust) · "
    "n = collapsed sig terms\n"
    "dashed line = FDR 0.05 · grey line = strength gap (top-6 vs rest) · "
    "4 obsolete IDs unmapped",
    ha="left", va="top", fontsize=6.8, linespacing=1.45, color="#111111")

# 矢量色条（60 个细矩形替代默认图像色条 → PDF 无栅格条）
cb_ax = fig.add_axes([0.900, 0.080, 0.022, 0.760])
n_strip = 60
for i in range(n_strip):
    v = i / (n_strip - 1)
    cb_ax.add_patch(plt.Rectangle((0, v - 0.5 / n_strip), 1, 1 / n_strip,
                                  transform=cb_ax.transAxes,
                                  facecolor=CMAP_REF(v), edgecolor="none"))
cb_ax.set_xlim(0, 1)
cb_ax.set_ylim(0, 1)
cb_ax.set_xticks([])
cb_ax.set_yticks([])
cb_ax.tick_params(length=0)
for tv in [0, 20, 40, 60, 80]:
    yv = tv / vmax
    cb_ax.plot([1.0, 1.03], [yv, yv], transform=cb_ax.get_yaxis_transform(),
               color="#111111", lw=0.6, clip_on=False)
    cb_ax.text(1.05, yv, f"{tv}", transform=cb_ax.get_yaxis_transform(),
               va="center", ha="left", fontsize=6)
cb_ax.set_ylabel("-log10(p.adjust)", fontsize=7, labelpad=2)

plt.subplots_adjust(left=0.30, right=0.88, top=0.84, bottom=0.08)
collision_scan(fig)

# 保存：PNG buffer @300dpi（精确 figsize×300 px，100 mm 宽）+ 矢量 PDF
fig.set_dpi(300)
fig.canvas.draw()
buf = np.asarray(fig.canvas.buffer_rgba())
png = Image.fromarray(buf).convert("RGB")
png.save(FIG / "h_reactome_agg_top22_v1.png", dpi=(300, 300))
with plt.rc_context({"savefig.bbox": None}):
    fig.savefig(FIG / "h_reactome_agg_top22_v1.pdf", format="pdf")
plt.close(fig)
print("saved:", FIG / "h_reactome_agg_top22_v1.png", flush=True)

for i in range(n_row):
    r = agg.iloc[i]
    print(f"  {r.neglog10_padj:6.1f}  n={r.n_sig:3d}  {r.parent_name[:44]}"
          f"  <- {r.rep_name[:52]}", flush=True)
