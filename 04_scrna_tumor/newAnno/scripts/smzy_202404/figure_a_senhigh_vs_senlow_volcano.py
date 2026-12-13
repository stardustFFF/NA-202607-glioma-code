# -*- coding: utf-8 -*-
"""
figure_a_senhigh_vs_senlow_volcano.py  (2026-10-18, v2)
=========================================================================
smzy_202404 面板 a 火山图：复现参考图 "SenHigh vs SenLow (Protein Coding Genes)"。

研究者确认：参考图的 "SenHigh vs SenLow" 就是组织 bulk 数据根目录
WT_High_vs_WT_Low 分析换名后的版本 —— 直接复用该 DESeq2 差异表，不重跑 DE。

  x = log2FoldChange (SenHigh / SenLow)      y = -log10(pvalue)
  阈值 |log2FC| > 2 且 pvalue < 0.05，仅 protein_coding
  复现目标：Down = 71、Up = 344（与参考图一致；用 pvalue 而非 padj）

分组即 SampleGroup.txt 的 WT_Low(7) vs WT_High(12)，High/Low 由 CIN70-average 中位数切分。

参考图（291x201 px）几何已逐像素标定，本脚本按该几何重建：
  axes 区 [left 0.165, right 0.921, bottom 0.134, top 0.823]、xlim(-5.85, 6.68)、
  ylim(-0.55, 10.6)、xticks -3/0/3/6、yticks 0/2.5/5/7.5/10、
  标题两行左对齐、图例居中于 axes 上方、计数标签贴 ±2 阈值线内侧顶部。

配色取自参考图像素取样：#E41A1C 上调 / #377EB8 下调 / #B3B3B3 NS，alpha 0.65。

输出: figures/smzy_202404/a_senhigh_vs_senlow_volcano_v1.png  (@300dpi)
      figures/smzy_202404/a_senhigh_vs_senlow_volcano_v1.pdf  (矢量，字体已嵌入)
      results/tables/smzy_202404/a_senhigh_vs_senlow_volcano_counts.csv
输入: D:/ALL Data/SMZY/202404TIssue-Seq/6.Differential/DiffGenes/
      WT_High_vs_WT_Low.diffGenes.xlsx   (原位引用，不复制 18 MB)
"""
import sys
import shutil
sys.stdout.reconfigure(encoding="utf-8")
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.text as mtext
from PIL import Image

ROOT = Path(r"D:\wisp-sci\ScMice\newAnno")
FIG = ROOT / "figures" / "smzy_202404"
TBL = ROOT / "results" / "tables" / "smzy_202404"
DE = Path(r"D:\ALL Data\SMZY\202404TIssue-Seq\6.Differential\DiffGenes"
          r"\WT_High_vs_WT_Low.diffGenes.xlsx")
STEM = "a_senhigh_vs_senlow_volcano_v1"

# ---------------------------------------------------------------- 样式
exec(compile(open(r"\\?\S:\wisp-science\skills\figure-style\runtime.py",
                  encoding="utf-8").read(), "runtime.py", "exec"))
apply_figure_style(frame="open", font="Arial", sizes=(8, 7, 6.5))
plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42,
                     "axes.linewidth": 0.8, "figure.facecolor": "white",
                     "savefig.facecolor": "white"})

UP_C, DOWN_C, NS_C = "#E41A1C", "#377EB8", "#B3B3B3"
ALPHA = 0.65
FC_CUT, P_CUT = 2.0, 0.05
LOG10_P = -np.log10(P_CUT)                       # 1.301

# ---------------------------------------------------------------- 读表
df = pd.read_excel(DE)
d = df[(df.gene_biotype == "protein_coding")
       & df.pvalue.notna() & df.log2FoldChange.notna()].copy()
d["nlp"] = -np.log10(d.pvalue)

sig_up = (d.log2FoldChange > FC_CUT) & (d.pvalue < P_CUT)
sig_dn = (d.log2FoldChange < -FC_CUT) & (d.pvalue < P_CUT)
n_up, n_dn = int(sig_up.sum()), int(sig_dn.sum())
n_ns = len(d) - n_up - n_dn
print(f"protein_coding rows {len(d)}  ->  Down {n_dn} / NS {n_ns} / Up {n_up}")
assert (n_dn, n_up) == (71, 344), f"计数与参考图不符: down={n_dn} up={n_up}"

# ---------------------------------------------------------------- 标注基因
# (基因, dx, dy[pt], ha, va) —— 相对数据点，按参考图逐个标定
LABELS = [("FEV",      0,  3, "left",   "bottom"),
          ("FRAS1",   -3,  0, "right",  "center"),
          ("NOS2",     4,  2, "center", "bottom"),
          ("LMO1",    -1,  2, "right",  "bottom"),
          ("FAM184B", -4,  2, "center", "bottom"),
          ("SLITRK5", -1,  2, "right",  "bottom"),
          ("PRDM8",    3,  2, "center", "bottom"),
          ("GPR143",   0,  2, "left",   "bottom"),
          ("GABRG1",   8,  2, "left",   "bottom"),
          ("WIF1",     2, -3, "center", "top")]
lab = []
for name, dx, dy, ha, va in LABELS:
    hit = d[d.gene_name == name].sort_values("pvalue")
    if hit.empty:
        raise RuntimeError(f"标注基因缺失: {name}")
    r = hit.iloc[0]
    lab.append((float(r.log2FoldChange), float(r.nlp), name, dx, dy, ha, va,
                bool(r.log2FoldChange > 0)))
print("labels:", ", ".join(f"{n}({x:.2f},{y:.2f})" for x, y, n, *_ in
                           sorted(lab, key=lambda t: t[0])))

# ---------------------------------------------------------------- 画布
fig, ax = plt.subplots(figsize=(110 / 25.4, 76 / 25.4))
fig.subplots_adjust(left=0.165, right=0.921, bottom=0.134, top=0.823)

ns = d[~sig_up & ~sig_dn]
ax.scatter(ns.log2FoldChange, ns.nlp, s=4.2, c=NS_C, alpha=ALPHA,
           edgecolors="none", linewidths=0, zorder=1, rasterized=True)
ax.scatter(d[sig_dn].log2FoldChange, d[sig_dn].nlp, s=6.5, c=DOWN_C, alpha=ALPHA,
           edgecolors="none", linewidths=0, zorder=2, rasterized=True)
ax.scatter(d[sig_up].log2FoldChange, d[sig_up].nlp, s=6.5, c=UP_C, alpha=ALPHA,
           edgecolors="none", linewidths=0, zorder=2, rasterized=True)

for x in (-FC_CUT, FC_CUT):
    ax.axvline(x, color="#8C8C8C", ls=(0, (4, 3)), lw=0.7, zorder=3)
ax.axhline(LOG10_P, color="#8C8C8C", ls=(0, (4, 3)), lw=0.7, zorder=3)

ax.set_xlim(-5.85, 6.68)
ax.set_ylim(-0.55, 10.6)
ax.set_xticks([-3, 0, 3, 6])
ax.set_yticks([0, 2.5, 5, 7.5, 10])
ax.set_yticklabels(["0.0", "2.5", "5.0", "7.5", "10.0"])
ax.set_xlabel("log2FoldChange (SenHigh / SenLow)", fontsize=8, labelpad=2.5)
ax.set_ylabel("-log10(p-value)", fontsize=8, labelpad=2.5)
ax.tick_params(axis="both", which="both", length=2.8, width=0.8, pad=2,
               labelsize=6.5)
set_frame(ax, "open")

# 标题两行（左对齐到 axes 左缘）+ 图例（居中于 axes 上方）
ax.text(0.0, 1.174, "SenHigh vs SenLow (Protein Coding Genes)",
        transform=ax.transAxes, ha="left", va="center", fontsize=8)
ax.text(0.0, 1.101, "|log2FC| > 2, p-value < 0.05",
        transform=ax.transAxes, ha="left", va="center", fontsize=7, color="black")

legend_handles = [
    plt.Line2D([], [], marker="o", ls="", ms=3.2, mfc=DOWN_C, mec="none",
               label="Down (SenLow)"),
    plt.Line2D([], [], marker="o", ls="", ms=3.2, mfc=NS_C, mec="none",
               label="NS"),
    plt.Line2D([], [], marker="o", ls="", ms=3.2, mfc=UP_C, mec="none",
               label="Up (SenHigh)"),
]
ax.legend(handles=legend_handles, loc="center", bbox_to_anchor=(0.5, 1.036),
          bbox_transform=ax.transAxes, ncol=3, frameon=False, fontsize=7,
          handletextpad=0.35, columnspacing=1.6, borderaxespad=0.0,
          handlelength=0.9)

# 计数标签：贴 ±2 阈值线内侧、绘图区顶部（参考图位置）
ax.text(-2.45, 9.76, f"Down: {n_dn}", color=DOWN_C, fontsize=7,
        ha="right", va="center", zorder=6)
ax.text(2.24, 9.76, f"Up: {n_up}", color=UP_C, fontsize=7,
        ha="left", va="center", zorder=6)

# 基因标签：直标，无引线
for x, y, name, dx, dy, ha, va, is_up in lab:
    ax.annotate(name, xy=(x, y), xytext=(dx, dy), textcoords="offset points",
                fontsize=7, color=UP_C if is_up else DOWN_C,
                ha=ha, va=va, zorder=7, annotation_clip=False)

panel_letter(ax, "a", dx=-0.173, dy=1.184, case="lower", fontsize=10)

# ---------------------------------------------------------------- QA 1: 碰撞扫描
fig.canvas.draw()
rend = fig.canvas.get_renderer()
labels = [(t, t.get_window_extent(rend)) for t in fig.findobj(mtext.Text)
          if t.get_text().strip() and t.get_visible()]
frames = [(s, s.get_window_extent(rend)) for axx in fig.axes
          for s in axx.spines.values() if s.get_visible()]
own = {axx: set(axx.get_xticklabels(which="both")
                + axx.get_yticklabels(which="both")) for axx in fig.axes}
hits = [(a.get_text(), b.get_text()) for i, (a, ba) in enumerate(labels)
        for b, bb in labels[i + 1:] if ba.overlaps(bb)]
hits += [(t.get_text(), "spine") for t, bt in labels for s, bs in frames
         if bt.overlaps(bs) and t not in own[s.axes]]
oob = [t.get_text() for t, bt in labels
       if bt.x0 < fig.bbox.x0 - 1 or bt.x1 > fig.bbox.x1 + 1
       or bt.y0 < fig.bbox.y0 - 1 or bt.y1 > fig.bbox.y1 + 1]
print(f"collision: {hits}   out-of-bounds: {oob}")
assert not hits and not oob, "排版未通过碰撞/越界检查"

# ---------------------------------------------------------------- QA 2: 保存 + 裁剪
FIG.mkdir(parents=True, exist_ok=True)
TBL.mkdir(parents=True, exist_ok=True)
fig.set_dpi(300)
fig.canvas.draw()
png = Image.fromarray(np.asarray(fig.canvas.buffer_rgba())).convert("RGB")
png.save(FIG / f"{STEM}.png", dpi=(300, 300))
with plt.rc_context({"savefig.bbox": None}):
    fig.savefig(FIG / f"{STEM}.pdf", format="pdf")
crops = save_panel_crops(str(FIG / f"{STEM}.png"), panel_crops(fig, dpi=300))
print("saved:", FIG / f"{STEM}.png", png.size)
for c in crops:
    print("  crop:", c)
plt.close(fig)

# ---------------------------------------------------------------- 计数表
pd.DataFrame({
    "comparison": ["WT_High_vs_WT_Low (displayed as SenHigh vs SenLow)"],
    "gene_filter": ["protein_coding"],
    "fc_threshold": [FC_CUT], "p_threshold": [P_CUT], "p_type": ["pvalue"],
    "n_down": [n_dn], "n_ns": [n_ns], "n_up": [n_up], "n_total": [len(d)],
    "n_down_padj005": [int(((d.log2FoldChange < -FC_CUT) & (d.padj < P_CUT)).sum())],
    "n_up_padj005": [int(((d.log2FoldChange > FC_CUT) & (d.padj < P_CUT)).sum())],
    "source_de_table": [str(DE)],
}).to_csv(TBL / f"{STEM}_counts.csv", index=False, encoding="utf-8-sig")
print("saved table:", TBL / f"{STEM}_counts.csv")

# 脚本随图落盘，便于复现
dst = ROOT / "scripts" / "smzy_202404"
dst.mkdir(parents=True, exist_ok=True)
shutil.copy2(__file__, dst / Path(__file__).name)
print("script copied to:", dst / Path(__file__).name)
