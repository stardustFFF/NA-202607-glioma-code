# -*- coding: utf-8 -*-
"""
figure_a_senhigh_vs_senlow_volcano.py  (2026-10-18, v1)
=========================================================================
smzy_202404 面板 a 火山图复现。

数据来源（研究者确认）：参考图标题 "SenHigh vs SenLow" 就是组织 bulk 数据根目录
WT_High_vs_WT_Low 分析换名后的版本，故直接复用该 DESeq2 差异表，不重跑 DE。

  x = log2FoldChange (SenHigh / SenLow)
  y = -log10(pvalue)
  阈值：|log2FC| > 2 且 pvalue < 0.05，仅 protein_coding
  复现目标：Down = 71、Up = 344（与参考图完全一致）

分组即 WT_Low（Control_T02…，7 例）vs WT_High（Treat_T04…，12 例），
High/Low 由 CIN70-average 打分中位数切分，见 SampleGroup.txt 的 WT_High/WT_Low 行。

配色取自参考图像素取样：#E41A1C 上调 / #377EB8 下调 / #B3B3B3 NS，alpha 0.65。

输出: figures/smzy_202404/a_senhigh_vs_senlow_volcano_v1.png  (buffer @300dpi)
      figures/smzy_202404/a_senhigh_vs_senlow_volcano_v1.pdf  (矢量，字体已嵌入)
      results/tables/smzy_202404/a_senhigh_vs_senlow_volcano_counts.csv
输入: D:/ALL Data/SMZY/202404TIssue-Seq/6.Differential/DiffGenes/
      WT_High_vs_WT_Low.diffGenes.xlsx  (直接引用原位，不复制 18 MB)
"""
import sys
sys.stdout.reconfigure(encoding="utf-8")
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

ROOT = Path(r"D:\wisp-sci\ScMice\newAnno")
FIG = ROOT / "figures" / "smzy_202404"
TBL = ROOT / "results" / "tables" / "smzy_202404"
FIG.mkdir(parents=True, exist_ok=True)
TBL.mkdir(parents=True, exist_ok=True)

DE = Path(r"D:\ALL Data\SMZY\202404TIssue-Seq\6.Differential\DiffGenes"
          r"\WT_High_vs_WT_Low.diffGenes.xlsx")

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
except Exception as e:  # 与同项目其它面板脚本保持同一降级策略
    print("figure-style kernel unavailable:", e, flush=True)
    plt.rcParams.update({"font.size": 8, "axes.titlesize": 9,
                         "axes.labelsize": 8, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "figure.dpi": 100})

plt.rcParams["font.family"] = "Arial"
plt.rcParams["font.sans-serif"] = ["Arial"]
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42

UP_C = "#E41A1C"
DOWN_C = "#377EB8"
NS_C = "#B3B3B3"
ALPHA = 0.65
FC_CUT = 2.0
P_CUT = 0.05
LOG10_P_CUT = -np.log10(P_CUT)          # 1.301

# ---------------------------------------------------------------- 读数据
df = pd.read_excel(DE)
d = df[df["gene_biotype"] == "protein_coding"].copy()
d = d[d["pvalue"].notna() & d["log2FoldChange"].notna()].copy()
d["nlp"] = -np.log10(d["pvalue"])
print(f"protein_coding rows: {len(d)} (unique symbols {d.gene_name.nunique()})", flush=True)

sig_up = (d.log2FoldChange > FC_CUT) & (d.pvalue < P_CUT)
sig_dn = (d.log2FoldChange < -FC_CUT) & (d.pvalue < P_CUT)
n_up, n_dn = int(sig_up.sum()), int(sig_dn.sum())
n_ns = len(d) - n_up - n_dn
print(f"Down {n_dn} / NS {n_ns} / Up {n_up}  (target: 71 / - / 344)", flush=True)
assert (n_dn, n_up) == (71, 344), f"计数与参考图不符: down={n_dn} up={n_up}"

# ---------------------------------------------------------------- 标注基因
# 参考图中标注的 5 上 / 5 下基因；偏移量按参考图相对位置设置（单位: points）
DOWN_LABELS = [("FEV", (-4, 10), "left"), ("FRAS1", (-6, -14), "right"),
               ("NOS2", (4, -12), "left"), ("LMO1", (-4, 10), "right"),
               ("FAM184B", (2, 11), "center")]
UP_LABELS = [("SLITRK5", (-4, 10), "right"), ("PRDM8", (2, 11), "center"),
             ("GPR143", (3, 10), "left"), ("GABRG1", (4, 9), "left"),
             ("WIF1", (-4, 8), "right")]

lab_rows = []
for name, off, ha in DOWN_LABELS + UP_LABELS:
    hit = d[d.gene_name == name].sort_values("pvalue")
    if hit.empty:
        print(f"WARN: label gene not found: {name}", flush=True)
        continue
    r = hit.iloc[0]
    lab_rows.append((float(r.log2FoldChange), float(r.nlp), name, off, ha,
                     bool(r.log2FoldChange > 0)))
print("labels placed:", len(lab_rows), flush=True)

# ---------------------------------------------------------------- 绘图
fig, ax = plt.subplots(figsize=(95 / 25.4, 65.5 / 25.4))

ns = d[~sig_up & ~sig_dn]
ax.scatter(ns.log2FoldChange, ns.nlp, s=7, c=NS_C, alpha=ALPHA,
           edgecolors="none", zorder=1, rasterized=True)
dn = d[sig_dn]
ax.scatter(dn.log2FoldChange, dn.nlp, s=13, c=DOWN_C, alpha=ALPHA,
           edgecolors="none", zorder=2, rasterized=True)
up = d[sig_up]
ax.scatter(up.log2FoldChange, up.nlp, s=13, c=UP_C, alpha=ALPHA,
           edgecolors="none", zorder=2, rasterized=True)

# 阈值参考线（虚线）
for x in (-FC_CUT, FC_CUT):
    ax.axvline(x, color="#888888", ls="--", lw=0.7, zorder=3)
ax.axhline(LOG10_P_CUT, color="#888888", ls="--", lw=0.7, zorder=3)

ax.set_xlim(-5.9, 6.7)
ax.set_ylim(-0.55, 10.6)
ax.set_xticks([-3, 0, 3, 6])
ax.set_yticks([0.0, 2.5, 5.0, 7.5, 10.0])
ax.set_yticklabels(["0.0", "2.5", "5.0", "7.5", "10.0"])
ax.set_xlabel("log2FoldChange (SenHigh / SenLow)", fontsize=8)
ax.set_ylabel("-log10(p-value)", fontsize=8)
ax.tick_params(axis="both", length=3, labelsize=7)

# 顶部两行标题（左对齐），图例紧接着放在其下方（参考图排版）
ax.set_title("SenHigh vs SenLow (Protein Coding Genes)\n"
             f"|log2FC| > 2, p-value < {P_CUT}",
             fontsize=8.5, loc="left", pad=6, linespacing=1.45)

leg = [
    plt.Line2D([], [], marker="o", ls="", ms=3.4, mfc=DOWN_C, mec="none",
               alpha=min(ALPHA + 0.2, 1.0), label="Down (SenLow)"),
    plt.Line2D([], [], marker="o", ls="", ms=3.4, mfc=NS_C, mec="none",
               alpha=min(ALPHA + 0.2, 1.0), label="NS"),
    plt.Line2D([], [], marker="o", ls="", ms=3.4, mfc=UP_C, mec="none",
               alpha=min(ALPHA + 0.2, 1.0), label="Up (SenHigh)"),
]
ax.legend(handles=leg, loc="lower left", bbox_to_anchor=(0.0, 1.005),
          ncol=3, frameon=False, fontsize=7, handletextpad=0.35,
          columnspacing=1.1, borderaxespad=0.0)

ax.text(-3.45, 7.55, f"Down: {n_dn}", color=DOWN_C, fontsize=7.5,
        ha="left", va="center", zorder=5)
ax.text(1.35, 7.55, f"Up: {n_up}", color=UP_C, fontsize=7.5,
        ha="left", va="center", zorder=5)

for x, y, name, off, ha, is_up in lab_rows:
    ax.annotate(name, xy=(x, y), xytext=off, textcoords="offset points",
                fontsize=6.3, color=UP_C if is_up else DOWN_C,
                ha=ha, va="center", zorder=6,
                arrowprops=dict(arrowstyle="-", color="#999999", lw=0.4,
                                shrinkA=0.5, shrinkB=1.5))

try:
    panel_letter(ax, "a", case="lower")
except NameError:
    ax.text(-0.13, 1.20, "a", transform=ax.transAxes, fontsize=11,
            fontweight="bold", ha="left", va="top")

fig.subplots_adjust(left=0.105, right=0.985, top=0.80, bottom=0.115)

# ---------------------------------------------------------------- 渲染校验
fig.canvas.draw()
rend = fig.canvas.get_renderer()
texts = [t for t in fig.findobj(matplotlib.text.Text)
         if t.get_text().strip() and t.get_visible()]
boxes = [(t, t.get_window_extent(rend)) for t in texts]
hits = [(a.get_text(), b.get_text())
        for i, (a, ba) in enumerate(boxes)
        for b, bb in boxes[i + 1:] if ba.overlaps(bb)]
assert not hits, f"文字碰撞: {hits}"
fb = fig.bbox
oob = [t.get_text() for t, bt in boxes
       if bt.x0 < fb.x0 - 1 or bt.x1 > fb.x1 + 1 or bt.y0 < fb.y0 - 1 or bt.y1 > fb.y1 + 1]
assert not oob, f"文字越界: {oob}"
print("collision scan clean", flush=True)

fig.set_dpi(300)
fig.canvas.draw()
png = Image.fromarray(np.asarray(fig.canvas.buffer_rgba())).convert("RGB")
png.save(FIG / "a_senhigh_vs_senlow_volcano_v1.png", dpi=(300, 300))
with plt.rc_context({"savefig.bbox": None}):
    fig.savefig(FIG / "a_senhigh_vs_senlow_volcano_v1.pdf", format="pdf")
plt.close(fig)
print("saved:", FIG / "a_senhigh_vs_senlow_volcano_v1.png", flush=True)

# ---------------------------------------------------------------- 计数表
out = pd.DataFrame({
    "comparison": ["WT_High_vs_WT_Low (displayed as SenHigh vs SenLow)"],
    "gene_filter": ["protein_coding"],
    "fc_threshold": [FC_CUT], "p_threshold": [P_CUT],
    "p_type": ["pvalue (not padj)"],
    "n_down": [n_dn], "n_ns": [n_ns], "n_up": [n_up], "n_total": [len(d)],
    "n_down_padj005": [int(((d.log2FoldChange < -FC_CUT) & (d.padj < P_CUT)).sum())],
    "n_up_padj005": [int(((d.log2FoldChange > FC_CUT) & (d.padj < P_CUT)).sum())],
    "source_de_table": [str(DE)],
})
out.to_csv(TBL / "a_senhigh_vs_senlow_volcano_counts.csv", index=False,
           encoding="utf-8-sig")
print("saved table:", TBL / "a_senhigh_vs_senlow_volcano_counts.csv", flush=True)

print("\nlabelled points:")
for x, y, name, off, ha, is_up in sorted(lab_rows, key=lambda r: r[0]):
    print(f"  {'UP ' if is_up else 'DOWN'} {name:8s} log2FC={x:6.2f} -log10p={y:5.2f}", flush=True)
