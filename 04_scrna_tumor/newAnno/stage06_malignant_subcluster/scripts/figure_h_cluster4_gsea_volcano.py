# -*- coding: utf-8 -*-
"""
figure_h_cluster4_gsea_volcano.py  (2026-08-28, v2 — 替代 v1 聚合 barplot)
=========================================================================
smzy_202404 h 图改造 v2（用户要求："cluster4 换成 nes 为横轴的 volcano；其余两个先不变"）：
cluster4 Reactome **GSEA** 火山图。数据来自源项目自身的 clusterProfiler GSEA 输出
（cluster_4_GSEA_Reactome.csv，与 ORA 输入同一 output 目录的 GSEA 结果）：

  x = NES, y = -log10(p.adjust)
  413 条 Reactome 通路全部 FDR<0.05（383 条 NES<0 在 cluster4 下调 / 30 条上调）
  蓝 = 下调、红 = 上调；顶部翻译机器块用组注释+2 个个体标签（adjustText 自动防重叠）。

方向语义（已核实）：GSEA 排名文件 cluster_4_GSEA_ranked_gene_entrez.csv 的 rank_score
与该 res0.6 的 All2510.6Marker.csv 中 cluster4 avg_log2FC 完全一致（RPL3 -0.605636 等），
故 NES<0 = 该通路基因在 cluster4 中下调。这修正了 ORA（cluster 4reactome.csv）的
表面"翻译富集"：ORA 的富集来自混合上下调 DEG 列表、无方向；GSEA 显示翻译机器在
cluster4 中真实方向为下调（顶部 NES -6.0 块），上调侧为 Netrin-1/MET/ECM 等小通路。

输出: figures/smzy_202404/h_cluster4_gsea_volcano_v1.png（buffer @300dpi, 110×140 mm）
      figures/smzy_202404/h_cluster4_gsea_volcano_v1.pdf（矢量可编辑, 0 栅格,
      savefig.bbox=None 覆盖 figure-style kernel 的 tight bbox）
输入: data/raw/smzy_202404/gsea/cluster_4_GSEA_Reactome.csv（源项目 GSEA 结果副本）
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
from PIL import Image

ROOT = Path(r"D:\wisp-sci\ScMice\newAnno")
TBL = ROOT / "results" / "tables" / "smzy_202404"
FIG = ROOT / "figures" / "smzy_202404"
RAW = ROOT / "data" / "raw" / "smzy_202404" / "gsea"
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

UP_C = "#D73027"
DOWN_C = "#4575B4"
GREY = "#666666"
FDR_05 = -np.log10(0.05)

g = pd.read_csv(RAW / "cluster_4_GSEA_Reactome.csv")
g["nl"] = -np.log10(g["p.adjust"])
g["up"] = g.NES > 0
n_down = int((g.NES < 0).sum())
n_up = int((g.NES > 0).sum())
n_total = len(g)
n_sig = int((g["p.adjust"] < 0.05).sum())
print(f"pathways: {n_total} (sig {n_sig}, down {n_down} / up {n_up})", flush=True)

# 标注集： (Description 精确匹配, 显示名)
DOWN_LABELS = [
    ("Viral mRNA Translation", "Viral mRNA Translation"),
    ("Translation", "Translation"),
    ("mRNA Splicing - Major Pathway", "mRNA Splicing (Major)"),
    ("mRNA 3'-end processing", "mRNA 3'-end processing"),
    ("Gene expression (Transcription)", "Gene expression (Transcription)"),
    ("Adaptive Immune System", "Adaptive Immune System"),
]
UP_LABELS = [
    ("Netrin-1 signaling", "Netrin-1 signaling"),
    ("PKMTs methylate histone lysines", "PKMTs methylate histone lysines"),
    ("Collagen degradation", "Collagen degradation"),
    ("MET activates PTK2 signaling", "MET activates PTK2 signaling"),
    ("ECM proteoglycans", "ECM proteoglycans"),
    ("Notch-HLH transcription pathway", "Notch-HLH transcription pathway"),
    ("Cardiac conduction", "Cardiac conduction"),
]

label_rows = []
for full, disp in DOWN_LABELS + UP_LABELS:
    hit = g[g["Description"] == full]
    if len(hit) == 0:
        print(f"WARN: label not found: {full}", flush=True)
        continue
    r = hit.iloc[0]
    label_rows.append((r["NES"], r["nl"], disp, bool(r["up"])))
print("label targets:", len(label_rows), flush=True)


def wrap(s, width=22):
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


fig, ax = plt.subplots(figsize=(110 / 25.4, 140 / 25.4))
ax.scatter(g.NES, g.nl, s=24, c=np.where(g.up, UP_C, DOWN_C),
           alpha=0.78, edgecolors="none", zorder=3)

# 参考线（虚线 = FDR 0.05；实线 = NES 0）
ax.axvline(0.0, color="#BBBBBB", lw=0.7, zorder=1)
ax.axhline(FDR_05, color="#999999", ls="--", lw=0.7, zorder=2)

ax.set_xlim(-8.4, 5.8)
ax.set_ylim(-0.3, 10.0)
ax.set_xlabel("NES", fontsize=8)
ax.set_ylabel("-log10(p.adjust)", fontsize=8)
ax.set_xticks([-6, -4, -2, 0, 2, 4])
ax.set_xticklabels(["-6", "-4", "-2", "0", "2", "4"], fontsize=7)
ax.set_yticks([0, 2, 4, 6, 8])
ax.set_yticklabels(["0", "2", "4", "6", "8"], fontsize=7)
ax.tick_params(axis="both", length=3)

# 顶部翻译机器块组注释（固定位置，最后再检查是否被标签覆盖）
note = ax.text(-6.9, 7.85, "translation machinery / NMD block\nn=15 · NES −5.8 … −6.0",
               fontsize=5.8, color=GREY, style="italic", ha="left", va="top",
               zorder=4, clip_on=False)

# 通路标注：全部标签用 adjustText 自动防重叠（箭头线连回点）
from adjustText import adjust_text  # noqa: E402

texts = []
for x, y, disp, _up in label_rows:
    t = ax.text(x, y, wrap(disp), fontsize=5.8, color="#111111",
                ha="center", va="center", zorder=5, clip_on=False,
                bbox=dict(boxstyle="square,pad=0.12", fc="white",
                          ec="none", alpha=0.88))
    texts.append(t)

adjust_text(
    texts, ax=ax,
    arrowprops=dict(arrowstyle="-", color="#AAAAAA", lw=0.5),
    expand=(1.7, 2.0), force_text=(1.3, 1.8), force_points=(0.4, 0.5),
    max_iterations=25,
    only_move={"points": "y", "text": "xy"},
)

fig.text(
    0.02, 0.965,
    "cluster4 GSEA volcano — Reactome (project clusterProfiler, entrez-ranked)\n"
    f"x = NES · y = −log10(FDR) · {n_total} pathways, all FDR<0.05 "
    f"(blue {n_down} depleted / red {n_up} enriched)\n"
    "NES<0 = down in cluster4 (rank_score = avg_log2FC) · labels: selected top pathways",
    ha="left", va="top", fontsize=6.2, linespacing=1.4, color="#111111")

plt.subplots_adjust(left=0.07, right=0.985, top=0.86, bottom=0.065)
collision_scan(fig)

# 保存：PNG buffer @300dpi + 矢量 PDF（无 colorbar/图例 → PDF 零栅格）
fig.set_dpi(300)
fig.canvas.draw()
buf = np.asarray(fig.canvas.buffer_rgba())
png = Image.fromarray(buf).convert("RGB")
png.save(FIG / "h_cluster4_gsea_volcano_v1.png", dpi=(300, 300))
with plt.rc_context({"savefig.bbox": None}):
    fig.savefig(FIG / "h_cluster4_gsea_volcano_v1.pdf", format="pdf")
plt.close(fig)
print("saved:", FIG / "h_cluster4_gsea_volcano_v1.png", flush=True)

print("\nlabelled points:")
for x, y, disp, up in label_rows:
    print(f"  {'UP ' if up else 'DOWN'} NES={x:6.2f} nl={y:5.2f} {disp}", flush=True)
