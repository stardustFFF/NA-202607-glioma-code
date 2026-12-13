# -*- coding: utf-8 -*-
"""
figure_e_reactome_dotplot.py  (2026-08-28, v1 — e 图正式版)
============================================================
smzy_202404 e 图：WT_High_vs_WT_Low 的 Reactome ORA dotplot，**神经为主主题**。
数据来自源项目自身的 clusterProfiler ORA 输出（WT_High_vs_WT_Low.reactomeEnrich.xlsx）：
998 行测试术语、28 条 padj<0.05 显著（第 1 名 = Neuronal System, padj 1e-7, n=55）。

设计（用户选定"神经主主题"，样式同 60 家族）：
  x = GeneRatio（k/572 DEG）、点大小 = Count、颜色 = -log10(p.adjust)
  （蓝→紫→红，红 = 最显著，同 60 家族 CMAP_REF 反转）
  28 条显著术语按 5 个主题分组（组分隔虚线 + 右侧旋转主题标签）：
    Neuronal & synaptic transmission（9 条，置顶、红字红标签 = 主主题）
    GPCR & receptor signaling（5） / ERBB family signaling（6）
    ECM & matrix remodeling（3） / Ion channels & excitability（5）
  神经主题术语文字红色 #D32F2F（同 60 神经标注），其余黑色；
  组内按 padj 升序（最显著在组顶），组序固定。

诚实口径：
  - 这是 ORA（超几何，clusterProfiler 自带），输入为混合上下调 DEG 列表、
    无方向语义（不同于 GSEA）；只讲"富集主题"，不讲上/下调。
  - 神经 = 显著术语中的首位主题（9/28），且 Neuronal System 为全表最显著，
    非全量 998 行中的占比（全量神经术语占比低，如实呈现显著集内的主导性）。
  - 主题归属为 curated 人工判定（脚本内硬编码，映射表同时存表格存档）。

输出: figures/smzy_202404/e_reactome_dotplot_v1.png（buffer @300dpi, 150×200 mm）
      figures/smzy_202404/e_reactome_dotplot_v1.pdf（矢量可编辑, 0 栅格,
      savefig.bbox=None 覆盖 figure-style kernel 的 tight bbox）
      results/tables/smzy_202404/reactome_e_28sig_themes.csv（主题归属存档）
输入: data/raw/smzy_202404/WT_High_vs_WT_Low.reactomeEnrich.xlsx（源项目 ORA 副本）
"""
import sys
sys.stdout.reconfigure(encoding="utf-8")
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image

ROOT = Path(r"D:\wisp-sci\ScMice\newAnno")
TBL = ROOT / "results" / "tables" / "smzy_202404"
FIG = ROOT / "figures" / "smzy_202404"
RAW = ROOT / "data" / "raw" / "smzy_202404"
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

NEURAL_RED = "#D32F2F"
CMAP_REF = LinearSegmentedColormap.from_list(
    "ref", ["#4575B4", "#7A3B8E", "#D73027"])   # 蓝 → 紫 → 红（红 = 最显著）

# ── 主题归属（curated 人工判定，顺序即图上组序，第一组 = 神经主主题）────────
THEMES = [
    ("Neuronal & synaptic transmission",
     ["Neuronal System",
      "Transmission across Chemical Synapses",
      "Neurotransmitter receptors and postsynaptic signal transmission",
      "Protein-protein interactions at synapses",
      "GABA receptor activation",
      "Long-term potentiation",
      "Sensory processing of sound",
      "Sensory processing of sound by inner hair cells of the cochlea",
      "Neurotoxicity of clostridium toxins"]),
    ("GPCR & receptor signaling",
     ["GPCR ligand binding",
      "Class A/1 (Rhodopsin-like receptors)",
      "Amine ligand-binding receptors",
      "Class B/2 (Secretin family receptors)",
      "G alpha (q) signalling events"]),
    ("ERBB family signaling",
     ["ERBB2 Activates PTK6 Signaling",
      "ERBB2 Regulates Cell Motility",
      "Signaling by ERBB4",
      "GRB2 events in ERBB2 signaling",
      "PI3K events in ERBB2 signaling",
      "PI3K events in ERBB4 signaling"]),
    ("ECM & matrix remodeling",
     ["Extracellular matrix organization",
      "ECM proteoglycans",
      "Degradation of the extracellular matrix"]),
    ("Ion channels & excitability",
     ["Cardiac conduction",
      "Stimuli-sensing channels",
      "Muscle contraction",
      "Phase 4 - resting membrane potential",
      "Potassium Channels"]),
]

# 展示名（仅缩短超长术语）
DISP = {
    "Sensory processing of sound by inner hair cells of the cochlea":
        "Sensory processing of sound (inner hair cells)",
    "Neurotransmitter receptors and postsynaptic signal transmission":
        "Neurotransmitter receptors & postsynaptic signaling",
    "Degradation of the extracellular matrix": "Degradation of extracellular matrix",
    "Transmission across Chemical Synapses": "Transmission across chemical synapses",
    "Phase 4 - resting membrane potential": "Phase 4 — resting membrane potential",
}

# 图上主题短标签（旋转 90°，长度控制 bbox 高度，避免相邻组重叠）
THEME_SHORT = {
    "Neuronal & synaptic transmission": "Neuronal & synaptic",
    "GPCR & receptor signaling": "GPCR signaling",
    "ERBB family signaling": "ERBB signaling",
    "ECM & matrix remodeling": "ECM remodeling",
    "Ion channels & excitability": "Ion channels & muscle",
}

# ── 读数据 ─────────────────────────────────────────────────────────────────
e = pd.read_excel(RAW / "WT_High_vs_WT_Low.reactomeEnrich.xlsx")
e["gr"] = e["GeneRatio"].map(lambda s: int(s.split("/")[0]) / int(s.split("/")[1]))
e["nl"] = -np.log10(e["p.adjust"])
sig = e[e["p.adjust"] < 0.05].copy()
print(f"tested {len(e)} terms, sig {len(sig)} (padj<0.05), "
      f"denominators {sorted(set(e['GeneRatio'].str.split('/').str[1].astype(int)))}",
      flush=True)

# 组装 28 行：组序固定，组内 padj 升序，组间插 1 空行（给旋转主题标签让位）
# 注意：matplotlib y 轴向上，row 0 在底部 → 用 reversed(THEMES) 分配行号，
# 使神经主主题（THEMES[0]）落在绘图区顶部。
rows = []
row = 0
for name, terms in reversed(THEMES):
    sub = sig[sig["Description"].isin(terms)].sort_values("p.adjust", ascending=False)
    assert len(sub) == len(terms), f"{name}: found {len(sub)}/{len(terms)}"
    for _, r in sub.iterrows():
        rows.append({"theme": name,
                     "desc": r["Description"],
                     "disp": DISP.get(r["Description"], r["Description"]),
                     "gr": r["gr"], "count": int(r["Count"]),
                     "nl": r["nl"], "padj": r["p.adjust"], "row": row})
        row += 1
    row += 1  # 组间空行
sel = pd.DataFrame(rows)
sel["neural"] = sel["theme"] == THEMES[0][0]
assert len(sel) == 28
sel.to_csv(TBL / "reactome_e_28sig_themes.csv", index=False)
print("theme counts:", sel["theme"].value_counts().to_dict(), flush=True)

# ── 绘图 ───────────────────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(150 / 25.4, 200 / 25.4))
counts = sel["count"].values
scale = 260.0 / max(counts)
xs = sel["gr"].values
ys = sel["row"].values
vmax_log = max(sel["nl"].max(), 1.0)
colors = CMAP_REF(sel["nl"].values / vmax_log)

ax.scatter(xs, ys, s=counts * scale, c=colors, edgecolors="none",
           alpha=0.85, zorder=3)

# y 标签：神经红 / 其余黑
ax.set_yticks(ys)
ytl = ax.set_yticklabels(sel["disp"].tolist(), fontsize=7)
for lbl, neu in zip(ytl, sel["neural"]):
    lbl.set_color(NEURAL_RED if neu else "black")
ax.set_ylim(-0.6, sel["row"].max() + 0.4)

# 组分隔线（块上缘）+ 块内右侧旋转主题标签（神经主题红加粗）
for name in [t for t, _ in THEMES]:
    rows_ = sel[sel["theme"] == name]["row"].tolist()
    ytop = max(rows_) + 0.5
    if ytop < sel["row"].max() + 0.4:
        ax.axhline(ytop, color="#BBBBBB", lw=0.7, ls="--")
    neu = name == THEMES[0][0]
    ax.text(0.985, (min(rows_) + max(rows_)) / 2, THEME_SHORT[name],
            transform=ax.get_yaxis_transform(), ha="right", va="center",
            fontsize=7, rotation=90, fontweight="bold",
            color=NEURAL_RED if neu else "#444444")
ax.set_xlim(0, xs.max() * 1.35)
ax.set_xlabel("GeneRatio")
ax.set_xticks(np.linspace(0, xs.max(), 4).round(3))
ax.tick_params(axis="y", length=0)

# 尺寸图例（Count，3 档）— 左上空白区（右上被大 GR 点占用，右下被旋转标签占用）
lev = [float(round(x)) for x in np.percentile(counts, [30, 65, 100])]
handles = [plt.scatter([], [], s=float(lv) * scale, c="#666666",
                       alpha=0.7, label=f"{lv:g}") for lv in lev]
leg1 = ax.legend(handles=handles, title="Count", loc="upper left",
                 frameon=False, fontsize=6.0, title_fontsize=6.5,
                 labelspacing=1.0, borderaxespad=0.2)
ax.add_artist(leg1)

# 颜色条：matplotlib ≥3.6 的 colorbar 在 PDF 会栅格化 → 手绘 N 个细矩形（矢量）
cbx = fig.add_axes([0.885, 0.10, 0.014, 0.72])
cbx.set_xlim(0, 1)
cbx.set_ylim(0, 1)
N_BAR = 64
for i in range(N_BAR):
    cbx.add_patch(plt.Rectangle((0, i / N_BAR), 1, 1 / N_BAR,
                                color=CMAP_REF(i / (N_BAR - 1)), lw=0))
cbx.set_xticks([])
cbt = np.linspace(0, vmax_log, 5)
cbx.set_yticks(np.linspace(0, 1, 5))
cbx.set_yticklabels([f"{t:.0f}" for t in cbt], fontsize=6.5)
cbx.tick_params(length=2, direction="out")
cbx.yaxis.tick_right()  # 刻度标签置右，避开左侧旋转主题标签
cbx.set_title("-log10(p.adjust)", fontsize=7, pad=4)

ax.set_title(
    "Reactome ORA in WT_High vs WT_Low — neuronal & synaptic transmission "
    "is the leading theme (9/28)\n"
    "clusterProfiler ORA · 28 of 998 tested terms significant (padj<0.05) · "
    "n = 572 DEGs · neural terms in red",
    fontsize=8.5, loc="left")

plt.subplots_adjust(left=0.40, right=0.88, top=0.86, bottom=0.07)

# 标题放 figure 坐标（ax.set_title 起于轴左缘会超页宽被裁）——覆盖上面 set_title
fig.text(
    0.02, 0.955,
    "Reactome ORA in WT_High vs WT_Low — neuronal & synaptic transmission "
    "is the leading theme (9/28)\n"
    "clusterProfiler ORA · 28 of 998 tested terms significant (padj<0.05) · "
    "n = 572 DEGs\n"
    "red text = neural & synaptic transmission terms",
    ha="left", va="top", fontsize=8.2, linespacing=1.5, color="#111111")
ax.set_title("")

# 碰撞扫描（figure-style：legend 文本按对象 id 去重）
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

# ── 保存：PNG buffer @300dpi + 矢量 PDF（savefig.bbox=None 恢复精确 bbox）──
fig.set_dpi(300)
fig.canvas.draw()
buf = np.asarray(fig.canvas.buffer_rgba())
png = Image.fromarray(buf).convert("RGB")
png.save(FIG / "e_reactome_dotplot_v1.png", dpi=(300, 300))
with plt.rc_context({"savefig.bbox": None}):
    fig.savefig(FIG / "e_reactome_dotplot_v1.pdf", format="pdf")
plt.close(fig)
print("saved:", FIG / "e_reactome_dotplot_v1.png", flush=True)

print("\nrows (theme | padj | n | GR | disp):")
for _, r in sel.iterrows():
    print(f"  {r['theme'][:28]:28s} padj={r['padj']:.2e} n={r['count']:2d} "
          f"GR={r['gr']:.3f}  {r['disp']}", flush=True)
