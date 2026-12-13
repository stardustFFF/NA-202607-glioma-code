# -*- coding: utf-8 -*-
"""
figure_c349_neural_heatmap.py  (2026-08-31, v1)
===============================================
59_neural_dev_lineage_heatmap_single 的 smzy_202404 c3/c4/c9 **神经相关版**：
精选神经术语 NES 热图（用户："和 59 一样做神经相关热图"）。

样式完全同 59（单面板热图）：
  - 行 = 精选神经相关术语（18 行，curated；三组：神经发育程序 /
    突触传递 & 轴突导向信号 / 神经退行疾病 KEGG，组间灰色横线 = 组边界；
    词汇来源 = curated matched_pattern 表 `neural_dev_independent_v1_curated_terms.csv`，
    每行 3/3 簇均有 GSEA 记录，无空格）；
  - 列 = C3 / C4 / C9（副标签 = 该簇 DEG 数 1,632 / 3,688 / 4,844）；
  - 格值 = 该术语在三簇 GSEA 中的 NES（RdBu_r 正红负蓝、对称 vmax、
    格内 +x.x 数值、深格白字/浅格黑字）；
  - 白色粗框 = FDR<0.05（同 59）；右侧色条 GSEA NES；底部灰线图例。

输入: results/tables/smzy_202404/gsea_c349_multidb/gsea_c349_all_results.csv
      results/tables/neural_dev_independent_v1_curated_terms.csv
输出: figures/c349_neural_heatmap_v1.png
      figures/smzy_202404/c349_neural_heatmap_v1.png/.pdf
      stage06_malignant_subcluster/outputs/figures/enrichment/ 同名副本
      results/tables/smzy_202404/gsea_c349_multidb/c349_neural_heatmap_selected.csv
"""
import sys
sys.stdout.reconfigure(encoding="utf-8")
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle
from matplotlib.lines import Line2D
from PIL import Image

ROOT = Path(r"D:\wisp-sci\ScMice\newAnno")
TBL = ROOT / "results" / "tables" / "smzy_202404" / "gsea_c349_multidb"
TBL_NEURO = ROOT / "results" / "tables"
FIG = ROOT / "figures"
FIG_SMZY = ROOT / "figures" / "smzy_202404"
STAGE = ROOT / "stage06_malignant_subcluster" / "outputs" / "figures" / "enrichment"
FIG_SMZY.mkdir(parents=True, exist_ok=True)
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

plt.rcParams["font.family"] = "Arial"
plt.rcParams["font.sans-serif"] = ["Arial"]
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42

CMAP = "RdBu_r"     # 同 59（正 NES 红 / 负 NES 蓝）
FIG_W, FIG_H = 120.0, 170.0   # mm：3 列 × 18 行（行高 ≈ 6.9 mm，接近 59 的 6.3 mm/行）
CLUSTERS = [3, 4, 9]
COL_NAMES = {3: "C3", 4: "C4", 9: "C9"}
DEG_N = {3: 1632, 4: 3688, 9: 4844}   # All2510.6Marker.csv 实测

# ── 精选神经术语（curated，同 59 的 TERMS 结构；词汇见
#    neural_dev_independent_v1_curated_terms.csv 的 matched_pattern）──────
# (db, pathway, group_label, display)
TERMS = [
    # 组1：神经发育程序（GOBP 发育术语 + Reactome 对照）
    ("GOBP", "Nervous System Development (GO:0007399)",
     "neural development programs", "Nervous System Dev. (GO)"),
    ("GOBP", "Central Nervous System Development (GO:0007417)",
     "neural development programs", "CNS Development"),
    ("GOBP", "Neuron Differentiation (GO:0030182)",
     "neural development programs", "Neuron Differentiation"),
    ("GOBP", "Neuron Development (GO:0048666)",
     "neural development programs", "Neuron Development"),
    ("GOBP", "Axonogenesis (GO:0007409)",
     "neural development programs", "Axonogenesis"),
    ("GOBP", "Axon Guidance (GO:0007411)",
     "neural development programs", "Axon Guidance (GO)"),
    ("Reactome", "Axon Guidance R-HSA-422475",
     "neural development programs", "Axon Guidance (Reactome)"),
    ("Reactome", "Nervous System Development R-HSA-9675108",
     "neural development programs", "Nervous System Dev. (Reactome)"),
    # 组2：突触传递 & 轴突导向信号
    ("GOBP", "Neuron Projection Guidance (GO:0097485)",
     "synaptic & axon-guidance signaling", "Neuron Projection Guidance"),
    ("GOBP", "Regulation Of Axonogenesis (GO:0050770)",
     "synaptic & axon-guidance signaling", "Reg. Axonogenesis"),
    ("GOBP", "Modulation Of Chemical Synaptic Transmission (GO:0050804)",
     "synaptic & axon-guidance signaling", "Modulation of Chem. Syn. Transmission"),
    ("GOBP", "Synapse Organization (GO:0050808)",
     "synaptic & axon-guidance signaling", "Synapse Organization"),
    ("Reactome", "Netrin-1 Signaling R-HSA-373752",
     "synaptic & axon-guidance signaling", "Netrin-1 Signaling"),
    ("Reactome", "EPH-Ephrin Signaling R-HSA-2682334",
     "synaptic & axon-guidance signaling", "EPH-Ephrin Signaling"),
    # 组3：神经退行疾病（KEGG）
    ("KEGG", "Parkinson disease",
     "neurodegenerative disease (KEGG)", "Parkinson disease (KEGG)"),
    ("KEGG", "Huntington disease",
     "neurodegenerative disease (KEGG)", "Huntington disease (KEGG)"),
    ("KEGG", "Alzheimer disease",
     "neurodegenerative disease (KEGG)", "Alzheimer disease (KEGG)"),
    ("KEGG", "Prion disease",
     "neurodegenerative disease (KEGG)", "Prion disease (KEGG)"),
]
GROUP_LABELS = ["neural development programs",
                "synaptic & axon-guidance signaling",
                "neurodegenerative disease (KEGG)"]
DISPLAY = [t[3] for t in TERMS]
assert len(set(DISPLAY)) == len(DISPLAY), "duplicate display names"
group_breaks = [sum(1 for t in TERMS if t[2] == g) for g in GROUP_LABELS]
group_breaks = np.cumsum(group_breaks)[:-1].tolist()
print(f"rows={len(TERMS)}  group sizes="
      f"{[sum(1 for t in TERMS if t[2]==g) for g in GROUP_LABELS]}", flush=True)

# ── 数据 ────────────────────────────────────────────────────────────
df = pd.read_csv(TBL / "gsea_c349_all_results.csv")
df.columns = [c.strip() for c in df.columns]
fdr_idx = df.set_index(["Database", "Term", "Cluster"])["FDR q-val"]
nes_idx = df.set_index(["Database", "Term", "Cluster"])["NES"]

n_r, n_c = len(TERMS), len(CLUSTERS)
mat = np.full((n_r, n_c), np.nan)
smat = np.zeros((n_r, n_c), dtype=bool)
for i, (db, term, grp, disp) in enumerate(TERMS):
    for j, c in enumerate(CLUSTERS):
        key = (db, term, c)
        if key not in nes_idx.index:
            continue
        mat[i, j] = nes_idx.loc[key]
        f = fdr_idx.loc[key]
        smat[i, j] = bool(f < 0.05)
assert np.isnan(mat).sum() == 0, "all curated terms must have NES in every cluster (59-style)"
vmax = float(np.nanmax(np.abs(mat)))
print(f"vmax |NES| = {vmax:.2f}; white-box cells = {int(smat.sum())}/{n_r*n_c}", flush=True)

# ── 绘图 ────────────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(FIG_W / 25.4, FIG_H / 25.4))
im = ax.imshow(mat, cmap=CMAP, vmin=-vmax, vmax=vmax, aspect="auto")

for i in range(n_r):
    for j in range(n_c):
        v = mat[i, j]
        if np.isnan(v):
            continue
        col = "white" if abs(v) > 0.45 * vmax else "black"
        ax.text(j, i, f"{v:+.1f}", ha="center", va="center", fontsize=5,
                color=col, fontweight="bold" if smat[i, j] else "normal", zorder=6)
        if smat[i, j]:
            ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False,
                                   edgecolor="white", lw=1.2, zorder=5))

# 灰色横线 = 术语组边界（同 59）
for brk in group_breaks:
    ax.axhline(brk - 0.5, color="#999999", lw=0.9)

# 列标签：C3/C4/C9 + DEG 数
ax.set_xticks(range(n_c))
xtl = ax.set_xticklabels([f"{COL_NAMES[c]}\nDEG {DEG_N[c]:,}" for c in CLUSTERS], fontsize=5.5)
for lbl in xtl:
    lbl.set_fontweight("bold")
ax.tick_params(axis="x", length=0)

ax.set_yticks(range(n_r))
ax.set_yticklabels(DISPLAY, fontsize=5)
ax.tick_params(axis="y", length=0)
ax.set_ylim(n_r - 0.5, -0.5)

ax.set_title("NES of curated neural programs in marker clusters C3/C4/C9 (GOBP / Reactome / KEGG)\n"
             "white box = FDR<0.05; grey lines = program-group boundaries",
             fontsize=5, loc="left")

# 手绘 64 细矩形矢量色条（项目惯例：避免 matplotlib ≥3.6 colorbar PDF 栅格化）
cax = fig.add_axes([0.905, 0.12, 0.012, 0.55])
NSEG = 64
for _k in range(NSEG):
    _t = _k / (NSEG - 1)
    _rgba = im.cmap(im.norm(-vmax + _t * 2 * vmax))
    cax.add_patch(Rectangle((0, _k / NSEG), 1, 1 / NSEG, transform=cax.transAxes,
                            facecolor=_rgba, edgecolor="none"))
cax.set_xlim(0, 1)
cax.set_ylim(0, 1)
cax.set_xticks([])
_tickv = np.linspace(-vmax, vmax, 5)
cax.set_yticks(np.linspace(0, 1, len(_tickv)))
cax.set_yticklabels([f"{v:.0f}" for v in _tickv], fontsize=5)
cax.tick_params(axis="y", length=2, labelsize=5)
cax.set_ylabel("GSEA NES", fontsize=5, rotation=90, labelpad=2)

# 图例：灰线解释（同 59）
leg_handles = [Line2D([0], [0], color="#999999", lw=1.2,
                      label="grey line = program-group boundary")]
fig.legend(handles=leg_handles, loc="lower center", ncol=1, frameon=False,
           fontsize=5, handlelength=1.4)

plt.subplots_adjust(left=0.36, right=0.90, top=0.955, bottom=0.10)

# ── 保存 ────────────────────────────────────────────────────────────
fig.set_dpi(300)
fig.canvas.draw()
_buf = np.asarray(fig.canvas.buffer_rgba())
_png = Image.fromarray(_buf).convert("RGB")
_png.save(FIG / "c349_neural_heatmap_v1.png", dpi=(300, 300))
_png.save(FIG_SMZY / "c349_neural_heatmap_v1.png", dpi=(300, 300))
_png.save(STAGE / "c349_neural_heatmap_v1.png", dpi=(300, 300))
with plt.rc_context({"savefig.bbox": None}):
    fig.savefig(FIG_SMZY / "c349_neural_heatmap_v1.pdf", format="pdf")
    fig.savefig(STAGE / "c349_neural_heatmap_v1.pdf", format="pdf")

# 选点存档（18 行，宽表）
sel_rows = []
for i, (db, term, grp, disp) in enumerate(TERMS):
    rec = {"group": grp, "Database": db, "Term": term, "display": disp}
    for c in CLUSTERS:
        rec[f"NES_{COL_NAMES[c]}"] = mat[i, CLUSTERS.index(c)]
        rec[f"FDR_{COL_NAMES[c]}"] = fdr_idx.loc[(db, term, c)]
    sel_rows.append(rec)
pd.DataFrame(sel_rows).to_csv(TBL / "c349_neural_heatmap_selected.csv", index=False)

# 碰撞扫描（同 59）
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
print(f"saved: PNG {_png.size} @300dpi = {_png.size[0] / 300 * 25.4:.0f} x "
      f"{_png.size[1] / 300 * 25.4:.0f} mm; PDF {FIG_W}x{FIG_H} mm", flush=True)
