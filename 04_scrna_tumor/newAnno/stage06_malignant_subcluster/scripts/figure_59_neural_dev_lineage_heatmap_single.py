# -*- coding: utf-8 -*-
"""
figure_59_neural_dev_lineage_heatmap_single.py  (2026-08-28, v3)
================================================================
56 的单热图版（16 个精选神经发育代表术语 NES 热图，仅 SC8 outflow 8 SC）。

v3 改动（用户要求，2026-08-28）：
  1. 显著性仅用白框表示：FDR<0.05 单元格 = 白色粗边框，不加星号。
  2. root / L1 / L2 之间不加间隔列（v2 的 NaN 间隔列移除，恢复 8 列连续谱系）。
  3. 横向灰色线（组边界）解释保留（图例条目 + 标题）。
  4. 画布 100 mm × 100 mm；PDF 为可编辑矢量版（matplotlib 直接导出，
     pdf.fonttype=42 TrueType + ToUnicode → 文本可选中/编辑，
     MediaBox 实测 283.46 pt = 100.0 mm）。
  5. 字体 Arial。
v2 历史：白框+星号、root/L1/L2 间隔列、fpdf2 位图嵌入 PDF（v3 已改为矢量 PDF）。

与 56 面板 b 其余一致：16 术语 3 组、PAGA 谱系顺序、RdBu_r、* = FDR<0.05；
SC 列标签字体颜色 = 45e ring 颜色（WT #4DBBD5 / CIN #E64B35 / Treat #F39B7F / Relapse #00A087）。

输入: results/tables/gsea_independent_v2/gsea_independent_v2_all_results.csv
      results/tables/neural_dev_independent_v1_curated_terms.csv
      results/tables/cluster_stage_v4_independent_v1.csv
输出: figures/59_neural_dev_lineage_heatmap_single_v1.png
      + stage06_malignant_subcluster/outputs/figures/enrichment/ png+pdf 副本
      （pdf 为可编辑矢量版：TrueType 嵌入，文本可选中/编辑）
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

# 字体 Arial（用户要求；覆盖 kernel 默认）
plt.rcParams["font.family"] = "Arial"
plt.rcParams["font.sans-serif"] = ["Arial"]
plt.rcParams["pdf.fonttype"] = 42   # TrueType 嵌入 → 可编辑矢量 PDF
plt.rcParams["ps.fonttype"] = 42

CMAP = "RdBu_r"   # 与 52b/56/57/58 一致（正 NES 红 / 负 NES 蓝）
FIG_MM = 100.0    # 画布 100 mm × 100 mm
OUTFLOW = ["SC8", "SC15", "SC3", "SC14", "SC10", "SC11", "SC7", "SC13"]
LEVEL = {"SC8": 0, "SC15": 1, "SC3": 1, "SC14": 1, "SC10": 2, "SC11": 2, "SC7": 2, "SC13": 2}
LEVEL_NAMES = {0: "root", 1: "L1", 2: "L2/terminal"}

# 45e ring 颜色（unified_palette GROUP_COLORS）
STAGE_COLORS = {
    "WT": "#4DBBD5", "CIN": "#E64B35", "Treat": "#F39B7F", "Relapse": "#00A087",
}
RING = {"SC8": "Treat", "SC15": "Treat", "SC3": "Relapse", "SC14": "Relapse",
        "SC10": "Treat", "SC11": "Relapse", "SC7": "Relapse", "SC13": "Relapse"}

# ── 数据（与 56 面板 b 完全相同）──────────────────────────────────────────
df = pd.read_csv(TBL / "gsea_independent_v2" / "gsea_independent_v2_all_results.csv")
cur = pd.read_csv(TBL / "neural_dev_independent_v1_curated_terms.csv")
cur_map = {(r.db, r.pathway): r.group for _, r in cur.iterrows()}
df["group"] = [cur_map.get((d, p)) for d, p in zip(df.db, df.pathway)]
dev = df[df.group == "development"].copy()
dev["sig"] = dev.padj < 0.05
cs = pd.read_csv(TBL / "cluster_stage_v4_independent_v1.csv")
frac = dict(zip(cs.cluster, cs.relapse_frac))

TERMS = [  # (db, pathway, group_label, display)
    ("GOBP", "Regulation Of Short-Term Neuronal Synaptic Plasticity (GO:0048172)", "root programs (up in SC8)", "Short-Term Neuronal Syn. Plasticity"),
    ("GOBP", "Peripheral Nervous System Development (GO:0007422)", "root programs (up in SC8)", "PNS Development"),
    ("Reactome", "Axon Guidance R-HSA-422475", "root programs (up in SC8)", "Axon Guidance (Reactome)"),
    ("Reactome", "NCAM Signaling For Neurite Out-Growth R-HSA-375165", "root programs (up in SC8)", "NCAM Neurite Out-Growth"),
    ("GOBP", "Axonal Transport (GO:0098930)", "root programs (up in SC8)", "Axonal Transport"),
    ("KEGG", "Neurotrophin signaling pathway", "root programs (up in SC8)", "Neurotrophin Signaling (KEGG)"),
    ("GOBP", "Nervous System Development (GO:0007399)", "core development (depleted)", "Nervous System Dev. (GO)"),
    ("GOBP", "Axon Guidance (GO:0007411)", "core development (depleted)", "Axon Guidance (GO)"),
    ("GOBP", "Myelination (GO:0042552)", "core development (depleted)", "Myelination"),
    ("GOBP", "Neuron Differentiation (GO:0030182)", "core development (depleted)", "Neuron Differentiation"),
    ("GOBP", "Regulation Of Dendrite Development (GO:0050773)", "core development (depleted)", "Reg. Dendrite Development"),
    ("Reactome", "EGR2 And SOX10-mediated Initiation Of Schwann Cell Myelination R-HSA-9619665", "core development (depleted)", "EGR2/SOX10 Myelination"),
    ("Reactome", "Signaling By NTRK1 (TRKA) R-HSA-187037", "neurotrophin retained (SC13)", "Signaling by NTRK1 (TRKA)"),
    ("Reactome", "Signaling By NTRKs R-HSA-166520", "neurotrophin retained (SC13)", "Signaling by NTRKs"),
    ("Reactome", "L1CAM Interactions R-HSA-373760", "neurotrophin retained (SC13)", "L1CAM Interactions"),
    ("Reactome", "Netrin-1 Signaling R-HSA-373752", "neurotrophin retained (SC13)", "Netrin-1 Signaling"),
]
mat = np.full((len(TERMS), len(OUTFLOW)), np.nan)
smat = np.zeros((len(TERMS), len(OUTFLOW)), dtype=bool)
for i, (db, pw, grp, disp) in enumerate(TERMS):
    sub = dev[(dev.db == db) & (dev.pathway == pw)].set_index("cluster")
    for j, sc in enumerate(OUTFLOW):
        if sc in sub.index:
            mat[i, j] = sub.loc[sc, "NES"]
            smat[i, j] = bool(sub.loc[sc, "sig"])
assert np.isnan(mat).sum() == 0, "all 16 terms must have NES in every outflow SC"
vmax = float(np.nanmax(np.abs(mat)))
print("59 vmax:", round(vmax, 2), flush=True)
group_breaks = [6, 12]
GROUP_LABELS = ["root programs (up in SC8)", "core development (depleted)",
                "neurotrophin retained (SC13)"]

# ── 列布局（v3：root | L1 | L2 连续 8 列，不加间隔列）───────────────────
NC = len(OUTFLOW)
data_cols = list(range(NC))
mat2 = mat
smat2 = smat
LEVEL_CENTER = {0: 0.0, 1: 2.5, 2: 6.0}  # root | L1(cols1-4) | L2/terminal(cols5-7)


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


n_r, n_c = mat2.shape
fig, ax = plt.subplots(figsize=(FIG_MM / 25.4, FIG_MM / 25.4))
im = ax.imshow(mat2, cmap=CMAP, vmin=-vmax, vmax=vmax, aspect="auto")

# 单元格：NES 数值；显著 = 白色粗边框（v3：无星号，白框即显著性）
for i in range(n_r):
    for j in range(n_c):
        v = mat2[i, j]
        if np.isnan(v):
            continue
        col = "white" if abs(v) > 0.45 * vmax else "black"
        ax.text(j, i, f"{v:+.1f}", ha="center", va="center", fontsize=4.5,
                color=col, fontweight="bold" if smat2[i, j] else "normal", zorder=6)
        if smat2[i, j]:
            ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False,
                                   edgecolor="white", lw=1.1, zorder=5))

# 横向灰色线 = 术语组边界（图例 + 标题解释）
for brk in group_breaks:
    ax.axhline(brk - 0.5, color="#999999", lw=0.8)

# 层级文字（root | L1 | L2/terminal），列组中心
for lv, xc in LEVEL_CENTER.items():
    ax.text(xc, -1.5, LEVEL_NAMES[lv], ha="center", va="center", fontsize=5, color="#555555")

# 列标签：SC 字体颜色 = 45e ring 颜色，加粗
ax.set_xticks(data_cols)
xtl = ax.set_xticklabels([f"{s}\n{frac[s]*100:.0f}%" for s in OUTFLOW], fontsize=5)
for lbl, s in zip(xtl, OUTFLOW):
    lbl.set_color(STAGE_COLORS[RING[s]])
    lbl.set_fontweight("bold")
ax.tick_params(axis="x", length=0)

ax.set_yticks(range(n_r))
ax.set_yticklabels([t[3] for t in TERMS], fontsize=4.5)
ax.tick_params(axis="y", length=0)
ax.set_ylim(n_r - 0.5, -2.5)

ax.set_title("NES of 16 curated neural-dev programs along the SC8 outflow —\n"
             "white box = FDR<0.05; grey lines = term-group boundaries",
             fontsize=5, loc="left")

cax = fig.add_axes([0.905, 0.14, 0.012, 0.28])
cb = fig.colorbar(im, cax=cax)
cb.set_label("GSEA NES", fontsize=4.5)
cb.ax.tick_params(labelsize=4.5)

# 图例：ring 颜色 + 灰线解释
leg_handles = [Patch(facecolor=STAGE_COLORS[st], label=f"ring {st}")
               for st in ["WT", "CIN", "Treat", "Relapse"]]
leg_handles += [Line2D([0], [0], color="#999999", lw=1.2, label="grey line = term-group boundary")]
fig.legend(handles=leg_handles, loc="lower center", ncol=5, frameon=False,
           fontsize=4.5, columnspacing=0.9, handlelength=1.4)

plt.subplots_adjust(left=0.34, right=0.90, top=0.94, bottom=0.155)
collision_scan(fig)

# ── 保存（精确 100 mm × 100 mm；PNG 位图 + 可编辑矢量 PDF）────────────────
# PNG：matplotlib 3.11 savefig 物理尺寸输出有 bug（≈0.77×figsize），
# 故用 canvas buffer @fig.dpi=300 直接导出 → 1181×1181 px = 100 mm。
# PDF：matplotlib 直接矢量导出（MediaBox 实测 283.46 pt = 100.0 mm，
# pdf.fonttype=42 TrueType + ToUnicode → 文本可选中/编辑），取代 v2 的 fpdf2 位图版。
fig.set_dpi(300)
fig.canvas.draw()
_buf = np.asarray(fig.canvas.buffer_rgba())
_png = Image.fromarray(_buf).convert("RGB")
_png.save(FIG / "59_neural_dev_lineage_heatmap_single_v1.png", dpi=(300, 300))
_png.save(STAGE / "59_neural_dev_lineage_heatmap_single_v1.png", dpi=(300, 300))
# 59 PDF：精确 figure bbox = 283.46 pt = 100 mm（kernel 的 savefig.bbox='tight' 会裁剪页面，
# 故用 rc_context 临时改回默认 None；文本 TrueType + ToUnicode → 可选中/编辑）
with plt.rc_context({"savefig.bbox": None}):
    fig.savefig(STAGE / "59_neural_dev_lineage_heatmap_single_v1.pdf", format="pdf")
collision_scan(fig)
print("59 v3 saved: PNG 1181px @300dpi = 99.99mm; PDF vector 283.46pt = 100mm", flush=True)
