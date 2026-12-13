# -*- coding: utf-8 -*-
"""
figure_59_neural_dev_lineage_heatmap_sc12_v1.py  (2026-10-12, v1)
==================================================================
在 59（`59_neural_dev_lineage_heatmap_single_v1.png`，16 术语 × SC8 outflow 8 列）
基础上**再加一个热图**：包含上游 inflow root SC12，且横轴顺序 **SC12 在 SC8 之前**
（用户要求，2026-10-12）。

面板
  a = 原 59 的 SC8 outflow 8 列（术语顺序、分组、配色、vmax 完全不变）
  b = 同一 16 术语，列 = SC12 + outflow 8 列 = 9 列，SC12 位于第 0 列（SC8 之前）

为什么 SC12 排在 SC8 前面（依据，非推测）：
  1. PAGA 拓扑：SC12→SC8 连通度 0.590（`outputs/tables/subcluster_paga_connectivity_v3.csv`）；
     SC8 唯一的 inflow 来源即 SC12（`figure_sc8_inflow_outflow_tree_v3.py` L9-11
     `INFLOW = [('SC12','SC8',0.590)]`）。
  2. 拟时序：SC12 中位 pt=0.336，早于 SC8（≈0.34），是轨迹根。
  3. SC12 也直接连到 Relapse 簇（SC12↔SC13 0.868、SC12↔SC3 0.749、SC12↔SC1 0.722），
     因此它是独立的上游根，而非 outflow 成员 —— 这也正是 56/57/58/59 原 8 列热图
     刻意排除 SC12 的原因。
  故面板 b 的层级注记为 inflow | root | L1 | L2/terminal。

输入（均只读）
  results/tables/gsea_independent_v2/gsea_independent_v2_all_results.csv
  results/tables/neural_dev_independent_v1_curated_terms.csv
  results/tables/cluster_stage_v4_independent_v1.csv
输出
  figures/59_neural_dev_lineage_heatmap_sc12_v1.png
  stage06_malignant_subcluster/outputs/figures/enrichment/ 同名 png + 可编辑矢量 pdf
  results/tables/neural_dev_lineage_sc12_nes_matrix_v1.csv（两面板 NES/padj 长表）

与 v1（single）的差异，仅以下 3 处，其余几何与配色逐项保持一致：
  1. 新增面板 b；画布由 100×100 mm 变为 180×100 mm（17 个数据列）。
  2. 两个面板的层级注记改用**组内列号均值**居中（原为 0.0/2.5/6.0，偏右 0.5 列）；
     两面板据此统一；两面板共用一条色标（vmax 相同 = 2.252，含 SC12 也不变）。
  3. 单元格文字颜色改为按 WCAG 对比度取黑/白（原规则 |NES|>0.45·vmax→白）。
     原规则在 |NES|≈1.0–1.5 区间会选到低对比色（如 +1.2 白字对比度仅 3.05:1，
     −1.5 白字 4.09:1，均低于 4.5:1 硬性下限）。本版对每个单元格取对比度更高的
     颜色并断言 ≥4.5:1。
  另：style 载入由 `kernel.py`（该文件**不存在**，原 try/except 静默吞掉、
  导致样式从未生效）改为真实的 `runtime.py`，且载入失败即报错，不再静默降级。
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
CACHE = ROOT / "analysis" / "cache" / "fig59_sc12_crops"

# ── figure-style：载入真实 runtime.py（kernel.py 不存在），失败即报错 ─────────
_RT = r"\\?\S:\wisp-science\skills\figure-style\runtime.py"
try:
    exec(compile(open(_RT, encoding="utf-8").read(), "runtime.py", "exec"))
except FileNotFoundError as e:
    raise SystemExit(f"figure-style runtime.py 缺失：{e}")
apply_figure_style(frame="none", font="Arial", sizes=(5.5, 5.0, 4.5))
assert "apply_figure_style" in dir(), "style 未定义"
print("figure-style runtime applied", flush=True)
plt.rcParams["font.family"] = "Arial"
plt.rcParams["font.sans-serif"] = ["Arial"]
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42

CMAP = "RdBu_r"
W_MM, H_MM = 180.0, 100.0
OUTFLOW = ["SC8", "SC15", "SC3", "SC14", "SC10", "SC11", "SC7", "SC13"]
OUTFLOW_SC12 = ["SC12"] + OUTFLOW          # 用户要求：SC12 在 SC8 之前
STAGE_COLORS = {"WT": "#4DBBD5", "CIN": "#E64B35", "Treat": "#F39B7F", "Relapse": "#00A087"}
# ring = 该 SC 在某 stage 全部恶性细胞中占比最大的 stage（check_ring_color.py 规则）；
# 本脚本用 cluster_stage_v4 计数表复算，8 个已发布 ring 值全部复现（含 SC15 的
# Treat 2.500% vs CIN 2.494% 极窄情形），故 SC12 → CIN（5.68%）可信。
RING_OUTFLOW = {"SC8": "Treat", "SC15": "Treat", "SC3": "Relapse", "SC14": "Relapse",
                "SC10": "Treat", "SC11": "Relapse", "SC7": "Relapse", "SC13": "Relapse"}
RING_SC12 = "CIN"

# ── 数据 ────────────────────────────────────────────────────────────────────
df = pd.read_csv(TBL / "gsea_independent_v2" / "gsea_independent_v2_all_results.csv")
cur = pd.read_csv(TBL / "neural_dev_independent_v1_curated_terms.csv")
cur_map = {(r.db, r.pathway): r.group for _, r in cur.iterrows()}
df["group"] = [cur_map.get((d, p)) for d, p in zip(df.db, df.pathway)]
dev = df[df.group == "development"].copy()

TERMS = [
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


def build(cols):
    nes = np.full((len(TERMS), len(cols)), np.nan)
    padj = np.full((len(TERMS), len(cols)), np.nan)
    for i, (db, pw, _, _) in enumerate(TERMS):
        sub = dev[(dev.db == db) & (dev.pathway == pw)].set_index("cluster")
        for j, sc in enumerate(cols):
            assert sc in sub.index, f"{sc} 缺少 {db}/{pw}"
            nes[i, j] = sub.loc[sc, "NES"]
            padj[i, j] = sub.loc[sc, "padj"]
    assert np.isnan(nes).sum() == 0 and np.isnan(padj).sum() == 0
    return nes, padj


MAT_A, PAD_A = build(OUTFLOW)
MAT_B, PAD_B = build(OUTFLOW_SC12)
SIG_A, SIG_B = PAD_A < 0.05, PAD_B < 0.05
vmax = float(max(np.abs(MAT_A).max(), np.abs(MAT_B).max()))
assert abs(vmax - float(np.abs(MAT_A).max())) < 1e-9, "SC12 不应改变 vmax"

# ring 复算（用计数表，避免读 2.7 GB h5ad）
cs = pd.read_csv(TBL / "cluster_stage_v4_independent_v1.csv").set_index("cluster")
STG = ["WT", "CIN", "Treat", "Relapse"]
_tot = {s: cs[s].sum() for s in STG}
_ring = {sc: max(STG, key=lambda s: cs.loc[sc, s] / _tot[s]) for sc in OUTFLOW_SC12}
for sc in OUTFLOW:
    assert _ring[sc] == RING_OUTFLOW[sc], f"ring 复算不一致：{sc} {_ring[sc]} != {RING_OUTFLOW[sc]}"
assert _ring["SC12"] == RING_SC12
frac = dict(zip(cs.index, cs.relapse_frac))
print(f"vmax={vmax:.3f} (两面板同标度)  SC12 ring={_ring['SC12']}  relapse={frac['SC12']*100:.0f}%", flush=True)


# ── 文字颜色：按 WCAG 对比度取黑/白，断言 ≥4.5:1 ────────────────────────────
def _lum(rgb):
    c = [x / 12.92 if x <= 0.03928 else ((x + 0.055) / 1.055) ** 2.4 for x in rgb[:3]]
    return 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2]


def _contrast(rgb, fg):
    a, b = _lum(rgb), _lum(fg)
    return (max(a, b) + 0.05) / (min(a, b) + 0.05)


_W, _K = (1.0, 1.0, 1.0), (0.0, 0.0, 0.0)


def text_color(v):
    rgb = plt.get_cmap(CMAP)((v + vmax) / (2 * vmax))
    cw, cb = _contrast(rgb, _W), _contrast(rgb, _K)
    col, best = ("white", cw) if cw >= cb else ("black", cb)
    assert best >= 4.5, f"NES={v:+.2f} 最佳对比度仅 {best:.2f}:1，低于 4.5:1"
    return col


# ── 绘制 ────────────────────────────────────────────────────────────────────
fig = plt.figure(figsize=(W_MM / 25.4, H_MM / 25.4))
gs = fig.add_gridspec(1, 2, width_ratios=[len(OUTFLOW), len(OUTFLOW_SC12)], wspace=0.045,
                      left=0.235, right=0.905, top=0.885, bottom=0.175)
N_R = len(TERMS)
GROUP_BREAKS = [6, 12]


def draw(ax, mat, sig, cols, levels, title, ylabels):
    im = ax.imshow(mat, cmap=CMAP, vmin=-vmax, vmax=vmax, aspect="auto")
    for i in range(N_R):
        for j in range(len(cols)):
            v = mat[i, j]
            ax.text(j, i, f"{v:+.1f}", ha="center", va="center", fontsize=5.0,
                    color=text_color(v), fontweight="bold" if sig[i, j] else "normal", zorder=6)
            if sig[i, j]:
                ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False,
                                       edgecolor="white", lw=1.1, zorder=5))
    for brk in GROUP_BREAKS:
        ax.axhline(brk - 0.5, color="#999999", lw=0.8)
    for lbl, cidx in levels:                      # 组内列号均值居中
        ax.text(float(np.mean(cidx)), -1.5, lbl, ha="center", va="center", fontsize=5.0,
                color="#555555")
    ax.set_xticks(range(len(cols)))
    xtl = ax.set_xticklabels([f"{s}\n{frac[s]*100:.0f}%" for s in cols], fontsize=5.5)
    for lbl, s in zip(xtl, cols):
        lbl.set_color(STAGE_COLORS[(_ring[s])])
        lbl.set_fontweight("bold")
    ax.tick_params(axis="x", length=0)
    ax.set_yticks(range(N_R))
    ax.set_yticklabels([t[3] for t in TERMS] if ylabels else [], fontsize=5.5)
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(N_R - 0.5, -2.5)
    ax.set_title(title, fontsize=5.5, loc="left")
    for sp in ax.spines.values():
        sp.set_visible(False)
    return im


ax_a = fig.add_subplot(gs[0, 0])
im_a = draw(ax_a, MAT_A, SIG_A, OUTFLOW,
     [("root", [0]), ("L1", [1, 2, 3]), ("L2/terminal", [4, 5, 6, 7])],
     f"16 curated neural-dev programs — SC8 outflow ({len(OUTFLOW)} SC)\n"
     f"descending root→terminal lineage", True)
ax_b = fig.add_subplot(gs[0, 1])
im_b = draw(ax_b, MAT_B, SIG_B, OUTFLOW_SC12,
     [("inflow", [0]), ("root", [1]), ("L1", [2, 3, 4]), ("L2/terminal", [5, 6, 7, 8])],
     f"+ SC12 inflow root (upstream of SC8, PAGA 0.59)\n"
     f"SC12 precedes SC8 on the x-axis", False)

panel_letter(ax_a, "a", dx=-0.115, dy=1.02)
panel_letter(ax_b, "b", dx=-0.045, dy=1.02)

cax = fig.add_axes([0.92, 0.35, 0.013, 0.30])
cb = fig.colorbar(im_b, cax=cax)
cb.set_label("GSEA NES", fontsize=5.5)
cb.set_ticks([-2, -1, 0, 1, 2])
cb.ax.tick_params(labelsize=4.5)

leg = [Patch(facecolor=STAGE_COLORS[st], label=f"ring {st}")
       for st in ["WT", "CIN", "Treat", "Relapse"]]
leg += [Patch(facecolor="none", edgecolor="black", lw=1.1, label="white box = FDR<0.05"),
        Line2D([0], [0], color="#999999", lw=1.2, label="grey line = term-group boundary")]
fig.legend(handles=leg, loc="lower center", ncol=6, frameon=False, fontsize=4.5,
           columnspacing=0.9, handlelength=1.4, handletextpad=0.5)


# ── 渲染后自检：碰撞扫描（figure-style 硬性要求）────────────────────────────
def collision_scan(fig):
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    labels = [(t, t.get_window_extent(rend)) for t in fig.findobj(matplotlib.text.Text)
              if t.get_text().strip() and t.get_visible()]
    frames = [(s, s.get_window_extent(rend)) for ax in fig.axes
              for s in ax.spines.values() if s.get_visible()]
    own = {ax: set(ax.get_xticklabels(which="both") + ax.get_yticklabels(which="both"))
           for ax in fig.axes}
    hits = [(a.get_text(), b.get_text()) for i, (a, ba) in enumerate(labels)
            for b, bb in labels[i + 1:] if ba.overlaps(bb)]
    hits += [(t.get_text(), s) for t, bt in labels for s, bs in frames
             if bt.overlaps(bs) and t not in own[s.axes]]
    assert not hits, f"collision scan FAILED: {hits[:6]}"
    fb = fig.bbox
    out = [t.get_text() for t, tb in labels
           if tb.x0 < fb.x0 - 1 or tb.y0 < fb.y0 - 1 or tb.x1 > fb.x1 + 1 or tb.y1 > fb.y1 + 1]
    assert not out, f"文字超出画布: {out[:6]}"
    print("collision scan clean", flush=True)


collision_scan(fig)

fig.set_dpi(300)
fig.canvas.draw()
_buf = np.asarray(fig.canvas.buffer_rgba())
_png = Image.fromarray(_buf).convert("RGB")
_png.save(FIG / "59_neural_dev_lineage_heatmap_sc12_v1.png", dpi=(300, 300))
_png.save(STAGE / "59_neural_dev_lineage_heatmap_sc12_v1.png", dpi=(300, 300))
with plt.rc_context({"savefig.bbox": None}):
    fig.savefig(STAGE / "59_neural_dev_lineage_heatmap_sc12_v1.pdf", format="pdf")
collision_scan(fig)
print(f"59-sc12 saved: PNG {_png.size[0]}x{_png.size[1]}px = {W_MM}x{H_MM}mm", flush=True)

# ── 分区放大核查图（按 axes 显示坐标裁剪已保存位图，原点左上）──────────────
CACHE.mkdir(parents=True, exist_ok=True)
_H, _Wd = _png.size[1], _png.size[0]


def crop(ax, name, pad=8):
    b = ax.get_window_extent()
    x0, y0 = int(b.x0) - pad, int(b.y0) - pad
    x1, y1 = int(b.x1) + pad, int(b.y1) + pad
    x0, x1 = max(0, x0), min(_Wd, x1)
    y0, y1 = max(0, y0), min(_H, y1)
    im = Image.fromarray(_buf[_H - y1:_H - y0, x0:x1]).convert("RGB")
    im.save(CACHE / name)
    print(f"  crop {name}: {im.size[0]}x{im.size[1]}px", flush=True)


crop(ax_a, "panel_a.png")
crop(ax_b, "panel_b.png")
_tb0 = int(cax.get_window_extent().x0)
crop(ax_b, "panel_b_sc12_head.png", pad=8)
_cb = _buf[_H - int(cax.get_window_extent().y1):_H - int(cax.get_window_extent().y0),
           _tb0 - 10:_Wd]
Image.fromarray(_cb).convert("RGB").save(CACHE / "colorbar.png")

# ── 数值长表（供核查新增面板）──────────────────────────────────────────────
rows = []
for i, (db, pw, grp, disp) in enumerate(TERMS):
    for j, sc in enumerate(OUTFLOW_SC12):
        rows.append(dict(db=db, pathway=pw, display=disp, term_group=grp, cluster=sc,
                         in_outflow=sc in OUTFLOW, NES=round(float(MAT_B[i, j]), 4),
                         padj=round(float(PAD_B[i, j]), 6),
                         sig_fdr05=bool(SIG_B[i, j])))
out_csv = TBL / "neural_dev_lineage_sc12_nes_matrix_v1.csv"
pd.DataFrame(rows).to_csv(out_csv, index=False, encoding="utf-8-sig")
print(f"matrix -> {out_csv}  ({len(rows)} rows)")

# 关键复核数字
s12 = MAT_B[:, 0]
print("SC12: n_sig=%d/16  mean NES=%+.3f  range %.2f..%.2f"
      % (int(SIG_B[:, 0].sum()), s12.mean(), s12.min(), s12.max()), flush=True)
print("SC8 : n_sig=%d/16  mean NES=%+.3f" % (int(SIG_A[:, 0].sum()), MAT_A[:, 0].mean()))
