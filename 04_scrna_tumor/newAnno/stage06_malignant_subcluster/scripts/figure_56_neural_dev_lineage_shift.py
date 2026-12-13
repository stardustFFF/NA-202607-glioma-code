# -*- coding: utf-8 -*-
"""
figure_56_neural_dev_lineage_shift.py  (2026-08-28)
=====================================================
展示图：神经发育程序沿 SC8 outflow 的方向转变（独立分析 v2 数据，不复现 v4）。

claim: Neural-development programs direction-shift along the SC8 outflow:
       pro-neural programs up in the quiescent root (SC8) are depleted toward
       relapse (SC7/SC13), leaving only neurotrophin signaling on at the terminal.

Panel a: development 组 FDR<0.05 up/down 计数条图沿 outflow 谱系顺序
         （root | L1 | L2 层级色带；up=蓝 #2166AC / down=红 #B2182B）
Panel b: 16 个精选神经发育代表术语的 NES 热图（同谱系顺序列；蓝=正/红=负语义零居中；
         * = FDR<0.05；行分 3 组：root programs / core development depleted / retained）

输入: results/tables/gsea_independent_v2/gsea_independent_v2_all_results.csv
      results/tables/neural_dev_independent_v1_curated_terms.csv
      results/tables/cluster_stage_v4_independent_v1.csv
输出: figures/56_neural_dev_lineage_shift_independent_v1.png
      + stage06_malignant_subcluster/outputs/figures/enrichment/ png+pdf 副本
      + figures/_tmp_56_panel_a/b.png（QA 用裁剪，QA 后删除）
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

NEG = "#B2182B"   # down / 负 NES
POS = "#2166AC"   # up / 正 NES
CMAP = "RdBu_r"   # 与 52b 完全一致的内置配色（正 NES 蓝 / 负 NES 红）
OUTFLOW = ["SC8", "SC15", "SC3", "SC14", "SC10", "SC11", "SC7", "SC13"]
LEVEL = {"SC8": 0, "SC15": 1, "SC3": 1, "SC14": 1, "SC10": 2, "SC11": 2, "SC7": 2, "SC13": 2}
LEVEL_NAMES = {0: "root", 1: "L1", 2: "L2/terminal"}
LV_COLORS = {0: "#f2f2f2", 1: "#e2e2e2", 2: "#d0d0d0"}

# ── 数据 ────────────────────────────────────────────────────────────────────
df = pd.read_csv(TBL / "gsea_independent_v2" / "gsea_independent_v2_all_results.csv")
cur = pd.read_csv(TBL / "neural_dev_independent_v1_curated_terms.csv")
cur_map = {(r.db, r.pathway): r.group for _, r in cur.iterrows()}
df["group"] = [cur_map.get((d, p)) for d, p in zip(df.db, df.pathway)]
dev = df[df.group == "development"].copy()
dev["sig"] = dev.padj < 0.05
dev["dir"] = np.where(dev.NES > 0, "up", "down")
cs = pd.read_csv(TBL / "cluster_stage_v4_independent_v1.csv")
frac = dict(zip(cs.cluster, cs.relapse_frac))

# Panel a 数据：outflow 8 SC 的 dev 组 sig up/down 计数
sig = dev[dev.sig & dev.cluster.isin(OUTFLOW)]
cnt = sig.pivot_table(index="cluster", columns="dir", values="pathway",
                      aggfunc="count").reindex(columns=["up", "down"]).reindex(OUTFLOW).fillna(0)

# Panel b 数据：16 个精选代表术语（3 组）× outflow 8 SC 的 NES + sig
TERMS = [  # (db, pathway, group_label, display)
    ("GOBP", "Regulation Of Short-Term Neuronal Synaptic Plasticity (GO:0048172)", "root programs (up in SC8)", "Reg. Short-Term Neuronal Syn. Plasticity"),
    ("GOBP", "Peripheral Nervous System Development (GO:0007422)", "root programs (up in SC8)", "Peripheral Nervous System Development"),
    ("Reactome", "Axon Guidance R-HSA-422475", "root programs (up in SC8)", "Axon Guidance (Reactome)"),
    ("Reactome", "NCAM Signaling For Neurite Out-Growth R-HSA-375165", "root programs (up in SC8)", "NCAM Neurite Out-Growth"),
    ("GOBP", "Axonal Transport (GO:0098930)", "root programs (up in SC8)", "Axonal Transport"),
    ("KEGG", "Neurotrophin signaling pathway", "root programs (up in SC8)", "Neurotrophin Signaling (KEGG)"),
    ("GOBP", "Nervous System Development (GO:0007399)", "core development (depleted)", "Nervous System Development (GO)"),
    ("GOBP", "Axon Guidance (GO:0007411)", "core development (depleted)", "Axon Guidance (GO)"),
    ("GOBP", "Myelination (GO:0042552)", "core development (depleted)", "Myelination"),
    ("GOBP", "Neuron Differentiation (GO:0030182)", "core development (depleted)", "Neuron Differentiation"),
    ("GOBP", "Regulation Of Dendrite Development (GO:0050773)", "core development (depleted)", "Reg. Dendrite Development"),
    ("Reactome", "EGR2 And SOX10-mediated Initiation Of Schwann Cell Myelination R-HSA-9619665", "core development (depleted)", "EGR2/SOX10 Schwann Cell Myelination"),
    ("Reactome", "Signaling By NTRK1 (TRKA) R-HSA-187037", "neurotrophin retained (SC13)", "Signaling By NTRK1 (TRKA)"),
    ("Reactome", "Signaling By NTRKs R-HSA-166520", "neurotrophin retained (SC13)", "Signaling By NTRKs"),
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
vmax = float(np.nanmax(np.abs(mat)))
assert np.isnan(mat).sum() == 0, "all 16 terms must have NES in every outflow SC"
print("panel b vmax:", round(vmax, 2), flush=True)
group_breaks = [6, 12]  # 组边界行索引（第 1 组 0-5, 第 2 组 6-11, 第 3 组 12-15）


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


def level_spans(ax, y_top, y_bottom):
    """在给定 y 区间画 root/L1/L2 层级色带（面板 a 底部、b 顶部均可）。"""
    seen = {}
    for i, sc in enumerate(OUTFLOW):
        lv = LEVEL[sc]
        if lv not in seen:
            seen[lv] = i
    lv_bounds = {}
    for lv, i0 in sorted(seen.items()):
        j1 = max(i for i, s in enumerate(OUTFLOW) if LEVEL[s] == lv)
        lv_bounds[lv] = (i0 - 0.5, j1 + 0.5)
    for lv, (x0, x1) in lv_bounds.items():
        ax.axvspan(x0, x1, ymin=y_bottom, ymax=y_top, color=LV_COLORS[lv],
                   zorder=0, transform=ax.get_xaxis_transform())


# ═══════════════ Panel a: 计数条图（谱系顺序） ═══════════════
fig, (axa, axb) = plt.subplots(
    1, 2, figsize=(11.8, 5.1), gridspec_kw={"width_ratios": [5, 7]})
x = np.arange(len(OUTFLOW))
w = 0.38
level_spans(axa, 1.0, 0.0)
b1 = axa.bar(x - w / 2, cnt["up"], w, color=POS, label="up (FDR<0.05)", zorder=3)
b2 = axa.bar(x + w / 2, cnt["down"], w, color=NEG, label="down (FDR<0.05)", zorder=3)
ymax = max(cnt["up"].max(), cnt["down"].max(), 6)
for b in list(b1) + list(b2):
    h = b.get_height()
    if h > 0:
        axa.text(b.get_x() + b.get_width() / 2, h + 0.15, f"{int(h)}",
                 ha="center", va="bottom", fontsize=6, zorder=4)
# 层级色带（a 面板只留色带；层级名在 b 面板标注一次，避免与图例重叠）
axa.set_xticks(x)
axa.set_xticklabels([f"{s}\n{frac[s]*100:.0f}%" for s in OUTFLOW], fontsize=6)
axa.set_yticks(np.arange(0, ymax + 1, 5 if ymax > 20 else 2))
axa.set_ylim(0, ymax * 1.18)
axa.set_xlim(-0.55, len(OUTFLOW) - 0.45)
axa.set_xlabel("malignant subcluster along SC8 outflow (relapse %); "
               "shading: root | L1 | L2/terminal (PAGA lineage)", fontsize=7)
axa.set_ylabel("significant development-group terms (FDR<0.05)", fontsize=7)
axa.set_title("Term counts flip from up (root) to down (relapse)",
              fontsize=8, loc="left")
axa.legend(frameon=False, fontsize=6.5, loc="upper left", ncol=1)
panel_letter(axa, "a", fontsize=11)
collision_scan(fig)

# ═══════════════ Panel b: 代表术语 NES 热图 ═══════════════
im = axb.imshow(mat, cmap=CMAP, vmin=-vmax, vmax=vmax, aspect="auto")
for i in range(mat.shape[0]):
    for j in range(mat.shape[1]):
        v = mat[i, j]
        if np.isnan(v):
            continue
        star = "*" if smat[i, j] else ""
        axb.text(j, i, f"{v:+.1f}{star}", ha="center", va="center", fontsize=5.6,
                 color="white" if abs(v) > 0.45 * vmax else "black")
# 组分隔线
for brk in group_breaks:
    axb.axhline(brk - 0.5, color="#999999", lw=0.9)
# 层级文字标签（b 面板色带被 imshow 覆盖，省略；层级色带在 a 面板已表达）
for lv, (x0, x1) in [(0, (-0.5, 0.5)), (1, (0.5, 3.5)), (2, (3.5, 7.5))]:
    axb.text((x0 + x1) / 2, -1.5, LEVEL_NAMES[lv], ha="center", va="center",
             fontsize=6, color="#555555")
axb.set_xticks(range(len(OUTFLOW)))
axb.set_xticklabels([f"{s}\n{frac[s]*100:.0f}%" for s in OUTFLOW], fontsize=6)
axb.set_yticks(range(len(TERMS)))
axb.set_yticklabels([t[3] for t in TERMS], fontsize=5.8)
axb.tick_params(axis="x", length=0)
axb.tick_params(axis="y", length=0)
axb.set_title("NES of 16 curated neural-dev programs across the outflow (* FDR<0.05)",
              fontsize=8, loc="left")
panel_letter(axb, "b", fontsize=11)
cax = fig.add_axes([0.90, 0.10, 0.012, 0.20])
cb = fig.colorbar(im, cax=cax)
cb.set_label("GSEA NES", fontsize=6.5)
cb.ax.tick_params(labelsize=5.5)

fig.suptitle("Neural-development programs direction-shift along the SC8 outflow: pro-neural/axon-growth "
             "programs up in the quiescent root (SC8) are depleted toward relapse (SC7), "
             "while terminal SC13 retains only neurotrophin signaling (independent fgsea v2)",
             fontsize=9, y=0.995)
plt.subplots_adjust(wspace=1.0, top=0.86, bottom=0.15, left=0.065, right=0.885)
collision_scan(fig)

# 保存
fig.savefig(FIG / "56_neural_dev_lineage_shift_independent_v1.png", dpi=300,
            bbox_inches="tight", facecolor="white")
fig.savefig(STAGE / "56_neural_dev_lineage_shift_independent_v1.png", dpi=300,
            bbox_inches="tight", facecolor="white")
fig.savefig(STAGE / "56_neural_dev_lineage_shift_independent_v1.pdf",
            bbox_inches="tight", facecolor="white")
collision_scan(fig)
print("56 saved", flush=True)

# QA 裁剪（临时，QA 后删除）
img = Image.open(FIG / "56_neural_dev_lineage_shift_independent_v1.png")
W, H = img.size
# 面板 a / b 分界：gridspec 5:7 + left margin，粗略按像素比例 0.415
cut = int(W * 0.415)
img.crop((0, 0, cut, H)).save(FIG / "_tmp_56_panel_a.png")
img.crop((cut, 0, W, H)).save(FIG / "_tmp_56_panel_b.png")
print("crops saved", flush=True)
print("done", flush=True)
