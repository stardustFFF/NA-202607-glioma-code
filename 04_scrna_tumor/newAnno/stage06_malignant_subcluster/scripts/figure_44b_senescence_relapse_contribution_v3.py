"""
figure_44b_senescence_relapse_contribution_v3.py
=================================================
44b: 衰老→复发贡献故事图 (V3), 4 面板 (180mm 双行):

  a) Treat 瓶颈幸存者构成条形图 — n=80, SC8=50% (Fisher OR=18.0, p=1.1e-29)
     对照条: 全体恶性区 SC8 基线占比 5.3%
  b) SC8/SC1/SC12 阶段轨迹双轴折线 — 左轴细胞数(log), 右轴 p21/Gadd45b expmean
     (SC8: p21↓再活化 + Gadd45b↑; SC12: SASP 持续)
  c) SC12@Relapse SASP-high 归属 — 31.5% vs 背景 6.7% (≈4.7×)
  d) 复发期恶性构成 + 衰老遗产线标注 — SC0/SC3/SC7/SC13 主体 + SC8/SC12

输入:
  newAnno/stage01_qc_integration/outputs/rds/malignant_subset_v3.h5ad
输出:
  newAnno/figures/44b_senescence_relapse_contribution_v3.png/.pdf
  newAnno/stage06_malignant_subcluster/outputs/figures/ 同名 PNG/PDF
"""
import sys
from pathlib import Path
import warnings
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

warnings.filterwarnings("ignore")
sys.path.insert(0, r"D:\wisp-sci\ScMice\analysis\scripts")
from unified_palette import GROUP_ORDER, GROUP_COLORS, SUB_CLUSTER_COLORS, NEFTEL_ORDER, NEFTEL_COLORS

PROJ = Path(r"D:\wisp-sci\ScMice")
H5AD = PROJ / "newAnno" / "stage01_qc_integration" / "outputs" / "rds" / "malignant_subset_v3.h5ad"
FIGS = PROJ / "newAnno" / "figures"
STAGE_FIGS = PROJ / "newAnno" / "stage06_malignant_subcluster" / "outputs" / "figures"

STAGES = ["WT", "CIN", "Treat", "Relapse"]
STAGE_LAB = {"WT": "WT", "CIN": "CIN", "Treat": "Treat\n(n=80)", "Relapse": "Relapse"}
C_SC8 = "#9467bd"; C_SC12 = "#e377c2"; C_SC1 = "#aec7e8"
GREY = "#BFC7CD"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "axes.linewidth": 0.8,
    "xtick.direction": "out", "ytick.direction": "out",
})

# ══════════ 数据准备 ══════════
ad = sc.read_h5ad(H5AD)
obs = ad.obs.copy()
X = ad.X.toarray() if hasattr(ad.X, "toarray") else np.asarray(ad.X)
var = list(ad.var_names)


def expmean(df_mask):
    """几何均值近似表达 (log-space mean -> linear)."""
    sub = X[np.asarray(df_mask)]
    return float(np.expm1(np.mean(np.log1p(sub))))


gi_p21 = var.index("Cdkn1a"); gi_gadd = var.index("Gadd45b")
obs["p21"] = X[:, gi_p21]; obs["gadd45b"] = X[:, gi_gadd]

stage_share = {}
for st in STAGES:
    m = obs.progression_stage_v4 == st
    vc = obs.loc[m, "malig_subcluster"].value_counts(normalize=True)
    stage_share[st] = vc * 100.0
share_df = pd.DataFrame(stage_share).fillna(0.0)

# 面板b 动态数据
dyn = {}
for s_ in ["SC8", "SC1", "SC12"]:
    sub = obs[obs.malig_subcluster == s_]
    dyn[s_] = pd.DataFrame({
        "n": [ (sub.progression_stage_v4 == st).sum() for st in STAGES],
        "p21": [expmean((sub.progression_stage_v4 == st).values) if False else None for st in STAGES],
    })
for s_ in ["SC8", "SC1", "SC12"]:
    sub = obs[obs.malig_subcluster == s_]
    rows = []
    for st in STAGES:
        m = (sub.progression_stage_v4 == st).values
        rows.append({"n": int(m.sum()),
                     "p21": np.expm1(np.mean(np.log1p(sub.p21.values[m]))),
                     "gadd": np.expm1(np.mean(np.log1p(sub.gadd45b.values[m])))})
    dyn[s_] = pd.DataFrame(rows, index=STAGES)

# 面板c 数据
thr = obs.SASP_score.quantile(0.9)
rel = obs[obs.progression_stage_v4 == "Relapse"]
sasp_high_rel = rel[rel.SASP_score > thr]
attr = sasp_high_rel.malig_subcluster.value_counts(normalize=True) * 100.0
sc12_pct = float(attr.get("SC12", 0.0))
bg_pct = float(share_df["Relapse"].get("SC12", 0.0))  # 复发期构成基线

# ══════════ 版面 ══════════
MM = 1 / 25.4
fig = plt.figure(figsize=(180 * MM, 128 * MM))
gs = fig.add_gridspec(2, 12, height_ratios=[1.0, 1.15], width_ratios=[1] * 12,
                      left=0.065, right=0.985, top=0.93, bottom=0.10,
                      wspace=1.35, hspace=0.62)


def panel_letter(ax, letter, dx=-0.13, dy=1.06, fs=11):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=fs,
            fontweight="bold", va="bottom", ha="left")


def strip(ax, keep=("left", "bottom")):
    for side in ("top", "right", "left", "bottom"):
        ax.spines[side].set_visible(side in keep)


# ══════════ Panel a: bottleneck survivors ══════════
axA = fig.add_subplot(gs[0, 0:5])
cats = ["SC8", "SC12", "SC1", "other"]
t80 = stage_share["Treat"]
vals_treat = [t80.get(c, 0.0) for c in cats]
bg_all = obs.malig_subcluster.value_counts(normalize=True) * 100.0
vals_bg = [bg_all.get(c, 0.0) if c != "other" else 100 - sum(bg_all.get(c, 0.0) for c in cats[:3]) for c in cats]
xpos = np.arange(len(cats)); w = 0.38
colors_map = {"SC8": C_SC8, "SC12": C_SC12, "SC1": C_SC1, "other": GREY}
b1 = axA.bar(xpos - w / 2, vals_treat, w, color=[colors_map[c] for c in cats],
             edgecolor="white", linewidth=0.4,
             label="Treat survivors (n=80)")
b2 = axA.bar(xpos + w / 2, vals_bg, w, facecolor="none",
             edgecolor="#6E7A83", linewidth=1.0, hatch="////",
             label="All malignant cells")
for xi, v in zip(xpos, vals_treat):
    axA.text(xi - w / 2, v + 1.2, f"{v:.0f}%", ha="center", fontsize=7.6, fontweight="bold")
axA.set_xticks(xpos); axA.set_xticklabels(cats, fontsize=8.5)
axA.set_ylabel("% of cells", fontsize=9)
axA.set_ylim(0, max(max(vals_treat), max(vals_bg)) * 1.22)
axA.legend(frameon=False, fontsize=7.6, loc="upper right", handlelength=1.2, handleheight=0.8)
strip(axA)
panel_letter(axA, "a", dx=-0.145)
axA.set_title("TMZ bottleneck enriches quiescent SC8\n(Fisher OR=18.0, p=1.1e-29)",
              fontsize=9, loc="left")

# ══════════ Panel b: trajectories ══════════
axB = fig.add_subplot(gs[0, 5:])
xi = np.arange(len(STAGES))
line_specs = {"SC8": dict(color=C_SC8, ls="-"), "SC12": dict(color=C_SC12, ls="-"), "SC1": dict(color=C_SC1, ls="-")}
for s_, spec in line_specs.items():
    d = dyn[s_]
    axB.plot(xi, d["n"].values, marker="o", ms=4, lw=1.6, color=spec["color"], label=s_)
axB.scatter([2] * 3, [max(dyn[s_]["n"][2], 1) for s_ in line_specs],
            marker="v", s=55, facecolor="white", edgecolor="#333333", lw=0.8, zorder=5)
for i, st in enumerate(STAGES):
    pass  # 期样本量已并入 x 轴标签
axB.set_yscale("symlog", linthresh=10)
axB.set_ylabel("cell count (symlog)", fontsize=9)
axB.set_xticks(xi); axB.set_xticklabels([STAGE_LAB[s_] for s_ in STAGES], fontsize=8.5)
axB.legend(frameon=False, fontsize=8, loc="center right", title="subclone", title_fontsize=7.5)
strip(axB)
panel_letter(axB, "b", dx=-0.115)

# 右轴: p21 & Gadd45b (SC8) + SASP proxy (SC12 用 p21? no—用 gadd+p21 only)
axB2 = axB.twinx()
axB2.plot(xi, dyn["SC8"]["p21"], ls="--", lw=1.2, color=C_SC8, alpha=0.85)
axB2.plot(xi, dyn["SC8"]["gadd"], ls=":", lw=1.2, color=C_SC8, alpha=0.9)
axB2.plot(xi, dyn["SC1"]["p21"], ls="--", lw=1.2, color=C_SC1, alpha=0.9)
axB2.set_ylabel("expmean (right axis)", fontsize=8)
axB2.tick_params(axis="y", labelsize=7.5)
axB2.spines["top"].set_visible(False)
# 注释箭头
axB2.annotate("p21\u2193 reactivation\nGadd45b\u2191", xy=(3, dyn["SC8"]["p21"][3]), xytext=(1.95, 2.05),
              fontsize=7.2, color=C_SC8,
              arrowprops=dict(arrowstyle="-|>", color=C_SC8, lw=0.9))

# 图例补充线型说明 (置于图下方, 避免遮挡曲线); 期样本量并入 x 轴标签
from matplotlib.lines import Line2D
handles = [
    Line2D([], [], color=C_SC8, marker="o", ms=4, lw=1.6, label="SC8 cells"),
    Line2D([], [], color=C_SC12, marker="o", ms=4, lw=1.6, label="SC12 cells"),
    Line2D([], [], color=C_SC1, marker="o", ms=4, lw=1.6, label="SC1 cells"),
    Line2D([], [], color="#666666", ls="--", lw=1.2, label="p21 (right axis)"),
    Line2D([], [], color="#666666", ls=":", lw=1.2, label="Gadd45b (right axis)"),
]
if axB.legend_ is not None:
    axB.legend_.remove()
leg = axB.legend(handles=handles, frameon=False, fontsize=7.0, loc="upper center",
                 bbox_to_anchor=(0.5, -0.30), ncol=3, handlelength=1.6,
                 columnspacing=1.0, labelspacing=0.3)
xt_lab = [f"{st}\nn={int((obs.progression_stage_v4 == st).sum()):,}" for st in STAGES]
axB.set_xticks(xi)
axB.set_xticklabels(xt_lab, fontsize=8.2)
axB.set_title("Senescence-lineage dynamics across stages\n(solid: cell count, dashed/dotted: expmean)",
              fontsize=9, loc="left")

# ══════════ Panel c: SASP-high attribution @ relapse ══════════
axC = fig.add_subplot(gs[1, 0:5])
top_attr = attr.sort_values(ascending=False).head(6)
other = 100 - top_attr.sum()
labels_c = list(top_attr.index) + ["other"]
vals_c = list(top_attr.values) + [other]
cols_c = [SUB_CLUSTER_COLORS.get(l_, "#999999") for l_ in labels_c]
wedges, txts, autos = axC.pie(vals_c, colors=cols_c, startangle=90, counterclock=False,
                               autopct=lambda p: f"{p:.1f}%" if p >= 3.0 else "",
                               pctdistance=0.78, wedgeprops=dict(width=0.42, edgecolor="white", linewidth=1.0),
                               textprops=dict(fontsize=7.4))
autos[0].set_fontweight("bold")
axC.text(0, 0.06, "SASP-high", ha="center", fontsize=9, fontweight="bold")
axC.text(0, -0.14, f"@Relapse\n(top10%, n={len(sasp_high_rel)})", ha="center", fontsize=7.4, color="#555555")
axC.legend(wedges, labels_c, frameon=False, fontsize=7.2, loc="lower center",
           bbox_to_anchor=(0.5, -0.16), ncol=4, columnspacing=0.8, handlelength=0.9)
panel_letter(axC, "c", dx=-0.145)
axC.set_title(f"SASP-high cells @ relapse:\nSC12 {sc12_pct:.1f}% vs {bg_pct:.1f}% baseline (\u2248{sc12_pct/bg_pct:.1f}\u00d7)",
              fontsize=9, loc="left")

# ══════════ Panel d: relapse composition ══════════
axD = fig.add_subplot(gs[1, 5:])
order_d = share_df["Relapse"].sort_values(ascending=False)
main = order_d.head(8)
rest_val = order_d.iloc[8:].sum()
labels_d = list(main.index) + ["other"]
vals_d = list(main.values) + [rest_val]
ypos = np.arange(len(labels_d))[::-1]
cols_d = []
for l_ in labels_d:
    if l_ in ("SC8", "SC12"):
        cols_d.append({"SC8": C_SC8, "SC12": C_SC12}[l_])
    elif l_ == "other":
        cols_d.append(GREY)
    else:
        cols_d.append(SUB_CLUSTER_COLORS.get(l_, "#999999"))
bars = axD.barh(ypos, vals_d, color=cols_d, edgecolor="white", linewidth=0.4, height=0.72)
for yp, v in zip(ypos, vals_d):
    axD.text(v + 0.35, yp, f"{v:.1f}%", va="center", fontsize=7.3)
axD.set_yticks(ypos); axD.set_yticklabels(labels_d, fontsize=8)
axD.set_xlabel("% of Relapse malignant cells", fontsize=9)
axD.set_xlim(0, main.max() * 1.18)
strip(axD)
panel_letter(axD, "d", dx=-0.115)
axD.axvline(bg_pct_of_relapse if False else 0, color="none")  # noop keep style
# 高亮框: 衰老遗产线 (SC8/SC12 可能不在 top8, 需容错)
i_sc8 = labels_d.index("SC8") if "SC8" in labels_d else None
i_sc12 = labels_d.index("SC12") if "SC12" in labels_d else None
for idx_, key_ in ((i_sc8, "SC8"), (i_sc12, "SC12")):
    if idx_ is not None:
        yy = ypos[idx_]
        axD.add_patch(plt.Rectangle((0, yy - 0.42), axD.get_xlim()[1], 0.84,
                                    fill=False, edgecolor=C_SC8 if key_ == "SC8" else C_SC12,
                                    lw=1.2, clip_on=False))
if i_sc8 is not None:
    axD.text(main.max() * 1.02, ypos[i_sc8], "← senescence legacy", fontsize=7.4,
             color="#8A2F32", va="center", style="italic")
axD.set_title("Relapse composition:\nMES-like SC0/SC3/SC7 + neural SC13", fontsize=9, loc="left")
# 衰老遗产线: 若 SC8/SC12 不在 top8, 追加为带真实 y 刻度标签的额外行
extra_rows = [s_ for s_ in ("SC8", "SC12") if s_ not in labels_d]
if extra_rows:
    y_extra = np.arange(len(extra_rows)) + min(ypos) - 1.35
    v_map = share_df["Relapse"]
    for ye, s_ in zip(y_extra, extra_rows):
        v_ = float(v_map.get(s_, 0.0))
        axD.barh(ye, v_, color=C_SC8 if s_ == "SC8" else C_SC12,
                 edgecolor="white", linewidth=0.4, height=0.72)
        axD.text(v_ + 0.35, ye, f"{v_:.1f}%", va="center", fontsize=7.3)
    axD.set_yticks(list(ypos) + list(y_extra))
    axD.set_yticklabels(labels_d + extra_rows, fontsize=8)
    for t_ in axD.get_yticklabels()[-len(extra_rows):]:
        s_ = t_.get_text()
        t_.set_color(C_SC8 if s_ == "SC8" else C_SC12)
    axD.axhspan(min(y_extra) - 0.5, max(y_extra) + 0.5, color="#FDF0F5", zorder=0)
    axD.text(0.98, min(y_extra) - 0.32, "senescence legacy", fontsize=7.6,
             color="#8A2F32", style="italic", ha="right", transform=axD.get_yaxis_transform())
axD.set_ylim(min(ypos) - len(extra_rows) * 1.35 - 0.9 if extra_rows else axD.get_ylim()[0],
             max(ypos) + 0.55)

fig.suptitle("Senescence-to-relapse contribution (malignant compartment, V3 annotation)",
             fontsize=11, y=0.985, fontweight="bold")

out_png = FIGS / "44b_senescence_relapse_contribution_v3.png"
fig.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
fig.savefig(out_png.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
fig.savefig(STAGE_FIGS / out_png.name, dpi=300, bbox_inches="tight", facecolor="white")
fig.savefig((STAGE_FIGS / out_png.name).with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
print("saved:", out_png)
print("DONE")
