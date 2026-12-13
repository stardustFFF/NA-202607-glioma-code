"""
figure_44a_gsea_senescence_custom_v3.py
========================================
GSEA_Senescence_Custom (V3) 汇总图 44a:
  A. NES 热图 (19 组 SC0-SC15+C0/C6/C7 × 5 定制衰老基因集, 蓝-白-红, 语义零=0)
  B. 显著条目点图 (-log10 FDR, FDR<0.05 标注)
  C. 组成背景: 各亚簇四阶段构成百分比堆叠条 (unified_palette 阶段色)

输入:
  - enrichment/GSEA_Senescence_Custom/cluster_*_GSEA_SenescenceCustom.csv
  - results/tables/02_malig_subcluster_x_group_pct.csv

输出:
  - figures/44a_gsea_senescence_custom_nes_v3.png/.pdf   (newAnno/figures + stage06 outputs/figures)
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap

sys.path.insert(0, r"D:\wisp-sci\ScMice\analysis\scripts")
from unified_palette import GROUP_ORDER, GROUP_COLORS

PROJ = Path(r"D:\wisp-sci\ScMice")
GSEA_DIR = PROJ / "newAnno" / "stage06_malignant_subcluster" / "outputs" / "enrichment" / "GSEA_Senescence_Custom"
FIGS = PROJ / "newAnno" / "figures"
STAGE_FIGS = PROJ / "newAnno" / "stage06_malignant_subcluster" / "outputs" / "figures"
FIGS.mkdir(exist_ok=True); STAGE_FIGS.mkdir(parents=True, exist_ok=True)

CLUSTERS = [f"SC{i}" for i in range(16)] + ["C0", "C6", "C7"]
TERMS = ["SenMayo", "SenCombined", "SASP", "SenClassic", "CellAge_Up"]
NLAB = {"SenMayo": "n=81", "SenCombined": "n=86", "SASP": "n=22",
        "SenClassic": "n=8", "CellAge_Up": "n=153"}

# ── load ──
rows = []
for f in sorted(GSEA_DIR.glob("cluster_*_GSEA_SenescenceCustom.csv")):
    df = pd.read_csv(f)
    df["Cluster"] = f.name.split("_")[1]
    rows.append(df)
res = pd.concat(rows, ignore_index=True)
nes_mat = res.pivot(index="Cluster", columns="Term", values="NES").reindex(index=CLUSTERS, columns=TERMS)
fdr_mat = res.pivot(index="Cluster", columns="Term", values="FDR q-val").reindex(index=CLUSTERS, columns=TERMS)

comp = pd.read_csv(PROJ / "results" / "tables" / "02_malig_subcluster_x_group_pct.csv")
comp = comp.set_index("malig_subcluster").reindex([str(i) for i in range(16)])
comp.columns = [c if c != "Wildtype" else "Wildtype" for c in comp.columns]

# ── style ──
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "axes.linewidth": 0.8,
})
cmap = LinearSegmentedColormap.from_list(
    "nes_bwr", ["#4B8BC0", "#F2F2F2", "#C65F64"])  # 项目富集图 NES 约定色
norm = TwoSlopeNorm(vmin=-3.0, vcenter=0.0, vmax=3.0)

fig = plt.figure(figsize=(11.5, 9.2))
gs = fig.add_gridspec(1, 3, width_ratios=[2.6, 1.35, 1.15], wspace=0.52,
                      left=0.085, right=0.985, top=0.90, bottom=0.09)

# ══ Panel A: NES heatmap ══
axA = fig.add_subplot(gs[0, 0])
im = axA.imshow(nes_mat.values, cmap=cmap, norm=norm, aspect="auto")
axA.set_xticks(range(len(TERMS)))
axA.set_xticklabels([f"{t}\n{NLAB[t]}" for t in TERMS], fontsize=8)
axA.xaxis.set_ticks_position("top"); axA.xaxis.set_label_position("top")
axA.set_yticks(range(len(CLUSTERS)))
ylabels = []
for c in CLUSTERS:
    star = ""
    if c == "SC12": star = "  ● senescence hub"
    elif c == "SC8": star = "  ○ quiescent pool"
    ylabels.append(c + star)
axA.set_yticklabels(ylabels, fontsize=8)
for i, cl in enumerate(CLUSTERS):
    for j, t in enumerate(TERMS):
        v = nes_mat.iloc[i, j]; q = fdr_mat.iloc[i, j]
        if np.isnan(v):
            continue
        txt_color = "#333333" if abs(v) < 1.9 else "white"
        sig = q < 0.05
        weight = "bold" if sig else "normal"
        axA.text(j, i, f"{v:.2f}", ha="center", va="center",
                 fontsize=7.6, color=txt_color, fontweight=weight)
# 高亮 hub 行框
for hub_row, col in [(CLUSTERS.index("SC12"), "#E64B35"), (CLUSTERS.index("SC8"), "#C46BAE")]:
    axA.add_patch(plt.Rectangle((-0.5, hub_row - 0.5), len(TERMS), 1,
                                fill=False, edgecolor=col, lw=1.8))
cb = fig.colorbar(im, ax=axA, fraction=0.045, pad=0.02, shrink=0.75)
cb.set_label("NES", fontsize=8); cb.ax.tick_params(labelsize=7)
axA.set_title("Custom senescence gene-set GSEA (gseapy.prerank, n_perm=1000)",
              fontsize=10, loc="left")

# ══ Panel B: significance dotplot ══
axB = fig.add_subplot(gs[0, 1])
sig_mask = fdr_mat < 0.05
nl = -np.log10(np.clip(fdr_mat.values.astype(float), 1e-4, None))
sc_sizes = 14 + 66 * np.clip(nl / np.nanmax(nl), 0, 1)
for j, t in enumerate(TERMS):
    for i, cl in enumerate(CLUSTERS):
        if np.isnan(nl[i, j]):
            continue
        is_sig = bool(sig_mask.iloc[i, j])
        axB.scatter(i, j,
                    s=sc_sizes[i, j] * 0.62,
                    facecolor="#C65F64" if is_sig else "#BFC7CD",
                    edgecolor="#8A2F32" if is_sig else "#9AA3AA",
                    linewidth=0.7 if is_sig else 0.4, zorder=3)
axB.set_yticks(range(len(TERMS))); axB.set_yticklabels(TERMS, fontsize=8)
axB.invert_yaxis()
axB.set_xticks(range(len(CLUSTERS)))
axB.set_xticklabels(CLUSTERS, rotation=90, fontsize=7.5)
axB.set_xlabel("Malignant group", fontsize=9)
axB.set_xlim(-0.7, len(CLUSTERS) - 0.3)
axB.spines[["top", "right"]].set_visible(False)
axB.set_title("Significance (dot size = $-\\log_{10}$FDR)\nred = FDR < 0.05",
              fontsize=9, loc="left")

# ══ Panel C: stage composition background ══
axC = fig.add_subplot(gs[0, 2])
x = np.arange(16)
bottom = np.zeros(16)
for g in GROUP_ORDER:
    vals = comp[g].values.astype(float)
    axC.bar(x, vals, bottom=bottom, width=0.78,
            color=GROUP_COLORS[g], label=g, edgecolor="white", linewidth=0.3)
    bottom += vals
axC.set_xticks(x); axC.set_xticklabels([f"SC{i}" for i in range(16)], rotation=90, fontsize=7.5)
axC.set_ylabel("% of cells", fontsize=9)
axC.set_ylim(0, 100)
axC.legend(frameon=False, fontsize=7.5, loc="upper left", bbox_to_anchor=(0, 1.02),
           handlelength=1.0, handleheight=0.9, labelspacing=0.25)
axC.spines[["top", "right"]].set_visible(False)
axC.set_title("Subclone stage composition\n(V3, all malignant cells)", fontsize=9, loc="left")

out_png = FIGS / "44a_gsea_senescence_custom_nes_v3.png"
fig.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
fig.savefig(STAGE_FIGS / out_png.name, dpi=300, bbox_inches="tight", facecolor="white")
fig.savefig(STAGE_FIGS / (out_png.stem + ".pdf"), bbox_inches="tight", facecolor="white")
print("saved:", out_png)
print("DONE")
