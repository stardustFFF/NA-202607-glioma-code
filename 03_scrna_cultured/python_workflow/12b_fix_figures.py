"""12b_fix_figures.py — 修复 12 模块两张图的缺陷（重绘，不重算分析）
1) 富集热图: x 轴库标签重叠 -> 垂直旋转 + 加大列间距
2) velocity 流向图: 补充 rest(Treat) 同期对照条 (数据在 12_seneac_velocity_outflow.csv 已含 rest_Treat)
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "/home/user/smzy_cell_scRNA"
OUT = os.path.join(ROOT, "pyScCell", "output")
FIG = os.path.join(OUT, "figures")
TAB = os.path.join(OUT, "tables")
os.makedirs(FIG, exist_ok=True)

# ---------------- 1) enrichment heatmap ----------------
ORA_LIBS_FILES = {
    "KEGG": "12_enrichr_KEGG_2021_Human.csv",
    "Reactome": "12_enrichr_Reactome_2022.csv",
    "GO_BP": "12_enrichr_GO_Biological_Process_2023.csv",
    "Hallmark": "12_enrichr_MSigDB_Hallmark_2020.csv",
}
ora_plots = []
for lib, f in ORA_LIBS_FILES.items():
    p = os.path.join(TAB, f)
    if not os.path.exists(p):
        print(f"skip missing {f}")
        continue
    r = pd.read_csv(p)
    r["Adjusted P-value"] = pd.to_numeric(r["Adjusted P-value"], errors="coerce")
    r = r.sort_values("Adjusted P-value").head(10).copy()
    r["-log10padj"] = -np.log10(r["Adjusted P-value"].clip(lower=1e-300))
    r["library"] = lib
    ora_plots.append(r)
plot = pd.concat(ora_plots, ignore_index=True)
terms = list(dict.fromkeys(plot["Term"].tolist()))[::-1]
libs = plot["library"].unique().tolist()
mat = plot.pivot_table(index="Term", columns="library", values="-log10padj", aggfunc="max").reindex(terms).fillna(0)
mat = mat.reindex(columns=libs)

fig, ax = plt.subplots(figsize=(8.5, 0.32 * len(terms) + 1.8))
im = ax.imshow(mat.values, aspect="auto", cmap="Reds", vmin=0,
               vmax=max(2.0, np.nanmax(mat.values)))
ax.set_xticks(range(len(libs)))
ax.set_xticklabels(libs, fontsize=9, rotation=45, ha="right", rotation_mode="anchor")
ax.set_yticks(range(len(terms)))
ax.set_yticklabels(terms, fontsize=7)
ax.set_title("Sene+AC subclone marker enrichment (top10 per library, -log10 adj p)", fontsize=10)
fig.colorbar(im, ax=ax, shrink=0.7, label="-log10 adjusted p-value")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "12_enrichr_dotplot.png"), dpi=300, bbox_inches="tight")
plt.close(fig)
print("fixed 12_enrichr_dotplot.png")

# ---------------- 2) velocity outflow with rest(Treat) ----------------
flow = pd.read_csv(os.path.join(TAB, "12_seneac_velocity_outflow.csv"))
print("flow cols:", list(flow.columns))
fig, ax = plt.subplots(figsize=(8.5, 4.8))
x = np.arange(len(flow))
w = 0.22
ax.bar(x - 1.5 * w, flow["Sene+AC"], width=w, label="Sene+AC (all)", color="#8C2D2D", alpha=0.85)
ax.bar(x - 0.5 * w, flow["rest"], width=w, label="rest (all)", color="#9E9E9E", alpha=0.85)
ax.bar(x + 0.5 * w, flow["Sene+AC_Treat"], width=w, label="Sene+AC (Treat)", color="#E64B35", alpha=0.9)
ax.bar(x + 1.5 * w, flow["rest_Treat"], width=w, label="rest (Treat)", color="#B0BEC5", alpha=0.9)
ax.set_xticks(x)
ax.set_xticklabels(flow["target"], fontsize=8)
ax.set_xlabel("Target cluster")
ax.set_ylabel("Outgoing velocity probability")
ax.set_title("Velocity outflow: Sene+AC vs rest (all & Treat-period)", fontsize=11)
ax.legend(frameon=False, fontsize=8, loc="upper right", ncol=2)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "12_seneac_velocity_outflow.png"), dpi=300, bbox_inches="tight")
plt.close(fig)
print("fixed 12_seneac_velocity_outflow.png")
print("DONE 12b")
