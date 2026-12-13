"""
figure_sc8_senescence_hub_v3.py
================================
SC8 衰老 hub 综合论证图 (4 面板)

Panel a: 多维 hub 评分 — 4 项标准化指标雷达/条形 (SC8 全维度高)
Panel b: 核心衰老细胞 (p21高+Ki67低) 各 SC 比例, SC8 高亮 (1.6x 富集)
Panel c: PAGA 网络, SC8 高亮为拓扑枢纽 (加权度 #2)
Panel d: 时序演变 — Treat 期 SC8 存活 50% (治疗诱导衰老抵抗池)

输出: figures/enrichment/sc8_senescence_hub_{a-d}.png/pdf + 综合图
"""
import scanpy as sc
import pandas as pd
import numpy as np
import os
import networkx as nx
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from pathlib import Path
import warnings
warnings.filterwarnings("ignore")

PROJECT = Path(r"D:\wisp-sci\ScMice\newAnno")
H5AD = PROJECT / "stage01_qc_integration" / "outputs" / "rds" / "malignant_subset_v3.h5ad"
FIG = PROJECT / "figures" / "enrichment"
STAGE06_PDF = PROJECT / "stage06_malignant_subcluster" / "outputs" / "enrichment" / "figures" / "enrichment"
os.makedirs(FIG, exist_ok=True)
os.makedirs(STAGE06_PDF, exist_ok=True)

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
    apply_figure_style()
except Exception:
    pass

SC8_COLOR = "#8E44AD"   # SC8 hub 紫色 (unified)
SC8_DARK = "#5B2C6F"
OTHER_COLOR = "#B0B0B0"
STAGE_ORDER = ["WT", "CIN", "Treat", "Relapse"]
GROUP_COLORS = {"WT": "#4DBBD5", "CIN": "#E64B35", "Treat": "#F39B7F", "Relapse": "#00A087"}

def save_fig(fig, name):
    for ext in ["png", "pdf"]:
        fig.savefig(STAGE06_PDF / f"{name}.{ext}", dpi=300, bbox_inches="tight",
                    facecolor="white", edgecolor="none")
    fig.savefig(FIG / f"{name}.png", dpi=300, bbox_inches="tight",
                facecolor="white", edgecolor="none")
    plt.close(fig)
    print(f"  saved {name}", flush=True)

print("Loading...")
ad = sc.read_h5ad(H5AD)
obs = ad.obs
sc_order = sorted(obs["malig_subcluster"].unique(), key=lambda x: int(x.replace("SC", "")))
SC8_IDX = sc_order.index("SC8")

# ── 计算所有指标 (与 sc8_hub_score.py 一致) ──
obs["Mki67_expr"] = ad[:, "Mki67"].X.toarray().flatten()
obs["Cdkn1a_expr"] = ad[:, "Cdkn1a"].X.toarray().flatten()
obs["Mki67_z"] = (obs["Mki67_expr"] - obs["Mki67_expr"].mean()) / obs["Mki67_expr"].std()
obs["Cdkn1a_z"] = (obs["Cdkn1a_expr"] - obs["Cdkn1a_expr"].mean()) / obs["Cdkn1a_expr"].std()
obs["arrest_z"] = obs["Cdkn1a_z"] - obs["Mki67_z"]
thr_arrest = obs["arrest_z"].quantile(0.8)
obs["core_sen"] = obs["arrest_z"] > thr_arrest

arrest_by_sc = obs.groupby("malig_subcluster")["arrest_z"].median()
sen_pct_by_sc = obs.groupby("malig_subcluster")["core_sen"].mean() * 100
conn = ad.uns["paga"]["connectivities"].toarray()
conn_df = pd.DataFrame(conn, index=sc_order, columns=sc_order)
degree_by_sc = conn_df.sum(axis=1)
treat_n = obs[obs["progression_stage_v4"] == "Treat"].groupby("malig_subcluster").size().reindex(sc_order, fill_value=0)
treat_total = obs[obs["progression_stage_v4"] == "Treat"].shape[0]
treat_frac_by_sc = treat_n / treat_total * 100

metrics = pd.DataFrame({
    "Cell-cycle arrest": arrest_by_sc,
    "Core-senescent cells %": sen_pct_by_sc,
    "PAGA connectivity": degree_by_sc,
    "Treat survival %": treat_frac_by_sc,
})
# z-score for radar/bars
mz = metrics.copy()
for c in metrics.columns:
    mz[c] = (metrics[c] - metrics[c].mean()) / metrics[c].std()

# ═══════════════════════════════════════════════════════════
# a) 四维条形图 — SC8 vs 其他 SC (z-score)
# ═══════════════════════════════════════════════════════════
fig, ax = plt.subplots(figsize=(10, 4.5))
x = np.arange(len(metrics.columns))
width = 0.35
others_z = mz.drop(index="SC8").mean(axis=0)
bars8 = ax.bar(x - width/2, mz.loc["SC8"].values, width, color=SC8_COLOR,
               edgecolor="white", label="SC8 (hub)")
bars_other = ax.bar(x + width/2, others_z.values, width, color="#C8C8C8",
                    edgecolor="white", label="Other SCs (mean)")
for i, v in enumerate(mz.loc["SC8"].values):
    ax.text(i - width/2, v + 0.08, f"{v:.2f}", ha="center", fontsize=9,
            fontweight="bold", color=SC8_DARK)
ax.axhline(0, color="#888888", lw=0.6)
ax.set_xticks(x)
ax.set_xticklabels(metrics.columns, fontsize=10)
ax.set_ylabel("Z-score", fontsize=10)
ax.set_title("(a) SC8 scores high on ALL four senescence-hub criteria", fontsize=11, fontweight="bold")
ax.legend(fontsize=8, frameon=False)
ax.spines[["top", "right"]].set_visible(False)
save_fig(fig, "sc8_senescence_hub_a")

# ═══════════════════════════════════════════════════════════
# b) 核心衰老细胞比例 (条形, SC8 高亮)
# ═══════════════════════════════════════════════════════════
fig, ax = plt.subplots(figsize=(10, 4.5))
vals = sen_pct_by_sc.reindex(sc_order)
colors = [SC8_COLOR if s == "SC8" else "#C8C8C8" for s in sc_order]
bars = ax.bar(range(len(sc_order)), vals.values, color=colors, edgecolor="white", width=0.8)
ax.axhline(20.0, color="#E64B35", ls="--", lw=1, label="global 20%")
for i, v in enumerate(vals.values):
    if sc_order[i] == "SC8":
        ax.text(i, v + 1.5, f"{v:.1f}%", ha="center", fontsize=10, fontweight="bold", color=SC8_DARK)
    elif v > 22:
        ax.text(i, v + 1, f"{v:.0f}", ha="center", fontsize=7, color="#555555")
ax.set_xticks(range(len(sc_order)))
ax.set_xticklabels(sc_order, rotation=90, fontsize=8)
ax.set_ylabel("% core-senescent cells", fontsize=10)
ax.set_title("(b) SC8 enriches core-senescent cells (p21-high / Ki67-low, 1.6×)", fontsize=11, fontweight="bold")
ax.legend(fontsize=8, frameon=False)
ax.spines[["top", "right"]].set_visible(False)
save_fig(fig, "sc8_senescence_hub_b")

# ═══════════════════════════════════════════════════════════
# c) PAGA 网络 (SC8 高亮 hub)
# ═══════════════════════════════════════════════════════════
fig, ax = plt.subplots(figsize=(9, 8))
G = nx.from_pandas_adjacency(conn_df)
pos = nx.spring_layout(G, seed=42, k=0.6, iterations=250)
dom_stage = obs.groupby("malig_subcluster")["progression_stage_v4"].agg(lambda x: x.mode().iloc[0])
node_colors = [GROUP_COLORS[dom_stage[s]] if s != "SC8" else SC8_COLOR for s in sc_order]
node_sizes = [120 + int((obs["malig_subcluster"] == s).sum()) * 0.018 for s in sc_order]
for u, v in G.edges():
    w = G[u][v]["weight"]
    if w < 0.3:
        continue
    is8 = (u == "SC8") or (v == "SC8")
    nx.draw_networkx_edges(G, pos, edgelist=[(u, v)],
                           width=w * 3.0 if is8 else w * 1.5,
                           alpha=0.8 if is8 else 0.2,
                           edge_color=SC8_COLOR if is8 else "#BBBBBB", ax=ax)
nonhub = [s for s in sc_order if s != "SC8"]
nx.draw_networkx_nodes(G, pos, nodelist=nonhub,
                       node_size=[node_sizes[sc_order.index(s)] for s in nonhub],
                       node_color=[node_colors[sc_order.index(s)] for s in nonhub],
                       edgecolors="white", linewidths=1, alpha=0.8, ax=ax)
nx.draw_networkx_nodes(G, pos, nodelist=["SC8"], node_size=[node_sizes[SC8_IDX] * 1.5],
                       node_color=[SC8_COLOR], edgecolors=SC8_DARK, linewidths=2.2, ax=ax)
for s in sc_order:
    lw = 2.0 if s == "SC8" else 0.5
    ax.text(pos[s][0], pos[s][1] + 0.05, s, ha="center", va="center",
            fontsize=9.5 if s == "SC8" else 7.5,
            fontweight="bold" if s == "SC8" else "normal",
            bbox=dict(boxstyle="round,pad=0.18", fc="white",
                      ec=SC8_DARK if s == "SC8" else "#CCCCCC", lw=lw, alpha=0.95))
ax.set_xticks([]); ax.set_yticks([])
ax.set_title("(c) SC8 is a PAGA topology hub (weighted degree #2/16)", fontsize=11, fontweight="bold")
stage_handles = [mpatches.Patch(color=GROUP_COLORS[s], label=s) for s in STAGE_ORDER]
ax.legend(handles=stage_handles, loc="lower left", fontsize=8, frameon=False,
          title="Node = dominant stage", title_fontsize=8)
for sp in ax.spines.values():
    sp.set_visible(False)
save_fig(fig, "sc8_senescence_hub_c")

# ═══════════════════════════════════════════════════════════
# d) Treat 期存活 — SC8 治疗抵抗衰老池
# ═══════════════════════════════════════════════════════════
fig, ax = plt.subplots(figsize=(9, 4.5))
treat_frac = treat_frac_by_sc.reindex(sc_order)
colors_d = [SC8_COLOR if s == "SC8" else "#C8C8C8" for s in sc_order]
ax.bar(range(len(sc_order)), treat_frac.values, color=colors_d, edgecolor="white", width=0.8)
for i, v in enumerate(treat_frac.values):
    if v > 0.5:
        ax.text(i, v + 1.2, f"{v:.0f}%", ha="center", fontsize=8, fontweight="bold",
                color=SC8_DARK if sc_order[i] == "SC8" else "#555555")
ax.set_xticks(range(len(sc_order)))
ax.set_xticklabels(sc_order, rotation=90, fontsize=8)
ax.set_ylabel("% of surviving malignant cells", fontsize=10)
ax.set_title("(d) SC8 is the dominant survivor of treatment (50% of Treat cells)", fontsize=11, fontweight="bold")
ax.spines[["top", "right"]].set_visible(False)
save_fig(fig, "sc8_senescence_hub_d")

print("DONE")
