"""09_prioritize_cluster.py — 综合评分：判断哪个 cluster 是治疗抵抗 + 复发驱动核心

输入: output/tables/ 下已产出的证据表 (03/05/06/07/08)
维度 (每个 cluster 0-1 归一化, 方向=越大越支持"治疗抵抗+复发驱动"):
  1. relapse_share       cluster 内 Relapse 细胞占比            (复发特异)
  2. relapse_abundance   Relapse 细胞占全部 Relapse 细胞比例     (复发主体)
  3. treat_persistence   Treat 中该 cluster 细胞占全部 Treat 比例 (治疗中存活/抵抗)
  4. novel_like_frac     07 两成分中 Treat/novel-like 占比       (复发新分化)
  5. proliferation       06 增殖评分 (≥0 方向)                  (增殖复活/驱动)
  6. cin70               06 CIN70 评分                          (CIN 驱动)
  7. senescence          06 SenMayo 评分                        (衰老+治疗抵抗)
  8. dpt_median          DPT 中位数 (拟时序晚期)                 (进展后期)
  9. velocity_out        velocity 流出到其他群概率 (1-对角线)    (状态转变活跃/驱动)
权重: 复发特异0.15 + 复发主体0.15 + 治疗存活0.15 + novel0.10 + 增殖0.15 + CIN70 0.10 + 衰老0.10 + DPT 0.05 + velocity 0.05
输出: tables/09_prioritize_score.csv, figures/09_*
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
os.makedirs(TAB, exist_ok=True)

WEIGHTS = {
    "relapse_share": 0.15,
    "relapse_abundance": 0.15,
    "treat_persistence": 0.15,
    "novel_like_frac": 0.10,
    "proliferation": 0.15,
    "cin70": 0.10,
    "senescence": 0.10,
    "dpt_median": 0.05,
    "velocity_out": 0.05,
}

# ---------------- load evidence tables ----------------
counts = pd.read_csv(os.path.join(TAB, "03_cell_counts_time_by_cluster.csv"), index_col=0)
scores = pd.read_csv(os.path.join(TAB, "06_scores_summary_per_cluster.csv"), index_col=0)
dpt = pd.read_csv(os.path.join(TAB, "05_dpt_summary_per_cluster.csv"), index_col=0)
sim = pd.read_csv(os.path.join(TAB, "07_cluster_similarity_to_states.csv"), index_col=0)
tc = pd.read_csv(os.path.join(TAB, "07_relapse_two_component_by_cluster.csv"), index_col=0)
trans = pd.read_csv(os.path.join(TAB, "08_cluster_transition_matrix.csv"), index_col=0)

clusters = sorted(counts.columns.astype(str), key=int)
n = len(clusters)
tot_rel = counts.loc["Relapse"].sum()
tot_treat = counts.loc["Treat"].sum()

# 统一索引为字符串（各表读出后 index 类型可能不同）
for df in (scores, dpt, sim, tc):
    df.index = df.index.astype(str)
trans.index = trans.index.astype(str)
trans.columns = trans.columns.astype(str)

# ---------------- per-dimension raw values ----------------
raw = pd.DataFrame(index=clusters)
raw["relapse_share"] = (counts.loc["Relapse"] / counts.sum(axis=0) * 100).astype(float)
raw["relapse_abundance"] = (counts.loc["Relapse"] / tot_rel * 100).astype(float)
raw["treat_persistence"] = (counts.loc["Treat"] / tot_treat * 100).astype(float)
raw["novel_like_frac"] = tc["Treat/novel-like"] / tc["n"] * 100
raw["proliferation"] = scores["score_PROLIFERATION"].astype(float)
raw["cin70"] = scores["score_CIN70_CORE"].astype(float)
raw["senescence"] = scores["score_SAUL_SEN_MAYO"].astype(float)
raw["dpt_median"] = dpt["dpt_median"].astype(float)
raw["velocity_out"] = 1.0 - np.diag(trans.values)

# ---------------- normalize to 0-1 (direction: higher = more driver-like) ----------------
def norm01(s):
    lo, hi = s.min(), s.max()
    if hi - lo < 1e-12:
        return pd.Series(0.5, index=s.index)
    return (s - lo) / (hi - lo)

norm = pd.DataFrame(index=clusters)
for col in raw.columns:
    norm[col] = norm01(raw[col])

# ---------------- weighted total ----------------
norm["total_score"] = sum(norm[c] * w for c, w in WEIGHTS.items())
norm["raw_total"] = sum(raw[c] * w for c, w in WEIGHTS.items())
rank = norm.sort_values("total_score", ascending=False)
rank.to_csv(os.path.join(TAB, "09_prioritize_score.csv"))

# per-cluster key info for interpretation
rank["n_cells"] = counts.sum(axis=0).astype(int)
rank["dominant_time"] = counts.idxmax(axis=0)
rank["relapse_pct"] = raw["relapse_share"].round(1)
rank["novel_pct"] = raw["novel_like_frac"].round(1)

print("\n=== Prioritization score (weighted, 0-1) ===")
show_cols = ["total_score", "relapse_share", "relapse_abundance", "treat_persistence",
             "novel_like_frac", "proliferation", "cin70", "senescence", "dpt_median", "velocity_out"]
print(rank[show_cols].round(3).to_string())
print("\n[interpretation table]")
print(rank[["total_score", "n_cells", "dominant_time", "relapse_pct", "novel_pct"]].round(3).to_string())

# ---------------- figures ----------------
# 1) horizontal bar of total score
fig, ax = plt.subplots(figsize=(6.5, 4.8))
order = rank.index.tolist()
colors = plt.cm.Reds(np.linspace(0.35, 0.95, n))
ax.barh(range(n), rank["total_score"].values[::-1],
        color=colors[::-1], edgecolor="black", linewidth=0.4)
ax.set_yticks(range(n))
ax.set_yticklabels([f"C{c}" for c in order[::-1]], fontsize=9)
ax.set_xlabel("Weighted driver score (0-1)")
ax.set_title("Cluster prioritization: treatment resistance + relapse driver", fontsize=10.5)
for i, v in enumerate(rank["total_score"].values[::-1]):
    ax.text(v + 0.005, i, f"{v:.2f}", va="center", fontsize=8)
ax.set_xlim(0, 1.0)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "09_prioritize_total_score.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 2) heatmap of normalized dimensions by cluster (ranked)
fig, ax = plt.subplots(figsize=(8.5, 4.6))
mat = norm.loc[order, [c for c in WEIGHTS]].values
im = ax.imshow(mat, aspect="auto", cmap="Reds", vmin=0, vmax=1)
ax.set_yticks(range(n)); ax.set_yticklabels([f"C{c}" for c in order], fontsize=8)
ax.set_xticks(range(len(WEIGHTS)))
ax.set_xticklabels([c.replace("_", " ") for c in WEIGHTS], fontsize=7, rotation=30, ha="right")
ax.set_title("Driver evidence dimensions (normalized 0-1, ranked by total)", fontsize=10.5)
fig.colorbar(im, ax=ax, shrink=0.8, label="normalized score")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "09_dimension_heatmap.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 3) radar chart for top-3 candidates
top3 = order[:3]
fig, ax = plt.subplots(figsize=(7, 7), subplot_kw=dict(polar=True))
dims = list(WEIGHTS.keys())
angles = np.linspace(0, 2 * np.pi, len(dims), endpoint=False).tolist()
angles += angles[:1]
for cl in top3:
    vals = norm.loc[cl, dims].tolist()
    vals += vals[:1]
    ax.plot(angles, vals, lw=1.8, label=f"C{cl}", marker="o", markersize=3)
    ax.fill(angles, vals, alpha=0.08)
ax.set_xticks(angles[:-1])
ax.set_xticklabels([d.replace("_", "\n") for d in dims], fontsize=7)
ax.set_ylim(0, 1)
ax.set_title("Top-3 candidate driver clusters (radar)", fontsize=11, pad=20)
ax.legend(frameon=False, loc="upper right", bbox_to_anchor=(1.25, 1.1), fontsize=9)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "09_radar_top3.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

print("\nDONE 09_prioritize_cluster")
