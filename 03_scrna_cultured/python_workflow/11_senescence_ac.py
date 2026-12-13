"""11_senescence_ac.py — 检验衰老(SenMayo)与 AC-like(Neftel) 的关联

输入: output/tables/06_scores_per_cell.csv (逐细胞衰老/增殖/CIN 评分)
      output/tables/10_neftel_per_cell.csv (逐细胞 Neftel 四状态评分+分型)
方法:
  1) 按 cell 合并两表
  2) 总体与分阶段 Pearson/Spearman: SenMayo vs neftel_AC / neftel_MES
  3) AC-like 细胞 vs 非 AC 的 SenMayo 差异 (Mann-Whitney U, 效应量)
  4) 双变量二维密度图: SenMayo x neftel_AC, 按 time 着色/分面
  5) 衰老-AC 双高细胞的比例随阶段变化 (与 06 细胞状态划分衔接)
输出: tables/11_*, figures/11_*
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr, mannwhitneyu
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

ROOT = "/home/user/smzy_cell_scRNA"
OUT = os.path.join(ROOT, "pyScCell", "output")
FIG = os.path.join(OUT, "figures")
TAB = os.path.join(OUT, "tables")
os.makedirs(FIG, exist_ok=True)
os.makedirs(TAB, exist_ok=True)

TIME_ORDER = ["WT", "CIN", "Treat", "Relapse"]
TIME_COLORS = {"WT": "#3C5488", "CIN": "#E64B35", "Treat": "#00A087", "Relapse": "#F39B7F"}
AC_COLOR = "#59A14F"
MES_COLOR = "#E15759"

# ---------------- load & merge ----------------
s6 = pd.read_csv(os.path.join(TAB, "06_scores_per_cell.csv"))
s10 = pd.read_csv(os.path.join(TAB, "10_neftel_per_cell.csv"))
print("06 per-cell:", s6.shape, "| 10 per-cell:", s10.shape)

# 两表的细胞标识列是写入时保留的索引列 "Unnamed: 0"
for df_ in (s6, s10):
    idcol = "Unnamed: 0" if "Unnamed: 0" in df_.columns else df_.columns[0]
    df_.rename(columns={idcol: "cell"}, inplace=True)
print("06 id col ok:", "cell" in s6.columns, "| 10 id col ok:", "cell" in s10.columns)

df = pd.merge(s6, s10, on="cell", how="inner", suffixes=("", "_n"))
print("merged:", df.shape)
df["time"] = pd.Categorical(df["time"], categories=TIME_ORDER, ordered=True)

# ---------------- 1) overall & per-time correlations ----------------
rows = []
for t in ["all"] + TIME_ORDER:
    d = df if t == "all" else df[df["time"] == t]
    for target, target_name in [("neftel_AC", "AC"), ("neftel_MES", "MES")]:
        p = pearsonr(d["score_SAUL_SEN_MAYO"], d[target])
        s = spearmanr(d["score_SAUL_SEN_MAYO"], d[target])
        rows.append({
            "time": t, "target": target_name, "n": len(d),
            "pearson_r": p.statistic, "pearson_p": p.pvalue,
            "spearman_rho": s.statistic, "spearman_p": s.pvalue,
        })
corr_df = pd.DataFrame(rows)
corr_df.to_csv(os.path.join(TAB, "11_senmayo_vs_neftel_corr.csv"), index=False)
print("\n[SenMayo vs Neftel correlations]")
print(corr_df.round(4).to_string(index=False))

# ---------------- 2) AC vs non-AC SenMayo difference ----------------
df["is_AC"] = df["neftel_state"] == "AC"
rows2 = []
for t in ["all"] + TIME_ORDER:
    d = df if t == "all" else df[df["time"] == t]
    a = d.loc[d["is_AC"], "score_SAUL_SEN_MAYO"].values
    b = d.loc[~d["is_AC"], "score_SAUL_SEN_MAYO"].values
    if len(a) > 0 and len(b) > 0:
        u = mannwhitneyu(a, b, alternative="two-sided")
        # rank-biserial effect size
        n1, n2 = len(a), len(b)
        eff = 1 - 2 * u.statistic / (n1 * n2)
        rows2.append({"time": t, "n_AC": len(a), "n_nonAC": len(b),
                      "AC_senmayo_median": float(np.median(a)),
                      "nonAC_senmayo_median": float(np.median(b)),
                      "U_p": u.pvalue, "rank_biserial_r": float(eff)})
mw_df = pd.DataFrame(rows2)
mw_df.to_csv(os.path.join(TAB, "11_AC_vs_nonAC_senmayo.csv"), index=False)
print("\n[AC vs non-AC SenMayo (Mann-Whitney)]")
print(mw_df.round(4).to_string(index=False))

# ---------------- 3) two-dim classification: senescence x AC ----------------
q_s = df["score_SAUL_SEN_MAYO"].quantile(0.75)
q_ac = df["neftel_AC"].quantile(0.75)
def quad(r):
    if r["score_SAUL_SEN_MAYO"] >= q_s and r["neftel_AC"] >= q_ac:
        return "Sene+AC"
    if r["score_SAUL_SEN_MAYO"] >= q_s:
        return "Sene only"
    if r["neftel_AC"] >= q_ac:
        return "AC only"
    return "Neither"
df["sene_ac_quad"] = [quad(r) for _, r in df.iterrows()]
QUAD_ORDER = ["Sene+AC", "Sene only", "AC only", "Neither"]
df["sene_ac_quad"] = pd.Categorical(df["sene_ac_quad"], categories=QUAD_ORDER, ordered=True)
ct = pd.crosstab(df["time"], df["sene_ac_quad"])
ct = ct.reindex(columns=QUAD_ORDER).fillna(0).astype(int)
ct_pct = ct.div(ct.sum(axis=1), axis=0) * 100
ct.to_csv(os.path.join(TAB, "11_sene_ac_quad_counts_time.csv"))
ct_pct.to_csv(os.path.join(TAB, "11_sene_ac_quad_pct_time.csv"))
print("\n[senescence x AC quadrant by time]")
print(ct.to_string())
print("\n[%]")
print(ct_pct.round(1).to_string())

# ---------------- figures ----------------
# 1) scatter SenMayo vs neftel_AC, colored by time + marginal
fig, ax = plt.subplots(figsize=(6.8, 5.8))
for t in TIME_ORDER:
    m = (df["time"] == t).values
    ax.scatter(df.loc[m, "score_SAUL_SEN_MAYO"], df.loc[m, "neftel_AC"],
               s=2, c=TIME_COLORS[t], alpha=0.5, label=t, rasterized=True)
# overall fit line
slope, intercept = np.polyfit(df["score_SAUL_SEN_MAYO"], df["neftel_AC"], 1)
xs = np.linspace(df["score_SAUL_SEN_MAYO"].min(), df["score_SAUL_SEN_MAYO"].max(), 50)
ax.plot(xs, slope * xs + intercept, "k--", lw=1.2, label=f"OLS slope={slope:.3f}")
ax.axvline(q_s, color="grey", lw=0.8, ls=":"); ax.axhline(q_ac, color="grey", lw=0.8, ls=":")
ax.set_xlabel("Senescence (SenMayo) score")
ax.set_ylabel("Neftel AC score")
ax.set_title("Senescence vs AC-like score per cell", fontsize=11)
ax.legend(frameon=False, fontsize=8, loc="upper left", markerscale=2)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "11_scatter_senmayo_vs_AC.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 2) boxplot SenMayo by Neftel state (per time facet or all)
fig, ax = plt.subplots(figsize=(6.5, 4.8))
states = ["NPC", "OPC", "AC", "MES"]
data = [df.loc[df["neftel_state"] == s, "score_SAUL_SEN_MAYO"].values for s in states]
bp = ax.boxplot(data, labels=states, patch_artist=True, widths=0.55,
                medianprops=dict(color="black", linewidth=1.2), showfliers=False)
state_colors = {"NPC": "#4E79A7", "OPC": "#F28E2B", "AC": "#59A14F", "MES": "#E15759"}
for patch, s in zip(bp["boxes"], states):
    patch.set_facecolor(state_colors[s]); patch.set_alpha(0.75)
ax.set_xlabel("Neftel 2019 state")
ax.set_ylabel("Senescence (SenMayo) score")
ax.set_title("Senescence score by Neftel state", fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "11_senmayo_by_neftel_state.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 3) SenMayo by Neftel state, faceted by time
fig, axes = plt.subplots(1, 4, figsize=(16, 4.2))
for ax, t in zip(axes, TIME_ORDER):
    d = df[df["time"] == t]
    data = [d.loc[d["neftel_state"] == s, "score_SAUL_SEN_MAYO"].values for s in states]
    bp = ax.boxplot(data, labels=states, patch_artist=True, widths=0.55,
                    medianprops=dict(color="black", linewidth=1.2), showfliers=False)
    for patch, s in zip(bp["boxes"], states):
        patch.set_facecolor(state_colors[s]); patch.set_alpha(0.75)
    ax.set_title(f"{t} (n={len(d):,})", fontsize=10)
    ax.tick_params(axis="x", labelsize=8)
    if t == "WT":
        ax.set_ylabel("Senescence (SenMayo) score")
fig.suptitle("Senescence by Neftel state, per time state", fontsize=12)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "11_senmayo_by_state_by_time.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 4) stacked bar: senescence x AC quadrant by time
fig, ax = plt.subplots(figsize=(7, 4.6))
QUAD_COLORS = {"Sene+AC": "#2F7F4F", "Sene only": "#B8542F", "AC only": "#7FBF7F", "Neither": "#C9C9C9"}
bottom = np.zeros(len(TIME_ORDER))
for q in QUAD_ORDER:
    ax.bar(range(len(TIME_ORDER)), ct_pct[q].values, bottom=bottom, label=q,
           color=QUAD_COLORS[q], width=0.6)
    bottom += ct_pct[q].values
ax.set_xticks(range(len(TIME_ORDER)))
ax.set_xticklabels(TIME_ORDER, fontsize=10)
ax.set_ylabel("Fraction of cells (%)")
ax.set_title("Senescence × AC quadrant composition by time", fontsize=11)
ax.legend(frameon=False, bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "11_sene_ac_quad_by_time.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

print("\nDONE 11_senescence_ac")
