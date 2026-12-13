"""05b_time_composition.py — 修复 05 的 time-composition-along-DPT 图

原因: 05 脚本中 pd.crosstab 的归一化除法索引对齐错误导致堆叠面积全 0。
本脚本直接从 05_dpt_per_cell.csv 重算 (不重跑 DPT) 并重绘。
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

TIME_ORDER = ["WT", "CIN", "Treat", "Relapse"]
TIME_COLORS = {"WT": "#3C5488", "CIN": "#E64B35", "Treat": "#00A087", "Relapse": "#F39B7F"}
N_DPT_BINS = 24

df = pd.read_csv(os.path.join(TAB, "05_dpt_per_cell.csv"))
df["time"] = pd.Categorical(df["time"], categories=TIME_ORDER, ordered=True)
print("loaded dpt per cell:", df.shape)

dpt = df["dpt_pseudotime"].values
bins = pd.cut(dpt, bins=N_DPT_BINS)

# 交叉表：bin × time（计数）
ct = pd.crosstab(bins, df["time"])
ct = ct.reindex(columns=TIME_ORDER).fillna(0)
# 归一化为每 bin 行占比
comp = ct.div(ct.sum(axis=1), axis=0) * 100
comp.index = [f"{iv.left:.2f}" for iv in comp.index]
print("composition range:", comp.values.min().round(3), "-", comp.values.max().round(3))

# 保存修复后的表格
comp.to_csv(os.path.join(TAB, "05_time_composition_along_dpt_pct.csv"))

# 堆叠面积图
fig, ax = plt.subplots(figsize=(8, 4.5))
x = np.arange(len(comp))
bottom = np.zeros(len(comp))
for t in TIME_ORDER:
    ax.fill_between(x, bottom, bottom + comp[t].values, label=t,
                    color=TIME_COLORS[t], alpha=0.9, step="mid")
    bottom += comp[t].values
ax.set_xticks(range(len(comp)))
ax.set_xticklabels(comp.index, fontsize=6, rotation=45)
ax.set_xlabel("DPT pseudotime bin (WT root -> late)")
ax.set_ylabel("Fraction of cells (%)")
ax.set_ylim(0, 100)
ax.set_title("Time-state composition along pseudotime", fontsize=11)
ax.legend(frameon=False, title="Time state", loc="upper left", bbox_to_anchor=(1.01, 1))
fig.tight_layout()
fig.savefig(os.path.join(FIG, "05_time_composition_along_dpt.png"), dpi=300, bbox_inches="tight")
plt.close(fig)
print("saved 05_time_composition_along_dpt.png and 05_time_composition_along_dpt_pct.csv")
print("DONE 05b")
