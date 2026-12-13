# -*- coding: utf-8 -*-
"""
figure_c4_ora_dotplot.py  (2026-08-31, v1)
============================================
smzy_202404 外部数据：cluster4 多数据库 ORA dotplot（e v1 样式单面板三库）。

数据：run_ora_c4_multidb_v1.py 的本地超几何 ORA 输出
  （c4 的 3,688 DEG × 人源 GO-BP / Reactome / KEGG GMT；
  背景 = 各库 GMT 基因并集；BH 校正）。

设计（对齐 e_reactome_dotplot_v1 + c49 多库分块惯例）：
  - 单面板，x = GeneRatio（hit / 3,688 DEG），点大小 = Count（命中基因数），
    颜色 = -log10(FDR q-val)（蓝→紫→红，红 = 最显著，动态 vmax）
  - 3 个库分块（GOBP→Reactome→KEGG 自上而下），块内 FDR 升序（最显著在块顶），
    块间虚线分隔 + 右侧旋转库标签
  - 选点：每库 FDR 升序 top 10 → 30 行，不筛选神经通路——真实富集排序如实呈现；
    神经术语仅作红色文字标注 #D32F2F（curated matched_pattern 词汇正则，与 60 一致）

诚实口径：
  - ORA 无方向（输入为 DEG 列表，无上下调信息）——只表富集程度，不做方向分色
  - 背景 = GMT 基因并集（近似人类全基因组，与外部 clusterProfiler 默认背景同阶）
  - 排名只含该簇 DEG → 显著性整体偏强（与外部项目自身 ORA/GSEA 口径一致）

输出: figures/smzy_202404/c4_ora_multidb_dotplot_v1.png（buffer @300dpi）
      figures/smzy_202404/c4_ora_multidb_dotplot_v1.pdf（矢量 0 栅格）
      results/tables/smzy_202404/ora_c4_multidb/ora_c4_selected.csv（选点存档）
输入: results/tables/smzy_202404/ora_c4_multidb/ora_c4_all_results.csv
      results/tables/neural_dev_independent_v1_curated_terms.csv
"""
import sys
sys.stdout.reconfigure(encoding="utf-8")
import re
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image

ROOT = Path(r"D:\wisp-sci\ScMice\newAnno")
TBL = ROOT / "results" / "tables" / "smzy_202404" / "ora_c4_multidb"
FIG = ROOT / "figures" / "smzy_202404"
TBL.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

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
    apply_figure_style(sizes=(9, 8, 7))
    print("figure-style kernel applied", flush=True)
except Exception as e:
    print("figure-style kernel unavailable:", e, flush=True)
    plt.rcParams.update({"font.size": 8, "axes.titlesize": 9,
                         "axes.labelsize": 8, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "figure.dpi": 100})

plt.rcParams["font.family"] = "Arial"
plt.rcParams["font.sans-serif"] = ["Arial"]
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42

NEURAL_RED = "#D32F2F"
CMAP_REF = LinearSegmentedColormap.from_list(
    "ref", ["#4575B4", "#7A3B8E", "#D73027"])   # 蓝 → 紫 → 红（红 = 最显著）
N_PER_DB = 10       # 每库 top N（真实排序）
DB_ORDER = ["GOBP", "Reactome", "KEGG"]
N_IN = 3688         # c4 DEG 数（GeneRatio 分母，实测自 marker 表）

# ── 数据 ───────────────────────────────────────────────────────────────────
res = pd.read_csv(TBL / "ora_c4_all_results.csv")

# 神经判定（curated matched_pattern 词汇，与 60 一致）
cur = pd.read_csv(ROOT / "results" / "tables" / "neural_dev_independent_v1_curated_terms.csv")
pat = re.compile("|".join(re.escape(p) for p in sorted(set(cur.matched_pattern))),
                 re.IGNORECASE)
res["neural"] = [bool(pat.search(t.lower())) for t in res["Term"]]
res["neg_log10"] = -np.log10(res["FDR q-val"].clip(1e-300, 1.0))

sig = res[res["FDR q-val"] < 0.05].copy()
print(f"sig rows: {len(sig)}; neural sig per DB: "
      f"{sig[sig.neural].groupby('Database').size().to_dict()}", flush=True)

# ── 选点：每库按真实排序取 top N（FDR 升序，次级 P-value）───────────────
sel = []
for db in DB_ORDER:
    sub = sig[sig.Database == db].sort_values(
        ["FDR q-val", "P-value"], ascending=[True, True]).head(N_PER_DB)
    block = sub.copy()
    block["Database"] = db
    sel.append(block)
sel = pd.concat(sel).reset_index(drop=True)
assert len(sel) == len(DB_ORDER) * N_PER_DB, len(sel)

# 展示名：去 "(GO:xxxx)" / " R-HSA-xxxx" 后缀，超 46 字符截断
def display_name(name):
    n = re.sub(r"\s*\(GO:\d+\)$", "", name)
    n = re.sub(r"\s*R-HSA-\d+$", "", n)
    n = n.strip()
    if len(n) > 46:
        n = n[:44] + "…"
    return n

sel["disp"] = [display_name(t) for t in sel.Term]

# 行号：y 自下而上；库块 GOBP(顶)→Reactome→KEGG(底) ⇒ 反向分配
rows = []
row = 0
for db in reversed(DB_ORDER):          # 先分配底部块（KEGG）→ 顶部块（GOBP）行号最大
    sub = sel[sel.Database == db].sort_values(
        ["FDR q-val", "P-value"], ascending=[True, True])
    for _, r in sub.iterrows():
        rows.append({"row": row, "db": db, "term": r.Term, "disp": r.disp,
                     "gr": r.GeneRatio, "count": int(r.Count),
                     "fdr": r["FDR q-val"], "neg_log10": r.neg_log10,
                     "set_size": int(r.set_size), "neural": bool(r.neural)})
        row += 1
selm = pd.DataFrame(rows)
selm.to_csv(TBL / "ora_c4_selected.csv", index=False)
print(f"selected {len(selm)} rows -> saved ora_c4_selected.csv", flush=True)

vmax_set = max(selm["count"])
scale = 260.0 / vmax_set
vmax_log = max(selm.neg_log10.max(), 1.0)

# ── 绘图：单面板三库 ─────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(150 / 25.4, 250 / 25.4))
xs, ys = selm.gr.values, selm.row.values
colors = CMAP_REF(selm.neg_log10.values / vmax_log)

ax.scatter(xs, ys, s=selm["count"].values * scale, c=colors,
           edgecolors="none", alpha=0.85, zorder=3)

ax.set_yticks(ys)
ytl = ax.set_yticklabels(selm.disp.tolist(), fontsize=7)
for lbl, neu in zip(ytl, selm.neural):
    lbl.set_color(NEURAL_RED if neu else "black")
ax.set_ylim(selm.row.min() - 0.6, selm.row.max() + 0.4)

# 库分块：虚线分隔 + 右侧旋转库标签
for db in DB_ORDER:
    rows_ = selm[selm.db == db]["row"].tolist()
    ytop = max(rows_) + 0.5
    if ytop < selm.row.max() + 0.4:
        ax.axhline(ytop, color="#BBBBBB", lw=0.7, ls="--")
    ax.text(0.975, (min(rows_) + max(rows_)) / 2, db,
            transform=ax.get_yaxis_transform(), ha="right", va="center",
            fontsize=7, color="#444444", rotation=90, fontweight="bold")
ax.tick_params(axis="y", length=0)
ax.set_xlim(0, xs.max() * 1.35)
ax.set_xlabel("GeneRatio", fontsize=8)
ax.set_xticks(np.linspace(0, xs.max(), 4).round(3))

# 尺寸图例（Count，3 档）— 左上空白区
lev = [float(round(x)) for x in np.percentile(selm["count"], [30, 65, 100])]
handles = [plt.scatter([], [], s=float(lv) * scale, c="#666666",
                       alpha=0.7, label=f"{lv:g}") for lv in lev]
leg1 = ax.legend(handles=handles, title="Gene count", loc="upper left",
                 frameon=False, fontsize=6.5, title_fontsize=6.5,
                 labelspacing=1.0, borderaxespad=0.2)
ax.add_artist(leg1)

# 颜色条（-log10 FDR q-val）— 手绘 64 细矩形（矢量，规避 matplotlib ≥3.6 栅格化）
cbx = fig.add_axes([0.885, 0.10, 0.014, 0.72])
cbx.set_xlim(0, 1)
cbx.set_ylim(0, 1)
N_BAR = 64
for i in range(N_BAR):
    cbx.add_patch(plt.Rectangle((0, i / N_BAR), 1, 1 / N_BAR,
                                color=CMAP_REF(i / (N_BAR - 1)), lw=0))
cbx.set_xticks([])
cbt = np.linspace(0, vmax_log, 5)
cbx.set_yticks(np.linspace(0, 1, 5))
cbx.set_yticklabels([f"{t:.0f}" for t in cbt], fontsize=6.5)
cbx.tick_params(length=2, direction="out")
cbx.yaxis.tick_right()
cbx.set_title("−log10(FDR q-val)", fontsize=7, pad=4, loc="right")

plt.subplots_adjust(left=0.40, right=0.885, top=0.86, bottom=0.07)

# 三行标题（figure 坐标，避免 ax.set_title 超页宽裁剪）
n_sig_total = len(sig)
n_neural = int(sig.neural.sum())
fig.text(
    0.02, 0.955,
    "ORA of cluster 4 markers — GO-BP / Reactome / KEGG "
    "(top 10 per DB by FDR)\n"
    f"hypergeometric ORA · n = {N_IN:,} c4 DEGs · background = human GMT union · "
    f"{n_sig_total:,} sig terms ({n_neural} neural)\n"
    "red text = neural-related term · dot size = gene count · "
    "color = −log10(FDR q-val)",
    ha="left", va="top", fontsize=7.8, linespacing=1.4, color="#111111")

# 碰撞扫描（figure-style：legend 文本按对象 id 去重）
fig.canvas.draw()
rend = fig.canvas.get_renderer()
seen = set()
labels = []
for t in fig.findobj(matplotlib.text.Text):
    if id(t) in seen:
        continue
    seen.add(id(t))
    if t.get_text().strip() and t.get_visible():
        labels.append((t, t.get_window_extent(rend)))
hits = [(a, b) for i, (a, ba) in enumerate(labels)
        for b, bb in labels[i + 1:] if ba.overlaps(bb)]
assert not hits, f"collision scan FAILED: {hits}"
print("collision scan clean", flush=True)

# ── 保存：PNG buffer @300dpi + 矢量 PDF（savefig.bbox=None 恢复精确 bbox）──
fig.set_dpi(300)
fig.canvas.draw()
buf = np.asarray(fig.canvas.buffer_rgba())
png = Image.fromarray(buf).convert("RGB")
png.save(FIG / "c4_ora_multidb_dotplot_v1.png", dpi=(300, 300))
with plt.rc_context({"savefig.bbox": None}):
    fig.savefig(FIG / "c4_ora_multidb_dotplot_v1.pdf", format="pdf")
plt.close(fig)
print("saved:", FIG / "c4_ora_multidb_dotplot_v1.png", flush=True)

print("\nselected rows (db | GR | FDR | count | neural | disp):")
for _, r in selm.sort_values("row").iterrows():
    print(f"  {r.db:9s} GR={r.gr:.3f} q={r.fdr:.1e} n={int(r['count']):4d} "
          f"neu={int(r.neural)}  {r.disp}", flush=True)
