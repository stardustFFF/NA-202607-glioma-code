# -*- coding: utf-8 -*-
"""
figure_c49_gsea_dotplot.py  (2026-08-31, v1)
============================================
smzy_202404 外部数据：cluster4 / cluster9 多数据库 GSEA dotplot，
样式对齐 e_reactome_dotplot_v1.pdf（主题/库分块、神经术语红字、手绘矢量色条、
fig.text 三行标题、碰撞扫描、PNG buffer @300dpi + 矢量 PDF）。

数据：run_gsea_c49_markers_v1.py 的 gseapy.prerank 输出
  （markers 按 avg_log2FC 排名；GO-BP / Reactome / KEGG 人源 GMT；
  1000 置换、seed=42、min 5 / max 500；与外部 cluster4 GSEA 交叉验证通过，
  如 Netrin-1 Signaling NES +2.22 与外部完全一致）。

设计（e v1 形式 × 多库 GSEA 适配）：
  - 两面板：cluster4（上，n=3,688 markers）/ cluster9（下，n=4,844），共享 x = NES
  - x = NES（GSEA 有方向：NES<0 = 簇内下调，0 处虚线），点大小 = 基因集大小，
    颜色 = -log10(FDR q-val)（蓝→紫→红，红 = 最显著；FDR=0 为 1000 置换地板，
    显示上限 50、饱和并注明）
  - 每面板 3 个库分块（GOBP→Reactome→KEGG 自上而下），块内按 FDR 升序（最显著在块顶），
    块间虚线分隔 + 右侧旋转库标签
  - 选点：每簇×库按 FDR 升序取 top 5（FDR=0 时按置换 NOM p-val 次级），
    不筛选神经通路——真实富集排序如实呈现；神经术语仅作红色文字标注 #D32F2F
    （判定 = curated matched_pattern 词汇正则，与 60 一致）→ 每簇 15 行、共 30 行

诚实口径：
  - 排名只含该簇 DEG（markers）→ 显著性整体偏强（与外部项目自身 GSEA 口径一致）；
    解读以 NES 方向与主题为主
  - GOBP 与 Reactome 对部分神经主题方向不一致（c4/c9 均：GOBP 神经发育术语上调，
    Reactome Axon Guidance / Nervous System Development 下调）——两库基因集构成不同，
    如实呈现（选点按显著性不按方向）
  - "神经" = 显著术语内的 curated 判定（含 Parkinson/Huntington 等神经退行疾病通路）

输出: figures/smzy_202404/c49_gsea_multidb_dotplot_v1.png（buffer @300dpi）
      figures/smzy_202404/c49_gsea_multidb_dotplot_v1.pdf（矢量 0 栅格）
      results/tables/smzy_202404/gsea_c49_multidb/gsea_c49_selected.csv（选点存档）
输入: results/tables/smzy_202404/gsea_c49_multidb/gsea_c49_all_results.csv
      results/tables/neural_dev_independent_v1_curated_terms.csv
      results/tables/foxp2_human_pathways/raw/*.gmt（求基因集大小）
"""
import sys
sys.stdout.reconfigure(encoding="utf-8")
import re
from pathlib import Path

import numpy as np
import pandas as pd
import gseapy as gp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image

ROOT = Path(r"D:\wisp-sci\ScMice\newAnno")
TBL = ROOT / "results" / "tables" / "smzy_202404" / "gsea_c49_multidb"
FIG = ROOT / "figures" / "smzy_202404"
GMT_DIR = ROOT / "results" / "tables" / "foxp2_human_pathways" / "raw"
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
N_PER_DB = 5        # 每簇×库 top N（真实排序）
DB_ORDER = ["GOBP", "Reactome", "KEGG"]
CLUSTERS = [4, 9]
VMAX_LOG = 50.0        # -log10 显示上限（FDR=0 饱和），标题注明
NES_XLIM = (-6.6, 3.2)
NES_TICKS = [-6, -4, -2, 0, 2]

# ── 数据 ───────────────────────────────────────────────────────────────────
res = pd.read_csv(TBL / "gsea_c49_all_results.csv")

# 每簇 marker 数（排名长度，实测自 marker 表）
marker = pd.read_csv(ROOT.parent / "results" / "tables" / "All2510.6Marker.csv")  # 项目内副本
marker["cluster"] = marker["cluster"].astype(int)
N_MARK = {c: int(marker[marker.cluster == c].gene.nunique())
          for c in CLUSTERS}

# 基因集大小（GMT 基因数，即 prerank 过滤后的集合大小）
gmts = {"GOBP": GMT_DIR / "GO_Biological_Process_2023.gmt",
        "Reactome": GMT_DIR / "Reactome_2022.gmt",
        "KEGG": GMT_DIR / "KEGG_2021_Human.gmt"}
sizes = {}
for db, p in gmts.items():
    sizes[db] = {name: len(g) for name, g in gp.read_gmt(str(p)).items()}
res["set_size"] = [sizes[r.Database].get(r.Term, np.nan) for r in res.itertuples()]

# 神经判定（curated matched_pattern 词汇，与 60 一致）
cur = pd.read_csv(ROOT / "results" / "tables" / "neural_dev_independent_v1_curated_terms.csv")
pat = re.compile("|".join(re.escape(p) for p in sorted(set(cur.matched_pattern))),
                 re.IGNORECASE)
res["neural"] = [bool(pat.search(t.lower())) for t in res["Term"]]
res["neg_log10"] = -np.log10(res["FDR q-val"].clip(1e-300, 1.0)).clip(0, VMAX_LOG)

sig = res[res["FDR q-val"] < 0.05].copy()
print(f"sig rows: {len(sig)}; neural sig per cluster×DB: "
      f"{sig[sig.neural].groupby(['Cluster','Database']).size().to_dict()}", flush=True)

# ── 选点：每簇×库按真实排序取 top N（FDR 升序，FDR=0 时按置换 NOM p-val 次级）──
# 不筛选神经通路——神经术语仅标注、不参与选点
sel = []
for c in CLUSTERS:
    for db in DB_ORDER:
        sub = sig[(sig.Cluster == c) & (sig.Database == db)].sort_values(
            ["FDR q-val", "NOM p-val"], ascending=[True, True]).head(N_PER_DB)
        block = sub.copy()
        block["Cluster"] = c
        block["Database"] = db
        sel.append(block)
sel = pd.concat(sel).reset_index(drop=True)
assert len(sel) == len(CLUSTERS) * len(DB_ORDER) * N_PER_DB, len(sel)

# 展示名：去 "(GO:xxxx)" / " R-HSA-xxxx" 后缀，超 46 字符截断
def display_name(name):
    n = re.sub(r"\s*\(GO:\d+\)$", "", name)
    n = re.sub(r"\s*R-HSA-\d+$", "", n)
    n = n.strip()
    if len(n) > 46:
        n = n[:44] + "…"
    return n

sel["disp"] = [display_name(t) for t in sel.Term]

# 行号：面板内 y 自下而上；库块 GOBP(顶)→Reactome→KEGG(底) ⇒ 反向分配
rows = []
row = 0
for c in CLUSTERS:
    for db in reversed(DB_ORDER):          # 先分配底部块（KEGG）→ 顶部块（GOBP）行号最大
        sub = sel[(sel.Cluster == c) & (sel.Database == db)].sort_values(
            ["FDR q-val", "NOM p-val"], ascending=[True, True])
        for _, r in sub.iterrows():
            rows.append({"row": row, "cluster": c, "db": db,
                         "term": r.Term, "disp": r.disp, "NES": r.NES,
                         "fdr": r["FDR q-val"], "neg_log10": r.neg_log10,
                         "set_size": int(r.set_size), "neural": bool(r.neural)})
            row += 1
selm = pd.DataFrame(rows)
selm.to_csv(TBL / "gsea_c49_selected.csv", index=False)
print(f"selected {len(selm)} rows -> saved gsea_c49_selected.csv", flush=True)

vmax_set = max(selm.set_size)
scale = 260.0 / vmax_set

# ── 绘图：2 面板（cluster4 上 / cluster9 下）───────────────────────────────
fig, axes = plt.subplots(2, 1, figsize=(150 / 25.4, 250 / 25.4), sharex=True,
                         gridspec_kw=dict(hspace=0.50))

for ax, c in zip(axes, CLUSTERS):
    sub = selm[selm.cluster == c].sort_values("row")
    xs, ys = sub.NES.values, sub.row.values
    colors = CMAP_REF(sub.neg_log10.values / VMAX_LOG)

    ax.scatter(xs, ys, s=sub.set_size.values * scale, c=colors,
               edgecolors="none", alpha=0.85, zorder=3)
    ax.axvline(0, color="#888888", lw=0.8, ls=":")

    ax.set_yticks(ys)
    ytl = ax.set_yticklabels(sub.disp.tolist(), fontsize=7)
    for lbl, neu in zip(ytl, sub.neural):
        lbl.set_color(NEURAL_RED if neu else "black")
    # ylim 按面板自身行范围（勿用全局 selm.row.max，否则 30 行/2 面板行距减半致标签重叠）
    ax.set_ylim(sub.row.min() - 0.6, sub.row.max() + 0.4)

    # 库分块：虚线分隔 + 右侧旋转库标签
    for db in DB_ORDER:
        rows_ = sub[sub.db == db]["row"].tolist()
        ytop = max(rows_) + 0.5
        if ytop < sub.row.max() + 0.4:
            ax.axhline(ytop, color="#BBBBBB", lw=0.7, ls="--")
        ax.text(0.975, (min(rows_) + max(rows_)) / 2, db,
                transform=ax.get_yaxis_transform(), ha="right", va="center",
                fontsize=7, color="#444444", rotation=90, fontweight="bold")
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(*NES_XLIM)
    ax.set_title(f"cluster {c} — {len(res[res.Cluster==c]):,} terms tested",
                 fontsize=8.5, loc="left")

axes[1].set_xlabel("NES", fontsize=8)
axes[1].set_xticks(NES_TICKS)

# 颜色条（-log10 FDR q-val）— 手绘 64 细矩形（矢量，规避 matplotlib ≥3.6 栅格化）
cbx = fig.add_axes([0.905, 0.10, 0.014, 0.66])
cbx.set_xlim(0, 1)
cbx.set_ylim(0, 1)
N_BAR = 64
for i in range(N_BAR):
    cbx.add_patch(plt.Rectangle((0, i / N_BAR), 1, 1 / N_BAR,
                                color=CMAP_REF(i / (N_BAR - 1)), lw=0))
cbx.set_xticks([])
cbt = np.linspace(0, VMAX_LOG, 6)
cbx.set_yticks(np.linspace(0, 1, 6))
cbx.set_yticklabels([f"{t:.0f}" for t in cbt], fontsize=6.5)
cbx.tick_params(length=2, direction="out")
cbx.yaxis.tick_right()
cbx.set_title("−log10(FDR q-val)", fontsize=7, pad=4, loc="right")

# 尺寸图例（Gene set size，3 档）— 全图唯一，置于左下角空白区（避免压数据点）
lev = [float(round(x)) for x in np.percentile(selm.set_size, [30, 65, 100])]
handles = [plt.scatter([], [], s=float(lv) * scale, c="#666666",
                       alpha=0.7, label=f"{lv:g}") for lv in lev]
fig.legend(handles=handles, title="Gene set size", loc="lower left",
           bbox_to_anchor=(0.005, 0.02), frameon=False, fontsize=6.5,
           title_fontsize=6.5, labelspacing=0.6, borderaxespad=0.1)

plt.subplots_adjust(left=0.40, right=0.885, top=0.86, bottom=0.07)

# 四行标题（figure 坐标，避免 ax.set_title 超页宽裁剪；行宽 ≤ ~106 字符防右缘截断）
n_sig_total = len(sig)
n_neural = int(sig.neural.sum())
fig.text(
    0.02, 0.955,
    "Multi-database GSEA of clusters 4 & 9 — GO-BP / Reactome / KEGG "
    "(top 5 per DB by FDR)\n"
    f"markers ranked by avg_log2FC (c4 {N_MARK[4]:,} / c9 {N_MARK[9]:,}) · "
    f"prerank 1000 perm · {n_sig_total:,} sig terms ({n_neural} neural)\n"
    "red text = neural-related term · dot size = gene set size · "
    "color = −log10(FDR q-val)\n"
    "color capped at −log10 = 50 (FDR = 0 at 1000-perm floor) · "
    "NES < 0 = down in cluster",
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
png.save(FIG / "c49_gsea_multidb_dotplot_v1.png", dpi=(300, 300))
with plt.rc_context({"savefig.bbox": None}):
    fig.savefig(FIG / "c49_gsea_multidb_dotplot_v1.pdf", format="pdf")
plt.close(fig)
print("saved:", FIG / "c49_gsea_multidb_dotplot_v1.png", flush=True)

print("\nselected rows (cluster | db | NES | FDR | set_size | neural | disp):")
for _, r in selm.sort_values(["cluster", "row"]).iterrows():
    print(f"  c{r.cluster} {r.db:9s} NES={r.NES:6.2f} q={r.fdr:.1e} sz={r.set_size:4d} "
          f"neu={int(r.neural)}  {r.disp}", flush=True)
