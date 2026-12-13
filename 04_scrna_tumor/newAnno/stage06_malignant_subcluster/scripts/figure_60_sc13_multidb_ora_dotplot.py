# -*- coding: utf-8 -*-
"""
figure_60_sc13_multidb_ora_dotplot.py  (2026-08-28, v1)
========================================================
SC13 多数据库（GO-BP / Reactome / KEGG）过表达富集 dotplot，
样式仿 clusterProfiler / 用户示意图（uploads/pasted_image_20260828131919_1.png）：
  x = GeneRatio（k / 该簇显著基因总数），点大小 = Count，颜色 = -log10(p.adjust)
  （红 = 最显著 → 蓝，与示意图红色=低 p 一致），神经相关术语文字标红，
  y 轴 top = GeneRatio 最大（同示意图排序）。

方法（诚实口径）：
  - 输入：dge_independent_v1_allgenes.csv（独立管线 per-cluster MWU，全基因组
    17,434 基因，mouse 符号）；SC13 FDR<0.05 基因 8,463（up 7,385 / down 1,078）。
  - 背景：同一 v2 管线的 mouse GMT（GO_Biological_Process_2023 /
    Reactome_2022 / KEGG_2019_Mouse，无描述列，field1=首个基因）。
  - 检验：超几何（scipy.stats.hypergeom，N=universe，m=集合基因数，k=命中数），
    BH 校正**按数据库分别进行**（与 v2 GSEA 一致的分组校正口径）。
  - 过滤：k>=3、集合与全基因组交集 m>=5、padj<0.05。
  - 选点：每库取 padj 最小 2 个神经术语 + 2 个一般术语（神经判定 = curated
    terms 的 matched_pattern 词汇表正则匹配），共 12 行；y 按 GeneRatio 降序。
  - 神经术语文字红色 #D32F2F，其余黑色（同示意图）。

输入: results/tables/dge_independent_v1_allgenes.csv
      results/tables/neural_dev_independent_v1_curated_terms.csv
      stage06_malignant_subcluster/outputs/enrichment_v2/_mouse_gmt/*.gmt
输出: results/tables/ora_sc13_multidb/ora_sc13_all_results.csv（全部显著行）
      results/tables/ora_sc13_multidb/ora_sc13_selected.csv（绘图选点）
      figures/60_sc13_multidb_ora_dotplot_v1.png（+ stage06 副本 png/pdf 矢量）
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
from matplotlib.offsetbox import AnchoredText
from PIL import Image
from scipy.stats import hypergeom

ROOT = Path(r"D:\wisp-sci\ScMice\newAnno")
TBL = ROOT / "results" / "tables"
FIG = ROOT / "figures"
GMT_DIR = ROOT / "stage06_malignant_subcluster" / "outputs" / "enrichment_v2" / "_mouse_gmt"
STAGE = ROOT / "stage06_malignant_subcluster" / "outputs" / "figures" / "enrichment"
ORA_DIR = TBL / "ora_sc13_multidb"
ORA_DIR.mkdir(parents=True, exist_ok=True)
FIG.mkdir(exist_ok=True)
STAGE.mkdir(parents=True, exist_ok=True)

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

# 字体 Arial（与 59 一致）；PDF 矢量可编辑
plt.rcParams["font.family"] = "Arial"
plt.rcParams["font.sans-serif"] = ["Arial"]
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42

CLUSTER = "SC13"
NEURAL_RED = "#D32F2F"
N_PER_DB = 4          # 每库总行数（神经 2 + 一般 2）
N_NEURAL = 2
MIN_K = 3
MIN_M = 5

# ── 数据 ───────────────────────────────────────────────────────────────────
df = pd.read_csv(TBL / "dge_independent_v1_allgenes.csv")
universe = set(df.gene.unique())
sig = set(df[(df.cluster == CLUSTER) & (df.pval_adj < 0.05)].gene)
print(f"{CLUSTER} sig genes: {len(sig)}", flush=True)

cur = pd.read_csv(TBL / "neural_dev_independent_v1_curated_terms.csv")
pat = re.compile("|".join(re.escape(p) for p in sorted(set(cur.matched_pattern))),
                 re.IGNORECASE)


def is_neural(name):
    return bool(pat.search(name.lower()))


def load_gmt(path):
    """GMT: name \t [desc?] \t genes...  — 这些 Enrichr mouse GMT 无描述列，
    故 field1 通常就是首个基因；若 field1 含空格/冒号才视为描述列。"""
    out = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            name = p[0].strip()
            rest = [g for g in p[1:] if g.strip()]
            if rest and (" " in rest[0] or ":" in rest[0]):
                rest = rest[1:]          # 描述列
            out[name] = rest
    return out


GMT_FILES = {
    "GOBP": GMT_DIR / "mouse_GO_Biological_Process_2023.gmt",
    "Reactome": GMT_DIR / "mouse_Reactome_2022.gmt",
    "KEGG": GMT_DIR / "mouse_KEGG_2019_Mouse.gmt",
}
sets = {db: load_gmt(f) for db, f in GMT_FILES.items()}
print("GMT sets:", {db: len(v) for db, v in sets.items()}, flush=True)

# ── ORA（超几何 + 每库 BH）────────────────────────────────────────────────
N = len(universe)
q = len(sig)
rows = []
for db, d in sets.items():
    for name, genes in d.items():
        gs = set(genes) & universe
        m = len(gs)
        if m < MIN_M:
            continue
        k = len(gs & sig)
        if k < MIN_K:
            continue
        p = float(hypergeom.sf(k - 1, N, m, q))
        rows.append({"db": db, "pathway": name, "set_size": m,
                     "count": k, "gene_ratio": k / q, "pval": p})
res = pd.DataFrame(rows)
res["padj"] = np.nan
for db in res.db.unique():
    ix = res.db == db
    pv = res.loc[ix, "pval"].values
    n_t = len(pv)
    order = np.argsort(pv)
    ranked = pv[order] * n_t / np.arange(1, n_t + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    res.loc[ix, "padj"] = ranked[np.argsort(order)]
res["padj"] = res["padj"].clip(1e-300, 1.0)
res = res[res.padj < 0.05].copy()
res["neural"] = [is_neural(n) for n in res.pathway]
res["neg_log10"] = -np.log10(res.padj)
res = res.sort_values(["db", "padj"]).reset_index(drop=True)
print(f"sig terms padj<0.05: {len(res)}  "
      f"per DB: {res.groupby('db').size().to_dict()}", flush=True)
res.to_csv(ORA_DIR / "ora_sc13_all_results.csv", index=False)

# ── 选点：每库 top-2 神经 + top-2 一般，按库分组（GOBP→Reactome→KEGG）──
sel = []
for db in ["GOBP", "Reactome", "KEGG"]:
    sub = res[res.db == db]
    neu = sub[sub.neural].head(N_NEURAL)
    gen = sub[~sub.neural].head(N_PER_DB - len(neu))
    sel.append(pd.concat([neu, gen]).sort_values("gene_ratio", ascending=False))
sel = pd.concat(sel).reset_index(drop=True)
sel["row"] = range(len(sel))
sel.to_csv(ORA_DIR / "ora_sc13_selected.csv", index=False)
print("selected rows:")
for i in range(len(sel)):
    r = sel.iloc[i]
    print(f"  {r['db']:9s} {r['neg_log10']:6.1f}  k={r['count']:4d} "
          f"GR={r['gene_ratio']:.3f}  neural={int(r['neural'])}  {r['pathway'][:60]}",
          flush=True)

# ── 展示名 ────────────────────────────────────────────────────────────────
def display_name(name):
    n = re.sub(r"\s*\(GO:\d+\)$", "", name)
    n = re.sub(r"\s*R-HSA-\d+$", "", n)
    n = n.strip()
    if len(n) > 46:
        n = n[:44] + "…"
    return n


sel["disp"] = [display_name(p) for p in sel.pathway]

# ── 绘图（clusterProfiler 风格）───────────────────────────────────────────
CMAP_REF = LinearSegmentedColormap.from_list(
    "ref", ["#D73027", "#7A3B8E", "#4575B4"])   # 红 → 紫 → 蓝（同示意图）

fig, ax = plt.subplots(figsize=(8.2, 5.8))
counts = sel["count"].values
scale = 260.0 / max(counts)
xs = sel["gene_ratio"].values
ys = sel["row"].values
vmax_log = max(sel.neg_log10.max(), 1.0)
colors = CMAP_REF(sel["neg_log10"].values / vmax_log)

ax.scatter(xs, ys, s=counts * scale, c=colors, edgecolors="none",
           alpha=0.85, zorder=3)

# y 标签：神经红 / 一般黑
ax.set_yticks(ys)
ytl = ax.set_yticklabels(sel["disp"].tolist(), fontsize=7)
for lbl, neu in zip(ytl, sel.neural):
    lbl.set_color(NEURAL_RED if neu else "black")
ax.set_ylim(-0.6, len(sel) - 0.4)

# DB 组分隔线（块上缘）+ 块内右侧 DB 标签（y 用数据坐标，x 用轴右侧空白）
for db in sel.db.unique():
    rows_ = sel[sel.db == db]["row"].tolist()
    ytop = max(rows_) + 0.5
    if ytop < len(sel) - 0.4:
        ax.axhline(ytop, color="#BBBBBB", lw=0.7, ls="--")
    ax.text(0.995, (min(rows_) + max(rows_)) / 2, db, transform=ax.get_yaxis_transform(),
            ha="right", va="center", fontsize=7, color="#444444",
            rotation=90, fontweight="bold")
ax.set_xlim(0, xs.max() * 1.12)
ax.set_xlabel("GeneRatio")
ax.set_xticks(np.linspace(0, xs.max(), 4).round(3))
ax.tick_params(axis="y", length=0)

# 尺寸图例（Count，3 档，取整）
lev = [float(round(x)) for x in np.percentile(counts, [30, 65, 100])]
handles = [plt.scatter([], [], s=float(lv) * scale, c="#666666",
                       alpha=0.7, label=f"{lv:g}") for lv in lev]
leg1 = ax.legend(handles=handles, title="Count", loc="lower right",
                 frameon=False, fontsize=6.5, title_fontsize=7,
                 labelspacing=1.1, borderaxespad=0.3)
ax.add_artist(leg1)

# 颜色条（-log10 p.adjust）
sm = plt.cm.ScalarMappable(cmap=CMAP_REF,
                           norm=matplotlib.colors.Normalize(0, vmax_log))
sm.set_array([])
cb = fig.colorbar(sm, ax=ax, fraction=0.035, pad=0.03, aspect=22)
cb.set_label("-log10(p.adjust)", fontsize=7)
ticks = np.linspace(0, vmax_log, 5)
cb.set_ticks(ticks)
cb.ax.set_yticklabels([f"{t:.0f}" for t in ticks], fontsize=6.5)

ax.set_title("SC13 multi-DB over-representation analysis (GO-BP / Reactome / KEGG)\n"
             f"{CLUSTER} DEGs FDR<0.05 n={q:,}; hypergeometric + BH per DB; "
             "neural terms in red",
             fontsize=8.5, loc="left")

# 神经说明小注（右上角内）
ax.add_artist(AnchoredText("red text = neural-related term",
                           loc="upper right", frameon=False,
                           prop=dict(size=6.5, color=NEURAL_RED)))

plt.subplots_adjust(left=0.30, right=0.90, top=0.88, bottom=0.10)

# 碰撞扫描（legend 文本会被 findobj 返回两次 → 按对象 id 去重）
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

# ── 保存 ───────────────────────────────────────────────────────────────────
fig.set_dpi(300)
fig.canvas.draw()
buf = np.asarray(fig.canvas.buffer_rgba())
png = Image.fromarray(buf).convert("RGB")
png.save(FIG / "60_sc13_multidb_ora_dotplot_v1.png", dpi=(300, 300))
png.save(STAGE / "60_sc13_multidb_ora_dotplot_v1.png", dpi=(300, 300))
# 60 PDF：精确 figure bbox（kernel 的 savefig.bbox='tight' 会裁剪页面，rc_context 改回默认）
with plt.rc_context({"savefig.bbox": None}):
    fig.savefig(STAGE / "60_sc13_multidb_ora_dotplot_v1.pdf", format="pdf")
print("60 saved", flush=True)
