# -*- coding: utf-8 -*-
"""
figure_60_sc13_perdb_ora_dotplot.py  (2026-08-28, v1)
======================================================
60_sc13_multidb_ora_dotplot 的分库版：GOBP / Reactome / KEGG 各出一张独立
dotplot，每张显示该库 **p.adjust 最小的 top 10** 术语（y 按 GeneRatio 降序，
同 clusterProfiler dotplot 排序）。样式与 60 / 用户示意图一致：
  x = GeneRatio，点大小 = Count，颜色 = -log10(p.adjust)（红→紫→蓝，红=最显著），
  神经相关术语文字标红 #D32F2F，Count 尺寸图例 + 颜色条。

方法（与 60 完全相同，诚实口径）：
  - SC13 FDR<0.05 基因 8,463（up 7,385 / down 1,078），背景 = v2 管线同款
    mouse GMT（GO_BP_2023 / Reactome_2022 / KEGG_2019，无描述列）。
  - 超几何检验（scipy.stats.hypergeom，N=17,434），BH 按数据库分别校正。
  - 过滤 k>=3、m>=5、padj<0.05；top10 按 padj 取最小 10 个。
  - 神经判定 = curated terms matched_pattern 词汇正则（与 60 一致）。

输入: results/tables/dge_independent_v1_allgenes.csv
      results/tables/neural_dev_independent_v1_curated_terms.csv
      stage06_malignant_subcluster/outputs/enrichment_v2/_mouse_gmt/*.gmt
输出: results/tables/ora_sc13_multidb/ora_sc13_top10_{gobp,reactome,kegg}.csv
      figures/60_sc13_ora_dotplot_{gobp,reactome,kegg}_v1.png
      + stage06 副本 png + pdf 矢量（可编辑）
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

plt.rcParams["font.family"] = "Arial"
plt.rcParams["font.sans-serif"] = ["Arial"]
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42

CLUSTER = "SC13"
NEURAL_RED = "#D32F2F"
TOP_N = 10
MIN_K = 3
MIN_M = 5
DB_META = [
    ("GOBP", "GO-BP", "mouse_GO_Biological_Process_2023.gmt"),
    ("Reactome", "Reactome", "mouse_Reactome_2022.gmt"),
    ("KEGG", "KEGG", "mouse_KEGG_2019_Mouse.gmt"),
]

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
    """GMT: name \t [desc?] \t genes... — 这些 Enrichr mouse GMT 无描述列。"""
    out = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            name = p[0].strip()
            rest = [g for g in p[1:] if g.strip()]
            if rest and (" " in rest[0] or ":" in rest[0]):
                rest = rest[1:]
            out[name] = rest
    return out


# ── ORA（全部 3 库一次算完，per-DB BH，与 60 相同）────────────────────────
N = len(universe)
q = len(sig)
sets = {db: load_gmt(GMT_DIR / fn) for db, _, fn in DB_META}
print("GMT sets:", {db: len(v) for db, v in sets.items()}, flush=True)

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
res.to_csv(ORA_DIR / "ora_sc13_all_results.csv", index=False)
print(f"sig terms padj<0.05: {len(res)}  per DB: {res.groupby('db').size().to_dict()}",
      flush=True)


def display_name(name):
    n = re.sub(r"\s*\(GO:\d+\)$", "", name)
    n = re.sub(r"\s*R-HSA-\d+$", "", n)
    n = n.strip()
    if len(n) > 46:
        n = n[:44] + "…"
    return n


def collision_scan(fig):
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


CMAP_REF = LinearSegmentedColormap.from_list(
    "ref", ["#D73027", "#7A3B8E", "#4575B4"])

# ── 逐库 dotplot ──────────────────────────────────────────────────────────
for db, dblabel, _fn in DB_META:
    n_sig = int((res.db == db).sum())
    sub = res[res.db == db].sort_values("padj").head(TOP_N)
    sub = sub.sort_values("gene_ratio", ascending=False).reset_index(drop=True)
    sub["row"] = range(len(sub))
    sub["disp"] = [display_name(p) for p in sub.pathway]
    sub.to_csv(ORA_DIR / f"ora_sc13_top10_{db.lower()}.csv", index=False)
    print(f"-- {db} (sig {n_sig}) top10:")
    for i in range(len(sub)):
        r = sub.iloc[i]
        print(f"   {r['neg_log10']:6.1f} k={r['count']:4d} GR={r['gene_ratio']:.3f} "
              f"neural={int(r['neural'])} {r['pathway'][:58]}", flush=True)

    fig, ax = plt.subplots(figsize=(8.2, 5.8))
    counts = sub["count"].values
    scale = 260.0 / max(counts)
    xs = sub["gene_ratio"].values
    ys = sub["row"].values
    vmax_log = max(sub.neg_log10.max(), 1.0)
    colors = CMAP_REF(sub["neg_log10"].values / vmax_log)

    ax.scatter(xs, ys, s=counts * scale, c=colors, edgecolors="none",
               alpha=0.85, zorder=3)
    ax.set_yticks(ys)
    ytl = ax.set_yticklabels(sub["disp"].tolist(), fontsize=7)
    for lbl, neu in zip(ytl, sub.neural):
        lbl.set_color(NEURAL_RED if neu else "black")
    ax.set_ylim(len(sub) - 0.45, -0.55)   # 反转 y：row 0（GeneRatio 最大）在最上，同 clusterProfiler/示意图

    ax.set_xlim(0, xs.max() * 1.12)
    ax.set_xlabel("GeneRatio")
    ax.set_xticks(np.linspace(0, xs.max(), 4).round(3))
    ax.tick_params(axis="y", length=0)

    # Count 尺寸图例
    lev = [float(round(x)) for x in np.percentile(counts, [30, 65, 100])]
    handles = [plt.scatter([], [], s=float(lv) * scale, c="#666666",
                           alpha=0.7, label=f"{lv:g}") for lv in lev]
    leg1 = ax.legend(handles=handles, title="Count", loc="lower right",
                     frameon=False, fontsize=6.5, title_fontsize=7,
                     labelspacing=1.1, borderaxespad=0.3)
    ax.add_artist(leg1)

    # 颜色条（-log10 p.adjust，per-DB 归一化）
    sm = plt.cm.ScalarMappable(cmap=CMAP_REF,
                               norm=matplotlib.colors.Normalize(0, vmax_log))
    sm.set_array([])
    cb = fig.colorbar(sm, ax=ax, fraction=0.035, pad=0.03, aspect=22)
    cb.set_label("-log10(p.adjust)", fontsize=7)
    ticks = np.linspace(0, vmax_log, 5)
    cb.set_ticks(ticks)
    cb.ax.set_yticklabels([f"{t:.0f}" for t in ticks], fontsize=6.5)

    ax.set_title(f"SC13 ORA — {dblabel} (top {TOP_N} by p.adjust)\n"
                 f"n={q:,} DEGs; {n_sig} sig terms; hypergeom + BH per DB; "
                 "neural terms in red",
                 fontsize=8.5, loc="left")
    ax.add_artist(AnchoredText("red text = neural-related term",
                               loc="upper right", frameon=False,
                               prop=dict(size=6.5, color=NEURAL_RED)))

    plt.subplots_adjust(left=0.30, right=0.90, top=0.88, bottom=0.10)
    collision_scan(fig)

    # 保存（PNG buffer @300dpi + PDF 矢量精确 bbox）
    fig.set_dpi(300)
    fig.canvas.draw()
    buf = np.asarray(fig.canvas.buffer_rgba())
    png = Image.fromarray(buf).convert("RGB")
    tag = db.lower()
    png.save(FIG / f"60_sc13_ora_dotplot_{tag}_v1.png", dpi=(300, 300))
    png.save(STAGE / f"60_sc13_ora_dotplot_{tag}_v1.png", dpi=(300, 300))
    with plt.rc_context({"savefig.bbox": None}):
        fig.savefig(STAGE / f"60_sc13_ora_dotplot_{tag}_v1.pdf", format="pdf")
    plt.close(fig)
    print(f"60 {db} saved", flush=True)
