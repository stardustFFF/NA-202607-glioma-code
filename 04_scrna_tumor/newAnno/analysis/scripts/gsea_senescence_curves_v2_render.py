"""
gsea_senescence_curves_v2_render.py
===================================
重绘 10 张 `gsea_curve_senescence_*` 图 (与 v2 口径的计算结果同源)。

只读取缓存, 不重新计算:
  analysis/cache/gsea_curves_v2/prerank_cache.npz   (RES 曲线 / hits / 排名)
  results/tables/gsea_curve_senescence_terms_v2.csv (ES/NES + NOM p-val/FDR q-val, 同一次运行)

与 v1 (`figure_gsea_senescence_curve_v3.py`, 已隔离) 的差别:
  ① 曲线 = gseapy 本次运行的 RES, 图例数字 = 同一次运行的 NES  -> 同源
     (v1 曲线自制加权 KS walk, 图例 NES 取自另一套引擎的 CSV)
  ② 排名 = wilcoxon logFC (v1 用组均值差, 且对已 log1p 的 X 二次归一化)
  ③ 修复关键基因标注错位: v1 用 var_names 下标当 x 坐标, 而 x 轴是排名位次;
     现按「该基因在排名列表中的位次」取 x
  ④ v1 的 figure-style 加载指向不存在的 kernel.py 且被 try/except 静默吞掉,
     实际用的是 matplotlib 默认样式; 现加载真实 runtime.py

输出: figures/enrichment/gsea_curve_senescence_{SC8,SC12}_{Cellular,p53,Reactive,
      Senescence-Associated,combo}.png  共 10 张
运行: python newAnno/analysis/scripts/gsea_senescence_curves_v2_render.py
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PROJ = Path(r"D:\wisp-sci\ScMice\newAnno")
CACHE = PROJ / "analysis" / "cache" / "gsea_curves_v2"
STATS = PROJ / "results" / "tables" / "gsea_curve_senescence_terms_v2.csv"
FIG = PROJ / "figures" / "enrichment"
CHK = PROJ / "results" / "tables" / "gsea_curve_senescence_render_check_v2.csv"
FIG.mkdir(parents=True, exist_ok=True)

exec(compile(open("\\\\?\\S:\\wisp-science\\skills\\figure-style\\runtime.py",
                  encoding="utf-8").read(), "runtime.py", "exec"))
assert callable(apply_figure_style), "figure-style runtime did not load"
apply_figure_style(sizes=(8, 7, 6))

# ── 通路 -> (颜色, 线型) 绑定, 单图与 combo 必须一致 ──
# Okabe-Ito 定性色板 (色觉安全), 避免 v1 中 #E64B35/#F39B7F 两个相近红橙
PATH = {
    "Cellular senescence": ("#D55E00", "-"),
    "Senescence-Associated Secretory Phenotype (SASP) R-HSA-2559582": ("#0072B2", (0, (5, 2))),
    "p53 Pathway": ("#CC79A7", (0, (1, 1.6))),
    "Reactive Oxygen Species Pathway": ("#009E73", (0, (4, 1.5, 1, 1.5))),
}
SHORT = {
    "Cellular senescence": "Cellular senescence",
    "Senescence-Associated Secretory Phenotype (SASP) R-HSA-2559582": "SASP",
    "p53 Pathway": "p53 pathway",
    "Reactive Oxygen Species Pathway": "Reactive oxygen species",
}
# 文件名后缀沿用 v1, 保证与旧引用/README 名称对得上
FILEKEY = {
    "Cellular senescence": "Cellular",
    "Senescence-Associated Secretory Phenotype (SASP) R-HSA-2559582": "Senescence-Associated",
    "p53 Pathway": "p53",
    "Reactive Oxygen Species Pathway": "Reactive",
}
KEY_GENES = ["CDKN1A", "CDKN2A", "TP53", "SERPINE1", "GLB1", "GADD45A",
             "IGFBP3", "TIMP1", "LGALS3", "IL6", "CXCL1", "MKI67"]

cache = np.load(CACHE / "prerank_cache.npz", allow_pickle=True)
stats = pd.read_csv(STATS)
checks = []


def scan(fig, name):
    """figure-style: 保存后做文字/边框碰撞扫描。"""
    rend = fig.canvas.get_renderer()
    labels = [(t, t.get_window_extent(rend)) for t in fig.findobj(matplotlib.text.Text)
              if t.get_text().strip() and t.get_visible()]
    frames = [(s, s.get_window_extent(rend)) for ax in fig.axes
              for s in ax.spines.values() if s.get_visible()]
    own = {ax: set(ax.get_xticklabels(which="both") + ax.get_yticklabels(which="both"))
           for ax in fig.axes}
    hits = [(a.get_text()[:22], b.get_text()[:22], "text/text")
            for i, (a, ba) in enumerate(labels)
            for b, bb in labels[i + 1:] if ba.overlaps(bb)]
    hits += [(t.get_text()[:22], "spine", "text/spine") for t, bt in labels
             for s, bs in frames if bt.overlaps(bs) and t not in own[s.axes]]
    for txt, other, kind in hits:
        print(f"    [WARN] {name}: '{txt}' vs {other} ({kind})")
    checks.append(dict(figure=name, n_pairs=len(hits),
                       violations="; ".join(f"{a}|{b}|{k}" for a, b, k in hits)))
    return len(hits)


def save(fig, name):
    out = FIG / f"{name}.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    n = scan(fig, name)
    save_panel_crops(str(out), panel_crops(fig))
    plt.close(fig)
    print(f"  saved {out.name}  (collisions: {n})", flush=True)


def row_of(sc_label, term):
    return stats[(stats["cluster"] == sc_label) & (stats["term"] == term)].iloc[0]


def genes_and_metric(sc_label):
    return (np.asarray(cache[f"{sc_label}|__genes__"]).astype(str),
            np.asarray(cache[f"{sc_label}|__metric__"], dtype=float))


def pick_labels(genes, pos_map, metric, min_gap_frac=0.008):
    """按 KEY_GENES 优先级挑选待标注基因, 跳过在排名上过于靠近已选中的基因
    (如小鼠 Cdkn1a/Lgals3 相邻, 位次几乎重合 -> 旋转标签会互相压住)。"""
    gap = min_gap_frac * len(genes)
    out = []
    for g in KEY_GENES:
        i = pos_map.get(g)
        if i is None or not (0 <= i < len(metric)):
            continue
        if any(abs(i - j) < gap for j in out):
            continue
        out.append(i)
        if len(out) >= 6:
            break
    return out


def panel_labels(ax, metric, genes, hit_pos, fallback_top=True):
    """只标注「既是关键衰老基因、又是该通路成员」的基因。
    x 坐标取该基因在排名列表中的真实位次 (修复 v1 的 var_names 下标错位)。"""
    members = {genes[i].upper(): int(i) for i in hit_pos if 0 <= i < len(genes)}
    top = {genes[i].upper(): int(i) for i in range(min(1000, len(genes)))}
    pos_map = members or (top if fallback_top else {})
    span = float(np.nanmax(metric) - np.nanmin(metric)) or 1.0
    for i in pick_labels(genes, pos_map, metric):
        g = genes[i].upper()
        up = metric[i] >= 0
        ax.text(i, metric[i] + (0.03 if up else -0.03) * span, g, fontsize=5.5,
                rotation=90, color="#333333", ha="center",
                va="bottom" if up else "top", clip_on=False)


def axes_common(ax, ylab, xlab=None):
    ax.axhline(0, color="#888888", lw=0.7, ls="--")
    if xlab:
        ax.set_xlabel(xlab, fontsize=7)
    if ylab:
        ax.set_ylabel(ylab, fontsize=7)
    set_frame(ax, "open")


def single(sc_label, term):
    r = row_of(sc_label, term)
    color, ls = PATH[term]
    res = np.asarray(cache[f"{sc_label}|{term}|RES"], dtype=float)
    hit_pos = np.asarray(cache[f"{sc_label}|{term}|hits"], dtype=int)
    genes, metric = genes_and_metric(sc_label)
    x = np.arange(len(res))

    fig = plt.figure(figsize=(9, 7))
    gs = fig.add_gridspec(3, 1, height_ratios=[1.6, 0.35, 1.0], hspace=0.10)

    axA = fig.add_subplot(gs[0])
    axA.plot(x, res, lw=2.0, color=color, ls=ls)
    axA.fill_between(x, res, 0, where=(res >= 0), color=color, alpha=0.22, lw=0)
    axA.axhline(0, color="#888888", lw=0.7, ls="--")
    pk = int(np.argmax(np.abs(res)))
    axA.plot(pk, res[pk], marker="o", ms=6, color="#222222", zorder=5)
    axA.annotate(f"ES={r['ES']:+.3f}", xy=(pk, res[pk]),
                 xytext=(8, -10 if res[pk] > 0 else 10), textcoords="offset points",
                 fontsize=7, color="#222222")
    axA.set_title(f"{sc_label} — {SHORT[term]}\n"
                  f"NES={r['NES']:+.2f}   NOM p={r['NOM p-val']:.3f}   "
                  f"FDR q={r['FDR q-val']:.3f}   hits={r['n_hits']}/{r['n_genes_ranked']}",
                  fontsize=9, fontweight="bold", loc="left")
    axA.margins(0.05)
    axes_common(axA, "Running enrichment score")
    axA.set_xticks([])

    axB = fig.add_subplot(gs[1], sharex=axA)
    axB.scatter(hit_pos, np.full(len(hit_pos), 0.5), marker="|", s=22, lw=0.8,
                color=color)
    axB.set_ylim(0, 1)
    axB.set_yticks([]); axB.set_xticks([])
    for sp in axB.spines.values():
        sp.set_visible(False)

    axC = fig.add_subplot(gs[2], sharex=axA)
    axC.vlines(x, 0, metric, color="#C8C8C8", lw=0.3, alpha=0.7)
    axC.vlines(hit_pos, 0, metric[hit_pos], color=color, lw=0.7)
    axes_common(axC, "Wilcoxon log2FC\n(SC vs rest)", "Rank in ordered dataset")
    panel_labels(axC, metric, genes, hit_pos)

    save(fig, f"gsea_curve_senescence_{sc_label}_{FILEKEY[term]}")


def combo(sc_label):
    genes, metric = genes_and_metric(sc_label)
    x = np.arange(len(metric))
    fig = plt.figure(figsize=(10, 8.5))
    gs = fig.add_gridspec(3, 1, height_ratios=[1.8, 0.9, 1.0], hspace=0.12,
                          top=0.83)

    axA = fig.add_subplot(gs[0])
    order = list(PATH)
    for term in order:
        r = row_of(sc_label, term)
        color, ls = PATH[term]
        axA.plot(x, np.asarray(cache[f"{sc_label}|{term}|RES"], dtype=float),
                 lw=2.0, color=color, ls=ls,
                 label=f"{SHORT[term]}  (NES={r['NES']:+.2f}, q={r['FDR q-val']:.2f})")
    axA.axhline(0, color="#888888", lw=0.7, ls="--")
    fig.text(0.008, 0.985, f"{sc_label} — core aging pathways vs. all other "
             "malignant cells", fontsize=9, fontweight="bold", ha="left", va="top")
    fig.text(0.008, 0.945, "Wilcoxon ranking, mouse GMTs, 1000 permutations",
             fontsize=8, ha="left", va="top")
    # 图例放在坐标区之外的预留带内, 避免压在曲线上
    axA.legend(fontsize=7, frameon=False, ncol=2, loc="lower left",
               bbox_to_anchor=(0, 1.005), borderaxespad=0.0)
    axA.margins(0.05)
    axes_common(axA, "Running enrichment score")
    axA.set_xticks([])

    axB = fig.add_subplot(gs[1], sharex=axA)
    for i, term in enumerate(order):
        hit_pos = np.asarray(cache[f"{sc_label}|{term}|hits"], dtype=int)
        axB.scatter(hit_pos, np.full(len(hit_pos), i + 0.5), marker="|", s=18,
                    lw=0.7, color=PATH[term][0])
    axB.set_ylim(0, len(order))
    axB.set_yticks([]); axB.set_xticks([])
    for sp in axB.spines.values():
        sp.set_visible(False)

    axC = fig.add_subplot(gs[2], sharex=axA)
    axC.vlines(x, 0, metric, color="#C8C8C8", lw=0.3, alpha=0.7)
    axes_common(axC, "Wilcoxon log2FC\n(SC vs rest)", "Rank in ordered dataset")
    hits_all = np.concatenate([np.asarray(cache[f"{sc_label}|{term}|hits"], dtype=int)
                               for term in order])
    panel_labels(axC, metric, genes, hits_all)

    save(fig, f"gsea_curve_senescence_{sc_label}_combo")


print("=" * 74)
for sc_label in ["SC12", "SC8"]:
    print(f"\n===== {sc_label} =====")
    for term in PATH:
        single(sc_label, term)
    combo(sc_label)

pd.DataFrame(checks).to_csv(CHK, index=False, encoding="utf-8-sig")
bad = int((pd.DataFrame(checks)["n_pairs"] > 0).sum()) if checks else 0
print("\n" + "=" * 74)
print(f"图件: {len(checks)} 张  -> {FIG}")
print(f"碰撞: {bad} 张存在告警  检查表: {CHK}")
print("DONE")
