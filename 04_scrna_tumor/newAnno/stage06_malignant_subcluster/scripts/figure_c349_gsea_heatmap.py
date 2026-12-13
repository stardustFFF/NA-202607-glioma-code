# -*- coding: utf-8 -*-
"""
figure_c349_gsea_heatmap.py  (2026-08-31, v1)
=============================================
59_neural_dev_lineage_heatmap_single 的 smzy_202404 c3/c4/c9 版：
三簇（外部细胞系 marker cluster 3/4/9）多数据库 GSEA NES 热图。

样式同 59（单面板热图）：
  - 行 = 精选富集程序（每簇×每库 FDR q-val top5，合并去重 40 行，
    按归属簇分 3 组，组间灰色横线 = 簇组边界）；
  - 列 = C3 / C4 / C9 三簇（副标签 = 该簇 DEG 数）；
  - 格值 = 该通路在三簇 GSEA 中的 NES（非该簇记录 → NaN 留白）；
  - 配色 RdBu_r（正 NES 红 / 负 NES 蓝），对称 vmax；
  - 白粗框 = FDR<0.05（gseapy BH q-val）；
  - 右侧色条 GSEA NES；底部图例解释灰线。

输入: results/tables/smzy_202404/gsea_c349_multidb/gsea_c349_all_results.csv
输出: figures/c349_gsea_heatmap_v1.png
      figures/smzy_202404/c349_gsea_heatmap_v1.png/.pdf
      stage06_malignant_subcluster/outputs/figures/enrichment/ 同名副本
      results/tables/smzy_202404/gsea_c349_multidb/c349_gsea_heatmap_selected.csv
"""
import sys
sys.stdout.reconfigure(encoding="utf-8")
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle
from matplotlib.lines import Line2D
from PIL import Image

ROOT = Path(r"D:\wisp-sci\ScMice\newAnno")
TBL = ROOT / "results" / "tables" / "smzy_202404" / "gsea_c349_multidb"
FIG = ROOT / "figures"
FIG_SMZY = ROOT / "figures" / "smzy_202404"
STAGE = ROOT / "stage06_malignant_subcluster" / "outputs" / "figures" / "enrichment"
FIG_SMZY.mkdir(parents=True, exist_ok=True)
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
    apply_figure_style(sizes=(8, 7, 6))
    print("figure-style kernel applied", flush=True)
except Exception as e:
    print("figure-style kernel unavailable:", e, flush=True)
    plt.rcParams.update({"font.size": 7, "axes.titlesize": 8,
                         "axes.labelsize": 7, "xtick.labelsize": 6,
                         "ytick.labelsize": 6, "figure.dpi": 100})

# 字体 Arial + TrueType 嵌入（同 59）
plt.rcParams["font.family"] = "Arial"
plt.rcParams["font.sans-serif"] = ["Arial"]
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42

CMAP = "RdBu_r"     # 同 59（正 NES 红 / 负 NES 蓝）
FIG_W, FIG_H = 130.0, 240.0   # mm：3 列 × 40 行（行标签加宽到 56 字符）
K = 5               # 每簇×每库 FDR top K
DB_ORDER = ["GOBP", "Reactome", "KEGG"]
CLUSTERS = [3, 4, 9]
COL_NAMES = {3: "C3", 4: "C4", 9: "C9"}
DEG_N = {3: 1632, 4: 3688, 9: 4844}   # All2510.6Marker.csv 实测
# 超长通路手动短名（唯一一条 72 字符的）
OVERRIDE = {
    "Immunoregulatory Interactions Between A Lymphoid And A non-Lymphoid Cell":
        "Immunoregulatory Interactions (Lymphoid/non-Lymphoid)",
}


def short_name(db, term, maxlen=56):
    """自动短化：去 (GO:...) / R-HSA-... 后缀，超长截断；OVERRIDE 优先（短化后形态）。"""
    if db == "GOBP":
        s = term.split(" (GO:")[0]
    elif db == "Reactome":
        s = term.split(" R-HSA-")[0]
    else:
        s = term
    s = OVERRIDE.get(s, s)
    if len(s) > maxlen:
        s = s[: maxlen - 1].rstrip() + "…"
    return s


# ── 行集：每簇×每库 FDR top5，合并去重，首次出现簇为准 ──────────────
df = pd.read_csv(TBL / "gsea_c349_all_results.csv")
df.columns = [c.strip() for c in df.columns]
fdr_idx = df.set_index(["Database", "Term", "Cluster"])["FDR q-val"]
nes_idx = df.set_index(["Database", "Term", "Cluster"])["NES"]

seen, rows = set(), []
for c in CLUSTERS:
    for db in DB_ORDER:
        sub = df[(df.Cluster == c) & (df.Database == db)].sort_values("FDR q-val").head(K)
        for _, r in sub.iterrows():
            key = (r.Database, r.Term)
            if key in seen:
                continue
            seen.add(key)
            rows.append((c, db, r.Term))
print(f"heatmap rows: {len(rows)} (grp sizes: "
      f"{pd.Series([r[0] for r in rows]).value_counts().sort_index().to_dict()})", flush=True)

n_r, n_c = len(rows), len(CLUSTERS)
mat = np.full((n_r, n_c), np.nan)
smat = np.zeros((n_r, n_c), dtype=bool)
for i, (c0, db, term) in enumerate(rows):
    for j, c in enumerate(CLUSTERS):
        v = nes_idx.get((db, term, c), np.nan)
        f = fdr_idx.get((db, term, c), np.nan)
        mat[i, j] = v
        smat[i, j] = bool(f < 0.05) if f == f else False
vmax = float(np.nanmax(np.abs(mat)))
print(f"vmax |NES| = {vmax:.2f}; NaN cells = {int(np.isnan(mat).sum())}/{n_r * n_c}", flush=True)

# 行组边界（C3 | C4 | C9）
grp_sizes = [sum(1 for r in rows if r[0] == c) for c in CLUSTERS]
breaks = np.cumsum(grp_sizes)[:-1].tolist()
ROW_GRP = {c: f"Cluster {COL_NAMES[c]} top{K}/db" for c in CLUSTERS}

# 唯一化：短化冲突项附加库来源后缀（如 Translation (Reactome)）
DISPLAY, _seen_disp = [], set()
for _c0, _db, _term in rows:
    _s = short_name(_db, _term)
    if _s in _seen_disp:
        _s = f"{_s} ({_db})"
    assert _s not in _seen_disp, f"display still duplicated: {_s}"
    _seen_disp.add(_s)
    DISPLAY.append(_s)
assert len(set(DISPLAY)) == len(DISPLAY), "duplicate display names"

# ── 绘图 ────────────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(FIG_W / 25.4, FIG_H / 25.4))
im = ax.imshow(mat, cmap=CMAP, vmin=-vmax, vmax=vmax, aspect="auto")

# 格内 NES 数值；白粗框 = FDR<0.05（同 59）
for i in range(n_r):
    for j in range(n_c):
        v = mat[i, j]
        if np.isnan(v):
            continue
        col = "white" if abs(v) > 0.45 * vmax else "black"
        ax.text(j, i, f"{v:+.1f}", ha="center", va="center", fontsize=4.5,
                color=col, fontweight="bold" if smat[i, j] else "normal", zorder=6)
        if smat[i, j]:
            ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False,
                                   edgecolor="white", lw=1.1, zorder=5))

# 灰色横线 = 簇组边界（同 59；40 行间距小，线稍粗加深以醒目）
for brk in breaks:
    ax.axhline(brk - 0.5, color="#888888", lw=1.2)

# 列标签：C3/C4/C9 + DEG 数（59 的 SC\n% 对应物）
ax.set_xticks(range(n_c))
xtl = ax.set_xticklabels([f"{COL_NAMES[c]}\nDEG {DEG_N[c]:,}" for c in CLUSTERS], fontsize=5)
for lbl in xtl:
    lbl.set_fontweight("bold")
ax.tick_params(axis="x", length=0)

ax.set_yticks(range(n_r))
ax.set_yticklabels(DISPLAY, fontsize=4.5)
ax.tick_params(axis="y", length=0)
ax.set_ylim(n_r - 0.5, -0.5)

ax.set_title("NES of top enriched programs in marker clusters C3/C4/C9 (GOBP / Reactome / KEGG)\n"
             "white box = FDR<0.05; grey lines = cluster-group boundaries; blank = no record",
             fontsize=5, loc="left")

# 手绘 64 细矩形矢量色条（项目惯例：避免 matplotlib ≥3.6 colorbar PDF 栅格化）
cax = fig.add_axes([0.905, 0.10, 0.012, 0.62])
NSEG = 64
for _k in range(NSEG):
    _t = _k / (NSEG - 1)
    _rgba = im.cmap(im.norm(-vmax + _t * 2 * vmax))
    cax.add_patch(Rectangle((0, _k / NSEG), 1, 1 / NSEG, transform=cax.transAxes,
                            facecolor=_rgba, edgecolor="none"))
cax.set_xlim(0, 1)
cax.set_ylim(0, 1)
cax.set_xticks([])
_tickv = np.linspace(-vmax, vmax, 5)
cax.set_yticks(np.linspace(0, 1, len(_tickv)))
cax.set_yticklabels([f"{v:.0f}" for v in _tickv], fontsize=4.5)
cax.tick_params(axis="y", length=2, labelsize=4.5)
cax.set_ylabel("GSEA NES", fontsize=4.5, rotation=90, labelpad=2)

# 图例：灰线解释（同 59 的 grey line 条目；ring 颜色图例不适用）
leg_handles = [Line2D([0], [0], color="#888888", lw=1.2,
                      label="grey line = cluster-group boundary")]
fig.legend(handles=leg_handles, loc="lower center", ncol=1, frameon=False,
           fontsize=4.5, handlelength=1.4)

plt.subplots_adjust(left=0.36, right=0.90, top=0.955, bottom=0.05)

# ── 保存 ────────────────────────────────────────────────────────────
fig.set_dpi(300)
fig.canvas.draw()
_buf = np.asarray(fig.canvas.buffer_rgba())
_png = Image.fromarray(_buf).convert("RGB")
_png.save(FIG / "c349_gsea_heatmap_v1.png", dpi=(300, 300))
_png.save(FIG_SMZY / "c349_gsea_heatmap_v1.png", dpi=(300, 300))
_png.save(STAGE / "c349_gsea_heatmap_v1.png", dpi=(300, 300))
with plt.rc_context({"savefig.bbox": None}):
    fig.savefig(FIG_SMZY / "c349_gsea_heatmap_v1.pdf", format="pdf")
    fig.savefig(STAGE / "c349_gsea_heatmap_v1.pdf", format="pdf")

# 选点存档（40 行，宽表：NES/FDR × 3 簇）
sel_rows = []
for i, (c0, db, term) in enumerate(rows):
    rec = {"group": COL_NAMES[c0], "Database": db, "Term": term, "display": DISPLAY[i]}
    for c in CLUSTERS:
        rec[f"NES_{COL_NAMES[c]}"] = mat[i, CLUSTERS.index(c)]
        rec[f"FDR_{COL_NAMES[c]}"] = fdr_idx.get((db, term, c), np.nan)
    sel_rows.append(rec)
pd.DataFrame(sel_rows).to_csv(TBL / "c349_gsea_heatmap_selected.csv", index=False)

# 碰撞扫描（同 59）
fig.canvas.draw()
rend = fig.canvas.get_renderer()
labels = [(t, t.get_window_extent(rend)) for t in fig.findobj(matplotlib.text.Text)
          if t.get_text().strip() and t.get_visible()]
frames = [(s, s.get_window_extent(rend)) for ax in fig.axes
          for s in ax.spines.values() if s.get_visible()]
own_ticks = {ax: set(ax.get_xticklabels(which="both") + ax.get_yticklabels(which="both"))
             for ax in fig.axes}
hits = [(a, b) for i, (a, ba) in enumerate(labels)
        for b, bb in labels[i + 1:] if ba.overlaps(bb)]
hits += [(t, s) for t, bt in labels for s, bs in frames
         if bt.overlaps(bs) and t not in own_ticks[s.axes]]
assert not hits, f"collision scan FAILED: {hits}"
print("collision scan clean", flush=True)
print(f"saved: PNG {_png.size} @300dpi = {_png.size[0] / 300 * 25.4:.0f} x "
      f"{_png.size[1] / 300 * 25.4:.0f} mm; PDF {FIG_W}x{FIG_H} mm", flush=True)
