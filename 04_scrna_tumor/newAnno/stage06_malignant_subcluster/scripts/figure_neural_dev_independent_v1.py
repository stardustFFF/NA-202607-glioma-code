# -*- coding: utf-8 -*-
"""
figure_neural_dev_independent_v1.py  (2026-08-28)
==================================================
独立分析图（输入 = dge_independent_v1 / gsea_independent_v2 / neural_dev_independent_v1 输出表；
          不复现、不验证归档 v4 结果）。

52a: 独立 DGE 方向条图 —— 每 SC 的 FDR<0.05 up/down 基因数（自实现 MWU z）
52b: development 组神经发育通路 NES 热图 × 16 SC（独立 fgsea v2；* = FDR<0.05；
     列按复发比例升序，右端最复发；outflow SC 加粗）
52c: development 组 per-SC FDR<0.05 up/down 计数条图

输出: figures/52{a,b,c}_neural_dev_independent_v1.png
      + stage06_malignant_subcluster/outputs/figures/enrichment/ png+pdf 副本
"""
import sys
sys.stdout.reconfigure(encoding="utf-8")
import re
import numpy as np
import pandas as pd
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
_GO_SUFFIX = re.compile(r"\s*\(GO:\d+\)$")

ROOT = Path(r"D:\wisp-sci\ScMice\newAnno")
TBL = ROOT / "results" / "tables"
FIG = ROOT / "figures"
STAGE = ROOT / "stage06_malignant_subcluster" / "outputs" / "figures" / "enrichment"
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
    apply_figure_style(sizes=(8, 7, 6))
    print("figure-style kernel applied", flush=True)
except Exception as e:
    print("figure-style kernel unavailable:", e, flush=True)
    plt.rcParams.update({"font.size": 7, "axes.titlesize": 8,
                         "axes.labelsize": 7, "xtick.labelsize": 6,
                         "ytick.labelsize": 6, "figure.dpi": 100})

NEG = "#B2182B"
POS = "#2166AC"
CMAP = "RdBu_r"
OUTFLOW = ["SC8", "SC15", "SC3", "SC14", "SC10", "SC11", "SC7", "SC13"]

dge = pd.read_csv(TBL / "dge_independent_v1_summary.csv")
cs = pd.read_csv(TBL / "cluster_stage_v4_independent_v1.csv")
cs["frac"] = cs["relapse_frac"]
order = cs.sort_values("frac")["cluster"].tolist()
frac = dict(zip(cs.cluster, cs.frac))
print("SC order (relapse asc):", [(s, f"{frac[s]*100:.0f}%") for s in order], flush=True)

df = pd.read_csv(TBL / "gsea_independent_v2" / "gsea_independent_v2_all_results.csv")
cur = pd.read_csv(TBL / "neural_dev_independent_v1_curated_terms.csv")
cur_map = {(r.db, r.pathway): r.group for _, r in cur.iterrows()}
df["group"] = [cur_map.get((d, p)) for d, p in zip(df.db, df.pathway)]
dev = df[df.group == "development"].copy()
dev["sig"] = (dev.padj < 0.05) & dev.padj.notna()
sig_any = dev.groupby(["db", "pathway"])["sig"].any()


def collision_scan(fig):
    fig.canvas.draw()  # 强制布局（legend 为渲染期布局，否则 bbox 为零面积误报）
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


def set_sc_ticks(ax, bold=True):
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([f"{s}\n{frac[s]*100:.0f}%" for s in order], fontsize=6)
    for lbl, s in zip(ax.get_xticklabels(), order):
        if bold and s in OUTFLOW:
            lbl.set_fontweight("bold")


def save_all(fig, name):
    fig.savefig(FIG / f"{name}.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(STAGE / f"{name}.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(STAGE / f"{name}.pdf", bbox_inches="tight", facecolor="white")
    print(f"{name} saved", flush=True)
    plt.close(fig)


# ═══════════════ 52a: 独立 DGE 方向条图 ═══════════════
dge_i = dge.set_index("cluster").loc[order]
x = np.arange(len(order))
w = 0.38
fig, ax = plt.subplots(figsize=(11.2, 4.4))
ax.bar(x - w / 2, dge_i["n_up_fdr05"], w, color=POS, label="up (FDR<0.05)")
ax.bar(x + w / 2, dge_i["n_down_fdr05"], w, color=NEG, label="down (FDR<0.05)")
ax.set_xticks(x)
ax.set_xticklabels([f"{s}\n{frac[s]*100:.0f}%" for s in order], fontsize=6.5)
for lbl, s in zip(ax.get_xticklabels(), order):
    if s in OUTFLOW:
        lbl.set_fontweight("bold")
ax.set_xlabel("malignant subcluster (relapse %) · bold = SC8 outflow lineage")
ax.set_ylabel("differentially expressed genes (FDR<0.05)")
ax.set_title("Independent DGE: up/down gene counts per subcluster "
             "(own vectorized Mann-Whitney z, all 17,434 genes)", fontsize=8)
ax.legend(frameon=False, fontsize=7, loc="upper left", ncol=2)
ax.margins(x=0.01)
fig.suptitle("Relapse-terminal SC13/SC14 are up-dominated (7,375 / 8,282 up-genes); "
             "WT-like SC3/SC15 are down-dominated (12,135 / 9,590 down-genes)",
             fontsize=9, y=0.99)
collision_scan(fig)
save_all(fig, "52a_dge_independent_v1")

# ═══════════════ 52b: development 组 NES 热图 ═══════════════
piv = dev.pivot_table(index=["db", "pathway"], columns="cluster", values="NES")
piv_sig = dev.pivot_table(index=["db", "pathway"], columns="cluster", values="sig").fillna(False)
rows = piv.loc[sig_any[sig_any].index].copy()
rows_sig = piv_sig.loc[sig_any[sig_any].index].copy()
# 行排序：SC8（outflow 根）NES 降序，其次按最大 |NES|
rows["_sc8"] = rows["SC8"].fillna(-9)
rows["_mx"] = rows.abs().max(axis=1)
rows = rows.sort_values(["_sc8", "_mx"], ascending=[False, False]).drop(columns=["_sc8", "_mx"])
rows_sig = rows_sig.loc[rows.index]
mat = rows[order].values
sigmat = rows_sig[order].values
vmax = float(np.nanmax(np.abs(mat)))
print("52b rows:", len(rows), "vmax:", round(vmax, 2), flush=True)

fig, ax = plt.subplots(figsize=(11.2, max(6.4, 2.2 + len(rows) * 0.155)))
im = ax.imshow(mat, cmap=CMAP, vmin=-vmax, vmax=vmax, aspect="auto")
lab_fs = 6 if len(rows) <= 40 else 5.2
for i in range(mat.shape[0]):
    for j in range(mat.shape[1]):
        v = mat[i, j]
        if np.isnan(v):
            continue
        star = "*" if sigmat[i, j] else ""
        ax.text(j, i, f"{v:+.1f}{star}", ha="center", va="center", fontsize=lab_fs,
                color="white" if abs(v) > 0.72 * vmax else "black")
set_sc_ticks(ax)
ax.set_yticks(range(len(rows.index)))
ax.set_yticklabels([f"[{db}] {_GO_SUFFIX.sub('', p.split(' R-HSA-')[0].strip())}"
                    for db, p in rows.index], fontsize=lab_fs)
ax.tick_params(axis="x", length=0)
ax.tick_params(axis="y", length=0)
dev_total = dev[["db", "pathway"]].drop_duplicates().shape[0]
ax.set_title(f"Development-group neural-dev pathways ({len(rows)} of {dev_total} curated terms, "
             f"FDR<0.05 in ≥1 SC) — * FDR<0.05", fontsize=8)
fig.suptitle("Neural-development NES across subclusters (independent fgsea, fgsea 1.36.2 · "
             "normal-score ranked MWU z · nperm 10000 · seed 2026) — columns sorted by relapse "
             "fraction (right = most relapse) · bold = SC8 outflow lineage",
             fontsize=9, y=0.99)
cax = fig.add_axes([0.30, 0.02, 0.40, 0.02])
cb = fig.colorbar(im, cax=cax, orientation="horizontal")
cb.set_label("GSEA NES (semantic zero = no enrichment)", fontsize=7)
cb.ax.tick_params(labelsize=6)
collision_scan(fig)
save_all(fig, "52b_neural_dev_independent_v1")

# ═══════════════ 52c: development 组 per-SC 计数 ═══════════════
cnt = dev[dev.sig].pivot_table(index="cluster", columns="direction" if "direction" in dev else "sig",
                               values="NES", aggfunc="count").fillna(0)
dev_s = dev[dev.sig].copy()
dev_s["dir"] = np.where(dev_s["NES"] > 0, "up", "down")
cnt = dev_s.pivot_table(index="cluster", columns="dir", values="pathway", aggfunc="count").reindex(
    columns=["up", "down"]).fillna(0).reindex(order)
fig, ax = plt.subplots(figsize=(11.2, 4.4))
xx = np.arange(len(order))
b1 = ax.bar(xx - w / 2, cnt["up"], w, color=POS, label="up (FDR<0.05)")
b2 = ax.bar(xx + w / 2, cnt["down"], w, color=NEG, label="down (FDR<0.05)")
for b in list(b1) + list(b2):
    h = b.get_height()
    if h > 0:
        ax.text(b.get_x() + b.get_width() / 2, h + 0.08, f"{int(h)}",
                ha="center", va="bottom", fontsize=6)
set_sc_ticks(ax)
ymax = max(cnt["up"].max(), cnt["down"].max(), 6)
ax.set_yticks(np.arange(0, ymax + 1, 2))
ax.set_ylim(0, ymax * 1.12)
ax.set_xlabel("malignant subcluster (relapse %) · bold = SC8 outflow lineage")
ax.set_ylabel("significant development-group terms (FDR<0.05)")
ax.set_title("Development-group neural-dev pathways: FDR<0.05 counts per subcluster", fontsize=8)
ax.legend(frameon=False, fontsize=7, loc="upper left", ncol=2)
ax.margins(x=0.01)
def _c(s, d):
    return int(cnt.loc[s, d]) if (s in cnt.index and d in cnt.columns) else 0

# 数据驱动 suptitle：最大 up/down 柱（top-3）+ outflow 根 SC8（不再硬编码 SC 列表）
top_up = cnt["up"].nlargest(3)
top_down = cnt["down"].nlargest(3)
sup = ("top up: " + " · ".join(f"{s}={int(v)}" for s, v in top_up.items()) +
       " | top down: " + " · ".join(f"{s}={int(v)}" for s, v in top_down.items()) +
       f" | outflow root SC8 up={_c('SC8', 'up')}/down={_c('SC8', 'down')}")
fig.suptitle("Development-group neural-dev terms (FDR<0.05) per subcluster — " + sup,
             fontsize=9, y=0.99)
collision_scan(fig)
save_all(fig, "52c_neural_dev_independent_v1")

print("done", flush=True)
