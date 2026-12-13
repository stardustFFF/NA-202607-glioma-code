# -*- coding: utf-8 -*-
"""
figure_neural_dev_gsea_v1.py  (2026-08-28)
===========================================
神经发育特征验证图（输入 = verify_dge_gsea_neural_dev_v1.py 的输出表）。

51a: GO/KEGG/Reactome 神经发育术语 NES 热图 × 16 SC
     （单元格 = v4 NES，* = FDR<0.05；列按复发比例升序=右侧最复发）
51b: 每库 per-SC 神经发育术语 mean NES lollipop + FDR<0.05 up/down 计数

输出: figures/51a_neural_dev_gsea_v1.png, figures/51b_neural_dev_gsea_v1.png
      + stage06_malignant_subcluster/outputs/figures/enrichment/ png+pdf 副本
"""
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
import pandas as pd
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

ROOT = Path(r"D:\wisp-sci\ScMice\newAnno")
TBL = ROOT / "results" / "tables"
FIG = ROOT / "figures"
STAGE = ROOT / "stage06_malignant_subcluster" / "outputs" / "figures" / "enrichment"
FIG.mkdir(exist_ok=True)
STAGE.mkdir(parents=True, exist_ok=True)

# figure-style 侧车（尽力加载；失败则回退默认样式）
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

summ = pd.read_csv(TBL / "neural_dev_gsea_v1_summary.csv")
terms = pd.read_csv(TBL / "neural_dev_gsea_v1_terms.csv")
DBs = ["GOBP", "KEGG", "Reactome"]
DB_TITLE = {"GOBP": "GO Biological Process", "KEGG": "KEGG", "Reactome": "Reactome"}
order = (summ[summ["Database"] == "GOBP"].sort_values("frac_relapse")
         ["cluster"].tolist())  # 复发比例升序
print("SC order (relapse asc):", order, flush=True)

NEG = "#B2182B"
POS = "#2166AC"
CMAP = "RdBu_r"
CAPS = {"GOBP": 30, "KEGG": 20, "Reactome": 20}


def collision_scan(fig):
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


def trunc(s, n=52):
    return s if len(s) <= n else s[: n - 1] + "…"


def clean_label(s, n=42):
    """Reactome 术语去掉 R-HSA-xxxx 编号，避免长标签跨面板重叠。"""
    s = s.split(" R-HSA-")[0].strip()
    return trunc(s, n)


# ═══════════════════════════════════════════════════════════════════════
# 51a 热图
vmax = float(np.nanmax(np.abs(terms["NES"])))
fig, axes = plt.subplots(1, 3, figsize=(17.5, 9.2),
                         gridspec_kw={"wspace": 0.45})
for ax, db in zip(axes, DBs):
    sub = terms[terms["Database"] == db]
    piv = sub.pivot_table(index="Term", columns="cluster", values="NES")
    fdr = sub.pivot_table(index="Term", columns="cluster",
                          values="FDR q-val") < 0.05
    piv = piv[order]
    fdr = fdr[order]
    sig_any = fdr.any(axis=1)
    maxabs = piv.abs().max(axis=1)
    cap = CAPS[db]
    by_maxabs = maxabs.sort_values(ascending=False).index.tolist()
    keep = [t for t in by_maxabs if sig_any[t]] + [t for t in by_maxabs if not sig_any[t]]
    keep = keep[:cap]
    piv = piv.loc[keep]
    fdr = fdr.loc[keep]
    im = ax.imshow(piv.values, cmap=CMAP, vmin=-vmax, vmax=vmax, aspect="auto")
    for i in range(piv.shape[0]):
        for j in range(piv.shape[1]):
            v = piv.values[i, j]
            if np.isnan(v):
                continue
            txt = "*" if fdr.values[i, j] else ""
            ax.text(j, i, txt, ha="center", va="center", fontsize=6.5,
                    color="white" if abs(v) > 0.75 * vmax else "black")
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([f"{s}\n{summ[summ.cluster==s].frac_relapse.iloc[0]*100:.0f}%" for s in order],
                       fontsize=6)
    ax.set_yticks(range(len(piv.index)))
    ax.set_yticklabels([clean_label(t) for t in piv.index], fontsize=6)
    ax.tick_params(axis="x", length=0)
    ax.tick_params(axis="y", length=0)
    n_sig_terms = int(sig_any.sum())
    ax.set_title(f"{DB_TITLE[db]} · {len(piv)} neural-dev terms "
                 f"({n_sig_terms} sig in ≥1 SC)", fontsize=8)
fig.suptitle("Neural-development GSEA NES across malignant subclusters (v4 standard · "
             "mouse GMT · full-genome wilcoxon · 1000 perm) — * FDR<0.05 · "
             "columns sorted by relapse fraction (right = most relapse)",
             fontsize=9, y=0.99)
cax = fig.add_axes([0.30, 0.02, 0.40, 0.02])
cb = fig.colorbar(im, cax=cax, orientation="horizontal")
cb.set_label("GSEA NES (semantic zero = no enrichment)", fontsize=7)
cb.ax.tick_params(labelsize=6)
collision_scan(fig)
for name in ("51a_neural_dev_gsea_v1",):
    fig.savefig(FIG / f"{name}.png", dpi=300, bbox_inches="tight",
                facecolor="white")
    fig.savefig(STAGE / f"{name}.png", dpi=300, bbox_inches="tight",
                facecolor="white")
    fig.savefig(STAGE / f"{name}.pdf", bbox_inches="tight", facecolor="white")
print("51a saved", flush=True)
plt.close(fig)

# ═══════════════════════════════════════════════════════════════════════
# 51b lollipop
fig, axes = plt.subplots(1, 3, figsize=(17.5, 5.2), sharey=True)
for ax, db in zip(axes, DBs):
    s = summ[summ["Database"] == db].set_index("cluster").loc[order]
    x = np.arange(len(order))
    y = s["mean_NES"].values
    for xi, yi in zip(x, y):
        ax.plot([xi, xi], [0, yi], color="#BBBBBB", lw=0.9, zorder=1)
        ax.scatter([xi], [yi], s=30, zorder=2,
                   color=POS if yi >= 0 else NEG)
        if s.loc[order[xi], "n_up_FDR005"] > 0:
            ax.text(xi, yi + 0.06, f"↑{s.loc[order[xi], 'n_up_FDR005']}",
                    ha="center", va="bottom", fontsize=5.5, color=POS)
        if s.loc[order[xi], "n_down_FDR005"] > 0:
            ax.text(xi, yi - 0.06, f"↓{s.loc[order[xi], 'n_down_FDR005']}",
                    ha="center", va="top", fontsize=5.5, color=NEG)
    ax.axhline(0, color="black", lw=0.7)
    ax.set_xticks(x)
    ax.set_xticklabels(order, fontsize=6.5)
    ax.tick_params(axis="x", rotation=90)
    ax.set_title(f"{DB_TITLE[db]} — mean NES of curated neural-dev terms",
                 fontsize=8)
    ax.margins(y=0.25)
axes[0].set_ylabel("mean NES (neural-dev terms)", fontsize=7)
fig.suptitle("Neural-development terms: no consistent GSEA enrichment toward relapse (SC0/SC12 positive outliers only) — "
             "per-SC mean NES (v4 standard); ↑/↓ = FDR<0.05 up/down term counts",
             fontsize=9, y=0.98)
collision_scan(fig)
for name in ("51b_neural_dev_gsea_v1",):
    fig.savefig(FIG / f"{name}.png", dpi=300, bbox_inches="tight",
                facecolor="white")
    fig.savefig(STAGE / f"{name}.png", dpi=300, bbox_inches="tight",
                facecolor="white")
    fig.savefig(STAGE / f"{name}.pdf", bbox_inches="tight", facecolor="white")
print("51b saved", flush=True)
plt.close(fig)
print("done", flush=True)
