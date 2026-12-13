"""
figure_figureya318_adapted.py
===============================
按 FigureYa318GenesetDEDotplot 发表级规范重构富集点图

模板规范 (FigureYa318, BMC Biol 2023):
  - x = pathway (90° rotated labels), y = group
  - dot COLOR = effect size (diverging Blue-White-Red: #4682B4 -> #FFFFFF -> #CD2626)
  - dot SIZE  = significance (FDR cut into bins; smaller FDR = larger dot)
  - bottom classification strip (colored tiles under x-axis)
  - light grey grid + theme_classic (no top/right spines)

数据映射 (本项目的 ORA/GSEA 结果):
  - y = Cluster (C0/C6/C7/SC0..SC15)
  - x = Term (top terms per cluster, 按分类排序)
  - color = NES (GSEA) 或 Combined Score (ORA)
  - size  = FDR_q 分档 (GSEA) 或 Adjusted P-value 分档 (ORA)
  - 底部色带 = Database 分类 (GSEA: GOBP/HALLMARK/KEGG/Reactome; ORA: 6 DB)

输出:
  figures/enrichment/gsea_figureya318_{DB}.png   + stage06 PDF
  figures/enrichment/ora_figureya318_{DB}.png    + stage06 PDF
"""
import pandas as pd
import numpy as np
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba, TwoSlopeNorm
from matplotlib.patches import Rectangle
from pathlib import Path
import warnings
warnings.filterwarnings("ignore")

PROJECT = Path(r"D:\wisp-sci\ScMice\newAnno")
FIG = PROJECT / "figures" / "enrichment"
STAGE06_PDF = PROJECT / "stage06_malignant_subcluster" / "outputs" / "enrichment" / "figures" / "enrichment"
ORA_CSV = PROJECT / "stage06_malignant_subcluster" / "outputs" / "enrichment" / "Summary" / "all_clusters_all_enrichment_results_with_GSEA.csv"
GSEA_CSV = PROJECT / "stage06_malignant_subcluster" / "outputs" / "enrichment" / "GSEA_manual" / "all_GSEA_manual_results.csv"

os.makedirs(FIG, exist_ok=True)
os.makedirs(STAGE06_PDF, exist_ok=True)

# ── FigureYa318 palette ──
DIVERGING = ["#4682B4", "#FFFFFF", "#CD2626"]   # low -> mid -> high effect
DB_STRIP = {
    "GOBP": "#D58986", "GOCC": "#80554C", "GOMF": "#71AC7A",
    "HALLMARK": "#E8D4B4", "KEGG": "#9ECAE1", "Reactome": "#C7B198",
}

CLUSTER_ORDER = ["C0", "C6", "C7"] + [f"SC{i}" for i in range(16)]

def fix_cluster(s):
    s = str(s)
    if s.startswith("SCSC"): return s[2:]
    return s

def save_fig(fig, name):
    for ext in ["png", "pdf"]:
        fig.savefig(STAGE06_PDF / f"{name}.{ext}", dpi=300, bbox_inches="tight",
                    facecolor="white", edgecolor="none")
    fig.savefig(FIG / f"{name}.png", dpi=300, bbox_inches="tight",
                facecolor="white", edgecolor="none")
    plt.close(fig)
    print(f"  saved {name}", flush=True)


def plot_figureya318_dotplot(df, name, xcol, ycol, color_col, size_col, cbar_label,
                             size_label, cmap_diverging=True, topn=14):
    """
    FigureYa318-style dot plot.
    df: data with columns xcol (term), ycol (cluster), color_col, size_col.
    """
    # keep top terms: top-n by |color|*significance per cluster, then unify
    df = df.dropna(subset=[color_col, size_col]).copy()
    df["rank"] = abs(df[color_col]) * (-np.log10(df[size_col].clip(lower=1e-300)))
    top_terms = set()
    for _, g in df.groupby(ycol):
        top_terms.update(g.nlargest(3, "rank")[xcol].tolist())
    # limit total terms
    term_importance = df[df[xcol].isin(top_terms)].groupby(xcol)["rank"].max()
    top_terms = term_importance.nlargest(topn).index.tolist()

    df = df[df[xcol].isin(top_terms)].copy()
    clusters_present = [c for c in CLUSTER_ORDER if c in df[ycol].values]
    terms_present = sorted(top_terms, key=lambda t: -term_importance[t])
    # term order: by classification (DB strip) then importance -> keep as-is (already sorted)
    term_order = terms_present

    # pivot matrices
    color_mat = pd.DataFrame(np.nan, index=clusters_present, columns=term_order)
    size_mat = pd.DataFrame(np.nan, index=clusters_present, columns=term_order)
    for _, r in df.iterrows():
        if r[ycol] in color_mat.index and r[xcol] in color_mat.columns:
            color_mat.loc[r[ycol], r[xcol]] = r[color_col]
            size_mat.loc[r[ycol], r[xcol]] = r[size_col]

    # significance bins (FigureYa318: FDR cut; larger significance = bigger dot)
    sig = size_mat.values
    # bin into 4 levels by -log10
    neglog = -np.log10(np.nan_to_num(sig, nan=1.0).clip(1e-300, 1.0))
    bins = np.percentile(neglog[neglog > 0], [0, 33, 66, 100]) if (neglog > 0).any() else [0, 1, 2, 3]
    bins = np.unique(np.append(bins, bins[-1] + 1e-9))
    sizes_map = {1: 40, 2: 90, 3: 160, 4: 260}
    sig_level = np.digitize(neglog, bins)  # 1..4
    dot_sizes = np.vectorize(lambda l: sizes_map.get(l, 40))(sig_level).astype(float)
    dot_sizes[np.isnan(size_mat.values)] = np.nan

    # color matrix
    cmap = plt.cm.RdBu_r if cmap_diverging else plt.cm.YlOrRd
    vmax = np.nanmax(np.abs(color_mat.values)) if cmap_diverging else np.nanmax(color_mat.values)
    vmax = max(vmax, 1e-9)
    if cmap_diverging:
        norm = TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax)
    else:
        norm = plt.Normalize(vmin=0, vmax=vmax)

    n_row, n_col = len(clusters_present), len(term_order)
    fig_h = max(4.5, 0.45 * n_row + 1.2)
    fig_w = max(10, 0.55 * n_col + 3)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h + 0.6))

    x = np.arange(n_col)
    y = np.arange(n_row)[::-1]  # cluster top->bottom

    for i, cl in enumerate(clusters_present):
        for j, t in enumerate(term_order):
            cval = color_mat.loc[cl, t]
            s = dot_sizes[i, j]
            if np.isnan(cval) or np.isnan(s):
                continue
            ax.scatter(j, i, s=s, c=[cmap(norm(cval))],
                       edgecolors="#333333", linewidths=0.25, zorder=3)

    # light grey grid (FigureYa318 style)
    ax.set_xticks(np.arange(-0.5, n_col + 0.5))
    ax.set_yticks(np.arange(-0.5, n_row + 0.5))
    ax.grid(color="grey", ls="-", lw=0.5, alpha=0.35)
    ax.set_axisbelow(True)

    ax.set_xticks(x)
    ax.set_xticklabels(term_order, rotation=90, fontsize=7.2, ha="center", va="top")
    ax.set_yticks(y)
    ax.set_yticklabels(clusters_present, fontsize=8.5)
    ax.set_ylim(-0.5, n_row - 0.5)

    # spines off (theme_classic-like, keep bottom/left faint)
    for sp in ["top", "right"]:
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_visible(False)
    ax.spines["left"].set_visible(False)

    # ── bottom classification strip (FigureYa318 p2) ──
    strip_ax = ax.inset_axes([0, -0.09, 1, 0.06]) if False else None
    # simpler: colour the x tick labels area via a bottom strip axis
    strip_h = 0.055
    strip = fig.add_axes([ax.get_position().x0, ax.get_position().y0 - strip_h - 0.01,
                          ax.get_position().width, strip_h])
    for j, t in enumerate(term_order):
        # classification = DB (from df)
        db = df[df[xcol] == t]["Database"].mode().iloc[0] if "Database" in df.columns else "GOBP"
        strip.add_patch(Rectangle((j - 0.5, 0), 1, 1, facecolor=DB_STRIP.get(db, "#CCCCCC"),
                                  edgecolor="white", lw=0.5))
    strip.set_xlim(-0.5, n_col - 0.5)
    strip.set_ylim(0, 1)
    strip.set_xticks([]); strip.set_yticks([])
    for sp in strip.spines.values():
        sp.set_visible(False)

    # colorbar
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax,
                      fraction=0.025, pad=0.02)
    cb.set_label(cbar_label, fontsize=8.5)
    cb.ax.tick_params(labelsize=7)

    # size legend (significance bins)
    from matplotlib.lines import Line2D
    n_bins = len(bins)
    leg_labels = []
    sig_handles = []
    for l in sorted(sizes_map):
        if l > n_bins:
            continue  # bins may be fewer after unique()
        hi = bins[min(l, n_bins - 1)]
        lo = bins[l - 1] if l - 1 >= 0 else 0
        sig_handles.append(
            Line2D([0], [0], marker='o', ls='', ms=np.sqrt(sizes_map[l]) / 2.4,
                   color="#BBBBBB", mec="#333333", mew=0.3))
        leg_labels.append(f"-log10(p) {lo:.0f}-{hi:.0f}")
    for h, lab in zip(sig_handles, leg_labels):
        h.set_label(lab)
    if sig_handles:
        ax.legend(handles=sig_handles, title=size_label, fontsize=6.5, title_fontsize=7,
                  loc="lower right", frameon=False, handletextpad=0.5)

    ax.set_title(name, fontsize=11, fontweight="bold", pad=8)
    save_fig(fig, f"figureya318_{name}_V1")


# ═══════════════════════════════════════════════════════════
# 1. GSEA dotplots (color = NES, size = FDR)
# ═══════════════════════════════════════════════════════════
print("GSEA...")
gsea = pd.read_csv(GSEA_CSV)
gsea["Cluster"] = gsea["Cluster"].map(fix_cluster)
gsea = gsea[gsea["Cluster"].isin(CLUSTER_ORDER)].copy()
for db, g in gsea.groupby("Database"):
    if g["NES"].nunique() < 3:
        continue
    plot_figureya318_dotplot(
        g, f"GSEA_{db}", xcol="Term", ycol="Cluster",
        color_col="NES", size_col="FDR_q",
        cbar_label="NES", size_label="FDR (log10)",
        cmap_diverging=True,
    )

# ═══════════════════════════════════════════════════════════
# 2. ORA dotplots (color = Combined Score, size = adj p)
# ═══════════════════════════════════════════════════════════
print("ORA...")
ora = pd.read_csv(ORA_CSV)
ora["Cluster"] = ora["Cluster"].map(fix_cluster)
ora = ora[ora["Cluster"].isin(CLUSTER_ORDER)].copy()
pcol = "Adjusted P-value" if "Adjusted P-value" in ora.columns else "P-value"
for db, g in ora.groupby("Database"):
    if g["Combined Score"].nunique() < 3:
        continue
    plot_figureya318_dotplot(
        g, f"ORA_{db}", xcol="Term", ycol="Cluster",
        color_col="Combined Score", size_col=pcol,
        cbar_label="Combined Score", size_label="adj. P",
        cmap_diverging=False,
    )

print("ALL DONE")
