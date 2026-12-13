"""
figure_figureya318_adapted_v2.py
=================================
按 FigureYa318GenesetDEDotplot (BMC Biol 2023 Fig.1f) 规范重构富集点图 — 综合版

模板规范:
  - x = pathway (90° rotated, short labels), y = cell type
  - dot COLOR = effect size (Blue-White-Red diverging: #4682B4 -> #FFFFFF -> #CD2626)
  - dot SIZE  = significance (FDR/adj-P bins; smaller p = bigger dot)
  - BOTTOM CLASSIFICATION STRIP: multi-colour tiles grouping pathways by DB category
  - light grey grid + theme_classic (no top/right spines)

综合图设计 (修复 v1 问题):
  - 每 DB 精选 top 通路 -> 跨 DB 综合 x 轴 (如模板跨功能分类)
  - 底部色带 = DB 分类 (多色块, 模板 style)
  - 通路名短标签: 去前缀 + 下划线转空格 + 限长
  - FDR 分档图例: 正确 -log10 区间标签

输出:
  figureya318_GSEA_all_{topn}.png/pdf   (GSEA 综合, color=NES)
  figureya318_ORA_all_{topn}.png/pdf    (ORA 综合, color=Combined Score)
"""
import pandas as pd
import numpy as np
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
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
DIVERGING = ["#4682B4", "#FFFFFF", "#CD2626"]
DB_STRIP = {
    "GOBP": "#D58986", "GOCC": "#80554C", "GOMF": "#71AC7A",
    "HALLMARK": "#E8D4B4", "KEGG": "#9ECAE1", "Reactome": "#C7B198",
}
DB_LABELS = {"GOBP": "GO BP", "GOCC": "GO CC", "GOMF": "GO MF",
             "HALLMARK": "Hallmark", "KEGG": "KEGG", "Reactome": "Reactome"}

CLUSTER_ORDER = ["C0", "C6", "C7"] + [f"SC{i}" for i in range(16)]

def fix_cluster(s):
    s = str(s)
    if s.startswith("SCSC"): return s[2:]
    return s

def short_term(t, line_len=20, max_total=42):
    """FigureYa318-style label: strip prefixes, lowercase, remove filler words.
    Uses FULL readable names (like the template's tolower(gsub(...))), wraps to 2 lines,
    truncates with ellipsis only for pathologically long GO terms."""
    s = str(t)
    for pfx in ["HALLMARK_", "GOBP:", "GOCC:", "GOMF:", "KEGG_", "REACTOME_"]:
        s = s.replace(pfx, "")
    s = s.replace("_", " ").lower()
    # remove filler words (keeps meaningful keywords)
    fillers = ["response to ", "regulation of ", "involved in ", "the ", "and ",
               "process ", "pathway ", " signaling", " biological ", " cellular ",
               " negative ", " positive ", " regulation"]
    for f in fillers:
        s = s.replace(f, " ")
    s = " ".join(s.split())
    if len(s) <= max_total:
        return s
    # long term: wrap into 2 lines at word boundaries, else truncate
    words = s.split(" ")
    line1, line2 = "", ""
    for w in words:
        if len(line1) + len(w) + 1 <= line_len:
            line1 = (line1 + " " + w).strip()
        elif len(line2) + len(w) + 1 <= line_len:
            line2 = (line2 + " " + w).strip()
        elif not line2:
            line2 = w
    if not line2:
        return line1
    if len(line2) > line_len:
        line2 = line2[:line_len - 1] + "…"
    return line1 + "\n" + line2

def save_fig(fig, name):
    for ext in ["png", "pdf"]:
        fig.savefig(STAGE06_PDF / f"{name}.{ext}", dpi=300, bbox_inches="tight",
                    facecolor="white", edgecolor="none")
    fig.savefig(FIG / f"{name}.png", dpi=300, bbox_inches="tight",
                facecolor="white", edgecolor="none")
    plt.close(fig)
    print(f"  saved {name}", flush=True)


def plot_318(df, name, color_col, size_col, cbar_label, size_label="-log10(FDR)",
             topn_per_db=3, cmap_diverging=True):
    """FigureYa318-style combined dotplot across DBs."""
    df = df.dropna(subset=[color_col, size_col]).copy()
    df["sig_log10"] = -np.log10(df[size_col].astype(float).replace(0, 1e-300).clip(lower=1e-300))

    # select top pathways: per DB, keep top-3 by |color|*sig across all clusters
    df["rank_score"] = abs(df[color_col]) * df["sig_log10"]
    sel_terms = []
    for db, g in df.groupby("Database"):
        top = g.groupby("Term")["rank_score"].max().nlargest(topn_per_db).index.tolist()
        sel_terms.extend(top)
    df = df[df["Term"].isin(sel_terms)].copy()

    clusters_present = [c for c in CLUSTER_ORDER if c in df["Cluster"].values]
    # term order: group by DB (strip colour), then by importance
    term_db = df.groupby("Term")["Database"].first()
    term_imp = df.groupby("Term")["rank_score"].max()
    db_order = ["GOBP", "GOCC", "GOMF", "HALLMARK", "KEGG", "Reactome"]
    term_order = []
    for db in db_order:
        terms_db = [t for t in term_db.index if term_db[t] == db]
        terms_db.sort(key=lambda t: -term_imp[t])
        term_order.extend(terms_db)

    n_row, n_col = len(clusters_present), len(term_order)
    # colour matrix
    cmat = pd.DataFrame(np.nan, index=clusters_present, columns=term_order)
    smat = pd.DataFrame(np.nan, index=clusters_present, columns=term_order)
    for _, r in df.iterrows():
        if r["Cluster"] in cmat.index and r["Term"] in cmat.columns:
            cmat.loc[r["Cluster"], r["Term"]] = r[color_col]
            smat.loc[r["Cluster"], r["Term"]] = r[size_col]

    # significance bins (4 levels) — cap -log10 at reasonable range
    smat_vals = smat.values.astype(float)
    neglog = -np.log10(np.where(np.isnan(smat_vals), np.nan, np.maximum(smat_vals, 1e-300)))
    neglog = np.clip(neglog, 0, 5)   # cap at 5 (FDR ~ 1e-5)
    vals = neglog[~np.isnan(neglog)]
    if len(vals) > 0:
        bins = np.quantile(vals, [0, 0.33, 0.66, 1.0])
        bins = np.unique(bins)
    else:
        bins = np.array([0, 1, 2, 3])
    sizes_map = {1: 45, 2: 100, 3: 180, 4: 300}
    lvl = np.digitize(np.nan_to_num(neglog, nan=-1), bins)
    dot_sizes = np.vectorize(lambda l: sizes_map.get(int(l), 40))(lvl).astype(float)
    dot_sizes[np.isnan(neglog)] = np.nan

    # colour norm
    cmap = plt.cm.RdBu_r if cmap_diverging else plt.cm.YlOrRd
    cv = cmat.values.astype(float)
    if cmap_diverging:
        vmax = np.nanmax(np.abs(cv)) if np.isfinite(cv).any() else 1.0
        vmax = max(vmax, 1e-9)
        norm = TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax)
    else:
        vmax = np.nanmax(cv) if np.isfinite(cv).any() else 1.0
        vmax = max(vmax, 1e-9)
        norm = plt.Normalize(vmin=0, vmax=vmax)

    fig_h = max(5.0, 0.42 * n_row + 1.5)
    fig_w = max(14, 0.95 * n_col + 3.5)   # wide enough for 2-line full labels
    fig, ax = plt.subplots(figsize=(fig_w, fig_h + 0.7))

    for i, cl in enumerate(clusters_present):
        for j, t in enumerate(term_order):
            cval = cmat.loc[cl, t]
            s = dot_sizes[i, j]
            if np.isnan(cval) or np.isnan(s):
                continue
            ax.scatter(j, i, s=s, c=[cmap(norm(cval))],
                       edgecolors="#333333", linewidths=0.25, zorder=3)

    # grid (FigureYa318 style)
    ax.set_xticks(np.arange(-0.5, n_col + 0.5))
    ax.set_yticks(np.arange(-0.5, n_row + 0.5))
    ax.grid(color="grey", ls="-", lw=0.5, alpha=0.3)
    ax.set_axisbelow(True)

    ax.set_xticks(range(n_col))
    ax.set_xticklabels([short_term(t) for t in term_order], rotation=90,
                       fontsize=7.6, ha="center", va="top", linespacing=1.15)
    ax.set_yticks(range(n_row))
    ax.set_yticklabels(clusters_present, fontsize=8.5)
    ax.set_ylim(-0.5, n_row - 0.5)
    # generous bottom room so 90-degree multi-line labels are never clipped
    fig.subplots_adjust(bottom=0.30)
    fig.canvas.draw()
    # enforce bottom margin explicitly (bbox_inches='tight' may still clip multiline
    # rotated tick labels; pad the axes bbox instead)
    for sp in ["top", "right"]:
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_visible(False)
    ax.spines["left"].set_visible(False)

    # ── bottom DB classification strip (multi-colour, template p2) ──
    strip_h = 0.045
    pos = ax.get_position()
    strip = fig.add_axes([pos.x0, pos.y0 - strip_h - 0.005, pos.width, strip_h])
    for j, t in enumerate(term_order):
        db = term_db[t]
        strip.add_patch(Rectangle((j - 0.5, 0), 1, 1, facecolor=DB_STRIP.get(db, "#CCCCCC"),
                                  edgecolor="white", lw=0.4))
    strip.set_xlim(-0.5, n_col - 0.5); strip.set_ylim(0, 1)
    strip.set_xticks([]); strip.set_yticks([])
    for sp in strip.spines.values():
        sp.set_visible(False)

    # strip legend (DB colours)
    db_handles = [Rectangle((0, 0), 1, 1, facecolor=DB_STRIP[d], label=DB_LABELS.get(d, d))
                  for d in [db for db in db_order if db in term_db.values]]
    strip.legend(handles=db_handles, loc="upper right", fontsize=6, frameon=False,
                 ncol=len(db_handles), bbox_to_anchor=(1.0, 1.6), handlelength=0.8, handleheight=0.8)

    # colorbar
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax,
                      fraction=0.02, pad=0.02)
    cb.set_label(cbar_label, fontsize=8.5)
    cb.ax.tick_params(labelsize=7)

    # size legend (significance bins, label = -log10(FDR))
    n_bins = len(bins)
    sig_handles, leg_labels = [], []
    for l in sorted(sizes_map):
        if l > n_bins:
            continue
        hi = bins[min(l, n_bins - 1)]
        lo = bins[l - 1] if l - 1 >= 0 else 0
        sig_handles.append(Line2D([0], [0], marker='o', ls='', ms=np.sqrt(sizes_map[l]) / 2.4,
                                  color="#BBBBBB", mec="#333333", mew=0.3))
        leg_labels.append(f"{lo:.1f}-{hi:.1f}")
    for h, lab in zip(sig_handles, leg_labels):
        h.set_label(lab)
    if sig_handles:
        ax.legend(handles=sig_handles, title=size_label, fontsize=6.5,
                  title_fontsize=7, loc="lower right", frameon=False, handletextpad=0.4)

    ax.set_title(name, fontsize=12, fontweight="bold", pad=10)
    save_fig(fig, f"figureya318_{name}_V2")


# ═══════════════════════════════════════════════════════════
print("GSEA combined (color=NES)...")
gsea = pd.read_csv(GSEA_CSV)
gsea["Cluster"] = gsea["Cluster"].map(fix_cluster)
gsea = gsea[gsea["Cluster"].isin(CLUSTER_ORDER)].copy()
plot_318(gsea, "GSEA_all_top4", color_col="NES", size_col="FDR_q",
         cbar_label="NES", topn_per_db=4, cmap_diverging=True)

print("ORA combined (color=Combined Score)...")
ora = pd.read_csv(ORA_CSV)
ora["Cluster"] = ora["Cluster"].map(fix_cluster)
ora = ora[ora["Cluster"].isin(CLUSTER_ORDER)].copy()
pcol = "Adjusted P-value" if "Adjusted P-value" in ora.columns else "P-value"
plot_318(ora, "ORA_all_top4", color_col="Combined Score", size_col=pcol,
         cbar_label="Combined Score", topn_per_db=4, cmap_diverging=False)

print("ALL DONE")
