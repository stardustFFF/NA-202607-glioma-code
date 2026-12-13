"""
figure_enrichment_all_v4.py
=============================
统一重做全部富集汇总图（figure-style 合规）

输入: stage06 ORA combined CSV + GSEA manual CSV + stage03 cluster enrichr CSV
输出:
  figures/enrichment/
    summary_bubble_top3_{DB}.png        每个DB一份柱状top3通路气泡图 (6张)
    summary_nes_heatmap.{png,pdf}       GSEA NES热图 (cluster×term)
    stage03_enrichment_dotplot.{png,pdf} stage03 multi-panel dotplot
"""

import pandas as pd
import numpy as np
import os, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
from matplotlib.colors import to_rgba
from pathlib import Path
import warnings
warnings.filterwarnings("ignore")

PROJECT = Path(r"D:\wisp-sci\ScMice\newAnno")
FIG = PROJECT / "figures" / "enrichment"
STAGE06_PDF = PROJECT / "stage06_malignant_subcluster" / "outputs" / "enrichment" / "figures" / "enrichment"
STAGE03_PDF = PROJECT / "stage03_enrichment" / "outputs" / "figures"
ORA_CSV = PROJECT / "stage06_malignant_subcluster" / "outputs" / "enrichment" / "Summary" / "all_clusters_all_enrichment_results_with_GSEA.csv"
GSEA_CSV = PROJECT / "stage06_malignant_subcluster" / "outputs" / "enrichment" / "GSEA_manual" / "all_GSEA_manual_results.csv"

for d in [FIG, STAGE06_PDF, STAGE03_PDF]:
    os.makedirs(d, exist_ok=True)

DB_LABELS = {"GOBP": "GO BP", "GOCC": "GO CC", "GOMF": "GO MF",
             "HALLMARK": "Hallmark", "KEGG": "KEGG", "Reactome": "Reactome"}
DB_COLORS = {"GOBP": "#377EB8", "GOCC": "#4DAF4A", "GOMF": "#984EA3",
             "HALLMARK": "#E64B35", "KEGG": "#FF7F00", "Reactome": "#00A087"}

def fix_cluster(s):
    s = str(s)
    if s.startswith("SCSC"): return s[2:]
    return s

CLUSTER_ORDER = ["C0", "C6", "C7"] + [f"SC{i}" for i in range(16)]

def save_fig(fig, name, stage=None):
    """stage=None -> figures/enrichment/ only; stage='stage03'|'stage06' -> also stage PDF"""
    for ext in ["png", "pdf"]:
        fig.savefig(FIG / f"{name}.{ext}", dpi=300, bbox_inches="tight",
                    facecolor="white", edgecolor="none")
    if stage == "stage06":
        fig.savefig(STAGE06_PDF / f"{name}.pdf", dpi=300, bbox_inches="tight",
                    facecolor="white", edgecolor="none")
    elif stage == "stage03":
        fig.savefig(STAGE03_PDF / f"{name}.pdf", dpi=300, bbox_inches="tight",
                    facecolor="white", edgecolor="none")
    plt.close(fig)
    print(f"  {name}", flush=True)


# ═══════════════════════════════════════════════════════════
# A.  Summary Bubble — Top 3 per cluster per DB
#    Each DB gets its own panel: clusters on x, bubble size=Combined Score,
#    colour=-log10 adj-p, text=top term name.
# ═══════════════════════════════════════════════════════════

print("Loading ORA...")
ora = pd.read_csv(ORA_CSV)
ora["Cluster"] = ora["Cluster"].map(fix_cluster)
ora = ora[ora["Cluster"].isin(CLUSTER_ORDER)].copy()
pval_col = "Adjusted P-value" if "Adjusted P-value" in ora.columns else "P-value"
ora["-log10p"] = -np.log10(ora[pval_col].astype(float).clip(lower=1e-300))
ora["size"] = ora.get("Combined Score", pd.Series(np.ones(len(ora)) * 50)).abs()

# Top 3 per cluster per DB
top3 = ora.groupby(["Cluster", "Database"], group_keys=False).apply(
    lambda g: g.nlargest(3, "-log10p")).reset_index(drop=True)

for db in sorted(top3["Database"].unique()):
    g = top3[top3["Database"] == db].copy()
    g["term_short"] = g["Term"].astype(str).str[:35]
    clusters_present = [c for c in CLUSTER_ORDER if c in g["Cluster"].values]
    # Pivot to matrix
    mat = pd.DataFrame(index=clusters_present, columns=[0,1,2], dtype=object)
    score_mat = np.zeros((len(clusters_present), 3))
    term_annot = pd.DataFrame(index=clusters_present, columns=[0,1,2], dtype=str)
    for ci, cl in enumerate(clusters_present):
        rows = g[g["Cluster"] == cl].sort_values("-log10p", ascending=False).head(3)
        for ri, (_, r) in enumerate(rows.iterrows()):
            score_mat[ci, ri] = r["-log10p"]
            term_annot.iloc[ci, ri] = str(r["Term"])[:32]

    fig, ax = plt.subplots(figsize=(max(10, 1.3*len(clusters_present)), 7))
    sz_raw = g["size"].values
    sz_min, sz_max = sz_raw.min(), sz_raw.max()
    for ci, cl in enumerate(clusters_present):
        for ri in range(3):
            v = score_mat[ci, ri]
            if v > 0:
                s = sz_raw[np.argmax(v == g["-log10p"].values)] if np.any(v == g["-log10p"].values) else 100
                s_norm = 40 + (s - sz_min) / (sz_max - sz_min + 1e-9) * 300
                alpha = max(0.35, min(0.95, v / score_mat.max()))
                ax.scatter(ci + ri*0.25 - 0.25, ri, s=s_norm, c=DB_COLORS.get(db, "#888"),
                           alpha=alpha, edgecolors="black", linewidths=0.4, zorder=3)
                txt = term_annot.iloc[ci, ri] or ""
                if txt:
                    ax.text(ci + ri*0.25 - 0.25, ri + 0.28, txt, fontsize=6.5, ha="center",
                            rotation=35, va="bottom")

    ax.set_xticks(range(len(clusters_present)))
    ax.set_xticklabels(clusters_present, rotation=90, fontsize=8)
    ax.set_yticks([0, 1, 2])
    ax.set_yticklabels(["1st", "2nd", "3rd"], fontsize=9)
    ax.set_title(f"{DB_LABELS.get(db, db)} — Top 3 enriched terms per cluster (ORA)", fontsize=12, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_ylim(-0.6, 3.4)
    # size legend
    ref_sizes = [np.percentile(sz_raw, 25), np.percentile(sz_raw, 75), sz_raw.max()]
    ref_handles = [Line2D([0],[0], marker='o', ls='', ms=np.sqrt(40+(r-sz_min)/(sz_max-sz_min+1e-9)*300)/2,
                   color=DB_COLORS.get(db,"#888"), alpha=0.8, mec='black', mew=0.3, label=f'Score {r:.0f}')
                   for r in ref_sizes]
    ax.legend(handles=ref_handles, title='Combined Score', fontsize=7.5, title_fontsize=8,
              loc='upper right', frameon=False)
    save_fig(fig, f"summary_bubble_top3_{db}", stage="stage06")

print(f"  Summary bubble: {sorted(top3['Database'].unique())}")

# ═══════════════════════════════════════════════════════════
# B.  GSEA NES Heatmap — cluster × term (top per cluster)
# ═══════════════════════════════════════════════════════════

if GSEA_CSV.exists():
    print("Loading GSEA...")
    gsea = pd.read_csv(GSEA_CSV)
    gsea["Cluster"] = gsea["Cluster"].map(fix_cluster)
    gsea = gsea[gsea["Cluster"].isin(CLUSTER_ORDER)].copy()

    # For each DB, select top 2 terms per cluster by abs(NES)*significance
    gsea["rank"] = abs(gsea["NES"]) * (-np.log10(gsea["NOM_p"].clip(lower=1e-5)))
    top2_gsea = gsea.groupby(["Cluster", "Database"], group_keys=False).apply(
        lambda g: g.nlargest(2, "rank")).reset_index(drop=True)

    for db in sorted(top2_gsea["Database"].unique()):
        g = top2_gsea[top2_gsea["Database"] == db].copy()
        # collect unique terms across clusters
        all_terms = list(g["Term"].unique())
        if len(all_terms) < 2:
            continue
        clusters_present = [c for c in CLUSTER_ORDER if c in g["Cluster"].values]

        # Build NES matrix: cluster × term
        mat = pd.DataFrame(np.nan, index=clusters_present, columns=all_terms)
        for _, r in g.iterrows():
            mat.loc[r["Cluster"], r["Term"]] = r["NES"]

        # Keep top 20 terms with most non-NaN entries
        term_counts = mat.notna().sum().sort_values(ascending=False).head(20)
        mat = mat[term_counts.index]

        fig, ax = plt.subplots(figsize=(max(10, 0.5*len(term_counts)+2),
                                        max(3.5, 0.28*len(clusters_present)+1.5)))
        im = ax.imshow(mat.astype(float), aspect="auto", cmap="RdBu_r",
                        vmin=-max(mat.abs().max().max() or 1, 1), vmax=max(mat.abs().max().max() or 1, 1))
        ax.set_xticks(range(len(mat.columns)))
        ax.set_xticklabels(mat.columns, rotation=90, fontsize=7, ha="right")
        ax.set_yticks(range(len(mat.index)))
        ax.set_yticklabels(mat.index, fontsize=8.5)
        ax.set_title(f"{DB_LABELS.get(db, db)} — GSEA NES per cluster (top 2 terms per cluster)",
                     fontsize=11, fontweight="bold")
        cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
        cb.set_label("NES", fontsize=9)
        save_fig(fig, f"summary_gsea_nes_{db}", stage="stage06")
    print(f"  GSEA NES heatmaps: {sorted(top2_gsea['Database'].unique())}")
else:
    print("  GSEA manual results not available")


# ═══════════════════════════════════════════════════════════
# C.  Stage03 multi-panel enrichment dotplot
#     Read per-cluster enrichr CSVs, aggregate top 5 per cluster
# ═══════════════════════════════════════════════════════════

print("\nLoading stage03 enrichr...")
ST3_TBL = PROJECT / "stage03_enrichment" / "outputs" / "tables"
plot_libs = ["GO_Biological_Process_2023", "KEGG_2019_Mouse",
             "Reactome_2022", "MSigDB_Hallmark_2020"]
lib_short = {"GO_Biological_Process_2023": "GOBP", "KEGG_2019_Mouse": "KEGG",
             "Reactome_2022": "Reactome", "MSigDB_Hallmark_2020": "Hallmark"}

st3_data = []  # [(cluster, lib, term, adj_p, combined_score)]
for cl_dir in sorted(ST3_TBL.iterdir()):
    if not cl_dir.is_dir() or not cl_dir.name.startswith("cluster_"):
        continue
    cl = cl_dir.name.replace("cluster_", "")
    for csv_f in cl_dir.iterdir():
        stem = csv_f.stem  # "GO_Biological_Process_2023"
        if stem not in plot_libs:
            continue
        lib_s = lib_short.get(stem, stem[:15])
        df = pd.read_csv(csv_f)
        pcol = "Adjusted P-value" if "Adjusted P-value" in df.columns else None
        if pcol is None:
            continue
        df["-log10p"] = -np.log10(df[pcol].astype(float).clip(lower=1e-300))
        cs_col = "Combined Score" if "Combined Score" in df.columns else None
        top5 = df.nlargest(5, "-log10p")
        for _, r in top5.iterrows():
            st3_data.append({
                "Cluster": f"C{cl}", "DB": lib_s,
                "Term": str(r["Term"])[:60],
                "-log10p": r["-log10p"],
                "Combined Score": float(r[cs_col]) if cs_col and pd.notna(r.get(cs_col)) else 50.0
            })

if st3_data:
    st3 = pd.DataFrame(st3_data)
    st3_clusters = sorted(st3["Cluster"].unique(), key=lambda x: int(x[1:]))
    dbs = sorted(st3["DB"].unique())
    stage3_cl_order = [f"C{i}" for i in range(18)]  # 18 leiden clusters

    fig, axes = plt.subplots(2, 2, figsize=(22, 16))
    axes = axes.flatten()
    for idx, lib_s in enumerate(dbs):
        ax = axes[idx]
        g = st3[st3["DB"] == lib_s]
        # pivot: cluster x rank
        piv = g.pivot(index="Cluster", columns="Term", values="-log10p")
        # aggregate across terms: top 3 per cluster
        top3_s3 = g.groupby("Cluster").apply(lambda x: x.nlargest(3, "-log10p")).reset_index(drop=True)
        term_set = list(pd.unique(top3_s3["Term"]))[:20]

        if len(term_set) < 2:
            ax.text(0.5, 0.5, f"No data for {lib_s}", ha="center", va="center",
                    transform=ax.transAxes, fontsize=14, color="#999")
            ax.set_title(DB_LABELS.get(lib_s, lib_s), fontsize=11, fontweight="bold")
            continue

        mat = pd.DataFrame(np.nan, index=[c for c in stage3_cl_order if c in st3_clusters],
                           columns=term_set)
        for _, r in g.iterrows():
            if r["Term"] in mat.columns and r["Cluster"] in mat.index:
                mat.loc[r["Cluster"], r["Term"]] = r["-log10p"]

        # fill NaN with 0 for display
        mat = mat.fillna(0)
        if mat.values.max() == 0:
            continue

        im = ax.imshow(mat.values, aspect="auto", cmap="YlOrRd", vmin=0)
        ax.set_xticks(range(len(mat.columns)))
        ax.set_xticklabels(mat.columns, rotation=90, fontsize=7, ha="right")
        ax.set_yticks(range(len(mat.index)))
        ax.set_yticklabels(mat.index, fontsize=8)
        ax.set_title(DB_LABELS.get(lib_s, lib_s), fontsize=11, fontweight="bold")
        cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
        cb.set_label("−log₁₀(adj P)", fontsize=8)
    for j in range(len(dbs), 4):
        axes[j].set_visible(False)
    fig.suptitle("Stage 03 — Top enriched terms per cluster (18 clusters, Enrichr ORA)",
                 fontsize=14, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    save_fig(fig, "stage03_enrichment_dotplot", stage="stage03")
    print("  stage03 dotplot done")
else:
    print("  No stage03 data found")

print("\nALL DONE")
