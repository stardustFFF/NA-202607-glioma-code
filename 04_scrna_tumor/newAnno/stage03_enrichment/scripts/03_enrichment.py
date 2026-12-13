"""
stage03_enrichment.py
=====================
小鼠胶质瘤 scRNA-seq — Stage 3: GO/KEGG/Reactome/Hallmark 富集 + GSEA

输入:  stage02_cell_annotation/outputs/markers/top10_markers_per_cluster.csv
输出:  outputs/tables/*_enrichment.csv
       outputs/gsea/*_gsea.csv
       outputs/figures/*_dotplot.pdf, *_netplot.pdf
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import gseapy as gp
from pathlib import Path
import warnings
warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent  # newAnno/ -> actually stage03 is 3 deep
ROOT = ROOT.parent  # newAnno/
MKR_FILE = ROOT / "stage02_cell_annotation" / "outputs" / "markers" / "all_cluster_markers.csv"
OUT_DIR  = ROOT / "stage03_enrichment" / "outputs"
FIG_DIR  = OUT_DIR / "figures"
TBL_DIR  = OUT_DIR / "tables"
GSEA_DIR = OUT_DIR / "gsea"

for d in [FIG_DIR, TBL_DIR, GSEA_DIR]:
    d.mkdir(parents=True, exist_ok=True)

# Gene set libraries
GENE_SETS = [
    "GO_Biological_Process_2023",
    "GO_Cellular_Component_2023",
    "GO_Molecular_Function_2023",
    "KEGG_2019_Mouse",
    "Reactome_2022",
    "MSigDB_Hallmark_2020",
]

PVALUE_CUTOFF = 0.05

# ============================================================
# 1. Load markers
# ============================================================
print("=" * 60)
print("Stage 3: Loading markers")
print("=" * 60)

markers = pd.read_csv(MKR_FILE)
# Enrichr/gseapy gene sets are UPPERCASE (e.g. SOX10); mouse symbols are title-case (Sox10)
if "names" in markers.columns:
    markers["names"] = markers["names"].astype(str).str.upper()
clusters = sorted(markers["cluster"].unique())
print(f"  Clusters: {clusters}")
print(f"  Gene names uppercased for Enrichr/GSEA compatibility (n={len(markers)})")


# ============================================================
# 2. Enrichment per cluster (enrichr API / gseapy)
# ============================================================
print("\n" + "=" * 60)
print("Stage 3a: Enrichr enrichment analysis")
print("=" * 60)

all_enrichments = {}

for cluster in clusters:
    print(f"\n  Cluster {cluster}:")
    cluster_genes = markers[markers["cluster"] == cluster].dropna(subset=["names"])
    gene_list = cluster_genes["names"].tolist()[:200]  # top 200 markers

    if len(gene_list) < 5:
        print(f"    ⚠ Too few genes ({len(gene_list)}), skipping")
        continue

    all_enrichments[cluster] = {}

    for lib in GENE_SETS:
        try:
            enr = gp.enrichr(
                gene_list=gene_list,
                gene_sets=lib,
                organism="mouse",
                outdir=None,
                no_plot=True,
            )
            if enr.results is not None and len(enr.results) > 0:
                sig = enr.results[enr.results["Adjusted P-value"] < PVALUE_CUTOFF]
                all_enrichments[cluster][lib] = enr.results
                print(f"    {lib}: {len(enr.results)} terms, {len(sig)} significant")
            else:
                print(f"    {lib}: no results")
        except Exception as e:
            print(f"    {lib}: ERROR — {e}")

    # Save per-cluster
    cluster_dir = TBL_DIR / f"cluster_{cluster}"
    cluster_dir.mkdir(exist_ok=True)
    for lib, df in all_enrichments[cluster].items():
        safe_lib = lib.replace(" ", "_").replace("(", "").replace(")", "")
        df.to_csv(cluster_dir / f"{safe_lib}.csv", index=False)


# ============================================================
# 3. GSEA (gene set enrichment analysis)
# ============================================================
print("\n" + "=" * 60)
print("Stage 3b: GSEA analysis")
print("=" * 60)

# Use all-cluster markers ranked by log2FC for GSEA
for cluster in clusters:
    cluster_genes = markers[markers["cluster"] == cluster].dropna(subset=["names", "logfoldchanges"]).copy()
    if len(cluster_genes) < 5:
        continue

    # Create ranked gene list (names already UPPERCASE)
    ranked = cluster_genes.set_index("names")["logfoldchanges"]
    ranked = ranked.sort_values(ascending=False)

    for lib in ["MSigDB_Hallmark_2020", "KEGG_2019_Mouse", "Reactome_2022"]:
        try:
            gsea_res = gp.prerank(
                rnk=ranked,
                gene_sets=lib,
                organism="mouse",
                outdir=None,
                no_plot=True,
                permutation_num=100,
                seed=42,
            )
            if gsea_res.results is not None and len(gsea_res.results) > 0:
                sig_gsea = gsea_res.results[gsea_res.results["FDR q-val"] < 0.25]
                safe_lib = lib.replace(" ", "_").replace("(", "").replace(")", "")
                gsea_res.results.to_csv(
                    GSEA_DIR / f"GSEA_cluster{cluster}_{safe_lib}.csv", index=False
                )
                print(f"  Cluster {cluster} {lib}: {len(gsea_res.results)} terms, {len(sig_gsea)} sig")
        except Exception as e:
            print(f"  Cluster {cluster} {lib}: ERROR — {e}")


# ============================================================
# 4. Visualization: Dotplot of top enrichments
# ============================================================
print("\n" + "=" * 60)
print("Stage 3c: Enrichment dotplot")
print("=" * 60)

# Combine top terms across clusters for key libraries
fig, axes = plt.subplots(2, 2, figsize=(20, 18))
axes = axes.flatten()

plot_libs = ["MSigDB_Hallmark_2020", "KEGG_2019_Mouse",
             "GO_Biological_Process_2023", "Reactome_2022"]

for idx, lib in enumerate(plot_libs):
    ax = axes[idx]
    combined = []
    for cluster in clusters:
        if cluster in all_enrichments and lib in all_enrichments[cluster]:
            df = all_enrichments[cluster][lib].copy()
            df["Cluster"] = str(cluster)
            combined.append(df.head(5))

    if combined:
        plot_df = pd.concat(combined, ignore_index=True)
        plot_df["-log10(adj.P)"] = -np.log10(plot_df["Adjusted P-value"].clip(lower=1e-50))

        top_terms = plot_df.groupby("Term")["-log10(adj.P)"].max().nlargest(30).index
        plot_sub = plot_df[plot_df["Term"].isin(top_terms)]

        scatter = ax.scatter(
            plot_sub["Cluster"], plot_sub["Term"],
            s=plot_sub["-log10(adj.P)"] * 30,
            c=plot_sub["-log10(adj.P)"], cmap="Reds",
            edgecolors="grey", linewidth=0.3,
        )
        ax.set_title(lib, fontsize=12, fontweight="bold")
        ax.set_xlabel("Cluster")
        ax.tick_params(axis="x", rotation=45)
    else:
        ax.text(0.5, 0.5, f"No results for {lib}", ha="center", transform=ax.transAxes)
        ax.set_title(lib)

fig.tight_layout()
fig.savefig(FIG_DIR / "enrichment_dotplot.pdf", dpi=300, bbox_inches="tight")
print(f"  OK enrichment_dotplot.pdf")


print("\n" + "=" * 60)
print("Stage 3 Complete!")
print("=" * 60)


