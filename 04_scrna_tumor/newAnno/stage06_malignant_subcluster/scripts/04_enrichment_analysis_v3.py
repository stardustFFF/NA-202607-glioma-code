#!/usr/bin/env python3
# ============================================================================
# Stage06 – Malignant Subcluster Enrichment Analysis (ORA + GSEA)
# Based on reference: R:\scRNA_mice\outputs\NoGLIR\enrichment
#
# ORA (enrichR): GOBP, GOCC, GOMF, Hallmark, KEGG, Reactome
# GSEA (prerank): GOBP, Hallmark, KEGG, Reactome
#
# Groups: orig_cluster (C0, C6, C7, C13) + malig_subcluster (SC0–SC15)
# ============================================================================

import os, sys, warnings, time
import numpy as np
import pandas as pd
import scanpy as sc
import gseapy as gp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path

warnings.filterwarnings("ignore")

# ---------------------------------------------------------------------------
# 0. Paths & constants
# ---------------------------------------------------------------------------
PROJ = Path("D:/wisp-sci/ScMice/newAnno")
STAGE06 = PROJ / "stage06_malignant_subcluster"
OUT = STAGE06 / "outputs/enrichment"
H5AD = PROJ / "stage01_qc_integration/outputs/rds/malignant_subset_v3.h5ad"

ORA_DBS = {
    "GOBP":     "GO_Biological_Process_2023",
    "GOCC":     "GO_Cellular_Component_2023",
    "GOMF":     "GO_Molecular_Function_2023",
    "HALLMARK": "MSigDB_Hallmark_2020",
    "KEGG":     "KEGG_2019_Mouse",
    "Reactome": "Reactome_2022",
}

GSEA_DBS = {
    "GOBP":     "GO_Biological_Process_2023",
    "HALLMARK": "MSigDB_Hallmark_2020",
    "KEGG":     "KEGG_2019_Mouse",
    "Reactome": "Reactome_2022",
}

# DEG thresholds (matching reference: p_val_adj < 0.05, avg_log2FC > 0.5)
ORA_PVAL_THRESH = 0.05
ORA_LFC_THRESH  = 0.25   # relaxed for within-malignant comparison
ORA_PCT_THRESH  = 0.1    # relaxed; C7 has few pct-high markers
TOP_N_PLOT      = 15   # top terms per dotplot
ORGANISM        = "mouse"

# ---------------------------------------------------------------------------
# 1. Directory creation
# ---------------------------------------------------------------------------
def create_dirs():
    for db in list(ORA_DBS.keys()) + ["GSEA_" + d for d in GSEA_DBS.keys()] + ["Summary"]:
        (OUT / db).mkdir(parents=True, exist_ok=True)
    print("Directories created under", OUT)

# ---------------------------------------------------------------------------
# 2. Load data & setup
# ---------------------------------------------------------------------------
def load_data():
    adata = sc.read_h5ad(H5AD)
    # Normalize for DEG: use raw counts stored in .X (already log1p-normalized in subset)
    # sc.tl.rank_genes_groups works on .X; ensure it's log-normalized
    adata.raw = adata.copy()
    print(f"Loaded: {adata.shape[0]} cells × {adata.shape[1]} genes")
    return adata

# ---------------------------------------------------------------------------
# 3. Compute DEG per group
# ---------------------------------------------------------------------------
def compute_deg(adata, group_col, group_val, ref_label="rest"):
    """
    Wilcoxon rank-sum of group_val vs rest in group_col.
    Returns DataFrame with columns: gene, log2FC, pval, pval_adj, pct.1, pct.2
    """
    from scipy.sparse import issparse
    mask = (adata.obs[group_col] == group_val).values
    n_in = mask.sum()
    n_out = (~mask).sum()
    if n_in < 3 or n_out < 3:
        print(f"  [WARN] {group_val}: too few cells (in={n_in}, out={n_out}), skipping")
        return None

    # expression means for pct computation
    X = adata.X
    if issparse(X):
        X = X.toarray()
    pct_in = np.mean(X[mask, :] > 0, axis=0).flatten()
    pct_out = np.mean(X[~mask, :] > 0, axis=0).flatten()

    # sc.tl.rank_genes_groups
    # Temporarily set ident
    adata.obs["__group__"] = adata.obs[group_col].astype(str)
    sc.tl.rank_genes_groups(
        adata, groupby="__group__", groups=[str(group_val)],
        reference="rest", method="wilcoxon", n_genes=adata.shape[1],
        corr_method="benjamini-hochberg", pts=False,
    )
    result = adata.uns["rank_genes_groups"]
    names = result["names"][str(group_val)]
    scores = result["scores"][str(group_val)]
    logfcs = result["logfoldchanges"][str(group_val)]
    pvals = result["pvals"][str(group_val)]
    padjs = result["pvals_adj"][str(group_val)]

    gene_idx = {g: i for i, g in enumerate(adata.var_names)}

    df = pd.DataFrame({
        "gene": names,
        "log2FC": logfcs,
        "score": scores,
        "pval": pvals,
        "pval_adj": padjs,
        "pct.1": [pct_in[gene_idx.get(g, -1)] if gene_idx.get(g, -1) >= 0 else np.nan for g in names],
        "pct.2": [pct_out[gene_idx.get(g, -1)] if gene_idx.get(g, -1) >= 0 else np.nan for g in names],
    })
    df["pct.1"] = df["pct.1"].fillna(0)
    df["pct.2"] = df["pct.2"].fillna(0)
    df["cluster"] = group_val
    del adata.obs["__group__"]
    print(f"  {group_val}: {len(df)} genes tested, in={n_in}, out={n_out}")
    return df

# ---------------------------------------------------------------------------
# 4. Filter ORA markers
# ---------------------------------------------------------------------------
def filter_ora_markers(deg_df):
    """Filter: p_val_adj < ORA_PVAL_THRESH, log2FC > ORA_LFC_THRESH, pct.1 > ORA_PCT_THRESH"""
    if deg_df is None or len(deg_df) == 0:
        return None
    filtered = deg_df[
        (deg_df["pval_adj"] < ORA_PVAL_THRESH) &
        (deg_df["log2FC"] > ORA_LFC_THRESH) &
        (deg_df["pct.1"] > ORA_PCT_THRESH)
    ].copy()
    filtered = filtered.sort_values("log2FC", ascending=False)
    return filtered

# ---------------------------------------------------------------------------
# 5. ORA via enrichR (with retries)
# ---------------------------------------------------------------------------
def run_ora(gene_list, db_name, cluster_label, max_retries=3):
    """Run enrichr ORA for a gene list against one database."""
    if len(gene_list) < 5:
        print(f"    [{db_name}] Too few genes ({len(gene_list)}), skipping")
        return None
    for attempt in range(max_retries):
        try:
            er = gp.enrichr(
                gene_list=gene_list,
                gene_sets=ORA_DBS[db_name],
                organism=ORGANISM,
                outdir=None,
                no_plot=True,
                verbose=False,
            )
            if er.results is not None and len(er.results) > 0:
                df = er.results.copy()
                df["Cluster"] = cluster_label
                df["Database"] = db_name
                df["AnalysisType"] = "ORA"
                return df
            return None
        except Exception as e:
            print(f"    [{db_name}] Attempt {attempt+1} failed: {e}")
            time.sleep(2 ** attempt)
    print(f"    [{db_name}] All retries failed")
    return None

# ---------------------------------------------------------------------------
# 6. GSEA via prerank
# ---------------------------------------------------------------------------
def run_gsea_prerank(deg_df, db_name, cluster_label, max_retries=3):
    """Run GSEA prerank using log2FC as ranking metric."""
    if deg_df is None or len(deg_df) < 10:
        print(f"    [GSEA_{db_name}] Too few genes ({len(deg_df) if deg_df is not None else 0}), skipping")
        return None
    # Prepare ranked gene list: gene, log2FC
    ranked = deg_df[["gene", "log2FC"]].dropna().copy()
    ranked = ranked.sort_values("log2FC", ascending=False)
    # Remove zero-variance genes
    if ranked["log2FC"].std() == 0:
        print(f"    [GSEA_{db_name}] No variance in log2FC, skipping")
        return None
    rnk = ranked.set_index("gene")["log2FC"]
    for attempt in range(max_retries):
        try:
            pr = gp.prerank(
                rnk=rnk,
                gene_sets=GSEA_DBS[db_name],
                organism=ORGANISM,
                outdir=None,
                no_plot=True,
                verbose=False,
                seed=42,
                min_size=5,
                max_size=5000,
            )
            if pr.results is not None:
                # gseapy prerank returns results as a dict with key 'prerank'
                if isinstance(pr.results, dict):
                    df = pr.results.get('prerank', pd.DataFrame()).copy()
                elif isinstance(pr.results, pd.DataFrame):
                    df = pr.results.copy()
                else:
                    df = pd.DataFrame(pr.results)
                if len(df) > 0:
                    df["Cluster"] = cluster_label
                    df["Database"] = db_name
                    df["AnalysisType"] = "GSEA"
                    return df
            return None
        except Exception as e:
            print(f"    [GSEA_{db_name}] Attempt {attempt+1} failed: {e}")
            time.sleep(2 ** attempt)
    print(f"    [GSEA_{db_name}] All retries failed")
    return None

# ---------------------------------------------------------------------------
# 7. Dotplot for enrichment results
# ---------------------------------------------------------------------------
def save_dotplot(enrich_df, out_path, title, top_n=TOP_N_PLOT):
    """Generate a dotplot (bubble chart) of top enriched terms."""
    if enrich_df is None or len(enrich_df) == 0:
        return
    df = enrich_df.copy()
    # Sort by adjusted p-value
    if "Adjusted P-value" in df.columns:
        sort_col = "Adjusted P-value"
    elif "P-value" in df.columns:
        sort_col = "P-value"
    else:
        sort_col = None
    if sort_col:
        df = df.sort_values(sort_col)
    df = df.head(top_n)
    if len(df) == 0:
        return
    # Determine count column
    if "Overlap" in df.columns:
        # Parse "X/Y" format
        counts = df["Overlap"].str.split("/").str[0].astype(float)
    elif "Gene_set_size" in df.columns:
        counts = df["Gene_set_size"]
    elif "Tag" in df.columns:
        try:
            counts = df["Tag"].str.split("/").str[0].astype(float)
        except Exception:
            counts = np.ones(len(df))
    else:
        counts = np.ones(len(df))
    pval_col = "Adjusted P-value" if "Adjusted P-value" in df.columns else "P-value"
    if pval_col not in df.columns:
        return

    fig, ax = plt.subplots(figsize=(8, max(4, len(df) * 0.35)))
    neg_log = -np.log10(df[pval_col].astype(float).clip(lower=1e-300))
    sc = ax.scatter(
        range(len(df)), df["Term"].values,
        s=counts.values * 15,
        c=neg_log, cmap="viridis", edgecolors="grey", alpha=0.9,
    )
    ax.set_yticks(range(len(df)))
    ax.set_yticklabels(df["Term"].values, fontsize=8)
    ax.set_xlabel("Term rank")
    ax.set_title(title, fontsize=10, fontweight="bold")
    cbar = plt.colorbar(sc, ax=ax, shrink=0.8)
    cbar.set_label("-log10(adj.P)", fontsize=8)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)

# ---------------------------------------------------------------------------
# 8. Main analysis loop
# ---------------------------------------------------------------------------
def analyze_groups(adata, group_col, groups, group_prefix):
    """Run ORA+GSEA for all groups in a column."""
    all_deg = {}
    all_ora = {}
    all_gsea = {}
    marker_count = []
    gsea_check = []

    for gv in groups:
        gv_str = str(gv)
        label = f"{group_prefix}{gv_str}"
        print(f"\n{'='*60}\n  Processing {label}\n{'='*60}")

        # ---- DEG ----
        deg = compute_deg(adata, group_col, gv_str)
        all_deg[label] = deg

        if deg is not None:
            # GSEA input check
            gsea_check.append({
                "cluster": label,
                "n_gene": len(deg),
                "n_pos": (deg["log2FC"] > 0).sum(),
                "n_neg": (deg["log2FC"] < 0).sum(),
            })

        # ---- ORA markers ----
        ora_genes = filter_ora_markers(deg)
        if ora_genes is not None and len(ora_genes) > 0:
            marker_count.append({"cluster": label, "n_marker": len(ora_genes)})
            gene_list = ora_genes["gene"].tolist()
        else:
            marker_count.append({"cluster": label, "n_marker": 0})
            gene_list = []

        # ---- ORA per database ----
        ora_results = {}
        for db_short, db_full in ORA_DBS.items():
            print(f"  ORA [{db_short}]...")
            res = run_ora(gene_list, db_short, label)
            ora_results[db_short] = res
            if res is not None:
                csv_path = OUT / db_short / f"cluster_{label}_{db_short}.csv"
                res.to_csv(csv_path, index=False)
                pdf_path = OUT / db_short / f"cluster_{label}_{db_short}_dotplot.pdf"
                save_dotplot(res, pdf_path, f"{label} {db_short} ORA")
        all_ora[label] = ora_results

        # ---- GSEA per database ----
        gsea_results = {}
        for db_short, db_full in GSEA_DBS.items():
            print(f"  GSEA [{db_short}]...")
            res = run_gsea_prerank(deg, db_short, label)
            gsea_results[db_short] = res
            if res is not None:
                csv_path = OUT / f"GSEA_{db_short}" / f"cluster_{label}_GSEA_{db_short}.csv"
                res.to_csv(csv_path, index=False)
                # Save ranked gene list
                rnk_df = deg[["gene", "log2FC", "pval_adj"]].dropna()
                rnk_df = rnk_df.sort_values("log2FC", ascending=False)
                rnk_path = OUT / "Summary" / f"cluster_{label}_GSEA_ranked_gene_symbol.csv"
                rnk_df.to_csv(rnk_path, index=False)
        all_gsea[label] = gsea_results

    # Save marker count
    pd.DataFrame(marker_count).to_csv(OUT / "Summary" / "marker_count_per_cluster.csv", index=False)
    # Save GSEA check
    pd.DataFrame(gsea_check).to_csv(OUT / "Summary" / "GSEA_input_check_per_cluster.csv", index=False)

    return all_deg, all_ora, all_gsea

# ---------------------------------------------------------------------------
# 9. Save ORA markers master file
# ---------------------------------------------------------------------------
def save_markers_master(adata, group_col, groups, group_prefix):
    """Save all markers used for ORA into a single CSV (like markers_for_enrichment.csv)."""
    all_rows = []
    for gv in groups:
        gv_str = str(gv)
        label = f"{group_prefix}{gv_str}"
        deg = compute_deg(adata, group_col, gv_str)
        if deg is None:
            continue
        filtered = filter_ora_markers(deg)
        if filtered is not None and len(filtered) > 0:
            filtered["cluster"] = label
            all_rows.append(filtered)
    if all_rows:
        master = pd.concat(all_rows, ignore_index=True)
        master.to_csv(OUT / "Summary" / "markers_for_enrichment.csv", index=False)
        print(f"Saved markers_for_enrichment.csv: {len(master)} rows")
    return

# ---------------------------------------------------------------------------
# 10. Combine all enrichment results & generate summaries
# ---------------------------------------------------------------------------
def generate_summaries(all_ora, all_gsea):
    """Merge all ORA+GSEA results and create summary tables + figures."""
    all_rows = []

    def _add(df):
        if df is not None and len(df) > 0:
            all_rows.append(df)

    for label, ora_dict in all_ora.items():
        for db, df in ora_dict.items():
            _add(df)
    for label, gsea_dict in all_gsea.items():
        for db, df in gsea_dict.items():
            _add(df)

    if not all_rows:
        print("No enrichment results to summarize!")
        return

    combined = pd.concat(all_rows, ignore_index=True)
    combined.to_csv(OUT / "Summary" / "all_clusters_all_enrichment_results_with_GSEA.csv", index=False)
    print(f"Combined results: {len(combined)} rows")

    # ---- Top 10 per cluster per database per analysis type ----
    # Standardize p-value column
    pval_col = None
    for c in ["Adjusted P-value", "P-value", "p.adjust", "FDR q-val"]:
        if c in combined.columns:
            pval_col = c
            break
    if pval_col is None and "NOM p-val" in combined.columns:
        pval_col = "NOM p-val"
    if pval_col is None:
        print("WARNING: cannot find p-value column; using first numeric column")
        pval_col = combined.select_dtypes(include=[np.number]).columns[0]

    combined["_pval_sort"] = combined[pval_col].astype(float)

    # Top 10
    top10 = combined.groupby(["Cluster", "AnalysisType", "Database"], group_keys=False).apply(
        lambda g: g.nsmallest(10, "_pval_sort")
    ).reset_index(drop=True)
    top10_path = OUT / "Summary" / "top10_terms_per_cluster_per_database_with_GSEA.csv"
    top10.to_csv(top10_path, index=False)
    print(f"Top10 summary: {len(top10)} rows → {top10_path}")

    # Top 1
    top1 = combined.groupby(["Cluster", "AnalysisType", "Database"], group_keys=False).apply(
        lambda g: g.nsmallest(1, "_pval_sort")
    ).reset_index(drop=True)
    top1_path = OUT / "Summary" / "top1_term_per_cluster_per_database_with_GSEA.csv"
    top1.to_csv(top1_path, index=False)
    print(f"Top1 summary: {len(top1)} rows → {top1_path}")

    # ---- Annotation summary table (pivot top1) ----
    if len(top1) > 0:
        term_col = "Term"
        if term_col not in top1.columns:
            # Fallback
            for c in ["Gene_set", "Name"]:
                if c in top1.columns:
                    term_col = c
                    break
        count_col = None
        for c in ["Overlap", "Tag", "Gene_set_size"]:
            if c in top1.columns:
                count_col = c
                break

        top1_copy = top1.copy()
        top1_copy["term_info"] = top1_copy.apply(
            lambda r: f"{r[term_col]} (adjP={r._pval_sort:.2e}" +
                      (f", n={r[count_col]}" if count_col else "") + ")",
            axis=1,
        )
        top1_copy["DB_type"] = top1_copy["AnalysisType"] + "_" + top1_copy["Database"]
        try:
            pivot = top1_copy.pivot_table(
                index="Cluster", columns="DB_type",
                values="term_info", aggfunc="first"
            )
            pivot.to_csv(OUT / "Summary" / "cluster_annotation_enrichment_summary_with_GSEA.csv")
            print("Annotation summary pivot saved.")
        except Exception as e:
            print(f"Pivot failed: {e}")

    # ---- Figures: bubble + labels ----
    if len(top1) > 0:
        top1_plot = top1.copy()
        top1_plot["AnalysisCluster"] = top1_plot["AnalysisType"] + "_" + top1_plot["Cluster"].astype(str)
        # Parse count for bubble size
        if count_col:
            try:
                if top1_plot[count_col].dtype == object:
                    top1_plot["_size"] = top1_plot[count_col].str.split("/").str[0].astype(float)
                else:
                    top1_plot["_size"] = top1_plot[count_col].astype(float)
            except Exception:
                top1_plot["_size"] = 1.0
        else:
            top1_plot["_size"] = 1.0

        # Bubble plot
        fig, ax = plt.subplots(figsize=(max(14, len(top1_plot["AnalysisCluster"].unique()) * 0.35), 6))
        sc = ax.scatter(
            top1_plot["AnalysisCluster"], top1_plot["Database"],
            s=top1_plot["_size"] * 20,
            c=-np.log10(top1_plot["_pval_sort"].clip(lower=1e-300)),
            cmap="viridis", edgecolors="grey", alpha=0.85,
        )
        ax.set_title("Top Enriched Term per Cluster and Database (ORA + GSEA)", fontweight="bold")
        ax.set_xlabel("AnalysisType_Cluster")
        ax.set_ylabel("Database")
        plt.xticks(rotation=60, ha="right", fontsize=7)
        cbar = plt.colorbar(sc, ax=ax, shrink=0.8)
        cbar.set_label("-log10(adj.P)")
        fig.tight_layout()
        fig.savefig(OUT / "Summary" / "top1_enrichment_bubble_with_GSEA.png", dpi=200)
        fig.savefig(OUT / "Summary" / "top1_enrichment_bubble_with_GSEA.tiff", dpi=200)
        plt.close(fig)
        print("Bubble plot saved.")

        # Label plot
        top1_plot["_label"] = top1_plot[term_col].str.slice(0, 50)
        fig, ax = plt.subplots(figsize=(max(16, len(top1_plot["AnalysisCluster"].unique()) * 0.4), 7))
        # Create a grid
        clusters_uniq = sorted(top1_plot["AnalysisCluster"].unique())
        dbs_uniq = sorted(top1_plot["Database"].unique())
        ax.set_xlim(-0.5, len(clusters_uniq) - 0.5)
        ax.set_ylim(-0.5, len(dbs_uniq) - 0.5)
        ax.set_xticks(range(len(clusters_uniq)))
        ax.set_xticklabels(clusters_uniq, rotation=60, ha="right", fontsize=7)
        ax.set_yticks(range(len(dbs_uniq)))
        ax.set_yticklabels(dbs_uniq, fontsize=8)
        for _, row in top1_plot.iterrows():
            xi = clusters_uniq.index(row["AnalysisCluster"]) if row["AnalysisCluster"] in clusters_uniq else 0
            yi = dbs_uniq.index(row["Database"]) if row["Database"] in dbs_uniq else 0
            ax.add_patch(plt.Rectangle((xi-0.45, yi-0.45), 0.9, 0.9, fill=True, facecolor="white", edgecolor="grey"))
            ax.text(xi, yi, row["_label"], ha="center", va="center", fontsize=5.5, wrap=True)
        ax.set_title("Top Enriched Term Labels (ORA + GSEA)", fontweight="bold")
        fig.tight_layout()
        fig.savefig(OUT / "Summary" / "top1_enrichment_labels_with_GSEA.png", dpi=200)
        fig.savefig(OUT / "Summary" / "top1_enrichment_labels_with_GSEA.tiff", dpi=200)
        plt.close(fig)
        print("Label plot saved.")

    return combined

# ---------------------------------------------------------------------------
# 11. Main
# ---------------------------------------------------------------------------
def main():
    create_dirs()

    print("=" * 60)
    print("Stage06 – Malignant Cluster Enrichment Analysis (ORA + GSEA)")
    print("=" * 60)

    adata = load_data()

    # ---- Main clusters (C0, C6, C7, C13) ----
    orig_clusters = sorted(adata.obs["orig_cluster"].unique(), key=lambda x: int(x))
    print(f"\n>>> Analyzing {len(orig_clusters)} main clusters: {orig_clusters}")

    deg_main, ora_main, gsea_main = analyze_groups(
        adata, "orig_cluster", orig_clusters, "C"
    )

    # ---- Subclusters (SC0–SC15) ----
    sub_clusters = sorted(adata.obs["malig_subcluster"].unique(), key=lambda x: int(x.replace('SC', '')))
    print(f"\n>>> Analyzing {len(sub_clusters)} subclusters: {sub_clusters}")

    deg_sub, ora_sub, gsea_sub = analyze_groups(
        adata, "malig_subcluster", sub_clusters, ""
    )

    # Merge ALL results
    all_ora_merged = {}
    all_ora_merged.update(ora_main)
    all_ora_merged.update(ora_sub)

    all_gsea_merged = {}
    all_gsea_merged.update(gsea_main)
    all_gsea_merged.update(gsea_sub)

    # ---- Save markers for enrichment ----
    save_markers_master(adata, "orig_cluster", orig_clusters, "C")
    save_markers_master(adata, "malig_subcluster", sub_clusters, "SC")

    # ---- Generate summaries ----
    generate_summaries(all_ora_merged, all_gsea_merged)

    print("\n" + "=" * 60)
    print("Enrichment analysis complete!")
    print(f"Outputs: {OUT}")
    print("=" * 60)

if __name__ == "__main__":
    main()


