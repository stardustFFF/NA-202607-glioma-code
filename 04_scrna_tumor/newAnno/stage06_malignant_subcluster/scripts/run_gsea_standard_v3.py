"""
run_gsea_standard_v3.py
=========================
标准 GSEA 全套 (gseapy.prerank, 本地 gmt 离线)

对 C0/C6/C7 + SC0-SC15 (19 组) × 4 库 (GOBP/HALLMARK/KEGG/Reactome) 运行标准 GSEA,
输出到标准目录 enrichment/GSEA_{DB}/cluster_{label}_GSEA_{DB}.csv (gseapy 标准格式).

方法:
  - DEG: rank_genes_groups (Wilcoxon, group vs rest, logfoldchanges 排序)
  - prerank: 加权 KS, 1000 置换 (与旧版一致), seed=42
  - min_size=5, max_size=500
"""
import scanpy as sc
import pandas as pd
import numpy as np
import gseapy as gp
from pathlib import Path
import time
import warnings
warnings.filterwarnings("ignore")

H5AD = Path(r"D:\wisp-sci\ScMice\newAnno\stage01_qc_integration\outputs\rds\malignant_subset_v3.h5ad")
GMT_DIR = Path(r"D:\wisp-sci\ScMice\newAnno\stage03_enrichment\outputs\_gmt_cache")
OUT = Path(r"D:\wisp-sci\ScMice\newAnno\stage06_malignant_subcluster\outputs\enrichment")
OUT.mkdir(parents=True, exist_ok=True)

GMTS = {
    "GOBP": GMT_DIR / "GO_Biological_Process_2023.gmt",
    "HALLMARK": GMT_DIR / "MSigDB_Hallmark_2020.gmt",
    "KEGG": GMT_DIR / "KEGG_2019_Mouse.gmt",
    "Reactome": GMT_DIR / "Reactome_2022.gmt",
}
N_PERM = 1000
SEED = 42
MIN_SIZE = 5
MAX_SIZE = 500
TOP_N_DEG = 3000   # ranked genes per group

GROUPS = [f"SC{i}" for i in range(16)] + ["C0", "C6", "C7"]

print("Loading h5ad ...")
malig = sc.read_h5ad(H5AD)
print(f"  {malig.shape}")

# ── per-group ranked gene lists ──
def get_ranked_genes(adata, group_col, group):
    """Wilcoxon DEG of group vs rest -> ranked by logfoldchange (desc)."""
    sc.tl.rank_genes_groups(adata, groupby=group_col, groups=[group],
                            reference="rest", method="wilcoxon",
                            n_genes=TOP_N_DEG)
    df = sc.get.rank_genes_groups_df(adata, group=group)
    df = df[["names", "logfoldchanges"]].dropna()
    df = df[df["names"].isin(adata.var_names)]
    # remove Inf
    df = df[np.isfinite(df["logfoldchanges"])]
    rnk = df[["names", "logfoldchanges"]]
    return rnk

# precompute DEG for subclusters (one pass) and orig clusters (one pass)
print("Computing DEG for subclusters (SC0-SC15)...")
rnk_sub = {}
sc.tl.rank_genes_groups(malig, groupby='malig_subcluster', reference='rest',
                        method='wilcoxon', n_genes=TOP_N_DEG)
for g in [f"SC{i}" for i in range(16)]:
    df = sc.get.rank_genes_groups_df(malig, group=g)[["names", "logfoldchanges"]].dropna()
    df = df[df["names"].isin(malig.var_names)]
    df = df[np.isfinite(df["logfoldchanges"])]
    rnk_sub[g] = df[["names", "logfoldchanges"]]
    print(f"  {g}: {len(rnk_sub[g])} genes")

print("Computing DEG for orig clusters (C0/C6/C7)...")
# orig_cluster values are '0'/'6'/'7' (no C prefix); output labels use C-prefix
ORIG_GROUPS = {'C0': '0', 'C6': '6', 'C7': '7'}
rnk_orig = {}
sc.tl.rank_genes_groups(malig, groupby='orig_cluster', reference='rest',
                        method='wilcoxon', n_genes=TOP_N_DEG)
for label, val in ORIG_GROUPS.items():
    df = sc.get.rank_genes_groups_df(malig, group=val)[["names", "logfoldchanges"]].dropna()
    df = df[df["names"].isin(malig.var_names)]
    df = df[np.isfinite(df["logfoldchanges"])]
    rnk_orig[label] = df[["names", "logfoldchanges"]]
    print(f"  {label} (orig={val}): {len(rnk_orig[label])} genes")

ALL_RNK = {**rnk_sub, **rnk_orig}

# ── run prerank per group × db ──
t0 = time.time()
summary_rows = []
for label in GROUPS:
    rnk = ALL_RNK[label]
    for db, gmt in GMTS.items():
        outdir = OUT / f"GSEA_{db}"
        outdir.mkdir(parents=True, exist_ok=True)
        csv_path = outdir / f"cluster_{label}_GSEA_{db}.csv"
        if csv_path.exists():
            print(f"  [skip] {label} {db} exists")
            continue
        try:
            pr = gp.prerank(
                rnk=rnk,
                gene_sets=str(gmt),
                outdir=None,
                min_size=MIN_SIZE,
                max_size=MAX_SIZE,
                permutation_num=N_PERM,
                seed=SEED,
                no_plot=True,
                threads=8,
            )
            res = pr.res2d.copy()
            res["Cluster"] = label
            res["Database"] = db
            res["AnalysisType"] = "GSEA"
            res.to_csv(csv_path, index=False)
            n_sig = (res["FDR q-val"] < 0.05).sum()
            summary_rows.append({"Cluster": label, "Database": db,
                                 "n_terms": len(res), "n_FDR<0.05": int(n_sig)})
            print(f"  [ok] {label} {db}: {len(res)} terms, {n_sig} sig")
        except Exception as e:
            print(f"  [FAIL] {label} {db}: {e}")
            summary_rows.append({"Cluster": label, "Database": db, "n_terms": 0, "n_FDR<0.05": -1})

# summary
pd.DataFrame(summary_rows).to_csv(OUT / "Summary" / "GSEA_standard_run_summary.csv", index=False)
print(f"\nDone in {(time.time()-t0)/60:.1f} min")
print(pd.DataFrame(summary_rows).to_string(index=False))
