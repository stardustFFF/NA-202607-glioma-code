"""
stage03_gsea_only_v2.py — stage03 GSEA 补跑 v2 (prerank)

修复 v1 (stage03_gsea_only.py) 经 audit 确认的三处方法问题:
  ① 排名: v1 用 stage02 markers top-200 (截断破坏排名分布)
          → v2 用 scvi_gpu_final.h5ad 的 leiden 0-17 全基因 wilcoxon logfoldchanges (n_genes=None)
  ② 置换: v1 permutation_num=100 → v2 1000 (seed=42)
  ③ 库:   v1 的 Reactome_2022.gmt 为人源大写库 (物种不匹配)
          → v2 用 enrichment_v2/_mouse_gmt/ 鼠源规范化库 (TitleCase 与 h5ad var_names 一致)

输入: stage01_qc_integration/outputs/rds/scvi_gpu_final.h5ad (151,363 x 17,434, leiden 0-17)
输出: stage03_enrichment/outputs/gsea_v2/GSEA_cluster{cluster}_{lib}.csv (不覆盖 v1 的 gsea/)
"""
import scanpy as sc
import pandas as pd
import gseapy as gp
from pathlib import Path
import time
import warnings
warnings.filterwarnings("ignore")

H5AD = Path(r"D:\wisp-sci\ScMice\newAnno\stage01_qc_integration\outputs\rds\scvi_gpu_final.h5ad")
GMT_DIR = Path(r"D:\wisp-sci\ScMice\newAnno\stage06_malignant_subcluster\outputs\enrichment_v2\_mouse_gmt")
GSEA_DIR = Path(r"D:\wisp-sci\ScMice\newAnno\stage03_enrichment\outputs\gsea_v2")
GSEA_DIR.mkdir(parents=True, exist_ok=True)

LIBS = {
    "MSigDB_Hallmark_2020": GMT_DIR / "mouse_MSigDB_Hallmark_2020.gmt",
    "KEGG_2019_Mouse": GMT_DIR / "mouse_KEGG_2019_Mouse.gmt",
    "Reactome_2022": GMT_DIR / "mouse_Reactome_2022.gmt",
}
N_PERM = 1000
SEED = 42
MIN_SIZE = 5
MAX_SIZE = 500
CLUSTERS = [str(i) for i in range(18)]  # leiden 0-17


def main():
    print("Loading scvi_gpu_final.h5ad ...")
    t0 = time.time()
    adata = sc.read_h5ad(H5AD)
    print(f"  {adata.shape} [load {time.time()-t0:.0f}s]", flush=True)

    print("Computing DEG per leiden cluster, all genes (wilcoxon, cluster vs rest) ...")
    t0 = time.time()
    sc.tl.rank_genes_groups(adata, groupby='leiden', reference='rest',
                            method='wilcoxon', n_genes=None)
    print(f"  ranking done [{(time.time()-t0)/60:.1f} min]", flush=True)

    ok = fail = 0
    for cluster in CLUSTERS:
        df = sc.get.rank_genes_groups_df(adata, group=cluster)[["names", "logfoldchanges"]].dropna()
        df = df[df["names"].isin(adata.var_names)]
        if len(df) < 5:
            print(f"  cluster {cluster}: too few genes ({len(df)}), skip", flush=True)
            continue
        ranked = df.set_index("names")["logfoldchanges"].sort_values(ascending=False)
        ranked = ranked[~ranked.index.duplicated(keep="first")]

        for lib, gmt_path in LIBS.items():
            out = GSEA_DIR / f"GSEA_cluster{cluster}_{lib}.csv"
            if out.exists() and out.stat().st_size > 0:
                ok += 1
                continue
            try:
                t1 = time.time()
                pr = gp.prerank(rnk=ranked, gene_sets=str(gmt_path), outdir=None,
                                no_plot=True, permutation_num=N_PERM, seed=SEED,
                                min_size=MIN_SIZE, max_size=MAX_SIZE, threads=8)
                res = pr.res2d.copy()
                res["Cluster"] = cluster
                res["Database"] = lib
                res["AnalysisType"] = "GSEA"
                res.to_csv(out, index=False)
                n_sig = (res["FDR q-val"] < 0.05).sum()
                ok += 1
                print(f"  cluster {cluster} {lib}: {len(res)} terms, {n_sig} sig "
                      f"[{time.time()-t1:.0f}s]", flush=True)
            except Exception as e:
                print(f"  cluster {cluster} {lib}: FAIL {type(e).__name__} {str(e)[:120]}", flush=True)
                fail += 1
        print(f"  cluster {cluster} done ({ok} ok so far)", flush=True)

    print(f"\nDONE: {ok} ok, {fail} fail/empty -> {GSEA_DIR}")


if __name__ == "__main__":
    main()
