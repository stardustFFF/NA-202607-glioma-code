"""
run_gsea_senescence_custom_v3.py
=================================
GSEA_Senescence_Custom (newAnno V3) — 定制衰老基因集 GSEA 全套

对 19 组 (SC0-SC15 + C0/C6/C7, 与 run_gsea_standard_v3.py 完全一致的分组与 DEG 方法)
× 5 个定制衰老基因集 (SenMayo / SASP / SenClassic / SenCombined / CellAge_Up)
运行 gseapy.prerank 标准加权 KS GSEA。

方法:
  - DEG: rank_genes_groups (Wilcoxon, group vs rest), 按 logfoldchanges 降序
  - 排名列表: 全部有限 logFC 基因 (~17.4k, 不做 top-N 截断)
    理由: SASP(22)/SenClassic(8) 为小基因集, top-3000 截断会使其在多数组
    落入 <min_size 被过滤; 且旧管线 V2 GSEA_Senescence_Custom 同样用全排名
  - prerank: permutation_num=1000, seed=42, min_size=4, max_size=500
    (SenClassic 仅 8 基因, 故 min_size 放宽到 4)
  - 基因集: custom_gmt/{SenMayo,SASP,SenClassic,SenCombined,CellAge_Up}.gmt

输出:
  - enrichment/GSEA_Senescence_Custom/cluster_{label}_GSEA_SenescenceCustom.csv
  - enrichment/Summary/GSEA_senescence_custom_summary.csv

运行: python run_gsea_senescence_custom_v3.py   (~2-3 min)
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
GMT_DIR = Path(r"D:\wisp-sci\ScMice\newAnno\stage06_malignant_subcluster\outputs\enrichment\custom_gmt")
OUT = Path(r"D:\wisp-sci\ScMice\newAnno\stage06_malignant_subcluster\outputs\enrichment\GSEA_Senescence_Custom")
SUMMARY = OUT.parent / "Summary"
OUT.mkdir(parents=True, exist_ok=True)
SUMMARY.mkdir(parents=True, exist_ok=True)

GMTS = {
    "SenMayo": GMT_DIR / "SenMayo.gmt",
    "SASP": GMT_DIR / "SASP.gmt",
    "SenClassic": GMT_DIR / "SenClassic.gmt",
    "SenCombined": GMT_DIR / "SenCombined.gmt",
    "CellAge_Up": GMT_DIR / "CellAge_up.gmt",
}
N_PERM = 1000
SEED = 42
MIN_SIZE = 4      # SenClassic 只有 8 基因
MAX_SIZE = 500

GROUPS = [f"SC{i}" for i in range(16)] + ["C0", "C6", "C7"]


def get_ranked_genes(adata, group_col, group):
    """Wilcoxon DEG of group vs rest -> ranked by logfoldchange (desc).
    不做 top-N 截断: 小基因集 (SASP/SenClassic) 需要全排名覆盖."""
    sc.tl.rank_genes_groups(adata, groupby=group_col, groups=[group],
                            reference="rest", method="wilcoxon",
                            n_genes=adata.n_vars)
    df = sc.get.rank_genes_groups_df(adata, group=group)
    df = df[["names", "logfoldchanges"]].dropna()
    df = df[df["names"].isin(adata.var_names)]
    df = df[np.isfinite(df["logfoldchanges"])]
    return df[["names", "logfoldchanges"]]


def main():
    print("Loading h5ad ...", flush=True)
    malig = sc.read_h5ad(H5AD)
    print(f"  {malig.shape}", flush=True)

    # 合并 5 个 gmt 为单一 gene_sets dict (gseapy 一次跑完所有 term)
    combined_sets = {}
    for name, p in GMTS.items():
        with open(p, encoding="utf-8") as fh:
            for line in fh:
                parts = line.strip().split("\t")
                if len(parts) >= 3:
                    combined_sets[parts[0]] = [g.upper() for g in parts[2:] if g]
    print(f"Gene sets: { {k: len(v) for k, v in combined_sets.items()} }", flush=True)

    t0 = time.time()
    summary_rows = []
    for label in GROUPS:
        out_csv = OUT / f"cluster_{label}_GSEA_SenescenceCustom.csv"
        if out_csv.exists():
            print(f"[skip] {label} exists", flush=True)
            prev = pd.read_csv(out_csv)
            summary_rows.append({"Cluster": label, "n_terms": len(prev),
                                 "n_FDR<0.05": int((prev["FDR q-val"] < 0.05).sum())})
            continue
        grp_col = "malig_subcluster" if label.startswith("SC") else "orig_cluster"
        grp_val = label if label.startswith("SC") else label[1:]
        rnk = get_ranked_genes(malig, grp_col, grp_val)
        try:
            pr = gp.prerank(rnk=rnk, gene_sets=combined_sets, outdir=None,
                            min_size=MIN_SIZE, max_size=MAX_SIZE,
                            permutation_num=N_PERM, seed=SEED,
                            no_plot=True, threads=8)
            res = pr.res2d.copy()
            res["Cluster"] = label
            res["Database"] = "SenescenceCustom"
            res["AnalysisType"] = "GSEA"
            # Term -> 来源基因集标注
            term_src = {}
            for db_name, p in GMTS.items():
                with open(p, encoding="utf-8") as fh:
                    for line in fh:
                        parts = line.strip().split("\t")
                        if len(parts) >= 3:
                            term_src[parts[0]] = db_name
            res["GeneSetSource"] = res["Term"].map(term_src).fillna("custom")
            res.to_csv(out_csv, index=False)
            n_sig = int((res["FDR q-val"] < 0.05).sum())
            summary_rows.append({"Cluster": label, "n_terms": len(res), "n_FDR<0.05": n_sig})
            top = res.loc[res["NES"].idxmax()] if len(res) else None
            print(f"[ok] {label}: {len(res)} terms, {n_sig} FDR<0.05"
                  + (f", top NES={top['NES']:.2f} ({top['Term']})" if top is not None else ""),
                  flush=True)
        except Exception as e:
            print(f"[FAIL] {label}: {e}", flush=True)
            summary_rows.append({"Cluster": label, "n_terms": 0, "n_FDR<0.05": -1})

    pd.DataFrame(summary_rows).to_csv(SUMMARY / "GSEA_senescence_custom_summary.csv", index=False)
    print(f"\nDone in {(time.time() - t0) / 60:.1f} min")
    print(pd.DataFrame(summary_rows).to_string(index=False))


if __name__ == "__main__":
    main()
    print("DONE")
