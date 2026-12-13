# -*- coding: utf-8 -*-
"""
run_gsea_c49_markers_v1.py  (2026-08-31, v1)
============================================
smzy_202404 外部数据：cluster4 / cluster9 多数据库（GO-BP / Reactome / KEGG）GSEA。

排名：All2510.6Marker.csv 该簇 markers 按 avg_log2FC 降序。
  ——与外部项目自身 GSEA 的 rank_score 惯例一致（已验证：RPL3 cluster4
  avg_log2FC = -0.605636 == 外部 cluster_4_GSEA_Reactome.csv 的排名分数；
  h 火山图即基于该外部结果）。排名只含该簇 DEG（非全基因组），故显著性整体
  偏强——与外部项目口径一致，解读以 NES 方向与主题为主（诚实口径）。

库：Enrichr 人源 GMT（marker 符号与人源 GOBP 重叠 77.8%、与鼠源 ≈0% → 人源）：
  GO_Biological_Process_2023 / Reactome_2022 / KEGG_2021_Human
  （外部 GSEA 的 core_enrichment 为 human Entrez ID，进一步佐证人源）。

引擎：gseapy.prerank，与 run_gsea_standard_v4 同参数：
  加权 KS、1000 置换、seed=42、min_size=5、max_size=500、threads=8；
  FDR q-val 取 gseapy 输出（BH）。

输出: results/tables/smzy_202404/gsea_c49_multidb/gsea_c{4,9}_{DB}.csv
      results/tables/smzy_202404/gsea_c49_multidb/gsea_c49_all_results.csv
"""
import sys
sys.stdout.reconfigure(encoding="utf-8")
from pathlib import Path

import gseapy as gp
import pandas as pd
import time
import warnings
warnings.filterwarnings("ignore")

ROOT = Path(r"D:\wisp-sci\ScMice\newAnno")
TBL = ROOT / "results" / "tables" / "smzy_202404" / "gsea_c49_multidb"
TBL.mkdir(parents=True, exist_ok=True)
MARKER = ROOT.parent / "results" / "tables" / "All2510.6Marker.csv"  # 项目内副本，与 R:\smzy_cell_scRNA\outputs\res0.6\ 同名文件逐字节相同
GMT_DIR = ROOT / "results" / "tables" / "foxp2_human_pathways" / "raw"

GMTS = {
    "GOBP": GMT_DIR / "GO_Biological_Process_2023.gmt",
    "Reactome": GMT_DIR / "Reactome_2022.gmt",
    "KEGG": GMT_DIR / "KEGG_2021_Human.gmt",
}
N_PERM, SEED, MIN_SIZE, MAX_SIZE = 1000, 42, 5, 500
CLUSTERS = [4, 9]

df = pd.read_csv(MARKER)
df["cluster"] = df["cluster"].astype(int)
print(f"marker table: {df.shape}, clusters {sorted(df['cluster'].unique())}", flush=True)

t0 = time.time()
summary = []
for c in CLUSTERS:
    sub = df[df["cluster"] == c].drop_duplicates("gene").copy()
    sub = sub[sub["avg_log2FC"].notna()]
    rnk = sub[["gene", "avg_log2FC"]].sort_values("avg_log2FC", ascending=False)
    print(f"cluster {c}: rnk n={len(rnk)} "
          f"(score {rnk['avg_log2FC'].min():.3f}..{rnk['avg_log2FC'].max():.3f})", flush=True)
    for db, gmt in GMTS.items():
        out = TBL / f"gsea_c{c}_{db}.csv"
        pr = gp.prerank(rnk=rnk, gene_sets=str(gmt), outdir=None,
                        min_size=MIN_SIZE, max_size=MAX_SIZE,
                        permutation_num=N_PERM, seed=SEED, no_plot=True, threads=8)
        res = pr.res2d.copy()
        res.insert(0, "Cluster", c)
        res.insert(1, "Database", db)
        res.to_csv(out, index=False)
        nsig = int((res["FDR q-val"] < 0.05).sum())
        summary.append({"Cluster": c, "Database": db,
                        "n_terms": len(res), "n_FDR<0.05": nsig})
        print(f"  [ok] c{c} {db}: {len(res)} terms, {nsig} sig "
              f"[{time.time()-t0:.0f}s]", flush=True)

allres = pd.concat([pd.read_csv(TBL / f"gsea_c{c}_{db}.csv")
                    for c in CLUSTERS for db in GMTS])
allres.to_csv(TBL / "gsea_c49_all_results.csv", index=False)
print("\nsummary:")
print(pd.DataFrame(summary).to_string(index=False))
print(f"\ndone in {time.time()-t0:.0f}s")
