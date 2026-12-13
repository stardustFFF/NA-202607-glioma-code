# -*- coding: utf-8 -*-
"""
run_gsea_c3_markers_v1.py  (2026-08-31, v1)
============================================
smzy_202404 外部数据：cluster3 多数据库（GO-BP / Reactome / KEGG）GSEA 补跑，
口径与 run_gsea_c49_markers_v1.py 完全一致（仅 cluster 不同），并把
c3/c4/c9 三簇结果合并为 gsea_c349_multidb/gsea_c349_all_results.csv。

排名：All2510.6Marker.csv 该簇 markers 按 avg_log2FC 降序（DEG-only，
与外部项目自身 GSEA rank_score 惯例一致——已验证 RPL3 c4 = -0.605636）。
库：Enrichr 人源 GMT（GO_Biological_Process_2023 / Reactome_2022 /
KEGG_2021_Human）。
引擎：gseapy.prerank：加权 KS、1000 置换、seed=42、min_size=5、
max_size=500、threads=8；FDR q-val = gseapy BH 输出。

输出: results/tables/smzy_202404/gsea_c349_multidb/gsea_c3_{DB}.csv
      results/tables/smzy_202404/gsea_c349_multidb/gsea_c349_all_results.csv
      （c4/c9 行直接复用 gsea_c49_multidb 既有结果，不重跑）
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
TBL49 = ROOT / "results" / "tables" / "smzy_202404" / "gsea_c49_multidb"
TBL349 = ROOT / "results" / "tables" / "smzy_202404" / "gsea_c349_multidb"
TBL349.mkdir(parents=True, exist_ok=True)
MARKER = ROOT.parent / "results" / "tables" / "All2510.6Marker.csv"  # 项目内副本，与 R:\smzy_cell_scRNA\outputs\res0.6\ 同名文件逐字节相同
GMT_DIR = ROOT / "results" / "tables" / "foxp2_human_pathways" / "raw"

GMTS = {
    "GOBP": GMT_DIR / "GO_Biological_Process_2023.gmt",
    "Reactome": GMT_DIR / "Reactome_2022.gmt",
    "KEGG": GMT_DIR / "KEGG_2021_Human.gmt",
}
N_PERM, SEED, MIN_SIZE, MAX_SIZE = 1000, 42, 5, 500
CLUSTER = 3

df = pd.read_csv(MARKER)
df["cluster"] = df["cluster"].astype(int)
print(f"marker table: {df.shape}", flush=True)

t0 = time.time()
sub = df[df["cluster"] == CLUSTER].drop_duplicates("gene").copy()
sub = sub[sub["avg_log2FC"].notna()]
rnk = sub[["gene", "avg_log2FC"]].sort_values("avg_log2FC", ascending=False)
print(f"cluster {CLUSTER}: rnk n={len(rnk)} "
      f"(score {rnk['avg_log2FC'].min():.3f}..{rnk['avg_log2FC'].max():.3f})", flush=True)

summary = []
for db, gmt in GMTS.items():
    out = TBL349 / f"gsea_c{CLUSTER}_{db}.csv"
    pr = gp.prerank(rnk=rnk, gene_sets=str(gmt), outdir=None,
                    min_size=MIN_SIZE, max_size=MAX_SIZE,
                    permutation_num=N_PERM, seed=SEED, no_plot=True, threads=8)
    res = pr.res2d.copy()
    res.insert(0, "Cluster", CLUSTER)
    res.insert(1, "Database", db)
    res.to_csv(out, index=False)
    nsig = int((res["FDR q-val"] < 0.05).sum())
    summary.append({"Cluster": CLUSTER, "Database": db,
                    "n_terms": len(res), "n_FDR<0.05": nsig})
    print(f"  [ok] c{CLUSTER} {db}: {len(res)} terms, {nsig} sig "
          f"[{time.time()-t0:.0f}s]", flush=True)

# ── 合并 c3/c4/c9（c4/c9 复用既有每库 csv）──────────────────────────────
parts = []
for c in [3, 4, 9]:
    for db in GMTS:
        src = (TBL349 if c == 3 else TBL49) / f"gsea_c{c}_{db}.csv"
        parts.append(pd.read_csv(src))
allres = pd.concat(parts, ignore_index=True)
allres.to_csv(TBL349 / "gsea_c349_all_results.csv", index=False)
print("merged:", allres.shape)
print("\nsummary:")
print(pd.DataFrame(summary).to_string(index=False))
print(f"\ndone in {time.time()-t0:.0f}s")
