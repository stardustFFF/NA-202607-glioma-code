# -*- coding: utf-8 -*-
"""
run_ora_c4_multidb_v1.py  (2026-08-31, v1)
============================================
smzy_202404 外部数据：cluster4 多数据库 ORA（超几何富集）
对 c4 的 3,688 个 DEG（markers，人源符号）做人源 GO-BP / Reactome / KEGG
超几何富集，背景 = 各库 GMT 基因并集（对应 gseapy.enrich 默认背景口径，
近似人类全基因组、与外部 clusterProfiler 默认背景同阶）。
GeneRatio 分母 = 输入 DEG 数（3,688，对齐外部项目 ORA 惯例——外部 e 数据
GeneRatio 分母 = 572 DEG）。p 值 = scipy.stats.hypergeom.sf（P(X>=k)），
多重检验 = 手写 BH 校正（FDR q-val）。

输出: results/tables/smzy_202404/ora_c4_multidb/ora_c4_all_results.csv
      （前置 Cluster=4, Database 列，FDR q-val 列）+ 每库 CSV
      results/tables/All2510.6Marker.csv（项目内副本，只读）
      results/tables/foxp2_human_pathways/raw/{GO_Biological_Process_2023,Reactome_2022,KEGG_2021_Human}.gmt
"""
import sys
sys.stdout.reconfigure(encoding="utf-8")
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom
import gseapy as gp

ROOT = Path(r"D:\wisp-sci\ScMice\newAnno")
OUT = ROOT / "results" / "tables" / "smzy_202404" / "ora_c4_multidb"
GMT_DIR = ROOT / "results" / "tables" / "foxp2_human_pathways" / "raw"
OUT.mkdir(parents=True, exist_ok=True)

MARKER = ROOT.parent / "results" / "tables" / "All2510.6Marker.csv"  # 项目内副本，与 R:\smzy_cell_scRNA\outputs\res0.6\ 同名文件逐字节相同
GMTS = {
    "GOBP": GMT_DIR / "GO_Biological_Process_2023.gmt",
    "Reactome": GMT_DIR / "Reactome_2022.gmt",
    "KEGG": GMT_DIR / "KEGG_2021_Human.gmt",
}


def bh_correct(pvals):
    """Benjamini-Hochberg FDR，保序单调化（从尾部累积 min），cap 1。"""
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    adj = ranked * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.minimum(adj, 1.0)
    out = np.empty(n)
    out[order] = adj
    return out


marker = pd.read_csv(MARKER)
marker["cluster"] = marker["cluster"].astype(int)
genes = sorted(set(marker.loc[marker.cluster == 4, "gene"]))
n_in = len(genes)
print(f"c4 DEG unique genes: {n_in}", flush=True)

frames = []
for db, p in GMTS.items():
    gmt = gp.read_gmt(str(p))
    universe = set().union(*[set(g) for g in gmt.values()])
    K = len(set(genes) & universe)
    N = len(universe)
    print(f"{db}: universe {N} genes, {len(gmt)} terms, DEG mapped {K}", flush=True)

    rows = []
    for term, gs in gmt.items():
        gs = [g for g in gs if g in universe]
        if len(gs) < 5 or len(gs) > 500:
            continue
        hit = set(genes) & set(gs)
        k = len(hit)
        # 超几何：总体 N（universe），成功数 K（DEG 映射），抽样 set_size
        # P(X >= k) = sf(k-1)
        pval = float(hypergeom.sf(k - 1, N, K, len(gs)))
        # Odds Ratio（2x2，加 0.5 平滑防除零）
        a, b = k, len(gs) - k
        c, d = K - k, N - len(gs) - (K - k)
        odds = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
        rows.append({"Term": term, "hit": k, "set_size": len(gs),
                     "P-value": pval, "Odds Ratio": odds,
                     "Genes": ";".join(sorted(hit))})
    df = pd.DataFrame(rows)
    df["FDR q-val"] = bh_correct(df["P-value"].values)
    df["Count"] = df["hit"]
    df["GeneRatio"] = df["hit"] / n_in
    df["Database"] = db
    df["Cluster"] = 4
    df = df.sort_values("FDR q-val").reset_index(drop=True)
    df = df[["Cluster", "Database", "Term", "P-value", "FDR q-val",
             "Odds Ratio", "hit", "set_size", "Count", "GeneRatio", "Genes"]]
    frames.append(df)
    df.to_csv(OUT / f"ora_c4_{db}.csv", index=False)
    n_sig = int((df["FDR q-val"] < 0.05).sum())
    print(f"{db}: tested {len(df)}, sig {n_sig} (FDR<0.05)", flush=True)

all_res = pd.concat(frames, ignore_index=True)
all_res.to_csv(OUT / "ora_c4_all_results.csv", index=False)
print(f"saved: {OUT / 'ora_c4_all_results.csv'} ({len(all_res)} rows)", flush=True)
