# -*- coding: utf-8 -*-
"""
独立分析（2026-08-28，用户指令：不复现之前结果，独立进行分析）
=============================================================
独立 DGE：自实现向量化 Mann-Whitney U（秩和检验）
  - 数据：malignant_subset_v3.h5ad（53,265 cells x 17,434 genes，X = 存储的 log1p 归一化表达）
  - 检验：group-vs-rest，全基因组 17,434 基因，无过滤
  - 实现：对每个基因在所有细胞上 rankdata(average ties)，
          一次排序后对所有 cluster 复用；正态近似 z（含连续性校正），
          双侧 p = 2*(1-Phi(|z|))，Benjamini-Hochberg FDR（statsmodels fdr_bh）
  - 效应量：AUC = U1/(n1*n2)；d_mean_log1p = mean(cluster) - mean(rest)（X 尺度）
  - 排序统计量：signed z（cluster 高表达为正），供 fgsea 使用（全基因组，无过滤）

不读取、不引用任何归档的 v4/复现性验证输出。

输出：
  results/tables/dge_independent_v1_allgenes.csv          # 278,944 行全基因表
  results/tables/dge_independent_v1_summary.csv           # 每 cluster 汇总 + top markers
  results/tables/gsea_independent_v1/ranked/cluster_SC{0..15}_ranked_z.tsv  # fgsea 输入
"""
import os, time
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import rankdata, norm
from statsmodels.stats.multitest import multipletests
import importlib.metadata

H5AD = r"D:\wisp-sci\ScMice\newAnno\stage01_qc_integration\outputs\rds\malignant_subset_v3.h5ad"
OUT_ALLGENES = r"D:\wisp-sci\ScMice\newAnno\results\tables\dge_independent_v1_allgenes.csv"
OUT_SUMMARY  = r"D:\wisp-sci\ScMice\newAnno\results\tables\dge_independent_v1_summary.csv"
OUT_RANKED   = r"D:\wisp-sci\ScMice\newAnno\results\tables\gsea_independent_v1\ranked"
CHUNK = 2000

def main():
    t0 = time.time()
    adata = sc.read_h5ad(H5AD)
    X = adata.X  # scipy.sparse csr, float32
    genes = np.asarray(adata.var_names, dtype=str)
    obs = adata.obs['malig_subcluster'].astype(str).values
    clusters = [f"SC{i}" for i in range(16)]
    n_cells = X.shape[0]
    print(f"loaded {X.shape} X.dtype={X.dtype} X.data min/max = {X.data.min():.4f}/{X.data.max():.4f}")

    masks = {c: obs == c for c in clusters}
    n1 = {c: m.sum() for c, m in masks.items()}
    n2 = {c: n_cells - n1[c] for c in clusters}

    # ---- pass 1: ranks per gene chunk, accumulate rank-sum T1 per cluster ----
    T1 = {c: np.zeros(len(genes), dtype=np.float64) for c in clusters}
    for start in range(0, len(genes), CHUNK):
        idx = np.arange(start, min(start + CHUNK, len(genes)))
        Xc = X[:, idx].toarray().astype(np.float64, copy=False)          # (n_cells, chunk)
        rk = rankdata(Xc, axis=0)                                        # (n_cells, chunk)
        for c in clusters:
            T1[c][idx] = rk[masks[c]].sum(axis=0)
        del Xc, rk
    print(f"ranks done {time.time()-t0:.0f}s")

    # ---- pass 2: mean expression per cluster (X scale, log1p) ----
    sum1 = {c: np.zeros(len(genes), dtype=np.float64) for c in clusters}
    sum2 = {c: np.zeros(len(genes), dtype=np.float64) for c in clusters}
    for start in range(0, len(genes), CHUNK):
        idx = np.arange(start, min(start + CHUNK, len(genes)))
        Xc = X[:, idx].toarray()
        for c in clusters:
            sum1[c][idx] = Xc[masks[c]].sum(axis=0)
            sum2[c][idx] = Xc[~masks[c]].sum(axis=0)
        del Xc

    rows, summ = [], []
    for c in clusters:
        nA, nB = n1[c], n2[c]
        mu = nA * nB / 2.0
        sigma = np.sqrt(nA * nB * (nA + nB + 1) / 12.0)
        U1 = T1[c] - nA * (nA + 1) / 2.0
        z = (U1 - mu) / sigma
        # continuity correction (0.5 toward mu)
        z = np.sign(z) * (np.abs(z) - 0.5 / sigma)
        p = 2.0 * norm.sf(np.clip(np.abs(z), 0, 38))
        padj = multipletests(p, method='fdr_bh')[1]
        auc = U1 / (nA * nB)
        mean_c = sum1[c] / nA
        mean_r = sum2[c] / nB
        dmean = mean_c - mean_r
        df = pd.DataFrame({
            'cluster': c, 'gene': genes, 'n1': nA, 'n2': nB,
            'z': z, 'pval': p, 'pval_adj': padj, 'auc': auc,
            'd_mean_log1p': dmean, 'mean_cluster': mean_c, 'mean_rest': mean_r,
        })
        rows.append(df)
        up = df[(df.pval_adj < 0.05) & (df.z > 0)].sort_values('z', ascending=False)
        dn = df[(df.pval_adj < 0.05) & (df.z < 0)].sort_values('z')
        summ.append({
            'cluster': c, 'n_cells': int(nA),
            'n_up_fdr05': int(len(up)), 'n_down_fdr05': int(len(dn)),
            'top10_up': ";".join(up['gene'].head(10)),
            'top10_down': ";".join(dn['gene'].head(10)),
        })
        print(f"{c}: n={nA} up={len(up)} down={len(dn)} | top5 up: {list(up['gene'].head(5))} | top5 down: {list(dn['gene'].head(5))}")

    allg = pd.concat(rows, ignore_index=True)
    os.makedirs(OUT_RANKED, exist_ok=True)
    for c in clusters:
        sub = allg[allg.cluster == c][['gene', 'z']].copy()
        sub['gene'] = sub['gene'].str.upper()   # GMT 符号为大写
        sub.to_csv(os.path.join(OUT_RANKED, f"cluster_{c}_ranked_z.tsv"), sep="\t", index=False)
    allg.to_csv(OUT_ALLGENES, index=False)
    pd.DataFrame(summ).to_csv(OUT_SUMMARY, index=False)

    ver = {
        'python': importlib.metadata.version('python') if False else __import__('sys').version.split()[0],
        'scanpy': importlib.metadata.version('scanpy'),
        'numpy': importlib.metadata.version('numpy'),
        'pandas': importlib.metadata.version('pandas'),
        'scipy': importlib.metadata.version('scipy'),
        'statsmodels': importlib.metadata.version('statsmodels'),
    }
    pd.DataFrame([ver]).to_csv(r"D:\wisp-sci\ScMice\newAnno\results\tables\dge_independent_v1_versions.csv", index=False)
    print("versions:", ver)
    print(f"TOTAL {time.time()-t0:.0f}s  rows={len(allg)}")

if __name__ == "__main__":
    main()
