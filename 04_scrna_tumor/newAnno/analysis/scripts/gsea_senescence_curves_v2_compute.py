"""
gsea_senescence_curves_v2_compute.py
====================================
重做 10 张 `gsea_curve_senescence_*` 曲线的「计算」阶段。

背景
----
被隔离的 v1 版本 (figures/_deprecated_v1_manual/) 有两个问题:
  ① 排名口径错误: 对已 log1p 的 X 再 normalize_total+log1p, 且用组均值差而非
     wilcoxon logFC 作为排名统计量;
  ② 曲线与图例数字不同源: 曲线由脚本内自制的加权 KS walk 画出, 而图例 NES
     取自另一套自写引擎 (run_gsea_manual.py) 的输出 CSV。

本脚本按 v2 口径 (与 run_gsea_standard_v4.py 完全一致) 重算排名并跑 gseapy.prerank:
  - 排名: scanpy rank_genes_groups(wilcoxon, group vs rest, n_genes=None) 的
          logfoldchanges 降序, 直接用 h5ad 中已 log1p 的 X, 无二次归一化
  - 库:   enrichment_v2/_mouse_gmt/ 的鼠源 GMT
  - 参数: 1000 置换, seed=42, min_size=5, max_size=500
  - 关键: 跑**完整库**(而非只含目标通路的子集), 因为 gseapy 的 FDR 使用
          跨全部基因集的合并零分布 (algorithm.gsea_fdr), 裁剪库会改变 FDR

曲线数据直接取 gseapy 本次运行内部的 running ES (`pr.results[term]['RES']`)
与命中位点 ('hits'), 因此曲线与 NES 必然同源。

同时落盘 .rnk 排名文件, 补上 v2 结果集未保存排名的缺口。

输出 (缓存, 供 plot 阶段复用):
  analysis/cache/gsea_curves_v2/prerank_cache.npz
  analysis/cache/gsea_curves_v2/prerank_cache_meta.json
  results/tables/gsea_curve_senescence_terms_v2.csv
  stage06_malignant_subcluster/outputs/enrichment_v2/GSEA_rnk/cluster_{SC}_prerank.rnk

运行: python newAnno/analysis/scripts/gsea_senescence_curves_v2_compute.py
"""
import json
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import gseapy as gp

warnings.filterwarnings("ignore")

PROJ = Path(r"D:\wisp-sci\ScMice\newAnno")
H5AD = PROJ / "stage01_qc_integration" / "outputs" / "rds" / "malignant_subset_v3.h5ad"
GMT_DIR = PROJ / "stage06_malignant_subcluster" / "outputs" / "enrichment_v2" / "_mouse_gmt"
V2_OUT = PROJ / "stage06_malignant_subcluster" / "outputs" / "enrichment_v2"
RNK_DIR = V2_OUT / "GSEA_rnk"
CACHE = PROJ / "analysis" / "cache" / "gsea_curves_v2"
TBL = PROJ / "results" / "tables"
for d in (RNK_DIR, CACHE, TBL):
    d.mkdir(parents=True, exist_ok=True)

# 与 run_gsea_standard_v4.py 完全一致的参数
N_PERM, SEED, MIN_SIZE, MAX_SIZE, THREADS = 1000, 42, 5, 500, 8

GMTS = {
    "KEGG": GMT_DIR / "mouse_KEGG_2019_Mouse.gmt",
    "HALLMARK": GMT_DIR / "mouse_MSigDB_Hallmark_2020.gmt",
    "Reactome": GMT_DIR / "mouse_Reactome_2022.gmt",
}

# 4 条目标通路 (沿用 v1 的选择, 术语名与 v2 鼠源库一致)
TARGETS = [
    ("KEGG", "Cellular senescence"),
    ("Reactome", "Senescence-Associated Secretory Phenotype (SASP) R-HSA-2559582"),
    ("HALLMARK", "p53 Pathway"),
    ("HALLMARK", "Reactive Oxygen Species Pathway"),
]

SCS = ["SC8", "SC12"]

print("=" * 74)
print("加载 h5ad (2.7 GB, 需数分钟) ...")
t0 = time.time()
malig = sc.read_h5ad(H5AD)
print(f"  shape = {malig.shape}  [{time.time()-t0:.0f}s]")
print(f"  obs 列含 malig_subcluster: {'malig_subcluster' in malig.obs.columns}")

# ── 排名: 与 v2 完全一致的全基因组 wilcoxon logFC ──
# 注意: sc.get.rank_genes_groups_df 返回的行序是按 wilcoxon z-score 排的, 不是按
# logFC。gseapy 内部会按 metric 降序自行排序, 因此必须在这里显式按 logFC 降序,
# 否则落盘的 .rnk 不是合法的预排序文件, 且 hits(位次) 与缓存的基因顺序错位。
print("\n计算 DEG (wilcoxon, group vs rest, n_genes=None) ...")
t1 = time.time()
sc.tl.rank_genes_groups(malig, groupby="malig_subcluster", reference="rest",
                        method="wilcoxon", n_genes=None)
print(f"  [{time.time()-t1:.0f}s]")

ranks = {}
for g in SCS:
    df = sc.get.rank_genes_groups_df(malig, group=g)[["names", "logfoldchanges"]].dropna()
    df = df[df["names"].isin(malig.var_names)]
    df = df[np.isfinite(df["logfoldchanges"])]
    df = df.sort_values("logfoldchanges", ascending=False, kind="stable")
    ranks[g] = df
    rnk_path = RNK_DIR / f"cluster_{g}_prerank.rnk"
    df.to_csv(rnk_path, sep="\t", header=False, index=False)
    print(f"  {g}: {len(df)} 基因 -> {rnk_path.name}  "
          f"(top={df['logfoldchanges'].iloc[0]:.2f})")


def load_gmt(path):
    s = {}
    for line in open(path, encoding="utf-8"):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 3:
            s[f[0]] = set(x.upper() for x in f[2:] if x)
    return s


GMT_SETS = {db: load_gmt(p) for db, p in GMTS.items()}

# ── prerank: 完整库 x 每个 SC ──
cache_arrays, stats_rows = {}, []
for sc_label in SCS:
    rnk = ranks[sc_label]
    metric = rnk["logfoldchanges"].to_numpy(dtype=float)
    genes = rnk["names"].to_numpy(dtype=str)
    cache_arrays[f"{sc_label}|__genes__"] = genes
    cache_arrays[f"{sc_label}|__metric__"] = metric

    for db, gmt in GMTS.items():
        t2 = time.time()
        print(f"\n[prerank] {sc_label} {db} ({gmt.name}) ...", flush=True)
        pr = gp.prerank(rnk=rnk, gene_sets=str(gmt), outdir=None,
                        min_size=MIN_SIZE, max_size=MAX_SIZE,
                        permutation_num=N_PERM, seed=SEED,
                        no_plot=True, threads=THREADS)
        res2d = pr.res2d.copy()
        print(f"  {len(res2d)} terms  [{time.time()-t2:.0f}s]")

        for tdb, term in TARGETS:
            if tdb != db:
                continue
            if term not in pr.results:
                print(f"  !! 未在 {db} 中找到术语: {term}")
                continue
            r = pr.results[term]
            res_curve = np.asarray(r["RES"], dtype=float)
            hits = np.asarray(r.get("hits", []), dtype=int)
            # 同源性守卫: hits 是 gseapy 排序后列表中的位次, 必须落在该基因集内
            frac = len({genes[i].upper() for i in hits if 0 <= i < len(genes)}
                       & GMT_SETS[db][term]) / max(len(hits), 1)
            if frac < 0.9:
                raise RuntimeError(
                    f"hits 位次与基因集不对齐 ({sc_label}/{term}: {frac:.1%}) —— "
                    f"排名字典序与 gseapy 内部序不一致, 曲线/刻度会与 ES 不同源")
            row = res2d[res2d["Term"] == term].iloc[0]
            print(f"   -> {term[:52]:<52} ES={row['ES']:+.4f} NES={row['NES']:+.4f} "
                  f"RES_len={len(res_curve)} hits={len(hits)} align={frac:.1%}")
            cache_arrays[f"{sc_label}|{term}|RES"] = res_curve
            cache_arrays[f"{sc_label}|{term}|hits"] = hits
            stats_rows.append(dict(
                cluster=sc_label, database=db, term=term,
                ES=float(row["ES"]), NES=float(row["NES"]),
                # 列名沿用 gseapy 标准命名, 避免被下游按 NOM_p/FDR_q 误判为 v1 手工引擎产物
                **{"NOM p-val": float(row["NOM p-val"]), "FDR q-val": float(row["FDR q-val"])},
                tag_pct=row["Tag %"], n_hits=int(len(hits)),
                n_genes_ranked=int(len(metric)), n_terms_in_db=int(len(res2d)),
                permutation_num=N_PERM, seed=SEED,
            ))

# ── 落盘 ──
np.savez_compressed(CACHE / "prerank_cache.npz", **cache_arrays)
stats = pd.DataFrame(stats_rows)
stats.to_csv(TBL / "gsea_curve_senescence_terms_v2.csv", index=False, encoding="utf-8-sig")
(CACHE / "prerank_cache_meta.json").write_text(json.dumps(dict(
    h5ad=str(H5AD), gmt_dir=str(GMT_DIR), groups=SCS,
    permutation_num=N_PERM, seed=SEED, min_size=MIN_SIZE, max_size=MAX_SIZE,
    ranking="scanpy wilcoxon group-vs-rest n_genes=None, logfoldchanges desc, no re-normalization",
    curve_source="gseapy Prerank.results[term]['RES'] (same run as NES)",
), ensure_ascii=False, indent=2), encoding="utf-8")

print("\n" + "=" * 74)
print("结果表:")
print(stats.to_string(index=False))
print(f"\n缓存: {CACHE / 'prerank_cache.npz'}")
print("DONE")
