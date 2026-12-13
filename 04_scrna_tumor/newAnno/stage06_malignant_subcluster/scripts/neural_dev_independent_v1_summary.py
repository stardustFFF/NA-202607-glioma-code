# -*- coding: utf-8 -*-
"""
neural_dev_independent_v1_summary.py  (2026-08-28)
====================================================
独立分析（不复现归档 v4）步骤④：从 GSEA v2 结果生成神经发育特征汇总表与方向感知 verdict。

输入:
  results/tables/gsea_independent_v2/gsea_independent_v2_all_results.csv  （fgsea v2，无 NA）
  results/tables/neural_dev_independent_v1_curated_terms.csv             （curated 三组术语）
  results/tables/cluster_stage_v4_independent_v1.csv                     （relapse 比例，SC 顺序）

输出（均覆写/新建，数据源 = GSEA v2）:
  results/tables/neural_dev_independent_v1_summary.csv  —— per (cluster,db,group) 计数
  results/tables/neural_dev_independent_v1_terms.csv    —— per curated 术语显著分布
  results/tables/neural_dev_independent_v1_verdict.json —— 方向感知结论（fgseaSimple nperm=10000）
"""
import sys
sys.stdout.reconfigure(encoding="utf-8")
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

TBL = Path(r"D:\wisp-sci\ScMice\newAnno\results\tables")
OUTFLOW = ["SC8", "SC15", "SC3", "SC14", "SC10", "SC11", "SC7", "SC13"]

df = pd.read_csv(TBL / "gsea_independent_v2" / "gsea_independent_v2_all_results.csv")
cur = pd.read_csv(TBL / "neural_dev_independent_v1_curated_terms.csv")
cur_map = {(r.db, r.pathway): (r.group, r.matched_pattern) for _, r in cur.iterrows()}
df["group"] = [cur_map.get((d, p), (None, None))[0] for d, p in zip(df.db, df.pathway)]
df = df[df.group.notna()]  # 仅 curated 三组术语（v2 覆盖全部 GMT 术语，此处只保留神经相关）
df["sig"] = df.padj < 0.05
df["dir"] = np.where(df.NES > 0, "up", "down")
cs = pd.read_csv(TBL / "cluster_stage_v4_independent_v1.csv")
assert df.pval.notna().all() and df.padj.notna().all() and df.NES.notna().all(), "v2 must be NA-free"

# ── 1. summary.csv（沿用既有 schema，v2 数据）──────────────────────────────
rows = []
for (sc, db, g), gdf in df.groupby(["cluster", "db", "group"]):
    sig = gdf[gdf.sig]
    rows.append(dict(
        cluster=sc, db=db, group=g,
        n_curated_tested=int(len(gdf)),
        n_sig_up=int((sig.dir == "up").sum()),
        n_sig_down=int((sig.dir == "down").sum()),
        mean_nes_all=round(float(gdf.NES.mean()), 3),
        top_sig_up=";".join(sig.loc[sig.dir == "up", "pathway"].head(3)),
        top_sig_down=";".join(sig.loc[sig.dir == "down", "pathway"].head(3))))
summ = pd.DataFrame(rows).sort_values(["cluster", "db"])
summ.to_csv(TBL / "neural_dev_independent_v1_summary.csv", index=False)

# ── 2. terms.csv（每个 curated 术语的显著分布，250 行）─────────────────────
sig = df[df.sig]
term_rows = []
for _, r in cur.iterrows():
    sub = sig[(sig.db == r.db) & (sig.pathway == r.pathway)]
    nup, ndown = (sub.dir == "up").sum(), (sub.dir == "down").sum()
    all_nes = df[(df.db == r.db) & (df.pathway == r.pathway)].NES
    term_rows.append(dict(
        db=r.db, pathway=r.pathway, group=r.group, matched_pattern=r.matched_pattern,
        n_sc_sig=int(len(sub)), n_up_sc=int(nup), n_down_sc=int(ndown),
        max_abs_nes=round(float(all_nes.abs().max()), 3),
        top_up_sc=";".join(sub.loc[sub.dir == "up"].sort_values("NES", ascending=False)
                           .cluster.head(4)),
        top_down_sc=";".join(sub.loc[sub.dir == "down"].sort_values("NES")
                             .cluster.head(4))))
terms = pd.DataFrame(term_rows)
terms.to_csv(TBL / "neural_dev_independent_v1_terms.csv", index=False)

# ── 3. verdict.json（v2 数据，方向感知结论）────────────────────────────────
dev = df[df.group == "development"]
sigdev = dev[dev.sig]
m = dev.groupby("cluster").NES.mean()
frac = cs.set_index("cluster").relapse_frac
rho16, p16 = spearmanr([frac[s] for s in cs.cluster], [m[s] for s in cs.cluster])
rho_o, p_o = spearmanr([frac[s] for s in OUTFLOW], [m[s] for s in OUTFLOW])
sc8 = sigdev[sigdev.cluster == "SC8"].sort_values("NES", ascending=False)
sc13 = sigdev[sigdev.cluster == "SC13"].sort_values("NES", ascending=False)
sc7 = sigdev[sigdev.cluster == "SC7"].sort_values("NES", ascending=False)


def detail(sub):
    return [dict(dir=r.dir, nes=round(float(r.NES), 2), padj=float(r.padj),
                 size=int(r.size), db=r.db, pathway=r.pathway)
            for _, r in sub.iterrows()]


verdict = {
    "method": ("独立管线：自实现 MWU DGE（dge_independent_v1，17,434 基因全基因组）→ "
               "R fgsea 1.36.2 GSEA v2（fgsea() 传 nperm 实际执行 fgseaSimple 普通置换；"
               "排序统计量 = van der Waerden 正态得分 qnorm(rank(z)/(n+1))；"
               "minSize=5, maxSize=500, nperm=10000, seed=2026, SerialParam；"
               "Enrichr mouse GMT GOBP/KEGG/Reactome）。"
               "v1（raw z 排序，V 形 |z| 权重致置换零分布单侧化，95 行 NA + 999 行下限）弃用，"
               "本 verdict 仅基于 v2（101,584 行，pval/padj/NES 零 NA）。"),
    "n_total_rows_v2": int(len(df)),
    "curated_term_counts_by_group": {
        g: {d: int(((cur.db == d) & (cur.group == g)).sum())
            for d in ["GOBP", "KEGG", "Reactome"]}
        for g in ["development", "signaling", "neurodegeneration"]},
    "sig_fdr05_all": {
        "development": {"up": int((sigdev.dir == "up").sum()),
                        "down": int((sigdev.dir == "down").sum()),
                        "unique_terms": int(sigdev.pathway.nunique())},
        "per_db_unique_terms": {d: int(sigdev[sigdev.db == d].pathway.nunique())
                                for d in ["GOBP", "KEGG", "Reactome"]}},
    "sig_fdr05_development_outflow8": {
        "up": int(((sigdev.cluster.isin(OUTFLOW)) & (sigdev.dir == "up")).sum()),
        "down": int(((sigdev.cluster.isin(OUTFLOW)) & (sigdev.dir == "down")).sum())},
    "development_sig_per_cluster": {
        sc: {"up": int(((sigdev.cluster == sc) & (sigdev.dir == "up")).sum()),
             "down": int(((sigdev.cluster == sc) & (sigdev.dir == "down")).sum())}
        for sc in sorted(dev.cluster.unique(), key=lambda x: int(x[2:]))},
    "lineage_evidence": {
        "SC8_root_16pct": {"n_sig": int(len(sc8)),
                           "up": int((sc8.dir == "up").sum()),
                           "down": int((sc8.dir == "down").sum()),
                           "top": detail(sc8.head(8))},
        "SC3_wt_like_50pct": {"up": int(((sigdev.cluster == "SC3") & (sigdev.dir == "up")).sum()),
                              "down": int(((sigdev.cluster == "SC3") & (sigdev.dir == "down")).sum())},
        "SC7_terminal_77pct": {"n_sig": int(len(sc7)),
                               "up": int((sc7.dir == "up").sum()),
                               "down": int((sc7.dir == "down").sum()),
                               "top": detail(sc7.head(12))},
        "SC13_terminal_86pct": {"n_sig": int(len(sc13)),
                                "up": int((sc13.dir == "up").sum()),
                                "down": int((sc13.dir == "down").sum()),
                                "top": detail(sc13.head(12))}},
    "spearman_relapse_vs_dev_mean_nes": {
        "all16": {"rho": round(float(rho16), 4), "p": float(p16), "n": 16},
        "outflow8": {"rho": round(float(rho_o), 4), "p": float(p_o), "n": 8}},
    "outflow_clusters": OUTFLOW,
    "conclusion": (
        "「神经发育特征在复发阶段富集」不成立（独立管线复核）。"
        "development 组 curated 通路 FDR<0.05 显著项全 16 SC 共 up=111 / down=117，"
        "SC8 outflow 8 SC 共 up=46 / down=81（明显 down 偏斜）。方向沿 lineage 呈系统性转变："
        "静息根 SC8（relapse 16%）10 up / 1 down —— 轴突导向（Axon Guidance R-HSA +1.87）、"
        "突触可塑性（+2.03/+1.86）、PNS 发育（+1.96）、NCAM 轴突生长（+1.84）、轴突运输（+1.85）、"
        "NTRK 神经营养信号（+1.55~+1.70）全面上调；WT 样 SC3（50%）6 up / 17 down；"
        "SC7（77%）3 up / 35 down —— 轴突导向（KEGG -2.10, GOBP -1.81）、髓鞘化（EGR2/SOX10 -2.10, "
        "Myelination -1.85）、树突发育（-2.11）、神经元分化（-1.92）大范围下调；"
        "终末 SC13（86%）11 up / 2 down 混合模式 —— 神经营养信号（NTRK1 +2.20, NTRKs +2.14, "
        "L1CAM +2.03, Neurotrophin KEGG +2.03）上调，但核心 Reactome 轴突通路 "
        "（NS Dev R-HSA -2.16, Axon Guidance R-HSA -2.25）下调。"
        "outflow 内 relapse 占比 vs dev 组平均 NES 的 Spearman rho=-0.286 (p=0.49, n=8)，"
        "全 16 SC rho=-0.229 (p=0.39, n=16)。"
        "→ 神经发育程序沿 SC8 outflow 发生方向转变：根部（SC8）促神经发生/轴突生长程序上调，"
        "向复发方向推移时核心发育程序（轴突导向、髓鞘化、神经元分化）系统性下调/耗竭，"
        "终末 SC13 仅部分神经营养信号（NTRK/L1CAM/Netrin）保留上调。"
        "复发亚群 = 神经发育程序「部分保留 + 核心耗竭」的混合状态，而非整体富集。")}

with open(TBL / "neural_dev_independent_v1_verdict.json", "w", encoding="utf-8") as f:
    json.dump(verdict, f, ensure_ascii=False, indent=2)

print("summary rows:", len(summ), "| terms rows:", len(terms))
print("dev sig all16 up/down:", verdict["sig_fdr05_all"]["development"]["up"],
      verdict["sig_fdr05_all"]["development"]["down"])
print("dev sig outflow8 up/down:", verdict["sig_fdr05_development_outflow8"]["up"],
      verdict["sig_fdr05_development_outflow8"]["down"])
print("spearman all16/outflow:", verdict["spearman_relapse_vs_dev_mean_nes"])
print("done", flush=True)
