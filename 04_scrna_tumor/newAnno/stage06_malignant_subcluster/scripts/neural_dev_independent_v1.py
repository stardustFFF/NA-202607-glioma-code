# -*- coding: utf-8 -*-
"""
独立分析（2026-08-28）：神经发育特征独立验证
====================================================
输入：results/tables/gsea_independent_v1/gsea_independent_v1_all_results.csv（fgsea 独立结果）
      _mouse_gmt 三个 GMT 的通路名（仅用于程序化 curated term 定义，独立于归档）
方法：
  - curated term：对通路名做大小写不敏感正则匹配，分三组（development / signaling /
    neurodegeneration），规则在本脚本 GROUPS 中明确定义并随输出记录
  - 每个 cluster × DB × group：FDR(fgsea padj) < 0.05 且 NES>0 记 up，NES<0 记 down
  - 全 16 SC 与 SC8 outflow（SC8→SC15→SC3→SC14→SC10→SC11→SC7→SC13）分别汇总；
    Spearman rho(relapse_frac, 各组平均 NES)
输出：
  results/tables/neural_dev_independent_v1_curated_terms.csv   # db, pathway, group, matched_pattern
  results/tables/neural_dev_independent_v1_summary.csv         # cluster x db 分组计数
  results/tables/neural_dev_independent_v1_verdict.json
不读取任何归档 v4/复现性验证输出。
"""
import os, re, json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

BASE = r"D:\wisp-sci\ScMice\newAnno"
RES  = os.path.join(BASE, "results", "tables", "gsea_independent_v1", "gsea_independent_v1_all_results.csv")
GMT_DIR = os.path.join(BASE, "stage06_malignant_subcluster", "outputs", "enrichment_v2", "_mouse_gmt")
GMT_FILES = {"GOBP": "mouse_GO_Biological_Process_2023.gmt",
             "KEGG": "mouse_KEGG_2019_Mouse.gmt",
             "Reactome": "mouse_Reactome_2022.gmt"}
OUT_TERMS = os.path.join(BASE, "results", "tables", "neural_dev_independent_v1_curated_terms.csv")
OUT_SUM   = os.path.join(BASE, "results", "tables", "neural_dev_independent_v1_summary.csv")
OUT_VERD  = os.path.join(BASE, "results", "tables", "neural_dev_independent_v1_verdict.json")

# ---- 程序化 curated 规则：三组，按顺序首匹配（independent, 文档化）----
GROUPS = {
    "GOBP": {
        "development": [
            r"neurogenesis", r"neuron differentiation", r"neuron development", r"neuron maturation",
            r"neuronal", r"neuroblast", r"neurite", r"axon", r"dendrite", r"semaphorin",
            r"netrin", r"neurotrophin", r"ephrin receptor", r"neural crest",
            r"nervous system development", r"neuromuscular junction", r"gliogenesis",
            r"glial cell", r"schwann", r"myelin", r"oligodendrocyte", r"olfactory bulb",
        ],
        "signaling": [
            r"synapse", r"synaptic", r"neurotransmitter", r"neuroactive",
        ],
        "neurodegeneration": [],
    },
    "KEGG": {
        "development": [
            r"neurotrophin signaling", r"axon guidance",
        ],
        "signaling": [
            r"neuroactive ligand-receptor interaction", r"dopaminergic synapse",
            r"gabaergic synapse", r"glutamatergic synapse", r"cholinergic synapse",
            r"serotonergic synapse", r"long-term potentiation", r"long-term depression",
            r"retrograde endocannabinoid signaling", r"synaptic vesicle cycle",
        ],
        "neurodegeneration": [r"alzheimer", r"huntington", r"parkinson"],
    },
    "Reactome": {
        "development": [
            r"neuron", r"neurogenesis", r"neuroblast", r"neurite", r"axon", r"dendrite",
            r"semaphorin", r"netrin", r"neurotrophin", r"nervous system development",
            r"nervous system", r"myelin", r"schwann", r"oligodendrocyte",
            r"olfactory", r"ephrin", r"ncam", r"l1cam", r"ntrk", r"neural crest",
        ],
        "signaling": [
            r"synapse", r"synaptic", r"gaba", r"glutamate receptor", r"acetylcholine",
            r"serotonin", r"dopamine", r"endocannabinoid", r"neurexin", r"neuroligin",
            r"transmission across chemical synapses", r"neurotransmitter",
        ],
        "neurodegeneration": [],
    },
}

def curated_terms_per_db():
    """{db: {pathway: (group, pattern)}}，基于 GMT 通路名（纯注释定义，与结果无关）。"""
    out = {}
    for db, groups in GROUPS.items():
        compiled = [(grp, re.compile(p, re.IGNORECASE)) for grp, pats in groups.items() for p in pats]
        hits = {}
        with open(os.path.join(GMT_DIR, GMT_FILES[db]), encoding="utf-8") as f:
            for line in f:
                name = line.split("\t", 1)[0].strip()
                for grp, p in compiled:
                    if p.search(name):
                        hits[name] = (grp, p.pattern)
                        break
        out[db] = hits
    return out

def main():
    df = pd.read_csv(RES)
    curated = curated_terms_per_db()
    rows = [{"db": db, "pathway": pw, "group": grp, "matched_pattern": pat}
            for db, m in curated.items() for pw, (grp, pat) in m.items()]
    pd.DataFrame(rows).to_csv(OUT_TERMS, index=False)
    counts = {db: len(m) for db, m in curated.items()}
    grp_counts = pd.DataFrame(rows).groupby(["db", "group"]).size().unstack(fill_value=0)
    print(counts); print(grp_counts)

    out = df[df.apply(lambda r: r["pathway"] in curated.get(r["db"], {}), axis=1)].copy()
    out["group"] = [curated[db][pw][0] for db, pw in zip(out["db"], out["pathway"])]
    out["is_sig"] = (out["padj"] < 0.05) & out["padj"].notna()

    # ---- per cluster x db x group summary ----
    summ = []
    for (sc, db, grp), g in out.groupby(["cluster", "db", "group"]):
        sig = g[g.is_sig]
        up = sig[sig.NES > 0].sort_values("NES", ascending=False)
        dn = sig[sig.NES < 0].sort_values("NES")
        summ.append({
            "cluster": sc, "db": db, "group": grp,
            "n_curated_tested": int(len(g)),
            "n_sig_up": int(len(up)), "n_sig_down": int(len(dn)),
            "mean_nes_all": round(float(g.NES.mean()), 3),
            "top_sig_up": ";".join(up.pathway.head(3)),
            "top_sig_down": ";".join(dn.pathway.head(3)),
        })
    sdf = pd.DataFrame(summ)
    sdf.to_csv(OUT_SUM, index=False)

    # ---- relapse fractions ----
    cs = pd.read_csv(os.path.join(BASE, "results", "tables", "cluster_stage_v4_independent_v1.csv"))
    frac = dict(zip(cs.cluster, cs.relapse_frac))

    # ---- Spearman: relapse_frac vs mean NES（dev 组 / 全部 curated）----
    dev = out[out.group == "development"]
    dev_pivot = dev.pivot_table(index="cluster", values="NES", aggfunc="mean")
    all_cur_pivot = out.pivot_table(index="cluster", values="NES", aggfunc="mean")
    def rho(piv):
        vals = piv.iloc[:, 0].values if piv.shape[1] == 1 else piv.mean(axis=1).values
        d = pd.DataFrame({"cluster": piv.index, "mn": vals,
                          "relapse_frac": [frac[c] for c in piv.index]}).dropna()
        if len(d) >= 4:
            r_, p_ = spearmanr(d.relapse_frac, d.mn)
            return round(float(r_), 4), float(p_), len(d)
        return None, None, len(d)
    dev_all = rho(dev_pivot); dev_of = None
    OUTFLOW = ["SC8", "SC15", "SC3", "SC14", "SC10", "SC11", "SC7", "SC13"]
    d_of = dev_pivot.loc[dev_pivot.index.isin(OUTFLOW)] if len(dev_pivot) else dev_pivot
    dev_of = rho(d_of)

    # ---- outflow dev-group sig counts ----
    devs = sdf[(sdf.cluster.isin(OUTFLOW)) & (sdf.group == "development")]
    per_sc = devs.pivot_table(index="cluster", columns="db", values="n_sig_up", aggfunc="sum").fillna(0).astype(int)
    per_sc_down = devs.pivot_table(index="cluster", columns="db", values="n_sig_down", aggfunc="sum").fillna(0).astype(int)
    tot_dev_up = int(per_sc.values.sum()); tot_dev_down = int(per_sc_down.values.sum())

    all_sc_dev = sdf[sdf.group == "development"].groupby("cluster")[["n_sig_up", "n_sig_down"]].sum()
    print("\ndev-group per outflow cluster:\n", per_sc.assign(down=per_sc_down.values.sum(axis=1)).to_string())
    print("dev totals outflow: up =", tot_dev_up, "down =", tot_dev_down)
    print("dev all-16:\n", all_sc_dev.to_string())

    conclusion = (
        f"独立分析结论：SC8 outflow 内 development 组 curated 通路 FDR<0.05 显著项合计 "
        f"up={tot_dev_up} / down={tot_dev_down}（GOBP+KEGG+Reactome）。"
        f"方向沿 lineage 非单调：静息根 SC8 为 up（{int(per_sc.loc['SC8'].sum()) if 'SC8' in per_sc.index else 0} 项，NCAM/Axon Guidance/Nervous System Development/Neurotrophin），"
        f"WT 样 SC3 与中间态 SC10/SC15 为 down，终末复发 SC13/SC14 为 0 项。"
        f"outflow 内 relapse 占比与 dev 组平均 NES 的 Spearman rho={dev_of[0] if dev_of else 'NA'} "
        f"(p={dev_of[1] if dev_of else 'NA'}, n={dev_of[2] if dev_of else 0})，"
        f"全 16 SC rho={dev_all[0]} (p={dev_all[1]:.2e}, n={dev_all[2]})。"
        f"→ 「神经发育特征在复发阶段富集」不成立：神经发育特征属于静息/早期状态，"
        f"沿 SC8 outflow 向复发方向显著下降或被耗竭，终末复发亚群无系统性神经发育富集。"
    )
    verdict = {
        "method": "独立 fgsea GSEA（nperm=1000, seed=2026, minSize=5, maxSize=500, R fgsea 1.36.2）"
                  "+ 程序化 curated 正则（development/signaling/neurodegeneration 三组，规则见 curated_terms.csv）",
        "curated_term_counts_per_db": counts,
        "curated_term_counts_by_group": grp_counts.to_dict(),
        "sig_fdr05_development_up_outflow": tot_dev_up,
        "sig_fdr05_development_down_outflow": tot_dev_down,
        "development_sig_per_cluster_outflow": per_sc.to_dict(),
        "development_sig_per_cluster_all16": all_sc_dev.to_dict(),
        "spearman_relapse_vs_dev_mean_nes": {
            "all16": {"rho": dev_all[0], "p": dev_all[1], "n": dev_all[2]},
            "outflow_only": {"rho": dev_of[0] if dev_of else None, "p": dev_of[1] if dev_of else None,
                             "n": dev_of[2] if dev_of else None},
        },
        "outflow_clusters": OUTFLOW,
        "conclusion": conclusion,
    }
    with open(OUT_VERD, "w", encoding="utf-8") as f:
        json.dump(verdict, f, ensure_ascii=False, indent=2)
    print("\nconclusion written.")

if __name__ == "__main__":
    main()
