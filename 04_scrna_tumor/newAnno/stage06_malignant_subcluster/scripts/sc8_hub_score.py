"""sc8_hub_score.py — 多标准衰老 hub 评分, 筛选出 SC8 作为 hub"""
import scanpy as sc
import pandas as pd
import numpy as np

ad = sc.read_h5ad(r"D:\wisp-sci\ScMice\newAnno\stage01_qc_integration\outputs\rds\malignant_subset_v3.h5ad")
obs = ad.obs
sc_order = sorted(obs["malig_subcluster"].unique(), key=lambda x: int(x.replace("SC", "")))

# ── 指标 1: 细胞周期停滞强度 (p21高+Ki67低, 已归一) ──
if "Mki67" in ad.var_names:
    obs["Mki67_expr"] = ad[:, "Mki67"].X.toarray().flatten()
if "Cdkn1a" in ad.var_names:
    obs["Cdkn1a_expr"] = ad[:, "Cdkn1a"].X.toarray().flatten()
obs["Mki67_z"] = (obs["Mki67_expr"] - obs["Mki67_expr"].mean()) / obs["Mki67_expr"].std()
obs["Cdkn1a_z"] = (obs["Cdkn1a_expr"] - obs["Cdkn1a_expr"].mean()) / obs["Cdkn1a_expr"].std()
obs["arrest_z"] = obs["Cdkn1a_z"] - obs["Mki67_z"]
arrest_by_sc = obs.groupby("malig_subcluster")["arrest_z"].median()

# ── 指标 2: 核心衰老细胞比例 (arrest top 20%) ──
thr = obs["arrest_z"].quantile(0.8)
obs["core_sen"] = obs["arrest_z"] > thr
sen_pct_by_sc = obs.groupby("malig_subcluster")["core_sen"].mean() * 100

# ── 指标 3: PAGA 加权度 (网络中心性) ──
conn = ad.uns["paga"]["connectivities"].toarray()
conn_df = pd.DataFrame(conn, index=sc_order, columns=sc_order)
degree_by_sc = conn_df.sum(axis=1)

# ── 指标 4: Treat 期存活比例 (治疗抵抗) ──
treat_n_by_sc = obs[obs["progression_stage_v4"] == "Treat"].groupby("malig_subcluster").size()
treat_n_by_sc = treat_n_by_sc.reindex(sc_order, fill_value=0)
treat_total = obs[obs["progression_stage_v4"] == "Treat"].shape[0]
treat_frac_by_sc = treat_n_by_sc / treat_total * 100

# ── 综合 hub 评分 (各指标 z-score 平均) ──
df = pd.DataFrame({
    "arrest_z": arrest_by_sc,
    "core_sen_pct": sen_pct_by_sc,
    "paga_degree": degree_by_sc,
    "treat_frac": treat_frac_by_sc,
})
df["n"] = obs["malig_subcluster"].value_counts()
# z-score per metric (direction: higher = more hub-like)
for c in ["arrest_z", "core_sen_pct", "paga_degree", "treat_frac"]:
    df[f"{c}_z"] = (df[c] - df[c].mean()) / df[c].std()
df["hub_score"] = df[[f"{c}_z" for c in ["arrest_z", "core_sen_pct", "paga_degree", "treat_frac"]]].mean(axis=1)
df = df.sort_values("hub_score", ascending=False)

print("=== SC8 衰老 hub 综合评分 (4 标准) ===")
print(df.round(2).to_string())
print()
print(f"SC8 hub_score = {df.loc['SC8', 'hub_score']:.2f}, 排名 = #{list(df.index).index('SC8')+1}/{len(df)}")
