"""12_sene_ac_subclone.py — 验证 "Sene+AC 双高亚群" 是否为治疗抵抗/复发克隆的前体

输入:
  - data/05_analyzed_pseudotime.h5ad (log-normalized X + time/leiden/dpt/UMAP)
  - resource/Sene_geneset.csv (SAUL_SEN_MAYO 列)
  - data/08_velocity.h5ad (velocity_graph, obs 顺序与 05 对齐)

方法:
  1) 重算 SenMayo 与 Neftel AC 评分 (与 06/10 同法), 定义 Sene+AC = 双 75 分位
  2) Sene+AC 亚群: 按 time/cluster 计数, DPT 分布, UMAP 位置
  3) DE (wilcoxon): Sene+AC vs rest -> top200 marker
  4) Enrichr ORA (KEGG/Reactome/GO_BP/Hallmark) on top200 marker
  5) 前体检验 A: Sene+AC top100 marker 与 C1(复发驱动群)/C2(AC高群) top100 的重叠 (Jaccard+超几何)
  6) 前体检验 B: 08 velocity 转移矩阵, Sene+AC 细胞(全部及 Treat 内)的流出目标 cluster 分布 vs rest
输出: tables/12_*, figures/12_*
"""
import os
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc
import gseapy as gp
from scipy.stats import hypergeom
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "/home/user/smzy_cell_scRNA"
OUT = os.path.join(ROOT, "pyScCell", "output")
FIG = os.path.join(OUT, "figures")
TAB = os.path.join(OUT, "tables")
DATA = os.path.join(ROOT, "pyScCell", "data")
os.makedirs(FIG, exist_ok=True)
os.makedirs(TAB, exist_ok=True)

TIME_ORDER = ["WT", "CIN", "Treat", "Relapse"]
TIME_COLORS = {"WT": "#3C5488", "CIN": "#E64B35", "Treat": "#00A087", "Relapse": "#F39B7F"}
TOP_MARKER = 200
ORA_LIBS = ["KEGG_2021_Human", "Reactome_2022", "GO_Biological_Process_2023", "MSigDB_Hallmark_2020"]
TOP_OVERLAP = 100

sc.settings.set_figure_params(dpi=150, frameon=False, fontsize=10)
np.random.seed(0)

# ---------------- load ----------------
adata = sc.read_h5ad(os.path.join(DATA, "05_analyzed_pseudotime.h5ad"))
print("Loaded:", adata.shape)
adata.obs["time"] = adata.obs["time"].astype("category").cat.reorder_categories(TIME_ORDER)
adata.obs["leiden"] = adata.obs["leiden"].astype(str)

# ---------------- recompute scores (same as 06/10) ----------------
sene = pd.read_csv(os.path.join(ROOT, "resource", "Sene_geneset.csv"))
sene.columns = [c.strip() for c in sene.columns]
senmayo = [g.strip().upper() for g in sene["SAUL_SEN_MAYO"].dropna().astype(str).tolist() if str(g).strip() != ""]
NEFTEL_AC = ["GFAP", "AQP4", "S100B", "CLU", "SPARCL1", "APOE", "GPM6B", "ATP1B2",
             "SLC1A3", "SLC1A2", "GLUL", "F3", "GJA1", "NDRG2", "ALDH1L1",
             "S100A6", "S100A11", "S100A16", "S100A10", "AQP1"]
NEFTEL_MES = ["VIM", "CD44", "CHI3L1", "OSMR", "STAT3", "TGFBI", "PLAUR",
              "SERPINE1", "ANXA1", "ANXA2", "LGALS1", "LGALS3", "EMP3", "TGM2",
              "TIMP1", "MMP14", "FN1", "SPARC", "SPP1", "LOX", "CTGF", "C1S", "C3", "TAP1", "CST3"]
sc.tl.score_genes(adata, gene_list=[g for g in senmayo if g in adata.var_names],
                  score_name="score_SAUL_SEN_MAYO", use_raw=False, random_state=0)
sc.tl.score_genes(adata, gene_list=[g for g in NEFTEL_AC if g in adata.var_names],
                  score_name="neftel_AC", use_raw=False, random_state=0)
sc.tl.score_genes(adata, gene_list=[g for g in NEFTEL_MES if g in adata.var_names],
                  score_name="neftel_MES", use_raw=False, random_state=0)

q_s = adata.obs["score_SAUL_SEN_MAYO"].quantile(0.75)
q_ac = adata.obs["neftel_AC"].quantile(0.75)
adata.obs["sene_ac"] = ((adata.obs["score_SAUL_SEN_MAYO"] >= q_s) &
                        (adata.obs["neftel_AC"] >= q_ac)).values
print(f"Sene+AC cells: {adata.obs['sene_ac'].sum()} / {adata.n_obs} ({100*adata.obs['sene_ac'].mean():.1f}%)")

# ---------------- tables: composition ----------------
ct_time = pd.crosstab(adata.obs["time"], adata.obs["sene_ac"])
ct_time.to_csv(os.path.join(TAB, "12_seneac_counts_time.csv"))
print("\n[by time]")
print(ct_time.to_string())

ct_cl = pd.crosstab(adata.obs["leiden"], adata.obs["sene_ac"])
ct_cl["pct_of_cluster"] = 100 * ct_cl[True] / ct_cl.sum(axis=1)
ct_cl["n_cells"] = ct_cl.sum(axis=1)
ct_cl.to_csv(os.path.join(TAB, "12_seneac_counts_cluster.csv"))
print("\n[by cluster]")
print(ct_cl.round(2).to_string())

dpt_stats = adata.obs.groupby("sene_ac", observed=True)["dpt_pseudotime"].agg(["median", "mean", "size"])
dpt_stats.to_csv(os.path.join(TAB, "12_seneac_dpt_stats.csv"))
print("\n[DPT stats]")
print(dpt_stats.round(3).to_string())

# ---------------- DE: Sene+AC vs rest ----------------
print("\n[DE Sene+AC vs rest, wilcoxon]")
adata.obs["sene_ac_group"] = np.where(adata.obs["sene_ac"], "Sene+AC", "rest")
sc.tl.rank_genes_groups(adata, groupby="sene_ac_group", groups=["Sene+AC"], reference="rest",
                        method="wilcoxon", use_raw=False)
de = sc.get.rank_genes_groups_df(adata, group="Sene+AC").head(TOP_MARKER)
de.to_csv(os.path.join(TAB, "12_seneac_markers_top200.csv"), index=False)
print("top markers:", de["names"].head(10).tolist())

# ---------------- Enrichr ORA ----------------
print("\n[Enrichr ORA]")
genes = de["names"].tolist()
for lib in ORA_LIBS:
    try:
        enr = gp.enrichr(gene_list=genes, gene_sets=[lib], organism="human", outdir=None)
        res = enr.results.copy()
        res.columns = [c.strip() for c in res.columns]
        res.to_csv(os.path.join(TAB, f"12_enrichr_{lib}.csv"), index=False)
        print(f"  {lib}: {len(res)} terms")
    except Exception as e:
        print(f"  WARN {lib}: {e}")

# ORA dotplot (top10 by adj p per library, combined)
ora_plots = []
for lib in ORA_LIBS:
    p = os.path.join(TAB, f"12_enrichr_{lib}.csv")
    if not os.path.exists(p):
        continue
    r = pd.read_csv(p)
    r["Adjusted P-value"] = pd.to_numeric(r["Adjusted P-value"], errors="coerce")
    r = r.sort_values("Adjusted P-value").head(10).copy()
    r["-log10padj"] = -np.log10(r["Adjusted P-value"].clip(lower=1e-300))
    r["library"] = lib.replace("_2021_Human", "").replace("_2022", "").replace("_2023", "").replace("MSigDB_", "")
    ora_plots.append(r)
if ora_plots:
    plot = pd.concat(ora_plots, ignore_index=True)
    terms = list(dict.fromkeys(plot["Term"].tolist()))[::-1]
    libs = plot["library"].unique().tolist()
    mat = plot.pivot_table(index="Term", columns="library", values="-log10padj", aggfunc="max").reindex(terms).fillna(0)
    mat = mat.reindex(columns=libs)
    fig, ax = plt.subplots(figsize=(0.62 * len(libs) + 3, 0.30 * len(terms) + 1.5))
    im = ax.imshow(mat.values, aspect="auto", cmap="Reds", vmin=0,
                   vmax=max(2.0, np.nanmax(mat.values)))
    ax.set_xticks(range(len(libs))); ax.set_xticklabels(libs, fontsize=9)
    ax.set_yticks(range(len(terms))); ax.set_yticklabels(terms, fontsize=7)
    ax.set_title("Sene+AC subclone marker enrichment (top10 per library, -log10 adj p)", fontsize=10)
    fig.colorbar(im, ax=ax, shrink=0.7, label="-log10 adjusted p-value")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "12_enrichr_dotplot.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)

# ---------------- precursor test A: marker overlap with C1/C2 ----------------
print("\n[marker overlap: Sene+AC vs C1/C2]")
sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon", use_raw=False)
overlap_rows = []
for cl in ["1", "2", "7"]:
    d = sc.get.rank_genes_groups_df(adata, group=cl).head(TOP_OVERLAP)
    s = set(d["names"].tolist())
    overlap = len(s & set(de.head(TOP_OVERLAP)["names"].tolist()))
    # hypergeometric: population = n_genes tested (29737)
    N = adata.n_vars
    K = len(s)
    n = TOP_OVERLAP
    p = hypergeom.sf(overlap - 1, N, K, n)
    overlap_rows.append({"cluster": f"C{cl}", "n_markers": TOP_OVERLAP, "overlap": overlap,
                         "jaccard": round(overlap / (2 * TOP_OVERLAP - overlap), 4),
                         "hypergeom_p": p})
ov = pd.DataFrame(overlap_rows)
ov.to_csv(os.path.join(TAB, "12_marker_overlap_C1_C2_C7.csv"), index=False)
print(ov.to_string(index=False))

# ---------------- precursor test B: velocity outflow of Sene+AC cells ----------------
print("\n[velocity outflow analysis]")
import scvelo as scv
velo = sc.read_h5ad(os.path.join(DATA, "08_velocity.h5ad"))
print("velo:", velo.shape, "| obs head match:", (velo.obs_names == adata.obs_names).all())
T = scv.tl.transition_matrix(velo).tocsr()
mask = adata.obs["sene_ac"].values
mask_treat = mask & (adata.obs["time"] == "Treat").values
clusters = sorted(set(adata.obs["leiden"]), key=int)
cl_arr = adata.obs["leiden"].values


def outflow(m, label):
    rows = np.where(m)[0]
    out = np.zeros(len(clusters))
    if len(rows) == 0:
        return out, 0
    sub = T[rows]
    for j, cj in enumerate(clusters):
        cols = np.where(cl_arr == cj)[0]
        out[j] = sub[:, cols].sum() / len(rows)
    return out, len(rows)


for label, m in [("Sene+AC (all)", mask), ("rest (all)", ~mask),
                 ("Sene+AC (Treat)", mask_treat), ("rest (Treat)", (~mask) & (adata.obs["time"] == "Treat").values)]:
    out, n = outflow(m, label)
    print(f"{label}: n={n}")
    top = np.argsort(-out)[:4]
    print("  top outflow:", [(f"C{clusters[j]}", round(out[j], 4)) for j in top])

flow_df = pd.DataFrame({f"C{c}": outflow(mask, None)[0] for c in clusters}, index=[f"C{c}" for c in clusters]).T
flow_all = pd.DataFrame({"target": [f"C{c}" for c in clusters],
                         "Sene+AC": outflow(mask, None)[0],
                         "rest": outflow(~mask, None)[0]})
flow_treat = pd.DataFrame({"target": [f"C{c}" for c in clusters],
                           "Sene+AC_Treat": outflow(mask_treat, None)[0],
                           "rest_Treat": outflow(~mask & (adata.obs["time"] == "Treat").values, None)[0]})
flow = pd.merge(flow_all, flow_treat, on="target")
flow.to_csv(os.path.join(TAB, "12_seneac_velocity_outflow.csv"), index=False)
print("\n[outflow table]")
print(flow.round(4).to_string(index=False))

# ---------------- figures ----------------
XU = adata.obsm["X_umap"]
# 1) UMAP highlight Sene+AC
fig, ax = plt.subplots(figsize=(6.8, 5.6))
m_hi = mask
m_lo = ~m_hi
ax.scatter(XU[m_lo, 0], XU[m_lo, 1], s=2, c="#CCCCCC", alpha=0.4, rasterized=True, label="rest")
ax.scatter(XU[m_hi, 0], XU[m_hi, 1], s=4, c="#8C2D2D", alpha=0.75, rasterized=True, label="Sene+AC")
ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
ax.set_title("Sene+AC double-high subclone on UMAP", fontsize=11)
ax.set_xticks([]); ax.set_yticks([])
ax.legend(frameon=False, fontsize=9, markerscale=2, loc="lower left")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "12_seneac_umap.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 2) Sene+AC fraction by cluster (horizontal bar, DPT-sorted)
dpt_med = adata.obs.groupby("leiden", observed=True)["dpt_pseudotime"].median()
cl_order = dpt_med.sort_values().index.tolist()
fracs = ct_cl.loc[cl_order, "pct_of_cluster"]
fig, ax = plt.subplots(figsize=(6.5, 4.6))
colors = plt.cm.Reds(np.linspace(0.35, 0.95, len(cl_order)))
ax.barh(range(len(cl_order)), fracs.values[::-1], color=colors[::-1], edgecolor="black", lw=0.4)
ax.set_yticks(range(len(cl_order)))
ax.set_yticklabels([f"C{c}" for c in cl_order[::-1]], fontsize=9)
ax.set_xlabel("Sene+AC fraction of cluster (%)")
ax.set_title("Sene+AC subclone by cluster (DPT-ordered)", fontsize=11)
for i, v in enumerate(fracs.values[::-1]):
    ax.text(v + 0.1, i, f"{v:.1f}%", va="center", fontsize=8)
ax.set_xlim(0, max(fracs.values) * 1.25)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "12_seneac_by_cluster.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 3) DPT box: Sene+AC vs rest
fig, ax = plt.subplots(figsize=(6, 4.4))
data = [adata.obs.loc[mask, "dpt_pseudotime"].values,
        adata.obs.loc[~mask, "dpt_pseudotime"].values]
bp = ax.boxplot(data, labels=["Sene+AC", "rest"], patch_artist=True, widths=0.5,
                medianprops=dict(color="black", linewidth=1.2), showfliers=False)
for patch, c in zip(bp["boxes"], ["#8C2D2D", "#9E9E9E"]):
    patch.set_facecolor(c); patch.set_alpha(0.8)
ax.set_ylabel("DPT pseudotime")
ax.set_title("Pseudotime: Sene+AC vs rest", fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "12_seneac_dpt_box.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 4) velocity outflow comparison (bar, top targets)
fig, ax = plt.subplots(figsize=(8, 4.8))
x = np.arange(len(flow))
w = 0.28
ax.bar(x - w, flow["Sene+AC"], width=w, label="Sene+AC (all)", color="#8C2D2D", alpha=0.85)
ax.bar(x, flow["rest"], width=w, label="rest (all)", color="#9E9E9E", alpha=0.85)
ax.bar(x + w, flow["Sene+AC_Treat"], width=w, label="Sene+AC (Treat)", color="#E64B35", alpha=0.85)
ax.set_xticks(x); ax.set_xticklabels(flow["target"], fontsize=8)
ax.set_xlabel("Target cluster")
ax.set_ylabel("Outgoing velocity probability")
ax.set_title("Velocity outflow: Sene+AC vs rest cells", fontsize=11)
ax.legend(frameon=False, fontsize=8, loc="upper right")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "12_seneac_velocity_outflow.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

print("\nDONE 12_sene_ac_subclone")
