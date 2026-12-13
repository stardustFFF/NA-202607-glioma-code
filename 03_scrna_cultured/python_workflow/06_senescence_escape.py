"""06_senescence_escape.py — 衰老/增殖/CIN 模块评分，检验
WT → CIN诱导 → CIN-high → 衰老+治疗抵抗 → 衰老逃逸 → 复发 模型

输入: data/05_analyzed_pseudotime.h5ad (log-normalized, 含 dpt/leiden/time)
基因集:
  - 衰老: resource/Sene_geneset.csv (R 工作流同款):
      SAUL_SEN_MAYO (SenMayo), REACTOME_CELLULAR_SENESCENCE,
      FRIDMAN_SENESCENCE_UP, REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE,
      REACTOME_ONCOGENE_INDUCED_SENESCENCE
  - CIN70: Carter et al. 2006 核心集 (curated core, 与数据取交集)
  - 增殖: 12 基因 (同 03)
  - 经典衰老标志: CDKN1A(p21)/CDKN2A(p16)/GLB1/SERPINE1
输出: output/tables/06_*, output/figures/06_*
"""
import os
import numpy as np
import pandas as pd
import scanpy as sc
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
N_BINS = 24

sc.settings.set_figure_params(dpi=150, frameon=False, fontsize=10)
np.random.seed(0)

# ---------------- load ----------------
adata = sc.read_h5ad(os.path.join(DATA, "05_analyzed_pseudotime.h5ad"))
print("Loaded:", adata.shape)
adata.obs["time"] = adata.obs["time"].astype("category").cat.reorder_categories(TIME_ORDER)
adata.obs["leiden"] = adata.obs["leiden"].astype(str)

# ---------------- gene sets ----------------
sene = pd.read_csv(os.path.join(ROOT, "resource", "Sene_geneset.csv"))
sene.columns = [c.strip() for c in sene.columns]
def clean(col):
    return [g.strip().upper() for g in sene[col].dropna().astype(str).tolist()
            if str(g).strip() != ""]
GS = {}
GS["SAUL_SEN_MAYO"] = clean("SAUL_SEN_MAYO")
GS["REACTOME_CELLULAR_SENESCENCE"] = clean("REACTOME_CELLULAR_SENESCENCE")
GS["FRIDMAN_SENESCENCE_UP"] = clean("FRIDMAN_SENESCENCE_UP")
GS["DD_TELOMERE_SEN"] = clean("REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE RE11")
GS["ONCOGENE_SEN"] = clean("REACTOME_ONCOGENE_INDUCED_SENESCENCE")

# CIN70 core (Carter et al. 2006)
CIN70_CORE = ["CDC20", "CDK1", "CCNB1", "CCNB2", "MAD2L1", "BUB1", "BUB1B",
              "CENPA", "CENPF", "CENPE", "TOP2A", "UBE2C", "AURKA", "AURKB",
              "PLK1", "TTK", "NEK2", "KIF2C", "NDC80", "NUF2", "TPX2", "FOXM1",
              "PRC1", "PTTG1", "CKS2", "ESPL1", "ZWINT", "TRIP13", "MELK",
              "NUSAP1", "DLGAP5", "TACC3", "GTSE1", "HMMR", "CDCA8", "CDCA5",
              "KIF11", "KIF23", "BIRC5", "CCNE1", "CCNE2"]
GS["CIN70_CORE"] = [g for g in CIN70_CORE if g in adata.var_names]

PROLIF_GENES = ["MKI67", "TOP2A", "CCNB1", "UBE2C", "BIRC5", "CDC20",
                "CCNE1", "AURKA", "AURKB", "PCNA", "TYMS", "CENPF"]
GS["PROLIFERATION"] = [g for g in PROLIF_GENES if g in adata.var_names]

CLASSIC_SEN = [g for g in ["CDKN1A", "CDKN2A", "GLB1", "SERPINE1"] if g in adata.var_names]

for k, v in GS.items():
    print(f"geneset {k}: {len(v)} genes")

# ---------------- score modules ----------------
for name, genes in GS.items():
    key = f"score_{name}"
    sc.tl.score_genes(adata, gene_list=genes, score_name=key, use_raw=False, random_state=0)
    print(f"scored {key}")

# classic senescence markers (raw log-normalized expression)
for g in CLASSIC_SEN:
    adata.obs[f"expr_{g}"] = np.asarray(adata[:, g].X.todense()).ravel()

# ---------------- cell state classification ----------------
s = adata.obs["score_SAUL_SEN_MAYO"]      # SenMayo
p = adata.obs["score_PROLIFERATION"]
q_s, q_p = s.quantile(0.75), p.quantile(0.75)
def classify(row):
    sen, pro = row["score_SAUL_SEN_MAYO"], row["score_PROLIFERATION"]
    if sen >= q_s and pro < q_p:
        return "Senescent"
    if pro >= q_p and sen < q_s:
        return "Proliferative"
    if sen >= q_s and pro >= q_p:
        return "Senescent+Proliferative"
    return "Quiescent"
adata.obs["cell_state"] = [classify(r) for _, r in
                           adata.obs[["score_SAUL_SEN_MAYO", "score_PROLIFERATION"]].iterrows()]
STATE_ORDER = ["Senescent", "Senescent+Proliferative", "Proliferative", "Quiescent"]
adata.obs["cell_state"] = pd.Categorical(adata.obs["cell_state"], categories=STATE_ORDER, ordered=True)
print("\ncell state counts:\n", adata.obs["cell_state"].value_counts().to_string())
print("time × state:\n", pd.crosstab(adata.obs["time"], adata.obs["cell_state"]).to_string())

# ---------------- figures ----------------
pal = [TIME_COLORS[t] for t in TIME_ORDER]

# 1) SenMayo & proliferation & CIN by time (3 panels)
fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
for ax, col, title in zip(axes,
                          ["score_SAUL_SEN_MAYO", "score_PROLIFERATION", "score_CIN70_CORE"],
                          ["Senescence (SenMayo)", "Proliferation score", "CIN70 score"]):
    data = [adata.obs.loc[adata.obs["time"] == t, col].values for t in TIME_ORDER]
    bp = ax.boxplot(data, labels=TIME_ORDER, patch_artist=True, widths=0.55,
                    medianprops=dict(color="black", linewidth=1.2))
    for patch, c in zip(bp["boxes"], pal):
        patch.set_facecolor(c); patch.set_alpha(0.75)
    ax.set_title(title, fontsize=11)
    ax.set_ylabel("module score")
fig.suptitle("Senescence / proliferation / CIN scores by time state", fontsize=12)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "06_scores_by_time.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 2) UMAP colored by SenMayo & proliferation (2 panels)
fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.2))
for ax, col, title, cmap in zip(axes,
                                ["score_SAUL_SEN_MAYO", "score_PROLIFERATION"],
                                ["Senescence (SenMayo)", "Proliferation"],
                                ["Purples", "YlGnBu"]):
    sc_ = ax.scatter(adata.obsm["X_umap"][:, 0], adata.obsm["X_umap"][:, 1],
                     c=adata.obs[col].values, s=3, cmap=cmap, rasterized=True)
    ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2"); ax.set_title(title, fontsize=11)
    ax.set_xticks([]); ax.set_yticks([])
    cbar = fig.colorbar(sc_, ax=ax, shrink=0.8)
    cbar.set_label("module score")
fig.suptitle("Senescence vs proliferation on UMAP", fontsize=12)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "06_umap_senescence_prolif.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 3) along-DPT binned means (key figure for the model)
dpt = adata.obs["dpt_pseudotime"].values
bins = pd.cut(dpt, bins=N_BINS)
bin_center = [iv.mid for iv in bins.categories]
dyn = pd.DataFrame({
    "bin": bins,
    "SenMayo": adata.obs["score_SAUL_SEN_MAYO"].values,
    "Proliferation": adata.obs["score_PROLIFERATION"].values,
    "CIN70": adata.obs["score_CIN70_CORE"].values,
    "p21_CDKN1A": adata.obs["expr_CDKN1A"].values if "expr_CDKN1A" in adata.obs else np.nan,
})
means = dyn.groupby("bin", observed=True)[["SenMayo", "Proliferation", "CIN70", "p21_CDKN1A"]].mean()
# z-score each line for comparability
fig, ax = plt.subplots(figsize=(8, 5))
x = np.arange(len(means))
lines = {"SenMayo": "#8C3B5E", "CIN70": "#C96A2B", "Proliferation": "#2E8B57",
         "p21_CDKN1A": "#6A51A3"}
for col, c in lines.items():
    v = means[col].values
    v = (v - v.mean()) / (v.std() + 1e-8)
    ax.plot(x, v, label=col, color=c, lw=1.8, marker="o", markersize=2.5)
ax.axvline(0, color="grey", lw=0.8, ls=":")
ax.set_xticks(x)
ax.set_xticklabels([f"{iv.left:.2f}" for iv in means.index], fontsize=6, rotation=45)
ax.set_xlabel("DPT pseudotime bin (WT root -> late)")
ax.set_ylabel("z-scored module mean")
ax.set_title("Senescence / CIN / proliferation along pseudotime", fontsize=11)
ax.legend(frameon=False, loc="upper left")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "06_along_dpt_senescence_cin_prolif.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 4) scatter senescence vs proliferation, colored by time, quadrant lines
fig, ax = plt.subplots(figsize=(6.8, 5.8))
for t in TIME_ORDER:
    m = adata.obs["time"] == t
    ax.scatter(adata.obs.loc[m, "score_SAUL_SEN_MAYO"], adata.obs.loc[m, "score_PROLIFERATION"],
               s=2, c=TIME_COLORS[t], alpha=0.55, label=t, rasterized=True)
ax.axhline(q_p, color="grey", lw=0.9, ls="--")
ax.axvline(q_s, color="grey", lw=0.9, ls="--")
ax.text(q_s + 0.02, 0.02, "Senescent", fontsize=8, color="grey")
ax.text(-0.35, q_p + 0.02, "Proliferative", fontsize=8, color="grey")
ax.set_xlabel("Senescence (SenMayo) score")
ax.set_ylabel("Proliferation score")
ax.set_title("Senescence vs proliferation by time state", fontsize=11)
ax.legend(frameon=False, title="Time state", loc="upper right", fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "06_scatter_senescence_vs_prolif.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 5) cell state composition by time (stacked)
ct = pd.crosstab(adata.obs["time"], adata.obs["cell_state"])
ct_pct = ct.div(ct.sum(axis=1), axis=0) * 100
ct_pct = ct_pct.reindex(columns=STATE_ORDER).fillna(0)
fig, ax = plt.subplots(figsize=(7, 4.6))
STATE_COLORS = {"Senescent": "#B8542F", "Senescent+Proliferative": "#E3B23C",
                "Proliferative": "#2E8B57", "Quiescent": "#9E9E9E"}
bottom = np.zeros(len(ct_pct))
for st in STATE_ORDER:
    ax.bar(range(len(ct_pct)), ct_pct[st].values, bottom=bottom, label=st,
           color=STATE_COLORS[st], width=0.6)
    bottom += ct_pct[st].values
ax.set_xticks(range(len(ct_pct)))
ax.set_xticklabels(ct_pct.index, fontsize=10)
ax.set_ylabel("Fraction of cells (%)")
ax.set_title("Cell state composition by time state", fontsize=11)
ax.legend(frameon=False, bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "06_cell_state_by_time.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# 6) per-cluster median scores heatmap + dominant state
cl_scores = adata.obs.groupby("leiden", observed=True)[
    ["score_SAUL_SEN_MAYO", "score_PROLIFERATION", "score_CIN70_CORE"]].median()
cl_scores = cl_scores.reindex(sorted(cl_scores.index, key=int))
fig, axes = plt.subplots(1, 3, figsize=(13, 3.2))
for ax, col, title in zip(axes, cl_scores.columns,
                          ["SenMayo", "Proliferation", "CIN70"]):
    v = cl_scores[col].values
    vmax = max(abs(v.min()), abs(v.max())) + 1e-8
    im = ax.imshow(v[None, :], aspect="auto", cmap="RdBu_r", vmin=-vmax, vmax=vmax)
    ax.set_xticks(range(len(cl_scores)))
    ax.set_xticklabels(cl_scores.index, fontsize=9)
    ax.set_yticks([])
    ax.set_title(f"{title} (median)", fontsize=10)
    fig.colorbar(im, ax=ax, shrink=0.9)
fig.suptitle("Module scores per Leiden cluster (median)", fontsize=12)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "06_scores_by_cluster.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# classic senescence markers by time (4 panels)
fig, axes = plt.subplots(2, 2, figsize=(11, 7))
for ax, g in zip(axes.ravel(), CLASSIC_SEN):
    data = [adata.obs.loc[adata.obs["time"] == t, f"expr_{g}"].values for t in TIME_ORDER]
    bp = ax.boxplot(data, labels=TIME_ORDER, patch_artist=True, widths=0.55,
                    medianprops=dict(color="black", linewidth=1.2), showfliers=False)
    for patch, c in zip(bp["boxes"], pal):
        patch.set_facecolor(c); patch.set_alpha(0.75)
    ax.set_title(f"{g} (classic senescence marker)", fontsize=10)
    ax.set_ylabel("log-normalized expr.")
fig.suptitle("Classic senescence marker expression by time state", fontsize=12)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "06_classic_senescence_markers_by_time.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# ---------------- tables ----------------
cols = ["time", "leiden", "dpt_pseudotime", "cell_state",
        "score_SAUL_SEN_MAYO", "score_PROLIFERATION", "score_CIN70_CORE",
        "score_REACTOME_CELLULAR_SENESCENCE", "score_FRIDMAN_SENESCENCE_UP"] + \
       [f"expr_{g}" for g in CLASSIC_SEN]
adata.obs[cols].to_csv(os.path.join(TAB, "06_scores_per_cell.csv"))

cl_sum = cl_scores.copy()
cl_sum["n_cells"] = adata.obs.groupby("leiden", observed=True).size()
cl_sum["dominant_state"] = [pd.crosstab(adata.obs["leiden"], adata.obs["cell_state"])
                            .loc[c].idxmax() for c in cl_sum.index]
cl_sum.to_csv(os.path.join(TAB, "06_scores_summary_per_cluster.csv"))

ct.to_csv(os.path.join(TAB, "06_cell_state_counts_time.csv"))
ct_pct.to_csv(os.path.join(TAB, "06_cell_state_pct_time.csv"))
means.to_csv(os.path.join(TAB, "06_module_means_along_dpt.csv"))

print("\n[per-cluster summary]")
print(cl_sum.round(3).to_string())
print("\nDONE 06_senescence_escape")
