"""04_enrichment.py — 每个 Leiden cluster 的通路富集分析

输入: data/02_analyzed.h5ad (log-normalized, 含 leiden res=0.6)
方法:
  A) ORA (Enrichr, gseapy): 每个 cluster 的 top300 marker (wilcoxon score 排序)
     对 KEGG_2021_Human / Reactome_2022 / GO (BP, CC, MF) / MSigDB Hallmark 做超几何富集
  B) GSEA prerank: 每个 cluster 的全基因组 log2FC 排序
     对 KEGG_2021_Human / Reactome_2022 / GO_BP / MSigDB Hallmark 做 prerank GSEA (perm=1000)
输出: output/tables/04_enrichr_*.csv, 04_gsea_*.csv, 04_*.png (dotplot)
"""
import os
import time
import numpy as np
import pandas as pd
import scanpy as sc
import gseapy as gp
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

TOP_MARKER = 300        # ORA 每个 cluster 使用的 marker 数
ORA_TOP_PER_CLUSTER = 5 # dotplot 每个 cluster 保留 top 通路数
GSEA_MIN_SIZE, GSEA_MAX_SIZE = 5, 500
PERM = 1000

# ---------------- load ----------------
adata = sc.read_h5ad(os.path.join(DATA, "02_analyzed.h5ad"))
print("Loaded:", adata.shape)
adata.obs["leiden"] = adata.obs["leiden"].astype(str)
clusters = sorted(set(adata.obs["leiden"]), key=int)
print("clusters:", clusters)

# ---------------- rank genes per cluster (full genome) ----------------
print("\n[rank_genes_groups by leiden, wilcoxon]")
sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon", use_raw=False)

# ---------------- libraries ----------------
cand = ["KEGG_2021_Human", "Reactome_2022",
        "GO_Biological_Process_2023", "GO_Cellular_Component_2023", "GO_Molecular_Function_2023",
        "MSigDB_Hallmark_2020"]
available = set(gp.get_library_name(organism="human"))
libs = [l for l in cand if l in available]
print("Enrichr libraries available:", libs)
GSEA_LIBS = ["KEGG_2021_Human", "Reactome_2022", "GO_Biological_Process_2023", "MSigDB_Hallmark_2020"]
GSEA_LIBS = [l for l in GSEA_LIBS if l in available]

# ================= A) ORA =================
print("\n=== A) Enrichr ORA ===")
ora_all = {lib: [] for lib in libs}
for cl in clusters:
    df = sc.get.rank_genes_groups_df(adata, group=cl)
    genes = df.sort_values("scores", ascending=False).head(TOP_MARKER)["names"].tolist()
    print(f"cluster {cl}: {len(genes)} genes")
    for lib in libs:
        try:
            enr = gp.enrichr(gene_list=genes, gene_sets=[lib], organism="human", outdir=None)
            res = enr.results.copy()
            res["cluster"] = cl
            res["library"] = lib
            ora_all[lib].append(res)
        except Exception as e:
            print(f"  WARN {lib} cluster {cl}: {e}")
        time.sleep(0.4)

for lib in libs:
    df = pd.concat(ora_all[lib], ignore_index=True)
    # 归一化列名（gseapy 不同版本可能不同）
    df.columns = [c.strip() for c in df.columns]
    df.to_csv(os.path.join(TAB, f"04_enrichr_{lib}_per_cluster.csv"), index=False)
    print(f"  saved 04_enrichr_{lib}_per_cluster.csv  rows={len(df)}")

# --- ORA dotplots ---
def ora_dotplot(lib):
    df = pd.concat(ora_all[lib], ignore_index=True)
    df["Adjusted P-value"] = pd.to_numeric(df["Adjusted P-value"], errors="coerce")
    df["-log10padj"] = -np.log10(df["Adjusted P-value"].clip(lower=1e-300))
    keep = []
    for cl in clusters:
        sub = df[df["cluster"] == cl].sort_values("Adjusted P-value").head(ORA_TOP_PER_CLUSTER)
        keep.append(sub)
    plot = pd.concat(keep, ignore_index=True)
    terms = list(dict.fromkeys(plot["Term"].tolist()))
    mat = plot.pivot_table(index="Term", columns="cluster", values="-log10padj", aggfunc="max")
    mat = mat.reindex(terms).fillna(0)
    fig, ax = plt.subplots(figsize=(0.62 * len(clusters) + 2.5, 0.32 * len(terms) + 1.5))
    im = ax.imshow(mat.values, aspect="auto", cmap="Reds",
                   vmin=0, vmax=max(2.0, mat.values.max()))
    ax.set_xticks(range(len(clusters))); ax.set_xticklabels(clusters, fontsize=8)
    ax.set_yticks(range(len(terms))); ax.set_yticklabels(terms, fontsize=7)
    ax.set_xlabel("Leiden cluster")
    ax.set_title(f"Enrichr ORA — {lib}\n(top {ORA_TOP_PER_CLUSTER} per cluster, -log10 adj. p)", fontsize=10)
    cbar = fig.colorbar(im, ax=ax, shrink=0.7)
    cbar.set_label("-log10 adjusted p-value")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, f"04_enrichr_dotplot_{lib}.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"  dotplot 04_enrichr_dotplot_{lib}.png")

for lib in libs:
    ora_dotplot(lib)

# ================= B) GSEA prerank =================
print("\n=== B) GSEA prerank ===")
gsea_all = {lib: [] for lib in GSEA_LIBS}
for cl in clusters:
    df = sc.get.rank_genes_groups_df(adata, group=cl)  # 全基因组
    rnk = df[["names", "logfoldchanges"]].dropna()
    rnk.columns = ["gene", "score"]
    print(f"cluster {cl}: rnk size={len(rnk)}")
    for lib in GSEA_LIBS:
        try:
            pre = gp.prerank(rnk=rnk, gene_sets=lib, outdir=None,
                             min_size=GSEA_MIN_SIZE, max_size=GSEA_MAX_SIZE,
                             permutation_num=PERM, seed=0, no_plot=True, threads=8)
            res = pre.res2d.copy()
            res["cluster"] = cl
            res["library"] = lib
            gsea_all[lib].append(res)
            print(f"  {lib}: {len(res)} terms")
        except Exception as e:
            print(f"  WARN {lib} cluster {cl}: {e}")

for lib in GSEA_LIBS:
    df = pd.concat(gsea_all[lib], ignore_index=True)
    df.columns = [c.strip() for c in df.columns]
    df.to_csv(os.path.join(TAB, f"04_gsea_{lib}_per_cluster.csv"), index=False)
    print(f"  saved 04_gsea_{lib}_per_cluster.csv  rows={len(df)}")

# --- GSEA dotplots (NES) ---
def gsea_dotplot(lib):
    df = pd.concat(gsea_all[lib], ignore_index=True)
    df["NES"] = pd.to_numeric(df["NES"], errors="coerce")
    df["FDR q-val"] = pd.to_numeric(df["FDR q-val"], errors="coerce")
    df["-log10q"] = -np.log10(df["FDR q-val"].clip(lower=1e-50))
    # 每个 cluster 取 |NES| 最大的 top5
    keep = []
    for cl in clusters:
        sub = df[df["cluster"] == cl].copy()
        sub = sub.reindex(sub["NES"].abs().sort_values(ascending=False).index).head(5)
        keep.append(sub)
    plot = pd.concat(keep, ignore_index=True)
    terms = list(dict.fromkeys(plot["Term"].tolist()))
    mat = plot.pivot_table(index="Term", columns="cluster", values="NES", aggfunc="first")
    mat = mat.reindex(terms).fillna(0)
    vmax = max(1.0, np.abs(mat.values).max())
    fig, ax = plt.subplots(figsize=(0.62 * len(clusters) + 2.5, 0.32 * len(terms) + 1.5))
    im = ax.imshow(mat.values, aspect="auto", cmap="RdBu_r", vmin=-vmax, vmax=vmax)
    ax.set_xticks(range(len(clusters))); ax.set_xticklabels(clusters, fontsize=8)
    ax.set_yticks(range(len(terms))); ax.set_yticklabels(terms, fontsize=7)
    ax.set_xlabel("Leiden cluster")
    ax.set_title(f"GSEA prerank — {lib}\n(top 5 by |NES| per cluster)", fontsize=10)
    cbar = fig.colorbar(im, ax=ax, shrink=0.7)
    cbar.set_label("Normalized enrichment score (NES)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, f"04_gsea_dotplot_{lib}.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"  dotplot 04_gsea_dotplot_{lib}.png")

for lib in GSEA_LIBS:
    gsea_dotplot(lib)

print("DONE 04_enrichment")
