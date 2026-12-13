"""stage03_enrichr_only.py — 补跑 Enrichr 富集（GSEA 已完成），带重试与容错"""
import pandas as pd
import gseapy as gp
import os, time, sys
sys.stdout.reconfigure(encoding="utf-8", errors="replace")

MKR = r"D:\wisp-sci\ScMice\newAnno\stage02_cell_annotation\outputs\markers\all_cluster_markers.csv"
TBL = r"D:\wisp-sci\ScMice\newAnno\stage03_enrichment\outputs\tables"
GENE_SETS = ["GO_Biological_Process_2023", "GO_Cellular_Component_2023",
             "GO_Molecular_Function_2023", "KEGG_2019_Mouse",
             "Reactome_2022", "MSigDB_Hallmark_2020"]
os.makedirs(TBL, exist_ok=True)

m = pd.read_csv(MKR)
m["names"] = m["names"].astype(str).str.upper()
clusters = sorted(m["cluster"].unique())

ok = fail = 0
for cluster in clusters:
    cl = m[m["cluster"] == cluster]
    gene_list = cl["names"].tolist()[:200]
    cdir = os.path.join(TBL, f"cluster_{cluster}")
    os.makedirs(cdir, exist_ok=True)
    for lib in GENE_SETS:
        safe = lib.replace(" ", "_").replace("(", "").replace(")", "")
        out = os.path.join(cdir, f"{safe}.csv")
        if os.path.exists(out) and os.path.getsize(out) > 0:
            ok += 1
            continue
        # retry up to 3 times
        for attempt in range(3):
            try:
                enr = gp.enrichr(gene_list=gene_list, gene_sets=lib,
                                 organism="mouse", outdir=None, no_plot=True)
                if enr.results is not None and len(enr.results) > 0:
                    enr.results.to_csv(out, index=False)
                    ok += 1
                else:
                    fail += 1
                break
            except Exception as e:
                if attempt == 2:
                    print(f"  cluster {cluster} {lib}: FAIL {type(e).__name__} {str(e)[:80]}")
                    fail += 1
                else:
                    time.sleep(3)
    print(f"  cluster {cluster} done ({ok} ok so far)", flush=True)

print(f"\nDONE: {ok} ok, {fail} fail/empty")
