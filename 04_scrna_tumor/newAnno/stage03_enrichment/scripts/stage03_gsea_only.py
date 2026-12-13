"""stage03_gsea_only.py — 补跑 GSEA (prerank)，本地 gmt 避免网络瞬断"""
import pandas as pd
import gseapy as gp
import os, sys, time
sys.stdout.reconfigure(encoding="utf-8", errors="replace")

MKR = r"D:\wisp-sci\ScMice\newAnno\stage02_cell_annotation\outputs\markers\all_cluster_markers.csv"
GSEA_DIR = r"D:\wisp-sci\ScMice\newAnno\stage03_enrichment\outputs\gsea"
GMT_DIR = r"D:\wisp-sci\ScMice\newAnno\stage03_enrichment\outputs\_gmt_cache"
os.makedirs(GSEA_DIR, exist_ok=True)
os.makedirs(GMT_DIR, exist_ok=True)

LIBS = ["MSigDB_Hallmark_2020", "KEGG_2019_Mouse", "Reactome_2022"]

# ── download gmt locally first ──
gmt_paths = {}
for lib in LIBS:
    p = os.path.join(GMT_DIR, f"{lib}.gmt")
    if not os.path.exists(p):
        for attempt in range(3):
            try:
                gmt = gp.get_library(name=lib, organism="mouse")
                with open(p, "w") as fh:
                    for term, genes in gmt.items():
                        fh.write(term + "\t" + "\t".join(genes) + "\n")
                print(f"  downloaded {lib}: {len(gmt)} sets -> {p}", flush=True)
                break
            except Exception as e:
                if attempt == 2:
                    print(f"  {lib}: FAIL download {e}", flush=True)
                else:
                    time.sleep(3)
    gmt_paths[lib] = p

# ── run prerank per cluster ──
m = pd.read_csv(MKR)
m["names"] = m["names"].astype(str).str.upper()
clusters = sorted(m["cluster"].unique())

ok = fail = 0
for cluster in clusters:
    cl = m[m["cluster"] == cluster].dropna(subset=["names", "logfoldchanges"])
    if len(cl) < 5:
        continue
    ranked = cl.set_index("names")["logfoldchanges"].sort_values(ascending=False)
    for lib in LIBS:
        safe = lib.replace(" ", "_").replace("(", "").replace(")", "")
        out = os.path.join(GSEA_DIR, f"GSEA_cluster{cluster}_{safe}.csv")
        if os.path.exists(out) and os.path.getsize(out) > 0:
            ok += 1
            continue
        for attempt in range(3):
            try:
                gs = gp.prerank(rnk=ranked, gene_sets=gmt_paths[lib], outdir=None,
                                no_plot=True, permutation_num=100, seed=42,
                                min_size=5, max_size=500)
                if gs.results is not None and len(gs.results) > 0:
                    gs.results.to_csv(out, index=False)
                    ok += 1
                else:
                    fail += 1
                break
            except Exception as e:
                if attempt == 2:
                    print(f"  cluster {cluster} {lib}: FAIL {type(e).__name__} {str(e)[:80]}", flush=True)
                    fail += 1
                else:
                    time.sleep(3)
    print(f"  cluster {cluster} done ({ok} ok so far)", flush=True)

print(f"\nDONE: {ok} ok, {fail} fail/empty")
