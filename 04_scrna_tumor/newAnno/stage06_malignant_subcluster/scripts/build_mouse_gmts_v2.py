"""build_mouse_gmts_v2.py — 构建鼠源规范化 gmt 库 (大小写不敏感匹配 var_names)
输出到 stage06_malignant_subcluster/outputs/enrichment_v2/_mouse_gmt/
"""
import scanpy as sc
import re
import os
from pathlib import Path

PROJ = Path(r"D:\wisp-sci\ScMice\newAnno")
H5AD = PROJ / "stage01_qc_integration/outputs/rds/malignant_subset_v3.h5ad"
SRC = PROJ / "stage03_enrichment/outputs/_gmt_cache"
DST = PROJ / "stage06_malignant_subcluster/outputs/enrichment_v2/_mouse_gmt"
DST.mkdir(parents=True, exist_ok=True)

malig = sc.read_h5ad(H5AD)
var_lower = {g.lower(): g for g in malig.var_names}
print(f"reference var_names: {len(var_lower)} genes")

def convert(name_in, name_out, min_genes=5):
    src = SRC / name_in
    lines = open(src, encoding="utf-8").read().strip().split("\n")
    kept = 0
    with open(DST / name_out, "w", encoding="utf-8") as fh:
        for ln in lines:
            parts = ln.split("\t")
            term, desc, genes = parts[0], parts[1] if len(parts) > 1 else "", parts[2:]
            mg = []
            for g in genes:
                gl = g.strip().lower()
                if gl in var_lower:
                    mg.append(var_lower[gl])
                else:
                    cand = re.sub(r"[^a-z0-9]", "", gl)
                    if cand in var_lower:
                        mg.append(var_lower[cand])
            mg = list(dict.fromkeys(mg))
            if len(mg) >= min_genes:
                fh.write("\t".join([term, desc] + mg) + "\n")
                kept += 1
    print(f"  {name_out}: {kept}/{len(lines)} sets kept (>= {min_genes} mouse-matched genes)")

print("Converting GMTs to mouse-normalized ...")
convert("GO_Biological_Process_2023.gmt", "mouse_GO_Biological_Process_2023.gmt")
convert("MSigDB_Hallmark_2020.gmt", "mouse_MSigDB_Hallmark_2020.gmt")
convert("KEGG_2019_Mouse.gmt", "mouse_KEGG_2019_Mouse.gmt")
# Reactome: 复用 48 的库（拷贝到 v2）
react_src = PROJ / "stage06_malignant_subcluster/outputs/enrichment/custom_gmt/mouse_Reactome_2022.gmt"
if react_src.exists():
    import shutil
    shutil.copy(react_src, DST / "mouse_Reactome_2022.gmt")
    n = sum(1 for _ in open(DST / "mouse_Reactome_2022.gmt", encoding="utf-8"))
    print(f"  mouse_Reactome_2022.gmt: copied ({n} sets)")
print("DONE")
