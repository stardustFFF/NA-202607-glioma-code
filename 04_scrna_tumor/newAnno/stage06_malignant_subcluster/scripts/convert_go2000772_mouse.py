"""convert_go2000772_mouse.py — convert GO:2000772 human symbols to mouse lowercase"""
import re
from pathlib import Path
import scanpy as sc

malig = sc.read_h5ad(r'D:\wisp-sci\ScMice\newAnno\stage01_qc_integration\outputs\rds\malignant_subset_v3.h5ad')
var_names = set(malig.var_names)
var_lower = {g.lower(): g for g in var_names}

gmt = Path(r'D:\wisp-sci\ScMice\newAnno\stage06_malignant_subcluster\outputs\enrichment\custom_gmt\GO2000772_Regulation_Cellular_Senescence.gmt')
# rebuild from Enrichr again (fetch raw)
import gseapy as gp
gs = gp.get_library(name='GO_Biological_Process_2023', organism='Mouse')
genes = list({k: v for k, v in gs.items() if 'GO:2000772' in k}.values())[0]
print('raw human genes:', len(genes))

matched = []
for g in genes:
    gl = g.lower()
    if gl in var_lower:
        matched.append(var_lower[gl])
    else:
        cand = re.sub(r'[^a-z0-9]', '', gl)
        if cand in var_lower:
            matched.append(var_lower[cand])
print(f'matched mouse: {len(matched)}/{len(genes)}')
print('matched:', matched)

out = Path(r'D:\wisp-sci\ScMice\newAnno\stage06_malignant_subcluster\outputs\enrichment\custom_gmt\GO2000772_Regulation_Cellular_Senescence.gmt')
out.write_text('GO2000772_Regulation_Cellular_Senescence\tGO:2000772\t' + '\t'.join(matched))
print(f'saved: {len(matched)} genes')
