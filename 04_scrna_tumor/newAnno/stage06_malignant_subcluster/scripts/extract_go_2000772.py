"""extract_go_2000772.py — get GO:2000772 Regulation of cellular senescence (mouse)"""
import gseapy as gp
import re
from pathlib import Path
import scanpy as sc

# fetch from Enrichr
gs = gp.get_library(name='GO_Biological_Process_2023', organism='Mouse')
hits = {k: v for k, v in gs.items() if 'GO:2000772' in k}
print('GO:2000772 hits:', len(hits))
for k, v in hits.items():
    print(f'  {k}: {len(v)} genes')

# use the hit
genes = list(hits.values())[0] if hits else []
print('\nmouse genes (from Enrichr Mouse):', genes)

# verify against h5ad var_names
malig = sc.read_h5ad(r'D:\wisp-sci\ScMice\newAnno\stage01_qc_integration\outputs\rds\malignant_subset_v3.h5ad')
var_names = set(malig.var_names)
matched = [g for g in genes if g in var_names]
print(f'\nmatched in h5ad: {len(matched)}/{len(genes)}')
print('matched:', matched)

# save as gmt
out = Path(r'D:\wisp-sci\ScMice\newAnno\stage06_malignant_subcluster\outputs\enrichment\custom_gmt\GO2000772_Regulation_Cellular_Senescence.gmt')
out.write_text('GO2000772_Regulation_Cellular_Senescence\tGO:2000772\t' + '\t'.join(matched))
print(f'\nsaved: {out.name} ({len(matched)} genes)')
