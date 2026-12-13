"""convert_msigdb_senescence_mouse.py — convert MSigDB senescence gmt to mouse symbols"""
import re
from pathlib import Path
import scanpy as sc

GMT_DIR = Path(r'D:\wisp-sci\ScMice\newAnno\stage06_malignant_subcluster\outputs\enrichment\custom_gmt')
H5AD = Path(r'D:\wisp-sci\ScMice\newAnno\stage01_qc_integration\outputs\rds\malignant_subset_v3.h5ad')

malig = sc.read_h5ad(H5AD)
var_names = set(malig.var_names)
var_lower = {g.lower(): g for g in var_names}

def convert_gmt(path, out_path):
    lines = path.read_text().splitlines()
    new_lines = []
    for ln in lines:
        parts = ln.split('\t')
        name, desc = parts[0], parts[1]
        genes = []
        for g in parts[2:]:
            g = g.strip()
            if not g:
                continue
            if g in var_names:
                genes.append(g)
            elif g.lower() in var_lower:
                genes.append(var_lower[g.lower()])
            else:
                cand = re.sub(r'[^A-Za-z0-9]', '', g).lower()
                if cand in var_lower:
                    genes.append(var_lower[cand])
        if len(genes) >= 3:
            new_lines.append('\t'.join([name, desc] + genes))
    out_path.write_text('\n'.join(new_lines))
    n_in = len(lines)
    n_kept = len(new_lines)
    n_genes = sum(len(l.split('\t')) - 2 for l in new_lines)
    print(f'{path.name}: {n_kept}/{n_in} sets, {n_genes} genes matched')

for gmt in sorted(GMT_DIR.glob('MSigDB2024_*.gmt')):
    if 'README' in gmt.name:
        continue
    out = GMT_DIR / gmt.name.replace('MSigDB2024_', 'mouse_MSigDB2024_')
    convert_gmt(gmt, out)
print('DONE')
