"""parse_msigdb_senescence_full.py — build gmt files from MSigDB senescence v2024.1"""
import csv
from pathlib import Path

SRC = (Path(__file__).resolve().parents[2] / "shared" / "references"
       / "senescence genesets.v2024.1.Hs.tsv")  # 项目内共享副本，原 R:\scRNA_mice\resource\geneset\
OUT = Path(r'D:\wisp-sci\ScMice\newAnno\stage06_malignant_subcluster\outputs\enrichment\custom_gmt')
OUT.mkdir(parents=True, exist_ok=True)

with open(SRC, encoding='utf-8') as f:
    rows = list(csv.reader(f, delimiter='\t'))

# parse blocks: each set starts with STANDARD_NAME row, fields until next STANDARD_NAME
# collect (name, symbols) pairs
sets = {}
cur_name = None
cur_symbols = None
for r in rows:
    if not r:
        continue
    field, val = r[0], r[1] if len(r) > 1 else ''
    if field == 'STANDARD_NAME':
        cur_name = val
        cur_symbols = []
        sets[cur_name] = cur_symbols
    elif field == 'GENE_SYMBOLS' and cur_name is not None:
        cur_symbols.extend([g for g in val.split(',') if g])

print('parsed sets:')
for name, genes in sets.items():
    print(f'  {name}: {len(genes)} genes')

# write per-set gmt (Hs genes, uppercase)
for name, genes in sets.items():
    out_path = OUT / f'MSigDB2024_{name}.gmt'
    out_path.write_text(f'{name}\t{name}\t' + '\t'.join(genes))
    print(f'  wrote {out_path.name}')

# summary file
with open(OUT / 'MSigDB2024_senescence_README.txt', 'w', encoding='utf-8') as f:
    f.write('MSigDB v2024.1 senescence gene sets (human, NCBI symbols)\n')
    f.write('Source: newAnno/shared/references/senescence genesets.v2024.1.Hs.tsv'
            ' (project-local mirror of R:\\scRNA_mice\\resource\\geneset\\senescence genesets.v2024.1.Hs.tsv)\n')
    f.write('Note: human gene symbols — need mouse orthologue conversion before use in mouse data\n\n')
    for name, genes in sets.items():
        f.write(f'{name}\t{len(genes)} genes\n')
print('DONE')
