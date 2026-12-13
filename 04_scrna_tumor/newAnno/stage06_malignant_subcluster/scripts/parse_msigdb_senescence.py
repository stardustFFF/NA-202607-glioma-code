"""parse_msigdb_senescence.py — parse MSigDB senescence v2024.1 to gmt files"""
import csv
from pathlib import Path

SRC = (Path(__file__).resolve().parents[2] / "shared" / "references"
       / "senescence genesets.v2024.1.Hs.tsv")  # 项目内共享副本，原 R:\scRNA_mice\resource\geneset\
OUT = Path(r'D:\wisp-sci\ScMice\newAnno\stage06_malignant_subcluster\outputs\enrichment\custom_gmt')
OUT.mkdir(parents=True, exist_ok=True)

# parse: each gene set = block of rows sharing the same first token value pattern
# format: rows[0] = STANDARD_NAME + value1, rows[1] = SYSTEMATIC_NAME + value2...
# Actually header is [STANDARD_NAME, <first set name>], then each row = [field, value] pair
with open(SRC, encoding='utf-8') as f:
    reader = csv.reader(f, delimiter='\t')
    rows = list(reader)

# header: rows[0] = ['STANDARD_NAME', <first set name>, ...?] — let's inspect structure
print('row0:', rows[0])
print('row1:', rows[1][:5])
print('row2:', rows[2][:5])

# The file likely: col0 = field name, col1 = value, with set name repeated? 
# From inspection: row0 = [STANDARD_NAME, REACTOME_CELLULAR_SENESCENCE]
# row1 = [SYSTEMATIC_NAME, M27188] ... this is a "long" format where each set has 20 rows
# but no set-name column — meaning the file contains ONLY ONE set? or the set name is in row0 col1
# Check unique values of col1 for STANDARD_NAME rows
std_names = [r[1] for r in rows if r and r[0] == 'STANDARD_NAME']
print('STANDARD_NAME values:', std_names[:10], '... total', len(std_names))
