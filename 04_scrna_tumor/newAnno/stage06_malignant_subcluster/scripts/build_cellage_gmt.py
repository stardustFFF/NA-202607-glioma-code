"""build_cellage_gmt.py — 从 cellSignatures 和 cellAge 提取衰老基因集, 创建 gmt"""
import pandas as pd
import os

DST = r"D:\wisp-sci\ScMice\newAnno\stage06_malignant_subcluster\outputs\enrichment\custom_gmt"
os.makedirs(DST, exist_ok=True)

# ── cellSignatures: 过表达的衰老基因 ──
sigs = pd.read_csv(os.path.join(DST, "cellSignatures", "signatures1.csv"), sep=";")
print(f"cellSignatures: {len(sigs)} genes, cols={list(sigs.columns)}")
# 过表达 (overexpressed in senescence) → senescence UP signature
up = sigs[sigs["ovevrexp"] > 0]["gene_symbol"].dropna().str.upper().tolist()
# 欠表达 (underexpressed) → senescence DOWN signature  
dn = sigs[sigs["underexp"] > 0]["gene_symbol"].dropna().str.upper().tolist()
print(f"  CellSignatures_Up: {len(up)} genes")
print(f"  CellSignatures_Dn: {len(dn)} genes")
# 创建 gmt
with open(os.path.join(DST, "CellSignatures_Up.gmt"), "w") as f:
    f.write("CellSignatures_Up\tCellSignatures_Up\t" + "\t".join(up))
with open(os.path.join(DST, "CellSignatures_Dn.gmt"), "w") as f:
    f.write("CellSignatures_Dn\tCellSignatures_Dn\t" + "\t".join(dn))

# ── cellAge: senescence_effect = Induces → CellAge_Up ──
ca = pd.read_csv(os.path.join(DST, "cellAge", "cellAge1.csv"), sep=";")
print(f"\ncellAge: {len(ca)} entries, cols={list(ca.columns)}")
print(f"  senescence_effect 分布: {ca['senescence_effect'].value_counts().to_dict()}")
# CellAge UP = genes where overexpression INDUCES senescence
ca_up = ca[ca["senescence_effect"].str.strip() == "Induces"]["gene_name"].dropna().str.upper().tolist()
ca_dn = ca[ca["senescence_effect"].str.strip() == "Inhibits"]["gene_name"].dropna().str.upper().tolist()
print(f"  CellAge_Up (Induces): {len(ca_up)} genes")
print(f"  CellAge_Dn (Inhibits): {len(ca_dn)} genes")
with open(os.path.join(DST, "CellAge_Up.gmt"), "w") as f:
    f.write("CellAge_Up\tCellAge_senescence_Up\t" + "\t".join(ca_up))
with open(os.path.join(DST, "CellAge_Dn.gmt"), "w") as f:
    f.write("CellAge_Dn\tCellAge_senescence_Dn\t" + "\t".join(ca_dn))

# ── SenMayo 已有 (81 基因) ──
print(f"\nSenMayo.gmt: 已有 ({os.path.getsize(os.path.join(DST, 'SenMayo.gmt'))} bytes)")

# ── 汇总 ──
print(f"\n=== 自定义基因集总览 ===")
for f in sorted(os.listdir(DST)):
    if f.endswith(".gmt"):
        with open(os.path.join(DST, f)) as fh:
            line = fh.readline().strip().split("\t")
            print(f"  {f}: {line[0]} ({len(line)-2} genes)")
