"""
build_senescence_gmt_v3.py
===========================
补齐 newAnno (V3) custom_gmt 中缺失的衰老基因集:
  - SASP         (24 基因定义, 去除小鼠不存在的 Il8/Cxcl8 -> 22 基因)
  - SenClassic   (8 经典衰老检查点基因)
  - SenCombined  (86 基因, 自旧管线 wisp_analysis GSEA_Senescence_Custom 工件原样迁移)

已存在且不动: SenMayo.gmt (81), CellAge_up/Dn.gmt, CellSignatures_Up/Dn.gmt
输出: newAnno/stage06_malignant_subcluster/outputs/enrichment/custom_gmt/{SASP,SenClassic,SenCombined}.gmt
"""
from pathlib import Path

GMT_DIR = Path(r"D:\wisp-sci\ScMice\newAnno\stage06_malignant_subcluster\outputs\enrichment\custom_gmt")

# ── 与 01_rebuild_subset_v3.py Step5 完全一致的基因列表 ──
# SASP (sasp_mouse); Il8/Cxcl8 为人类基因, 小鼠无同名直系 -> 移除
SASP_MOUSE = [
    'Il6', 'Il8', 'Il1a', 'Il1b', 'Ccl2', 'Ccl5', 'Ccl20', 'Cxcl1',
    'Cxcl2', 'Cxcl8', 'Cxcl10', 'Mmp1a', 'Mmp3', 'Mmp9', 'Mmp10', 'Serpine1',
    'Timp1', 'Vegfa', 'Csf1', 'Csf2', 'Tgfb1', 'Igfbp3', 'Igfbp5', 'Igfbp7'
]
SASP = [g.upper() for g in SASP_MOUSE if g not in ('Il8', 'Cxcl8')]

# Senescence Classic (sen_classic_mouse)
SEN_CLASSIC = [g.upper() for g in
               ['Cdkn1a', 'Cdkn2a', 'Cdkn2b', 'Trp53', 'Rb1', 'Lmnb1', 'H2afx', 'Glb1']]

# SenCombined: 原样取自旧管线工件
#   wisp_analysis/stage06_.../GSEA_Senescence_Custom/C7_Senescence_Combined_tmp/gene_sets.gmt
SEN_COMBINED = """Ccl3 Cdkn2a Timp2 Timp1 Serpine1 Il17a Il1b Areg Il2 Csf2 Igf1 Ccl8 Lamc1 Bmp2 Il6 Vegfc Lmnb1 Tgfa Csf1 Egf Igfbp5 Igfbp4 Ccl5 Pdgfb Icam5 Spp1 Mmp13 Mmp14 Plau Tnf Il1a Il7 Tnfrsf11b Mmp9 Rb1 Glb1 Igfbp7 Angptl4 Ccl1 Gdf15 Igfbp2 Nfkb1 Ccl24 Lama3 Hgf Fgf7 Acta2 Il10 Cxcl1 Lamb1 Cxcl10 Axl Icam1 Mmp2 Edn1 Cebpb Col3a1 Map2k1 Cxcl14 Fn1 Plat Pdgfa Cdkn2b Tgfb1 Ccl2 Ccl7 Cxcl2 Ifng Igfbp6 Il15 Igfbp3 H2afx Col1a1 Il18 Cxcl9 Lama1 Ang Ccl4 Cdkn1a Fgf2 Vegfa Mmp12 Cxcl12 Tnfrsf10b Trp53 Fas""".split()


def write_gmt(name, source, genes):
    path = GMT_DIR / f"{name}.gmt"
    uniq = list(dict.fromkeys(genes))
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join([name, source] + uniq))
    print(f"  {name}.gmt: {len(uniq)} genes -> {path.name}")


if __name__ == "__main__":
    GMT_DIR.mkdir(parents=True, exist_ok=True)
    write_gmt("SASP", "SASP_gene_set", SASP)
    write_gmt("SenClassic", "Senescence_Classic", SEN_CLASSIC)
    write_gmt("SenCombined", "Senescence_Combined_legacy", SEN_COMBINED)

    # 校验既有 SenMayo
    sm = (GMT_DIR / "SenMayo.gmt").read_text(encoding="utf-8").strip().split("\t")
    print(f"  [exists] SenMayo.gmt: {len(sm) - 2} genes")
    print("DONE")
