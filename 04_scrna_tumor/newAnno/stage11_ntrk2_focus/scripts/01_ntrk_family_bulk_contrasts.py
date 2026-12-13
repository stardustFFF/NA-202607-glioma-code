#!/usr/bin/env python
"""
fig6 support: does the NTRK programme converge on the NTRK2 single gene?

Reads the three U251 bulk RNA-seq contrasts behind fig6b and tabulates every
NTRK-family member (receptors, ligands, co-receptor, sorting receptor, protease,
and FOXP2 itself) gene by gene:

  A  CIN vs. WT      WT251AZ_vs_WT251.diffGenes.xlsx        (U251Az vs U251)
  B  FOXP2 OE vs. NC U251_FOXP2_vs_U251_NC.diffGenes.xlsx   (U251-FOXP2 vs U251-NC)
  C  Relapse vs. WT  CR251_2_vs_WT251.diffGenes.xlsx        (R251Rmo vs U251)

It answers three questions with actual numbers instead of prose:

  1. Which NTRK receptor carries the signal in each contrast?
     -> receptor FDR status table (only NTRK2 passes FDR, in 2 of 3 contrasts)
  2. Is that a matter of effect size or of detectability?
     -> baseMean / expression percentile per receptor
  3. Is NTRK2 specifically the one FOXP2 can bind?
     -> membership of every family member across the 9 curated FOXP2 target sets

No cell-line "87" data is read or produced anywhere in this module.

Outputs -> newAnno/results/tables/ntrk2_focus_v1/
  ntrk_family_three_contrasts_v1.csv
  ntrk_family_receptor_fdr_status_v1.csv
  ntrk_family_head_to_head_v1.csv
  ntrk_family_foxp2_target_membership_v1.csv
  ntrk_family_meta_v1.json
"""

from __future__ import annotations

import hashlib
import json
import pathlib

import numpy as np
import pandas as pd

SMZY = pathlib.Path(r"D:\ALL Data\SMZY")
CELL = next(p for p in SMZY.iterdir()
            if p.is_dir() and p.name.startswith("20240410"))
FOXP2_TARGETS = pathlib.Path(
    r"D:\wisp-sci\ScMice\newAnno\results\tables\foxp2_targets\FOXP2_targets_mouse.gmt")
OUT = pathlib.Path(
    r"D:\wisp-sci\ScMice\newAnno\results\tables\ntrk2_focus_v1")

CONTRASTS = {
    "B_FOXP2OE_vs_NC": dict(
        label="U251 FOXP2-OE vs NC",
        group_vs="U251_FOXP2", group_ref="U251_NC",
        path=CELL / "20250213-F2OE/results/6.Differential/DiffGenes/"
                     "U251_FOXP2_vs_U251_NC.diffGenes.xlsx"),
    "A_CIN_vs_WT": dict(
        label="U251-Az (CIN) vs U251",
        group_vs="U251Az", group_ref="U251",
        path=CELL / "CIN induce/0429/6.Differential/DiffGenes/"
                     "WT251AZ_vs_WT251.diffGenes.xlsx"),
    "C_Relapse_vs_WT": dict(
        label="U251 relapse (R251Rmo) vs U251",
        group_vs="R251Rmo", group_ref="U251",
        path=CELL / "CIN induce/0429/6.Differential/DiffGenes/"
                     "CR251_2_vs_WT251.diffGenes.xlsx"),
}

# role of each gene in the neurotrophin/NTRK axis
FAMILY = {
    "NTRK2": "receptor (TrkB; high-affinity BDNF/NTF4)",
    "NTRK1": "receptor (TrkA; high-affinity NGF)",
    "NTRK3": "receptor (TrkC; high-affinity NTF3)",
    "BDNF": "ligand (NTRK2/NTRK1)",
    "NGF": "ligand (NTRK1)",
    "NTF3": "ligand (NTRK3)",
    "NTF4": "ligand (NTRK2)",
    "NGFR": "co-receptor (p75NTR)",
    "SORT1": "sortilin; NTRK2/NGF trafficking",
    "PCSK5": "proprotein convertase; proneurotrophin processing",
    "FOXP2": "upstream TF (fig6b centre gene)",
}
RECEPTORS = ["NTRK2", "NTRK1", "NTRK3"]
GENES = list(FAMILY)

FDR = 0.05
UP_LFC = 1.0
UP_P = 0.05


def sha16(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def read_contrast(path: pathlib.Path) -> pd.DataFrame:
    """Full differential table with an upper-case symbol column."""
    d = pd.read_excel(path, sheet_name=0)
    d["sym"] = d["gene_name"].astype(str).str.upper()
    return d


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)

    # ---- FOXP2 target-set membership (9 curated sets) --------------------
    sets: dict[str, set[str]] = {}
    for line in FOXP2_TARGETS.read_text(encoding="utf-8", errors="replace").splitlines():
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 3 or "FOXP2" not in parts[0].upper():
            continue
        sets[parts[0]] = {g.upper() for g in parts[2:] if g}
    if not sets:
        raise SystemExit("no FOXP2 target sets parsed from " + str(FOXP2_TARGETS))

    rows, head_to_head, meta_sets = [], [], []
    for key, spec in CONTRASTS.items():
        d = read_contrast(spec["path"])
        tested = d["padj"].notna()
        base = d.loc[tested, "baseMean"].astype(float)
        pct = {}
        for g in GENES:
            hit = d[d["sym"] == g]
            if not hit.empty and pd.notna(hit["baseMean"].iloc[0]):
                pct[g] = float((base < float(hit["baseMean"].iloc[0])).mean())
        n_tested = int(tested.sum())

        for g in GENES:
            hit = d[d["sym"] == g]
            if hit.empty:
                rows.append(dict(contrast=key, contrast_label=spec["label"], gene=g,
                                 family_role=FAMILY[g], present_in_contrast=False))
                continue
            r = hit.iloc[0]
            padj = r["padj"]
            rows.append(dict(
                contrast=key, contrast_label=spec["label"], gene=g,
                family_role=FAMILY[g], present_in_contrast=True,
                baseMean=round(float(r["baseMean"]), 3),
                log2FoldChange=round(float(r["log2FoldChange"]), 4),
                lfcSE=round(float(r["lfcSE"]), 4),
                stat=round(float(r["stat"]), 4),
                pvalue=float(r["pvalue"]) if pd.notna(r["pvalue"]) else np.nan,
                padj=float(padj) if pd.notna(padj) else np.nan,
                gene_biotype=r.get("gene_biotype"),
                in_up_set=bool(pd.notna(r["pvalue"]) and r["log2FoldChange"] > UP_LFC
                               and r["pvalue"] < UP_P),
                passes_fdr_q05=bool(pd.notna(padj) and padj < FDR),
                expression_percentile_among_tested=round(pct.get(g, np.nan), 4)
                if g in pct else np.nan,
                n_genes_tested=n_tested))

        # ---- receptor head-to-head -------------------------------------
        rec = {g: d[d["sym"] == g].iloc[0] for g in RECEPTORS if (d["sym"] == g).any()}
        for a, b in [("NTRK2", "NTRK1"), ("NTRK2", "NTRK3")]:
            if a not in rec or b not in rec:
                continue
            ra, rb = rec[a], rec[b]
            head_to_head.append(dict(
                contrast=key, contrast_label=spec["label"],
                receptor_a=a, receptor_b=b,
                log2FC_a=round(float(ra["log2FoldChange"]), 4),
                log2FC_b=round(float(rb["log2FoldChange"]), 4),
                log2FC_a_minus_b=round(float(ra["log2FoldChange"] - rb["log2FoldChange"]), 4),
                baseMean_a=round(float(ra["baseMean"]), 2),
                baseMean_b=round(float(rb["baseMean"]), 2),
                baseMean_ratio_a_over_b=round(float(ra["baseMean"] / rb["baseMean"]), 2)
                if rb["baseMean"] else np.nan,
                padj_a=float(ra["padj"]) if pd.notna(ra["padj"]) else np.nan,
                padj_b=float(rb["padj"]) if pd.notna(rb["padj"]) else np.nan,
                a_only_passes_fdr=bool(pd.notna(ra["padj"]) and ra["padj"] < FDR
                                       and not (pd.notna(rb["padj"]) and rb["padj"] < FDR)),
                note=("padj is NaN when DESeq2 independent filtering drops the gene "
                      "(too few counts to test); a NaN padj means the gene is not "
                      "reliably quantified, not that it is unchanged")))

    for s, genes in sets.items():
        for g in GENES:
            meta_sets.append(dict(set_name=s, n_genes=len(genes), gene=g,
                                  in_set=bool(g in genes)))

    # ---- tables -----------------------------------------------------------
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "ntrk_family_three_contrasts_v1.csv", index=False, encoding="utf-8-sig")

    rech = df[df.gene.isin(RECEPTORS)].copy()
    rech["fdr_verdict"] = np.where(
        rech.passes_fdr_q05, "passes FDR<0.05",
        np.where(rech.padj.isna(), "not testable (padj NaN: independent filtering)",
                 "fails FDR<0.05"))
    rech[["contrast", "contrast_label", "gene", "baseMean", "log2FoldChange",
          "pvalue", "padj", "passes_fdr_q05", "fdr_verdict",
          "expression_percentile_among_tested"]] \
        .sort_values(["contrast", "gene"]).to_csv(
            OUT / "ntrk_family_receptor_fdr_status_v1.csv", index=False,
            encoding="utf-8-sig")

    pd.DataFrame(head_to_head).to_csv(
        OUT / "ntrk_family_head_to_head_v1.csv", index=False, encoding="utf-8-sig")

    ms = pd.DataFrame(meta_sets)
    wide = (ms.pivot(index="gene", columns="set_name", values="in_set")
              .astype(int).reset_index())
    wide["n_sets_of_9"] = wide[list(sets)].sum(axis=1)
    wide["in_any_foxp2_set"] = wide["n_sets_of_9"] > 0
    wide.to_csv(OUT / "ntrk_family_foxp2_target_membership_v1.csv", index=False,
                encoding="utf-8-sig")

    meta = dict(
        module="stage11_ntrk2_focus",
        question="does the NTRK programme converge on the NTRK2 single gene?",
        contrasts={k: dict(label=v["label"], group_vs=v["group_vs"],
                           group_ref=v["group_ref"], file=str(v["path"]),
                           sha256_16=sha16(v["path"])) for k, v in CONTRASTS.items()},
        thresholds=dict(fdr=FDR, up_log2FC=UP_LFC, up_pvalue=UP_P),
        foxp2_target_gmt=str(FOXP2_TARGETS), foxp2_target_gmt_sha256_16=sha16(FOXP2_TARGETS),
        n_foxp2_sets=len(sets), foxp2_set_names=list(sets),
        cell_line_87_used=False,
    )
    (OUT / "ntrk_family_meta_v1.json").write_text(
        json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")

    # ---- console verdict --------------------------------------------------
    print("=" * 78)
    print("RECEPTOR FDR STATUS  (up = log2FC>%.1f & p<%.2f; FDR<%.2f)" % (UP_LFC, UP_P, FDR))
    print("=" * 78)
    for key, spec in CONTRASTS.items():
        sub = rech[rech.contrast == key].set_index("gene").reindex(RECEPTORS)
        print(f"\n{key}  ({spec['label']})")
        for g, r in sub.iterrows():
            if pd.isna(r.get("baseMean")):
                print(f"   {g}: absent")
                continue
            pj = "NaN" if pd.isna(r.padj) else f"{r.padj:.3g}"
            print(f"   {g}: baseMean={r.baseMean:8.2f}  log2FC={r.log2FoldChange:+7.3f}"
                  f"  p={r.pvalue:.3g}  padj={pj:>9}  -> {r.fdr_verdict}")
    print("\n" + "=" * 78)
    print("FOXP2 TARGET-SET MEMBERSHIP (of %d curated sets)" % len(sets))
    print("=" * 78)
    print(wide[["gene", "n_sets_of_9", "in_any_foxp2_set"]].to_string(index=False))
    print("\nhead-to-head (NTRK2 vs the other two receptors):")
    print(pd.DataFrame(head_to_head)[
        ["contrast", "receptor_a", "receptor_b", "log2FC_a", "log2FC_b",
         "baseMean_ratio_a_over_b", "padj_a", "padj_b", "a_only_passes_fdr"]]
        .to_string(index=False))
    print("\nDONE ->", OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
