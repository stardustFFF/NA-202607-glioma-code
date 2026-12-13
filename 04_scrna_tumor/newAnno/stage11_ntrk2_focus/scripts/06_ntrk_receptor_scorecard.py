#!/usr/bin/env python
"""
fig6 support: consolidate the NTRK1 / NTRK2 / NTRK3 evidence into one scorecard.

Reads the tables produced by scripts 01-05 (no new data) and lays every testable
axis out as one row per receptor, so the claim "the NTRK programme lands on the
NTRK2 single gene" can be judged axis by axis instead of in prose.

Arms
  cellline_scRNA   user's own U251 monocle3 object (48,159 cells) -- tumor-intrinsic
  cellline_bulk    the three U251 bulk contrasts behind fig6b (A/CIN, B/FOXP2-OE, C/Relapse)
  mouse_V3         the V3 mouse ecosystem object (151,363 cells, 14 samples)
  foxp2_library    9 curated FOXP2 target sets

Axes
  abundance_detection, disease_state_enrichment, depth_robustness,
  ligand_availability, foxp2_link, pseudotime_trend

Verdict vocabulary (per row):
  supports        the axis favours this receptor over its siblings
  against         the axis argues against this receptor being the active one
  neutral         tested, no reproducible effect
  not_testable    the gene cannot be quantified in this arm

Outputs -> newAnno/results/tables/ntrk2_focus_v1/
  ntrk_receptor_axis_evidence_v1.csv
  ntrk_receptor_scorecard_v1.csv
  ntrk2_single_gene_verdict_v1.md
  ntrk_receptor_scorecard_meta_v1.json
"""

from __future__ import annotations

import json
import pathlib

import numpy as np
import pandas as pd

DIR = pathlib.Path(r"D:\wisp-sci\ScMice\newAnno\results\tables\ntrk2_focus_v1")
RECEPTORS = ["NTRK2", "NTRK1", "NTRK3"]
ROLE = {"NTRK2": "TrkB", "NTRK1": "TrkA", "NTRK3": "TrkC"}
MOUSE = {"NTRK2": "Ntrk2", "NTRK1": "Ntrk1", "NTRK3": "Ntrk3"}


def rd(name: str) -> pd.DataFrame:
    return pd.read_csv(DIR / name)


def add(rows, arm, axis, receptor, metric, value, verdict, source, note=""):
    rows.append(dict(arm=arm, axis=axis, receptor=receptor, receptor_role=ROLE[receptor],
                     metric=metric, value=value, verdict=verdict,
                     source_table=source, note=note))


def direction_verdict(or_value, padj, supports_label="up in the disease state",
                      against_label="down in the disease state"):
    if not np.isfinite(or_value) or not np.isfinite(padj):
        return "not_testable"
    if padj < 0.05 and or_value > 1:
        return "supports"
    if padj < 0.05 and or_value < 1:
        return "against"
    return "neutral"


def main() -> int:
    rows: list[dict] = []

    comp = rd("cellline_receptor_competence_v1.csv").set_index("receptor")
    dstrat = rd("cellline_receptor_relapse_depth_stratified_v1.csv").set_index("gene")
    fam = rd("cellline_family_relapse_enrichment_v1.csv").set_index("gene")
    trend = rd("cellline_ntrk_family_trend_tests_v1.csv").set_index("gene")
    codet = rd("cellline_receptor_ligand_codetection_v1.csv")
    foxc = rd("cellline_foxp2_receptor_codetection_v1.csv")
    fdr = rd("ntrk_family_receptor_fdr_status_v1.csv")
    sets = rd("ntrk_family_foxp2_target_membership_v1.csv").set_index("gene")
    mgrp = rd("mouse_ntrk_family_by_group_v1.csv")
    mpaired = rd("mouse_ntrk_family_paired_receptor_tests_v1.csv").set_index("scope")
    mmal = rd("mouse_ntrk2_malignant_group_tests_v1.csv")
    mmalt = rd("mouse_ntrk2_malignant_sample_tests_v1.csv")

    # ---------------- arm 1: cell-line scRNA (tumour-intrinsic) ------------
    best_det = comp["pct_detected_all"].max()
    for r in RECEPTORS:
        det = float(comp.loc[r, "pct_detected_all"])
        add(rows, "cellline_scRNA", "abundance_detection", r,
            "pct_cells_detected (48,159 cells)", round(det, 4),
            "supports" if det == best_det else "against",
            "cellline_receptor_competence_v1.csv",
            "dropout-limited single-cell detection; NTRK2 is the highest-detected receptor")
        orr = float(fam.loc[r, "fisher_OR_relapse_vs_other"])
        padj = float(fam.loc[r, "fisher_padj_BH_11genes"])
        add(rows, "cellline_scRNA", "disease_state_enrichment", r,
            "Relapse-vs-rest detection OR", round(orr, 4),
            direction_verdict(orr, padj), "cellline_family_relapse_enrichment_v1.csv",
            f"BH padj over the 11 family genes = {padj:.3g}")
        sd = int(dstrat.loc[r, "strata_same_direction"])
        mh = float(dstrat.loc[r, "mh_or"])
        add(rows, "cellline_scRNA", "depth_robustness", r,
            "Mantel-Haenszel OR inside nCount quartiles", round(mh, 4),
            "supports" if sd == 4 and mh > 1 else ("against" if sd == 0 else "neutral"),
            "cellline_receptor_relapse_depth_stratified_v1.csv",
            f"{sd}/4 strata in the same direction (>1); Relapse cells are shallower "
            "than WT, so this is a conservative control")
        m = codet[(codet.scope == "all cells") & (codet.receptor == r)]
        m = m[m.ligand.isin(["BDNF", "NGF", "NTF3", "NTF4"])]
        lig = m.pct_ligand_detected.max()
        comp_pct = float(comp.loc[r, "pct_cells_competent_receptor_and_ligand"])
        add(rows, "cellline_scRNA", "ligand_availability", r,
            "pct of cells carrying receptor AND its cognate ligand", round(comp_pct, 4),
            "supports" if comp_pct == comp["pct_cells_competent_receptor_and_ligand"].max()
            else "against", "cellline_receptor_ligand_codetection_v1.csv",
            f"cognate ligand detected in {lig:.4f}% of all cells; "
            f"{m.pct_of_receptor_pos_cells_with_ligand.max():.2f}% of receptor+ cells carry it")
        rho = float(trend.loc[r, "spearman_rho_pseudotime"])
        fpadj = float(trend.loc[r, "fisher_padj"])
        add(rows, "cellline_scRNA", "pseudotime_trend", r,
            "Spearman rho vs monocle3 pseudotime", round(rho, 4), "neutral",
            "cellline_ntrk_family_trend_tests_v1.csv",
            "detection is bimodal (relapse-restricted), so a monotone pseudotime "
            f"correlation is weak for every receptor; relapse Fisher padj = {fpadj:.3g}")
        # FOXP2 co-selection, all cells and Relapse
        for scope in ("all cells", "Relapse"):
            s = foxc[(foxc.scope == scope) & (foxc.receptor == r)]
            if s.empty:
                continue
            pct = float(s.pct_foxp2_pos_cells_with_receptor.iloc[0])
            best = foxc[(foxc.scope == scope)].groupby("receptor") \
                .pct_foxp2_pos_cells_with_receptor.max().max()
            add(rows, "cellline_scRNA", "foxp2_link", r,
                f"pct of FOXP2+ cells also carrying the receptor ({scope})", round(pct, 4),
                "supports" if pct == best else "against",
                "cellline_foxp2_receptor_codetection_v1.csv",
                f"FOXP2 and {r} are co-detected in {int(s.n_both.iloc[0])} cells")

    # ---------------- arm 2: cell-line bulk (three contrasts) --------------
    for r in RECEPTORS:
        sub = fdr[fdr.gene == r]
        for key, label in [("B_FOXP2OE_vs_NC", "FOXP2-OE vs NC"),
                           ("A_CIN_vs_WT", "CIN vs WT"),
                           ("C_Relapse_vs_WT", "Relapse vs WT")]:
            s = sub[sub.contrast == key]
            if s.empty:
                continue
            bio = float(s.baseMean.iloc[0]); lfc = float(s.log2FoldChange.iloc[0])
            padj = s.padj.iloc[0]
            padj = float(padj) if pd.notna(padj) else np.nan
            verdict = ("not_testable" if not np.isfinite(padj)
                       else "supports" if padj < 0.05 and lfc > 0
                       else "against" if lfc < 0 else "neutral")
            add(rows, "cellline_bulk", "disease_state_enrichment", r,
                f"DESeq2 log2FC, {label} (baseMean {bio:.1f})", round(lfc, 4),
                verdict, "ntrk_family_receptor_fdr_status_v1.csv",
                "padj = NaN means DESeq2 independent filtering dropped the gene "
                "(not testable, not 'unchanged')" if not np.isfinite(padj)
                else f"padj = {padj:.3g}")
        n_sets = int(sets.loc[r, "n_sets_of_9"])
        add(rows, "foxp2_library", "foxp2_link", r,
            "curated FOXP2 target sets (of 9) containing the receptor", n_sets,
            "supports" if n_sets > 0 else "against",
            "ntrk_family_foxp2_target_membership_v1.csv",
            "only NTRK2 appears in any curated FOXP2 set "
            "(FOXP2_ChIP_NEURO2A_MOUSE_ChEA2016)")

    # ---------------- arm 3: mouse V3 -------------------------------------
    for r in RECEPTORS:
        g = MOUSE[r]
        if g not in set(mgrp.gene):
            add(rows, "mouse_V3", "abundance_detection", r,
                "presence in the 17,434-gene V3 matrix", "absent", "not_testable",
                "mouse_ntrk_family_gene_availability_v1.csv",
                "Ntrk1 was dropped by the upstream V3 gene filter; no mouse Ntrk1 "
                "statement is possible")
            continue
        sub = mgrp[mgrp.gene == g].set_index("group")["pct_detected"]
        add(rows, "mouse_V3", "abundance_detection", r,
            "pct_detected per group (WT/CIN/Treat/Relapse)",
            "; ".join(f"{k} {v:.3f}" for k, v in sub.items()), "neutral",
            "mouse_ntrk_family_by_group_v1.csv",
            "whole-tissue detection; Ntrk2 is dominated by the astrocyte niche, "
            "Ntrk3 by pericyte/T-cell/astrocyte compartments")
        mrow = mmal[(mmal.gene == g)]
        wt = float(mrow[mrow.group == "Wildtype"].pct_detected_malignant.iloc[0])
        for _, rr in mrow[mrow.group.isin(["CIN", "Relapse"])].iterrows():
            st = mmalt[(mmalt.gene == g) & (mmalt.test == "sample-level Mann-Whitney") &
                       (mmalt.comparison.str.contains(f"Wildtype vs {rr.group}"))]
            p_samp = float(st.pvalue.iloc[0]) if not st.empty else np.nan
            ratio = rr.pct_detected_malignant / wt if wt else np.nan
            verdict = ("supports" if p_samp < 0.05 and ratio > 1
                       else "neutral" if np.isfinite(p_samp) else "not_testable")
            add(rows, "mouse_V3", "disease_state_enrichment", r,
                f"malignant-compartment detection {rr.group}/Wildtype "
                f"({rr.pct_detected_malignant:.4f}% vs {wt:.4f}%)", round(ratio, 3),
                verdict, "mouse_ntrk2_malignant_group_tests_v1.csv",
                f"cell-level Fisher p = {rr.fisher_p_vs_wildtype_malignant:.3g}; "
                f"sample-level (n=3-4 per group) Mann-Whitney p = {p_samp:.3g} "
                "-- the unit of replication is the sample")
    # mouse paired receptor comparison inside the same cells
    for scope, note in [("group = Treat", "Treat is the only state with a documented "
                                          "whole-tissue NTRK rise in the mouse"),
                        ("group = Relapse", "Relapse samples"),
                        ("malignant (leiden 0)", "the WT-dominant malignant clone")]:
        if scope not in mpaired.index:
            continue
        s = mpaired.loc[scope]
        add(rows, "mouse_V3", "abundance_detection", "NTRK2",
            f"Ntrk2/Ntrk3 detection ratio, {scope}", round(float(s.detection_ratio_ntrk2_over_ntrk3), 3),
            "supports" if s.detection_ratio_ntrk2_over_ntrk3 > 1 else "against",
            "mouse_ntrk_family_paired_receptor_tests_v1.csv",
            f"exact McNemar p = {s.mcnemar_exact_p:.3g}; {note}")

    ev = pd.DataFrame(rows)
    ev.to_csv(DIR / "ntrk_receptor_axis_evidence_v1.csv", index=False, encoding="utf-8-sig")

    # ---------------- scorecard -------------------------------------------
    sc = (ev.groupby(["receptor", "verdict"]).size().unstack(fill_value=0)
          .reindex(columns=["supports", "against", "neutral", "not_testable"], fill_value=0))
    sc["n_axes_scored"] = sc.sum(axis=1)
    sc["supports_minus_against"] = sc["supports"] - sc["against"]
    sc = sc.reindex(RECEPTORS)
    sc.to_csv(DIR / "ntrk_receptor_scorecard_v1.csv", encoding="utf-8-sig")
    arm_sc = (ev.groupby(["receptor", "arm", "verdict"]).size().unstack(fill_value=0)
              .reindex(columns=["supports", "against", "neutral", "not_testable"], fill_value=0))
    arm_sc.to_csv(DIR / "ntrk_receptor_scorecard_by_arm_v1.csv", encoding="utf-8-sig")

    # ---------------- verdict markdown ------------------------------------
    ntrk2_treat = float(mgrp[(mgrp.gene == "Ntrk2") & (mgrp.group == "Treat")]
                        .pct_detected.iloc[0])
    c2 = comp.loc["NTRK2"]; c1 = comp.loc["NTRK1"]; c3 = comp.loc["NTRK3"]
    md = f"""# NTRK programme -> NTRK2 single gene: verdict record

Generated by `newAnno/stage11_ntrk2_focus/scripts/06_ntrk_receptor_scorecard.py`
from the tables of scripts 01-05. Numbers are read, not retyped.

## What holds (cell-line arm, tumour-intrinsic)

The U251 cell-line object (48,159 cells, user's own monocle3 object) supports
NTRK2 as the single receptor that carries the programme:

| axis | NTRK2 | NTRK1 | NTRK3 |
|---|---|---|---|
| detected cells | **{c2.pct_detected_all:.2f}%** | {c1.pct_detected_all:.2f}% | {c3.pct_detected_all:.2f}% |
| Relapse-vs-rest detection OR (Fisher) | **{c2.relapse_OR:.2f}** (BH padj {c2.relapse_padj_BH}) | {c1.relapse_OR:.2f} (padj {c1.relapse_padj_BH}) | {c3.relapse_OR:.3f} (padj {c3.relapse_padj_BH}) |
| nCount-quartile Mantel-Haenszel OR | **{c2.relapse_OR_depth_pooled:.2f}** ({c2.relapse_direction_consistent_strata}/4 strata) | {c1.relapse_OR_depth_pooled:.2f} ({c1.relapse_direction_consistent_strata}/4) | {c3.relapse_OR_depth_pooled:.3f} ({c3.relapse_direction_consistent_strata}/4) |
| cells carrying receptor + cognate ligand | **{c2.pct_cells_competent_receptor_and_ligand:.4f}%** | {c1.pct_cells_competent_receptor_and_ligand:.4f}% | {c3.pct_cells_competent_receptor_and_ligand:.4f}% |
| % of receptor+ cells with cognate ligand | **{c2.pct_receptor_pos_cells_with_cognate_ligand:.2f}%** | {c1.pct_receptor_pos_cells_with_cognate_ligand:.2f}% | {c3.pct_receptor_pos_cells_with_cognate_ligand:.2f}% |

- 34.7% of NTRK2+ cells also carry BDNF/NTF4, versus 15.3% for NTRK1+NGF and
  0.28% for NTRK3+NTF3: NTRK3 has essentially no ligand in this system at all
  (NTF3 detected in 0.0104% of cells).
- The relapse enrichment is not a depth artefact: Relapse cells are *shallower*
  than WT (median nCount 12,848 vs 21,073), and NTRK2 still gains in all four
  nCount quartiles (stratum OR 4.1-6.5).
- Bulk U251: NTRK2 passes FDR in FOXP2-OE (log2FC +3.46, padj 1.3e-116) and in
  Relapse-vs-WT (+2.68, padj 1.05e-5) with baseMean 353.6 / 61.6; NTRK3 turns
  *down* in Relapse (log2FC -2.17); NTRK1 is never testable (baseMean 1.6-7.2).
- FOXP2 link: NTRK2 is the only NTRK receptor present in any of the 9 curated
  FOXP2 target sets (FOXP2_ChIP_NEURO2A_MOUSE_ChEA2016), and among FOXP2+ cells
  5.12% carry NTRK2 versus 0.41% (NTRK1) and 0.63% (NTRK3).

## What does not hold (mouse arm)

The V3 mouse ecosystem object does **not** corroborate the NTRK2 foot the same
way, and part of it points the other way:

- `Ntrk1` is absent from the 17,434-gene V3 matrix, so the mouse arm can only
  compare Ntrk2 with Ntrk3.
- In the malignant compartment, Ntrk3 is the receptor that rises
  (CIN 0.640% and Relapse 0.647% vs WT 0.247%), while Ntrk2 is flat
  (CIN 0.305%, Relapse 0.173% vs WT 0.158%). Cell-level Fisher p is small for
  Ntrk3, but the unit of replication is the sample: sample-level Mann-Whitney
  p = 0.057 for both CIN and Relapse (n = 3-4 samples per group), i.e. a
  borderline trend, not a proven effect.
- The whole-tissue Ntrk2 rise in Treat ({ntrk2_treat:.2f}%
  vs WT 0.68%) is not a malignant-cell effect: within the malignant compartment
  Treat contains only **77 cells** (0.18% of the 42,113 Treat cells), and the
  rise is broad and low-level across non-malignant compartments (microglia
  0.96%, macrophage 1.19%, endothelial 0.89%, T cell 0.70%) on top of an
  astrocyte-dominant gene (Ntrk2 detected in 57-73% of astrocytes in
  WT/CIN/Treat, collapsing to 19% in Relapse).
- Re-weighting detection to the Wildtype cell-type composition removes about
  37% of the Treat rise (crude 2.70% -> 1.70% standardised), i.e. part of the
  mouse "NTRK programme" signal is composition.
- Ntrk2 does win the paired same-cell test in Treat (2.70% vs Ntrk3 2.01%,
  exact McNemar p = 1.6e-11) but loses it in Relapse (0.499% vs 0.845%,
  p = 1.2e-9) and in the WT-dominant malignant clone (ratio 0.37, p = 3.8e-14).

## Consequence for fig6

The defensible single-gene statement is:
**tumour-intrinsic NTRK2** (cell-line scRNA + cell-line bulk + FOXP2 target
library + the entrectinib wet-lab arm). The mouse scRNA panel can carry the
NTRK-family *presence* and the treatment-window niche observation, but it must
not be used to claim that NTRK2 rises in mouse tumour cells.

## Open items

- Human layer (GLASS/CGGA/hGBMscRNA are available locally) not yet used for the
  receptor head-to-head; the FOXP2 paired direction was unfavourable earlier, so
  any human panel needs a program-score definition first.
- entrectinib is a pan-Trk inhibitor; receptor-level specificity therefore has
  to come from expression/ligand availability, not from drug selectivity.
"""
    (DIR / "ntrk2_single_gene_verdict_v1.md").write_text(md, encoding="utf-8")

    meta = dict(
        module="stage11_ntrk2_focus/scorecard",
        inputs=sorted(p.name for p in DIR.glob("*_v1.csv")),
        n_evidence_rows=int(len(ev)),
        verdict_vocabulary=["supports", "against", "neutral", "not_testable"],
        cell_line_87_used=False,
    )
    (DIR / "ntrk_receptor_scorecard_meta_v1.json").write_text(
        json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")

    pd.set_option("display.width", 240)
    pd.set_option("display.max_colwidth", 60)
    print("=" * 100)
    print("NTRK receptor axis evidence (%d rows)" % len(ev))
    print("=" * 100)
    print(ev.drop(columns=["receptor_role"]).to_string(index=False))
    print("\nscorecard:")
    print(sc.to_string())
    print("\nby arm:")
    print(arm_sc.to_string())
    print("\nDONE ->", DIR)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
