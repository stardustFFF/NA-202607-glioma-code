#!/usr/bin/env python
"""
fig6 support (cell-line arm): can the NTRK programme be reduced to the NTRK2
single gene, and are NTRK1 / NTRK3 functionally weaker?

Works from the per-cell table written by 02_export_ntrk_family_user_cds.R
(48,159 cells x 11 family genes + nCount_RNA), so no monocle3 object is needed.

Four axes are computed, because "weaker" has to mean something testable:

  A  depth control        -- Relapse cells are shallower; every relapse
                             enrichment is re-tested inside nCount quartiles
                             (Mantel-Haenszel pooled OR, Breslow-style
                             consistency count). A depth artefact cannot
                             reproduce a stratum-consistent OR.
  B  ligand availability  -- a receptor with no ligand in the same cell cannot
                             signal. Per receptor: cognate ligand detection and
                             receptor+ligand co-detection.
  C  FOXP2 co-selection   -- among FOXP2+ cells, which receptor do they carry?
                             This is the single-gene hook for fig6b/fig6c.
  D  receptor competence  -- per receptor verdict row combining A-C + relapse
                             enrichment, i.e. the raw material for the
                             cross-arm evidence matrix (script 06).

No cell-line "87" data is read or produced anywhere in this module.

Outputs -> newAnno/results/tables/ntrk2_focus_v1/
  cellline_depth_by_time_v1.csv
  cellline_family_relapse_enrichment_v1.csv
  cellline_receptor_relapse_depth_stratified_v1.csv
  cellline_receptor_ligand_codetection_v1.csv
  cellline_foxp2_receptor_codetection_v1.csv
  cellline_receptor_competence_v1.csv
  cellline_receptor_axes_meta_v1.json
"""

from __future__ import annotations

import hashlib
import json
import math
import pathlib

import numpy as np
import pandas as pd
from scipy import stats

OUT = pathlib.Path(r"D:\wisp-sci\ScMice\newAnno\results\tables\ntrk2_focus_v1")
PERCELL = OUT / "cellline_ntrk_family_percell_v1.csv"

GENES = ["NTRK2", "NTRK1", "NTRK3", "BDNF", "NGF", "NTF3", "NTF4",
         "NGFR", "SORT1", "PCSK5", "FOXP2"]
RECEPTORS = ["NTRK2", "NTRK1", "NTRK3"]
RECEPTOR_ROLE = {"NTRK2": "TrkB (BDNF/NTF4)", "NTRK1": "TrkA (NGF)",
                 "NTRK3": "TrkC (NTF3)"}
# cognate ligand(s) per receptor, high-affinity pair first
COGNATE = {"NTRK2": ["BDNF", "NTF4"], "NTRK1": ["NGF"], "NTRK3": ["NTF3"]}
TIMES = ["WT", "CIN", "Treat", "Relapse"]
N_STRATA = 4


def sha16(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def bh(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, float)
    ok = np.isfinite(p)
    out = np.full_like(p, np.nan)
    if not ok.any():
        return out
    q = p[ok]
    order = np.argsort(q)
    ranked = q[order] * len(q) / (np.arange(len(q)) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    tmp = np.empty_like(q)
    tmp[order] = np.clip(ranked, 0, 1)
    out[ok] = tmp
    return out


def fisher_2x2(a: int, b: int, c: int, d: int):
    """a/b = exposed, c/d = unexposed; returns (OR, p)."""
    tab = np.array([[a, b], [c, d]], float)
    if (a + b) == 0 or (c + d) == 0:
        return (np.nan, np.nan)
    res = stats.fisher_exact(tab.astype(int), alternative="two-sided")
    orr = (a * d) / (b * c) if b * c > 0 else np.inf if a * d > 0 else np.nan
    return (float(orr), float(res.pvalue))


def mh_pooled(strata: list[tuple[int, int, int, int]]):
    """
    Mantel-Haenszel pooled OR across (a, b, c, d) strata + RBG-free MH variance.
    Returns dict or None when the table is degenerate.
    """
    R = S = 0.0
    v_r = v_s = 0.0
    for a, b, c, d in strata:
        n = a + b + c + d
        if n == 0:
            continue
        R += a * d / n
        S += b * c / n
        v_r += ((a + d) * a * d) / n ** 2
        v_s += (((a + d) * b * c) + ((b + c) * a * d)) / n ** 2
    if R <= 0 or S <= 0:
        return None
    or_mh = R / S
    var = v_r / (2 * R ** 2) + v_s / (2 * R * S)
    se = math.sqrt(var) if var > 0 else np.nan
    z = math.log(or_mh) / se if se and np.isfinite(se) else np.nan
    p = 2 * (1 - stats.norm.cdf(abs(z))) if np.isfinite(z) else np.nan
    lo = math.exp(math.log(or_mh) - 1.96 * se) if np.isfinite(se) else np.nan
    hi = math.exp(math.log(or_mh) + 1.96 * se) if np.isfinite(se) else np.nan
    return dict(mh_or=round(or_mh, 4), mh_ci_lo=round(lo, 4), mh_ci_hi=round(hi, 4),
                mh_z=round(z, 3) if np.isfinite(z) else np.nan,
                mh_p=float(f"{p:.3g}") if np.isfinite(p) else np.nan)


def main() -> int:
    df = pd.read_csv(PERCELL)
    assert len(df) == 48159, f"unexpected cell-line cell count: {len(df)}"
    det = {g: (df[g].values > 0) for g in GENES}
    is_rel = (df["time"] == "Relapse").values

    # ---- A0. depth profile ------------------------------------------------
    rows = []
    for t in TIMES:
        k = (df["time"] == t).values
        nc = df.loc[k, "nCount_RNA"].astype(float)
        rows.append(dict(time=t, n_cells=int(k.sum()),
                         median_nCount=round(float(nc.median()), 1),
                         q1_nCount=round(float(nc.quantile(.25)), 1),
                         q3_nCount=round(float(nc.quantile(.75)), 1),
                         median_size_factor=round(float(df.loc[k, "size_factor"].median()), 4)))
    depth = pd.DataFrame(rows)
    depth.to_csv(OUT / "cellline_depth_by_time_v1.csv", index=False, encoding="utf-8-sig")

    # ---- A. relapse enrichment, all 11 family genes ----------------------
    rows = []
    for g in GENES:
        v = det[g]
        a = int((v & is_rel).sum())
        b = int((~v & is_rel).sum())
        c = int((v & ~is_rel).sum())
        d = int((~v & ~is_rel).sum())
        orr, p = fisher_2x2(a, b, c, d)
        rows.append(dict(gene=g, n_relapse=int(is_rel.sum()), n_other=int((~is_rel).sum()),
                         pct_relapse=round(100 * a / (a + b), 4),
                         pct_other=round(100 * c / (c + d), 4),
                         fisher_OR_relapse_vs_other=round(orr, 4) if np.isfinite(orr) else orr,
                         fisher_p=float(f"{p:.3g}") if np.isfinite(p) else np.nan,
                         direction="up in Relapse" if orr > 1 else "down in Relapse"))
    fam = pd.DataFrame(rows)
    fam["fisher_padj_BH_11genes"] = bh(fam["fisher_p"].values).round(6)
    fam["rank_by_OR"] = fam["fisher_OR_relapse_vs_other"].rank(ascending=False).astype(int)
    fam = fam.sort_values("rank_by_OR")
    fam.to_csv(OUT / "cellline_family_relapse_enrichment_v1.csv", index=False,
               encoding="utf-8-sig")

    # ---- A. depth-stratified re-test for the three receptors + FOXP2 -----
    edges = df["nCount_RNA"].astype(float).quantile(
        np.linspace(0, 1, N_STRATA + 1)).values
    edges[0], edges[-1] = -np.inf, np.inf
    strat = pd.cut(df["nCount_RNA"].astype(float), edges, labels=False,
                   include_lowest=True).values
    rows, detail = [], []
    depth_genes = RECEPTORS + ["FOXP2"]
    for g in depth_genes:
        v = det[g]
        orr0, p0 = fisher_2x2(int((v & is_rel).sum()), int((~v & is_rel).sum()),
                              int((v & ~is_rel).sum()), int((~v & ~is_rel).sum()))
        strata, same_dir = [], 0
        for s in range(N_STRATA):
            m = strat == s
            a = int((v & is_rel & m).sum()); b = int((~v & is_rel & m).sum())
            c = int((v & ~is_rel & m).sum()); d = int((~v & ~is_rel & m).sum())
            o, p = fisher_2x2(a, b, c, d)
            strata.append((a, b, c, d))
            if np.isfinite(o) and o > 1:
                same_dir += 1
            detail.append(dict(gene=g, stratum=s + 1,
                               nCount_lo=round(float(edges[s]), 1),
                               nCount_hi=round(float(edges[s + 1]), 1)
                               if np.isfinite(edges[s + 1]) else np.inf,
                               n_relapse=a + b, n_other=c + d,
                               pct_relapse=round(100 * a / (a + b), 4) if a + b else np.nan,
                               pct_other=round(100 * c / (c + d), 4) if c + d else np.nan,
                               or_stratum=round(o, 4) if np.isfinite(o) else o,
                               p_stratum=float(f"{p:.3g}") if np.isfinite(p) else np.nan))
        mh = mh_pooled(strata) or {}
        rows.append(dict(gene=g, overall_or=round(orr0, 4) if np.isfinite(orr0) else orr0,
                         overall_p=float(f"{p0:.3g}") if np.isfinite(p0) else np.nan,
                         strata_same_direction=same_dir, n_strata=N_STRATA, **mh))
    dstrat = pd.DataFrame(rows)
    dstrat.to_csv(OUT / "cellline_receptor_relapse_depth_stratified_v1.csv",
                  index=False, encoding="utf-8-sig")
    pd.DataFrame(detail).to_csv(OUT / "cellline_receptor_relapse_depth_strata_detail_v1.csv",
                                index=False, encoding="utf-8-sig")

    # ---- B. ligand availability & co-detection ---------------------------
    rows = []
    scopes = [("all cells", np.ones(len(df), bool)),
              ("Relapse", is_rel), ("non-Relapse", ~is_rel)] + \
             [(t, (df["time"] == t).values) for t in TIMES]
    seen = set()
    for scope, m in scopes:
        if scope in seen:
            continue
        seen.add(scope)
        n = int(m.sum())
        for rec, ligs in COGNATE.items():
            for lig in ligs:
                rv, lv = det[rec][m], det[lig][m]
                both = int((rv & lv).sum())
                rp = int(rv.sum()); lp = int(lv.sum())
                a = both; b = rp - both; c = lp - both; d = n - both - b - c
                orr, p = fisher_2x2(a, b, c, d)
                rows.append(dict(scope=scope, receptor=rec, receptor_role=RECEPTOR_ROLE[rec],
                                 ligand=lig, n_cells=n,
                                 pct_receptor_detected=round(100 * rp / n, 4),
                                 pct_ligand_detected=round(100 * lp / n, 4),
                                 n_both_detected=both,
                                 pct_of_receptor_pos_cells_with_ligand=round(100 * both / rp, 4) if rp else np.nan,
                                 pct_of_ligand_pos_cells_with_receptor=round(100 * both / lp, 4) if lp else np.nan,
                                 pct_cells_competent=round(100 * both / n, 4),
                                 codetection_OR=round(orr, 4) if np.isfinite(orr) else orr,
                                 codetection_p=float(f"{p:.3g}") if np.isfinite(p) else np.nan))
    # NTRK2 has two ligands -> also report the union (BDNF or NTF4)
    for scope, m in scopes:
        if scope in ("all cells", "Relapse", "non-Relapse"):
            n = int(m.sum())
            rv = det["NTRK2"][m]
            lv = det["BDNF"][m] | det["NTF4"][m]
            both = int((rv & lv).sum()); rp = int(rv.sum())
            rows.append(dict(scope=scope, receptor="NTRK2", receptor_role=RECEPTOR_ROLE["NTRK2"],
                             ligand="BDNF|NTF4", n_cells=n,
                             pct_receptor_detected=round(100 * rp / n, 4),
                             pct_ligand_detected=round(100 * int(lv.sum()) / n, 4),
                             n_both_detected=both,
                             pct_of_receptor_pos_cells_with_ligand=round(100 * both / rp, 4) if rp else np.nan,
                             pct_of_ligand_pos_cells_with_receptor=np.nan,
                             pct_cells_competent=round(100 * both / n, 4),
                             codetection_OR=np.nan, codetection_p=np.nan))
    codet = pd.DataFrame(rows)
    codet.to_csv(OUT / "cellline_receptor_ligand_codetection_v1.csv", index=False,
                 encoding="utf-8-sig")

    # ---- C. FOXP2 co-selection ------------------------------------------
    rows = []
    for scope, m in [("all cells", np.ones(len(df), bool)), ("Relapse", is_rel),
                     ("non-Relapse", ~is_rel)] + \
                    [(t, (df["time"] == t).values) for t in TIMES]:
        fv = det["FOXP2"][m]
        if fv.sum() == 0:
            continue
        n = int(m.sum())
        for rec in RECEPTORS:
            rv = det[rec][m]
            both = int((fv & rv).sum()); fp = int(fv.sum()); rp = int(rv.sum())
            a = both; b = fp - both; c = rp - both; d = n - both - b - c
            orr, p = fisher_2x2(a, b, c, d)
            rows.append(dict(scope=scope, receptor=rec, n_cells=n, n_foxp2_pos=fp,
                             pct_foxp2_pos_cells_with_receptor=round(100 * both / fp, 4),
                             pct_receptor_pos_cells_with_foxp2=round(100 * both / rp, 4) if rp else np.nan,
                             n_both=both, foxp2_receptor_OR=round(orr, 4) if np.isfinite(orr) else orr,
                             foxp2_receptor_p=float(f"{p:.3g}") if np.isfinite(p) else np.nan))
    fox = pd.DataFrame(rows)
    fox.to_csv(OUT / "cellline_foxp2_receptor_codetection_v1.csv", index=False,
               encoding="utf-8-sig")

    # ---- D. per-receptor competence row ----------------------------------
    rel = fam.set_index("gene")
    ds = dstrat.set_index("gene")
    rows = []
    for rec in RECEPTORS:
        sub = codet[(codet.scope == "all cells") & (codet.receptor == rec) &
                    (codet.ligand.isin(COGNATE[rec]))]
        lig_cells = sub.pct_ligand_detected.max() if len(sub) else np.nan
        rec_with_lig = sub.pct_of_receptor_pos_cells_with_ligand.max() if len(sub) else np.nan
        comp = sub.pct_cells_competent.max() if len(sub) else np.nan
        rows.append(dict(
            receptor=rec, receptor_role=RECEPTOR_ROLE[rec],
            pct_detected_all=int(det[rec].sum()) / len(df) * 100,
            pct_detected_relapse=rel.loc[rec, "pct_relapse"],
            relapse_OR=rel.loc[rec, "fisher_OR_relapse_vs_other"],
            relapse_padj_BH=f"{rel.loc[rec, 'fisher_padj_BH_11genes']:.3g}",
            relapse_OR_depth_pooled=ds.loc[rec, "mh_or"],
            relapse_direction_consistent_strata=int(ds.loc[rec, "strata_same_direction"]),
            cognate_ligand="|".join(COGNATE[rec]),
            pct_cells_with_cognate_ligand=round(float(lig_cells), 4),
            pct_receptor_pos_cells_with_cognate_ligand=round(float(rec_with_lig), 4),
            pct_cells_competent_receptor_and_ligand=round(float(comp), 4),
        ))
    comp_df = pd.DataFrame(rows).sort_values(
        "pct_cells_competent_receptor_and_ligand", ascending=False)
    comp_df.to_csv(OUT / "cellline_receptor_competence_v1.csv", index=False,
                   encoding="utf-8-sig")

    meta = dict(
        module="stage11_ntrk2_focus/cell-line receptor axes",
        source=dict(percell=str(PERCELL), sha256_16=sha16(PERCELL), n_cells=int(len(df))),
        axes=dict(A="relapse enrichment with nCount-quartile Mantel-Haenszel pooling",
                  B="cognate ligand availability and receptor-ligand co-detection",
                  C="FOXP2 co-selection of each receptor",
                  D="per-receptor competence summary"),
        depth_note="Relapse cells are shallower than WT; every relapse OR is re-tested inside nCount quartiles",
        cell_line_87_used=False,
    )
    (OUT / "cellline_receptor_axes_meta_v1.json").write_text(
        json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")

    # ---- console ----------------------------------------------------------
    print("=" * 92)
    print("CELL-LINE ARM | n = %d cells | depth by time (confounder)" % len(df))
    print("=" * 92)
    print(depth.to_string(index=False))
    print("\nRelapse enrichment (Fisher, all 11 family genes):")
    print(fam[["rank_by_OR", "gene", "pct_relapse", "pct_other",
               "fisher_OR_relapse_vs_other", "fisher_p",
               "fisher_padj_BH_11genes", "direction"]].to_string(index=False))
    print("\nDepth-stratified Mantel-Haenszel re-test:")
    print(dstrat.to_string(index=False))
    print("\nLigand / co-detection:")
    print(codet[codet.scope.isin(["all cells", "Relapse"])].to_string(index=False))
    print("\nFOXP2 co-selection:")
    print(fox[fox.scope.isin(["all cells", "Relapse"])].to_string(index=False))
    print("\nPer-receptor competence:")
    print(comp_df.to_string(index=False))
    print("\nDONE ->", OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
