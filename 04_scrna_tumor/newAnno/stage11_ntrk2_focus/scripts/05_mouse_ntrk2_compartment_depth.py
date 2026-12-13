#!/usr/bin/env python
"""
fig6 support (mouse arm, second pass): where exactly does the V3 mouse Ntrk2
signal sit, and how much of the Treat-phase rise survives (i) the depth
confounder and (ii) cell-type composition?

Script 03 established the family-level numbers. This script pins down the
compartment, because the V3 mouse arm is a *whole ecosystem* (malignant +
astrocyte + immune), unlike the pure cell-line object:

  1. compartment split      -- malignant vs non-malignant vs astrocyte, per group
  2. composition control    -- detection re-weighted to the Wildtype cell-type
                               composition (direct standardisation); the drop
                               from crude to standardised = composition effect
  3. depth control          -- Treat vs Wildtype re-tested inside nCount
                               quartiles (Mantel-Haenszel), since Treat/CIN/
                               Relapse cells are shallower than Wildtype
  4. ligand availability    -- Bdnf co-detection inside Ntrk2+ cells

No cell-line "87" data is read or produced anywhere in this module.

Outputs -> newAnno/results/tables/ntrk2_focus_v1/
  mouse_ntrk2_depth_by_group_v1.csv
  mouse_ntrk2_by_compartment_v1.csv
  mouse_ntrk2_celltype_stratified_v1.csv
  mouse_ntrk2_composition_standardised_v1.csv
  mouse_ntrk2_malignant_group_tests_v1.csv
  mouse_ntrk2_malignant_sample_level_v1.csv
  mouse_ntrk2_malignant_sample_tests_v1.csv
  mouse_ntrk2_depth_stratified_treat_v1.csv
  mouse_ntrk2_ligand_codetection_v1.csv
  mouse_ntrk2_composition_meta_v1.json
"""

from __future__ import annotations

import hashlib
import json
import math
import pathlib

import anndata as ad
import numpy as np
import pandas as pd
from scipy import stats

H5AD = pathlib.Path(
    r"D:\wisp-sci\ScMice\newAnno\stage01_qc_integration\outputs\rds\scvi_gpu_final.h5ad")
OUT = pathlib.Path(r"D:\wisp-sci\ScMice\newAnno\results\tables\ntrk2_focus_v1")

GENES = ["Ntrk2", "Ntrk3", "Bdnf", "Ngf", "Foxp2"]
GROUPS = ["Wildtype", "CIN", "Treat", "Relapse"]
N_STRATA = 4
MIN_CELLS = 30          # a cell type must have this many cells in a group to be scored


def sha16(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def mh_pooled(strata: list[tuple[int, int, int, int]]):
    R = S = v_r = v_s = 0.0
    for a, b, c, d in strata:
        n = a + b + c + d
        if n == 0:
            continue
        R += a * d / n; S += b * c / n
        v_r += ((a + d) * a * d) / n ** 2
        v_s += (((a + d) * b * c) + ((b + c) * a * d)) / n ** 2
    if R <= 0 or S <= 0:
        return {}
    or_mh = R / S
    var = v_r / (2 * R ** 2) + v_s / (2 * R * S)
    se = math.sqrt(var) if var > 0 else np.nan
    z = math.log(or_mh) / se if np.isfinite(se) else np.nan
    p = 2 * (1 - stats.norm.cdf(abs(z))) if np.isfinite(z) else np.nan
    return dict(mh_or=round(or_mh, 4),
                mh_ci_lo=round(math.exp(math.log(or_mh) - 1.96 * se), 4) if np.isfinite(se) else np.nan,
                mh_ci_hi=round(math.exp(math.log(or_mh) + 1.96 * se), 4) if np.isfinite(se) else np.nan,
                mh_p=float(f"{p:.3g}") if np.isfinite(p) else np.nan)


def main() -> int:
    a = ad.read_h5ad(H5AD, backed="r")
    present = [g for g in GENES if g in a.var_names]
    obs = a.obs[["group", "sample", "cell_type_refined", "is_malignant", "leiden",
                 "nCount_RNA"]].copy()
    sub = a[:, present].to_memory()
    C = np.asarray(sub.layers["counts"].todense())          # raw counts
    del a, sub
    cnt = pd.DataFrame(C, columns=present, index=obs.index)
    del C
    obs["group"] = obs["group"].astype(str)
    obs["cell_type_refined"] = obs["cell_type_refined"].astype(str)
    obs["is_malignant"] = obs["is_malignant"].astype(bool)
    obs["nCount_RNA"] = obs["nCount_RNA"].astype(float)
    det = {g: (cnt[g].values > 0) for g in present}
    grp = obs["group"].values
    mal = obs["is_malignant"].values

    # ---- 1. depth by group ------------------------------------------------
    rows = []
    for g in GROUPS:
        k = grp == g
        nc = obs.loc[k, "nCount_RNA"]
        rows.append(dict(group=g, n_cells=int(k.sum()),
                         median_nCount=round(float(nc.median()), 1),
                         q1_nCount=round(float(nc.quantile(.25)), 1),
                         q3_nCount=round(float(nc.quantile(.75)), 1),
                         pct_malignant=round(100 * float(mal[k].mean()), 2)))
    depth = pd.DataFrame(rows)
    depth.to_csv(OUT / "mouse_ntrk2_depth_by_group_v1.csv", index=False,
                 encoding="utf-8-sig")

    # ---- 2. compartment split --------------------------------------------
    astro = (obs["cell_type_refined"] == "Astrocyte").values
    comps = [("all cells", np.ones(len(obs), bool)),
             ("malignant", mal), ("non-malignant", ~mal),
             ("Astrocyte", astro), ("non-Astrocyte", ~astro)]
    rows = []
    for cname, cm in comps:
        for g in present:
            v = det[g]
            for gg in GROUPS:
                k = cm & (grp == gg)
                if k.sum() == 0:
                    continue
                rows.append(dict(compartment=cname, gene=g, group=gg, n_cells=int(k.sum()),
                                 n_positive=int((v & k).sum()),
                                 pct_detected=round(100 * float(v[k].mean()), 4)))
    bycomp = pd.DataFrame(rows)
    bycomp.to_csv(OUT / "mouse_ntrk2_by_compartment_v1.csv", index=False,
                  encoding="utf-8-sig")

    # ---- 3. cell-type stratified + composition standardisation ------------
    strat_rows, std_rows = [], []
    cts = sorted(obs["cell_type_refined"].unique())
    for g in ["Ntrk2", "Ntrk3"]:
        v = det[g]
        wt_frac, crude, std_vals = {}, {}, {}
        for ct in cts:
            k_ct = obs["cell_type_refined"].values == ct
            wt_frac[ct] = float((k_ct & (grp == "Wildtype")).mean())
            for gg in GROUPS:
                k = k_ct & (grp == gg)
                if k.sum() < MIN_CELLS:
                    continue
                strat_rows.append(dict(gene=g, cell_type=ct, group=gg, n_cells=int(k.sum()),
                                       pct_detected=round(100 * float(v[k].mean()), 4)))
        for gg in GROUPS:
            k = grp == gg
            crude[gg] = round(100 * float(v[k].mean()), 4)
            num = den = 0.0
            for ct in cts:
                k_ct = obs["cell_type_refined"].values == ct
                kk = k_ct & k
                if kk.sum() < MIN_CELLS:
                    continue
                num += wt_frac[ct] * float(v[kk].mean())
                den += wt_frac[ct]
            std_vals[gg] = round(100 * num / den, 4) if den > 0 else np.nan
        for gg in GROUPS:
            std_rows.append(dict(gene=g, group=gg,
                                 crude_pct_detected=crude[gg],
                                 wt_composition_standardised_pct_detected=std_vals[gg],
                                 composition_attributable_delta=round(crude[gg] - std_vals[gg], 4)))
    pd.DataFrame(strat_rows).to_csv(OUT / "mouse_ntrk2_celltype_stratified_v1.csv",
                                    index=False, encoding="utf-8-sig")
    pd.DataFrame(std_rows).to_csv(OUT / "mouse_ntrk2_composition_standardised_v1.csv",
                                  index=False, encoding="utf-8-sig")

    # ---- 4. malignant-only group tests (sample level) ---------------------
    rows, samp_vals = [], []
    for g in ["Ntrk2", "Ntrk3"]:
        v = det[g]
        for gg in GROUPS:
            k = mal & (grp == gg)
            if k.sum() == 0:
                continue
            # sample-level detection rate inside the malignant compartment
            s = obs.loc[k, "sample"].astype(str).values
            r = pd.Series(v[k]).groupby(s).mean()
            for sname, val in r.items():
                samp_vals.append(dict(gene=g, group=gg, sample=sname,
                                      n_malignant_cells=int((s == sname).sum()),
                                      pct_detected_malignant=round(100 * float(val), 4)))
            rows.append(dict(gene=g, group=gg, n_malignant_cells=int(k.sum()),
                             n_samples=int(r.shape[0]),
                             pct_detected_malignant=round(100 * float(v[k].mean()), 4),
                             median_sample_pct=round(100 * float(r.median()), 4),
                             min_sample_pct=round(100 * float(r.min()), 4),
                             max_sample_pct=round(100 * float(r.max()), 4)))
    malg = pd.DataFrame(rows)
    ml = malg[malg.group == "Wildtype"].set_index("gene")["pct_detected_malignant"]
    pv = []
    for _, r in malg.iterrows():
        a = int(round(r.pct_detected_malignant / 100 * r.n_malignant_cells))
        b = int(r.n_malignant_cells - a)
        wt_n = int(malg[(malg.gene == r.gene) & (malg.group == "Wildtype")].n_malignant_cells.iloc[0])
        c = int(round(ml.loc[r.gene] / 100 * wt_n)); d = wt_n - c
        pv.append(stats.fisher_exact([[a, b], [c, d]])[1] if min(a + b, c + d) > 0 else np.nan)
    malg["fisher_p_vs_wildtype_malignant"] = [float(f"{p:.3g}") if np.isfinite(p) else np.nan
                                              for p in pv]
    malg.to_csv(OUT / "mouse_ntrk2_malignant_group_tests_v1.csv", index=False,
                encoding="utf-8-sig")

    # sample-level (unit of replication) test on the same compartment
    sv = pd.DataFrame(samp_vals)
    sv.to_csv(OUT / "mouse_ntrk2_malignant_sample_level_v1.csv", index=False,
              encoding="utf-8-sig")
    rows = []
    for g in ["Ntrk2", "Ntrk3"]:
        piv = {gg: sv[(sv.gene == g) & (sv.group == gg)]["pct_detected_malignant"].values
               for gg in GROUPS}
        piv = {k2: v2 for k2, v2 in piv.items() if len(v2) >= 3}
        kw = stats.kruskal(*piv.values()) if len(piv) >= 3 else None
        for i, c in enumerate(piv):
            for c2 in list(piv)[i + 1:]:
                u = stats.mannwhitneyu(piv[c], piv[c2], alternative="two-sided")
                rows.append(dict(gene=g, test="sample-level Mann-Whitney",
                                 comparison=f"{c} vs {c2}", n_a=len(piv[c]), n_b=len(piv[c2]),
                                 median_a=round(float(np.median(piv[c])), 4),
                                 median_b=round(float(np.median(piv[c2])), 4),
                                 pvalue=round(float(u.pvalue), 4)))
        if kw is not None:
            rows.append(dict(gene=g, test="sample-level Kruskal-Wallis",
                             comparison="all groups with >=3 samples", n_a=len(piv),
                             n_b=np.nan, median_a=np.nan, median_b=np.nan,
                             pvalue=round(float(kw.pvalue), 4)))
    pd.DataFrame(rows).to_csv(OUT / "mouse_ntrk2_malignant_sample_tests_v1.csv",
                              index=False, encoding="utf-8-sig")

    # ---- 5. depth-stratified Treat vs Wildtype ---------------------------
    edges = obs["nCount_RNA"].quantile(np.linspace(0, 1, N_STRATA + 1)).values
    edges[0], edges[-1] = -np.inf, np.inf
    strat = pd.cut(obs["nCount_RNA"], edges, labels=False, include_lowest=True).values
    rows = []
    for g in ["Ntrk2", "Ntrk3"]:
        v = det[g]
        for other in ["Wildtype", "CIN", "Relapse"]:
            for focal in ["Treat"]:
                strata = []
                for s in range(N_STRATA):
                    m = strat == s
                    a = int((v & m & (grp == focal)).sum()); b = int((~v & m & (grp == focal)).sum())
                    c = int((v & m & (grp == other)).sum()); d = int((~v & m & (grp == other)).sum())
                    strata.append((a, b, c, d))
                crude_a = float(v[grp == focal].mean()); crude_b = float(v[grp == other].mean())
                rows.append(dict(gene=g, comparison=f"{focal} vs {other}",
                                 crude_pct_a=round(100 * crude_a, 4),
                                 crude_pct_b=round(100 * crude_b, 4),
                                 **mh_pooled(strata)))
    pd.DataFrame(rows).to_csv(OUT / "mouse_ntrk2_depth_stratified_treat_v1.csv",
                              index=False, encoding="utf-8-sig")

    # ---- 6. ligand co-detection ------------------------------------------
    rows = []
    for cname, cm in [("all cells", np.ones(len(obs), bool)), ("malignant", mal),
                      ("Astrocyte", astro),
                      *[(f"group = {g}", grp == g) for g in GROUPS],
                      *[(f"malignant, group = {g}", mal & (grp == g)) for g in GROUPS]]:
        n = int(cm.sum())
        if n == 0 or "Ntrk2" not in present or "Bdnf" not in present:
            continue
        rv, lv = det["Ntrk2"][cm], det["Bdnf"][cm]
        both = int((rv & lv).sum()); rp = int(rv.sum()); lp = int(lv.sum())
        a = both; b = rp - both; c = lp - both; d = n - both - b - c
        p = stats.fisher_exact([[a, b], [c, d]])[1] if min(a + b, c + d) > 0 else np.nan
        rows.append(dict(scope=cname, n_cells=n,
                         pct_ntrk2_detected=round(100 * rp / n, 4),
                         pct_bdnf_detected=round(100 * lp / n, 4),
                         n_both=both,
                         pct_of_ntrk2_pos_cells_with_bdnf=round(100 * both / rp, 4) if rp else np.nan,
                         pct_cells_competent=round(100 * both / n, 4),
                         fisher_p=float(f"{p:.3g}") if np.isfinite(p) else np.nan))
    pd.DataFrame(rows).to_csv(OUT / "mouse_ntrk2_ligand_codetection_v1.csv", index=False,
                              encoding="utf-8-sig")

    meta = dict(
        module="stage11_ntrk2_focus/mouse arm, compartment + confounder control",
        source_h5ad=str(H5AD), source_sha256_16=sha16(H5AD),
        n_cells=int(obs.shape[0]), genes=present,
        min_cells_per_celltype_group=MIN_CELLS,
        standardisation="direct standardisation of per-cell-type detection to the Wildtype cell-type composition",
        depth_control="Mantel-Haenszel pooling inside nCount quartiles",
        ntrk1_note="Ntrk1 is absent from the 17,434-gene V3 matrix; no mouse Ntrk1 statement is possible",
        cell_line_87_used=False,
    )
    (OUT / "mouse_ntrk2_composition_meta_v1.json").write_text(
        json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")

    # ---- console ----------------------------------------------------------
    pd.set_option("display.width", 220)
    print("=" * 92)
    print("MOUSE V3 ARM | n = %d cells | %d genes present" % (obs.shape[0], len(present)))
    print("=" * 92)
    print(depth.to_string(index=False))
    print("\ncrude vs Wildtype-composition-standardised detection:")
    print(pd.DataFrame(std_rows).to_string(index=False))
    print("\nNtrk2 by compartment:")
    print(bycomp[bycomp.gene == "Ntrk2"].to_string(index=False))
    print("\nmalignant compartment only:")
    print(malg.to_string(index=False))
    print("\nmalignant compartment, sample-level tests:")
    print(pd.read_csv(OUT / "mouse_ntrk2_malignant_sample_tests_v1.csv").to_string(index=False))
    print("\ndepth-stratified Treat-vs-other MH:")
    print(pd.read_csv(OUT / "mouse_ntrk2_depth_stratified_treat_v1.csv").to_string(index=False))
    print("\nNtrk2 x Bdnf co-detection:")
    print(pd.DataFrame(rows).to_string(index=False))
    print("\nDONE ->", OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
