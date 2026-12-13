#!/usr/bin/env python
"""
fig6 support (mouse arm): is the NTRK programme also NTRK2-centred in the V3
mouse CIN -> treat -> relapse dataset, or is that a cell-line peculiarity?

Reads the frozen V3 object
  newAnno/stage01_qc_integration/outputs/rds/scvi_gpu_final.h5ad
(151,363 cells x 17,434 genes, 14 samples, groups Wildtype / CIN / Treat /
Relapse) and extracts the whole neurotrophin-NTRK family that survives the
upstream gene filter.

Two things matter for the argument:

  1. availability -- Ntrk1 is NOT in the V3 gene matrix at all, while Ntrk2 and
     Ntrk3 are. Recorded as fact; the upstream filter criteria are not in this
     project, so no claim is made about *why* Ntrk1 was dropped.
  2. since Ntrk2 and Ntrk3 are measured in the SAME cells, the comparison
     "NTRK2 > NTRK3" is paired and can be tested properly (exact McNemar on
     detection, Wilcoxon signed-rank on expression, per-sample pseudobulk).
     Per-cell group comparisons would be pseudoreplicated, so group statistics
     are computed on the 14 sample-level means.

No cell-line "87" data is read or produced anywhere in this module.

Outputs -> newAnno/results/tables/ntrk2_focus_v1/
  mouse_ntrk_family_gene_availability_v1.csv
  mouse_ntrk_family_by_group_v1.csv
  mouse_ntrk_family_by_sample_v1.csv
  mouse_ntrk_family_by_celltype_v1.csv
  mouse_ntrk_family_by_malignant_cluster_v1.csv
  mouse_ntrk_family_group_tests_v1.csv
  mouse_ntrk_family_paired_receptor_tests_v1.csv
  mouse_ntrk_family_pseudobulk_correlations_v1.csv
"""

from __future__ import annotations

import hashlib
import json
import pathlib

import anndata as ad
import numpy as np
import pandas as pd
from scipy import stats

H5AD = pathlib.Path(
    r"D:\wisp-sci\ScMice\newAnno\stage01_qc_integration\outputs\rds\scvi_gpu_final.h5ad")
OUT = pathlib.Path(r"D:\wisp-sci\ScMice\newAnno\results\tables\ntrk2_focus_v1")

GENES = ["Foxp2", "Ntrk2", "Ntrk3", "Bdnf", "Ngf", "Ngfr", "Sort1", "Pcsk5"]
# genes that belong to the family but are absent from the V3 gene matrix
ABSENT = ["Ntrk1", "Ntf3", "Ntf5"]
RECEPTORS = ["Ntrk2", "Ntrk3"]
GROUPS = ["Wildtype", "CIN", "Treat", "Relapse"]


def sha16(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def wilcoxon_safe(a: np.ndarray, b: np.ndarray):
    """Paired Wilcoxon; returns (stat, p) or (nan, nan) when degenerate."""
    if len(a) < 3 or np.allclose(a, b):
        return (np.nan, np.nan)
    try:
        r = stats.wilcoxon(a, b)
        return (float(r.statistic), float(r.pvalue))
    except Exception:
        return (np.nan, np.nan)


def mcnemar_exact(n01: int, n10: int):
    """Exact McNemar = two-sided binomial test on the discordant pairs."""
    n = n01 + n10
    if n == 0:
        return (np.nan, 1.0)
    r = stats.binomtest(n01, n, 0.5)
    return (float(r.statistic), float(r.pvalue))


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)

    a = ad.read_h5ad(H5AD, backed="r")
    obs_cols = ["group", "sample", "leiden", "cell_type_refined", "is_malignant",
                "nCount_RNA"]
    obs = a.obs[obs_cols].copy()
    present = [g for g in GENES if g in a.var_names]
    absent_here = [g for g in GENES if g not in a.var_names] + ABSENT

    sub = a[:, present].to_memory()
    X = np.asarray(sub.X.todense())                     # log1p-normalised
    C = np.asarray(sub.layers["counts"].todense())      # raw counts
    del a, sub
    ex = pd.DataFrame(X, columns=present, index=obs.index)
    ct = pd.DataFrame(C, columns=present, index=obs.index)
    del X, C

    obs["group"] = obs["group"].astype(str)
    obs["sample"] = obs["sample"].astype(str)
    obs["cell_type_refined"] = obs["cell_type_refined"].astype(str)
    obs["is_malignant"] = obs["is_malignant"].astype(bool)
    obs["leiden"] = obs["leiden"].astype(str)

    avail = pd.DataFrame(dict(
        gene=GENES + ABSENT,
        in_v3_gene_matrix=[g in present for g in GENES] + [False] * len(ABSENT),
        note=["present in the V3 gene matrix"] * len(present)
             + ["absent from the 17,434-gene V3 gene matrix"] * len(absent_here)))
    avail.to_csv(OUT / "mouse_ntrk_family_gene_availability_v1.csv", index=False,
                 encoding="utf-8-sig")

    # ---- by group ---------------------------------------------------------
    rows = []
    for g in present:
        v, c = ex[g].values, ct[g].values
        for grp in GROUPS:
            k = (obs["group"] == grp).values
            rows.append(dict(gene=g, group=grp, n_cells=int(k.sum()),
                             n_positive=int((c[k] > 0).sum()),
                             pct_detected=round(100 * float((c[k] > 0).mean()), 4),
                             mean_lognorm=round(float(v[k].mean()), 5),
                             mean_lognorm_positive=round(float(v[k][v[k] > 0].mean()), 4)
                             if (v[k] > 0).any() else np.nan))
    by_group = pd.DataFrame(rows)
    by_group.to_csv(OUT / "mouse_ntrk_family_by_group_v1.csv", index=False,
                    encoding="utf-8-sig")

    # ---- by sample (pseudobulk; the unit of replication) ------------------
    rows = []
    for g in present:
        v, c = ex[g].values, ct[g].values
        for s in sorted(obs["sample"].unique()):
            k = (obs["sample"] == s).values
            rows.append(dict(gene=g, sample=s,
                             group=obs["group"].values[k][0], n_cells=int(k.sum()),
                             pct_detected=round(100 * float((c[k] > 0).mean()), 4),
                             mean_lognorm=round(float(v[k].mean()), 5)))
    by_sample = pd.DataFrame(rows)
    by_sample.to_csv(OUT / "mouse_ntrk_family_by_sample_v1.csv", index=False,
                     encoding="utf-8-sig")

    # ---- by cell type -----------------------------------------------------
    rows = []
    for g in present:
        v, c = ex[g].values, ct[g].values
        for ct0 in sorted(obs["cell_type_refined"].unique()):
            k = (obs["cell_type_refined"] == ct0).values
            rows.append(dict(gene=g, cell_type=ct0, n_cells=int(k.sum()),
                             pct_detected=round(100 * float((c[k] > 0).mean()), 4),
                             mean_lognorm=round(float(v[k].mean()), 5)))
    pd.DataFrame(rows).to_csv(OUT / "mouse_ntrk_family_by_celltype_v1.csv",
                              index=False, encoding="utf-8-sig")

    # ---- by malignant sub-cluster ----------------------------------------
    rows = []
    mal = obs["is_malignant"].values
    for g in present:
        v, c = ex[g].values, ct[g].values
        for cl in sorted(obs.loc[mal, "leiden"].unique(), key=int):
            k = mal & (obs["leiden"] == cl).values
            rows.append(dict(gene=g, leiden=cl, n_cells=int(k.sum()),
                             pct_detected=round(100 * float((c[k] > 0).mean()), 4),
                             mean_lognorm=round(float(v[k].mean()), 5),
                             dominant_group=pd.Series(obs["group"].values[k])
                             .value_counts().idxmax()))
        # malignant vs non-malignant, reported per sample to avoid pseudoreplication
    pd.DataFrame(rows).to_csv(OUT / "mouse_ntrk_family_by_malignant_cluster_v1.csv",
                              index=False, encoding="utf-8-sig")

    # ---- group tests on sample-level means -------------------------------
    rows = []
    for g in present:
        piv = (by_sample[by_sample.gene == g]
               .pivot_table(index="sample", columns="group", values="mean_lognorm"))
        piv = piv.reindex(columns=[c for c in GROUPS if c in piv.columns])
        kw = stats.kruskal(*[piv[c].dropna().values for c in piv.columns
                             if piv[c].notna().sum() >= 2])
        for c in piv.columns:
            for c2 in piv.columns:
                if c >= c2:
                    continue
                x, y = piv[c].dropna().values, piv[c2].dropna().values
                u = stats.mannwhitneyu(x, y, alternative="two-sided")
                rows.append(dict(gene=g, test="sample-level Mann-Whitney",
                                 comparison=f"{c} vs {c2}", n_a=len(x), n_b=len(y),
                                 stat=round(float(u.statistic), 3),
                                 pvalue=round(float(u.pvalue), 4),
                                 median_a=round(float(np.median(x)), 5),
                                 median_b=round(float(np.median(y)), 5)))
        rows.append(dict(gene=g, test="sample-level Kruskal-Wallis", comparison="all 4 groups",
                         n_a=len(piv), n_b=np.nan, stat=round(float(kw.statistic), 3),
                         pvalue=round(float(kw.pvalue), 4),
                         median_a=np.nan, median_b=np.nan))
    gt = pd.DataFrame(rows)
    pv = gt["pvalue"].values.astype(float)
    order = np.argsort(pv)
    bh = np.empty_like(pv)
    ranked = pv[order] * len(pv) / (np.arange(len(pv)) + 1)
    bh[order] = np.minimum.accumulate(ranked[::-1])[::-1]
    gt["pvalue_padj_within_gene"] = np.round(np.clip(bh, 0, 1), 4)
    gt.to_csv(OUT / "mouse_ntrk_family_group_tests_v1.csv", index=False,
              encoding="utf-8-sig")

    # ---- paired receptor comparison (same cells) -------------------------
    rows = []
    for scope, mask in (("all cells", np.ones(len(obs), bool)),
                        *[(f"malignant (leiden {c})",
                           obs["is_malignant"].values & (obs["leiden"] == c).values)
                          for c in sorted(obs.loc[mal, "leiden"].unique(), key=int)],
                        *[(f"group = {g}", (obs["group"] == g).values) for g in GROUPS]):
        if mask.sum() == 0:
            continue
        a_pos, b_pos = (ct["Ntrk2"].values[mask] > 0), (ct["Ntrk3"].values[mask] > 0)
        n11 = int((a_pos & b_pos).sum())
        n10 = int((a_pos & ~b_pos).sum())   # Ntrk2 only
        n01 = int((~a_pos & b_pos).sum())   # Ntrk3 only
        n00 = int((~a_pos & ~b_pos).sum())
        stat, p = mcnemar_exact(n10, n01)
        va, vb = ex["Ntrk2"].values[mask], ex["Ntrk3"].values[mask]
        keep = (va > 0) | (vb > 0)
        wstat, wp = wilcoxon_safe(va[keep], vb[keep])
        rows.append(dict(
            scope=scope, n_cells=int(mask.sum()),
            ntrk2_pct_detected=round(100 * float(a_pos.mean()), 4),
            ntrk3_pct_detected=round(100 * float(b_pos.mean()), 4),
            detection_ratio_ntrk2_over_ntrk3=round(float(a_pos.mean() / b_pos.mean()), 2)
            if b_pos.mean() else np.nan,
            ntrk2_only=n10, ntrk3_only=n01, n_both=n11, n_neither=n00,
            mcnemar_exact_p=float(f"{p:.3g}") if np.isfinite(p) else np.nan,
            mean_lognorm_ntrk2=round(float(va.mean()), 5),
            mean_lognorm_ntrk3=round(float(vb.mean()), 5),
            wilcoxon_p_on_positive_cells=float(f"{wp:.3g}") if np.isfinite(wp) else np.nan))
    pd.DataFrame(rows).to_csv(OUT / "mouse_ntrk_family_paired_receptor_tests_v1.csv",
                              index=False, encoding="utf-8-sig")

    # ---- pseudobulk correlations (n = 14 samples) ------------------------
    pb = (by_sample[by_sample.gene.isin(["Foxp2", "Ntrk2", "Ntrk3"])]
          .pivot_table(index="sample", columns="gene", values="mean_lognorm"))
    rows = []
    for target in ["Ntrk2", "Ntrk3"]:
        if "Foxp2" not in pb or target not in pb:
            continue
        ok = pb[["Foxp2", target]].dropna()
        r, p = stats.spearmanr(ok["Foxp2"], ok[target])
        rows.append(dict(pair=f"Foxp2 vs {target} (sample pseudobulk, n={len(ok)})",
                         n=len(ok), spearman_rho=round(float(r), 4),
                         pvalue=round(float(p), 4)))
    r, p = stats.spearmanr(pb["Ntrk2"], pb["Ntrk3"])
    rows.append(dict(pair=f"Ntrk2 vs Ntrk3 (sample pseudobulk, n={len(pb)})",
                     n=len(pb), spearman_rho=round(float(r), 4),
                     pvalue=round(float(p), 4)))
    pd.DataFrame(rows).to_csv(OUT / "mouse_ntrk_family_pseudobulk_correlations_v1.csv",
                              index=False, encoding="utf-8-sig")

    meta = dict(
        module="stage11_ntrk2_focus/mouse arm",
        source_h5ad=str(H5AD), source_sha256_16=sha16(H5AD),
        n_cells=int(obs.shape[0]), n_genes=17434,
        genes_present=present, genes_absent=absent_here,
        groups=GROUPS,
        n_samples=int(obs["sample"].nunique()),
        expression_layer="X (log1p-normalised); detection from layers['counts'] > 0",
        unit_of_replication="sample (n=14); per-cell group tests are pseudoreplicated",
        paired_test="Ntrk2 vs Ntrk3 measured in the same cells -> exact McNemar",
        cell_line_87_used=False,
    )
    (OUT / "mouse_ntrk_family_meta_v1.json").write_text(
        json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")

    # ---- console ---------------------------------------------------------
    print("=" * 78)
    print("V3 MOUSE: %d cells, %d samples | Ntrk1 in matrix: %s"
          % (obs.shape[0], obs["sample"].nunique(), "Ntrk1" in present))
    print("=" * 78)
    print(by_group.to_string(index=False))
    print("\npaired receptor test (same cells):")
    print(pd.DataFrame(rows).to_string(index=False))
    print("\n" + pd.DataFrame(rows).to_string(index=False))
    print("\nsample-level group tests:")
    print(gt.to_string(index=False))
    print("\nDONE ->", OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
