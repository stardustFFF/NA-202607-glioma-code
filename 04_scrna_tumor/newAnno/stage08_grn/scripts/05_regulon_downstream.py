#!/usr/bin/env python
"""05_regulon_downstream.py -- SCENIC step 4 (V3, stage08_grn).

Turns the per-cell AUCell matrix into the tables the project needs:

  1. regulon activity by (cell type x stage)
  2. malignant-compartment stage dynamics (Wildtype -> CIN -> Treat -> Relapse)
  3. TF out-degree hub ranking of the GRNBoost2 network itself
  4. AP-1 hub verdict  (the claim "AP-1 hub (Fos/Atf3/Jun)" is either supported
     or retracted on the two independent definitions above)
  5. depth / CNV covariate check on regulon activity

Inputs
  newAnno/stage08_grn/outputs/aucell/aucell_regulon_activity.parquet
  newAnno/stage08_grn/outputs/regulons/regulons_summary.tsv
  newAnno/stage08_grn/outputs/grn/adjacencies.tsv
  newAnno/stage01_qc_integration/outputs/rds/scvi_gpu_final.h5ad   (obs only)

Outputs -> newAnno/stage08_grn/outputs/tables/
"""
from __future__ import annotations

import json
import platform
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy
from scipy import stats

PROJECT_ROOT = Path(__file__).resolve().parents[3]
STAGE = PROJECT_ROOT / "newAnno" / "stage08_grn"
AUC_PARQUET = STAGE / "outputs" / "aucell" / "aucell_regulon_activity.parquet"
REG_SUMMARY = STAGE / "outputs" / "regulons" / "regulons_summary.tsv"
ADJ = STAGE / "outputs" / "grn" / "adjacencies.tsv"
H5AD = PROJECT_ROOT / "newAnno" / "stage01_qc_integration" / "outputs" / "rds" / "scvi_gpu_final.h5ad"
OUT = STAGE / "outputs" / "tables"

OBS_COLS = ["cell_type_refined", "group", "sample", "leiden", "is_malignant",
            "total_counts", "n_genes", "pct_counts_mt", "cnv_score"]
GROUP_ORDER = ["Wildtype", "CIN", "Treat", "Relapse"]

# AP-1 (activating protein-1) complex members, mouse symbols: Fos/Jun/Atf/Maf families.
AP1_TFS = ["Fos", "Fosb", "Fosl1", "Fosl2", "Jun", "Junb", "Jund", "Jdp2",
           "Atf1", "Atf2", "Atf3", "Atf4", "Atf5", "Atf6", "Atf7", "Atfx",
           "Batf", "Batf2", "Batf3", "Maf", "Mafa", "Mafb", "Mafg", "Mafk", "Maff",
           "Nfatc1", "Nfatc2", "Nfatc3", "Nfatc4"]


def read_obs(path: Path, cols: list[str]) -> pd.DataFrame:
    out = {}
    with h5py.File(path, "r") as f:
        for col in cols:
            g = f["obs"][col]
            if isinstance(g, h5py.Group):                      # categorical
                cats = np.array([c.decode() if isinstance(c, bytes) else str(c)
                                 for c in g["categories"][:]], dtype=object)
                out[col] = cats[g["codes"][:]]
            else:
                v = g[:]
                out[col] = np.array([c.decode() if isinstance(c, bytes) else c
                                     for c in v], dtype=object)
        idx = f["obs"]["_index"][:]
    idx = np.array([c.decode() if isinstance(c, bytes) else c for c in idx], dtype=object)
    return pd.DataFrame(out, index=idx)


def cliffs_delta(a: np.ndarray, b: np.ndarray) -> float:
    """Rank-biserial effect size in [-1, 1]; positive = a > b."""
    if len(a) == 0 or len(b) == 0:
        return np.nan
    u = stats.mannwhitneyu(a, b, alternative="two-sided").statistic
    return float(2 * u / (len(a) * len(b)) - 1)


def bh(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    ok = np.isfinite(p)
    q = np.full_like(p, np.nan)
    if ok.sum() == 0:
        return q
    idx = np.argsort(p[ok])
    n = ok.sum()
    ranked = p[ok][idx] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    tmp = np.empty(n)
    tmp[idx] = np.clip(ranked, 0, 1)
    q[ok] = tmp
    return q


def main() -> None:
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)

    auc = pd.read_parquet(AUC_PARQUET)
    bc = auc.pop("barcode").astype(str).values
    regulons = list(auc.columns)
    auc.index = bc
    print(f"auc matrix: {auc.shape[0]:,} cells x {auc.shape[1]} regulons")

    obs = read_obs(H5AD, OBS_COLS)
    obs = obs.loc[obs.index.intersection(bc)]
    auc = auc.loc[obs.index]
    print("groups:", dict(obs["group"].value_counts()))
    print("cell types:", obs["cell_type_refined"].nunique())

    # ---- 1. regulon activity by cell type x stage -----------------------------
    reg_arr = auc.values.astype(np.float64)
    ct = obs["cell_type_refined"].values
    grp = obs["group"].values
    recs = []
    for (c, g), sub in pd.DataFrame({"i": np.arange(len(ct)), "c": ct, "g": grp}).groupby(["c", "g"], observed=True):
        m = reg_arr[sub["i"].values]
        recs.append(pd.DataFrame({
            "cell_type_refined": c, "group": g, "n_cells": len(sub),
            "regulon": regulons,
            "mean_auc": m.mean(axis=0), "median_auc": np.median(m, axis=0),
            "sd_auc": m.std(axis=0, ddof=1),
        }))
    by_ct = pd.concat(recs, ignore_index=True)
    by_ct.to_csv(OUT / "regulon_activity_by_celltype_stage.csv", index=False)
    print(f"wrote regulon_activity_by_celltype_stage.csv ({len(by_ct):,} rows)")

    # ---- 2. malignant-compartment stage dynamics ------------------------------
    mal = np.array([str(x).lower() in ("true", "1") for x in obs["is_malignant"].values], dtype=bool)
    mm = reg_arr[mal]
    mg = grp[mal]
    rows = []
    for r, name in enumerate(regulons):
        v = mm[:, r]
        per = {}
        for g in GROUP_ORDER:
            sel = v[mg == g]
            per[g] = (float(np.mean(sel)) if len(sel) else np.nan, int(len(sel)))
        wt, rl = v[mg == "Wildtype"], v[mg == "Relapse"]
        if len(wt) and len(rl):
            p = stats.mannwhitneyu(rl, wt, alternative="two-sided").pvalue
            d = cliffs_delta(rl, wt)
        else:
            p, d = np.nan, np.nan
        rows.append({
            "regulon": name,
            **{f"mean_{g}": per[g][0] for g in GROUP_ORDER},
            **{f"n_{g}": per[g][1] for g in GROUP_ORDER},
            "delta_relapse_minus_wt": per["Relapse"][0] - per["Wildtype"][0],
            "cliffs_delta_relapse_vs_wt": d, "p_mannwhitney": p,
        })
    dyn = pd.DataFrame(rows)
    dyn["q_mannwhitney"] = bh(dyn["p_mannwhitney"].values)
    dyn["abs_cliffs_delta"] = dyn["cliffs_delta_relapse_vs_wt"].abs()
    dyn = dyn.sort_values("abs_cliffs_delta", ascending=False, na_position="last")
    dyn.to_csv(OUT / "regulon_dynamics_malignant.csv", index=False)
    print(f"wrote regulon_dynamics_malignant.csv ({len(dyn)} regulons, malignant n={mal.sum():,})")

    # ---- 3. TF out-degree hub ranking of the GRN itself -----------------------
    adj = pd.read_csv(ADJ, sep="\t", usecols=["TF", "target", "importance"])
    hub = adj.groupby("TF").agg(
        n_targets=("target", "size"),
        sum_importance=("importance", "sum"),
        max_importance=("importance", "max"),
    ).reset_index()
    hub["rank_n_targets"] = hub["n_targets"].rank(ascending=False, method="min").astype(int)
    hub["rank_sum_importance"] = hub["sum_importance"].rank(ascending=False, method="min").astype(int)
    hub["is_ap1"] = hub["TF"].isin(AP1_TFS)
    hub = hub.sort_values("n_targets", ascending=False)
    hub.to_csv(OUT / "tf_network_hubs.csv", index=False)
    print(f"wrote tf_network_hubs.csv ({len(hub)} TFs, {len(adj):,} edges)")

    # ---- 4. AP-1 hub verdict --------------------------------------------------
    rsum = pd.read_csv(REG_SUMMARY, sep="\t")
    act = (by_ct[by_ct["cell_type_refined"] == "Malignant"]
           .groupby("regulon")["mean_auc"].mean().rename("malignant_mean_auc"))
    verdict = hub[hub["is_ap1"]].copy()
    verdict = verdict.merge(rsum, on="TF", how="left")
    verdict = verdict.merge(dyn[["regulon", "delta_relapse_minus_wt", "cliffs_delta_relapse_vs_wt",
                                 "q_mannwhitney", "mean_Wildtype", "mean_Relapse"]],
                            left_on="TF", right_on="regulon", how="left").drop(columns="regulon")
    verdict["malignant_mean_auc"] = verdict["TF"].map(act)
    verdict["rank_regulon_malignant_auc"] = verdict["malignant_mean_auc"].rank(ascending=False, method="min")
    verdict["rank_delta_relapse"] = verdict["delta_relapse_minus_wt"].rank(ascending=False, method="min")
    verdict = verdict.sort_values("rank_n_targets")
    verdict.to_csv(OUT / "ap1_hub_report.csv", index=False)
    print(f"wrote ap1_hub_report.csv ({len(verdict)} AP-1 family TFs)")

    # ---- 5. depth / CNV covariate check --------------------------------------
    covariates = ["total_counts", "n_genes", "pct_counts_mt", "cnv_score"]
    cov = obs[covariates].apply(pd.to_numeric, errors="coerce")
    covrows = []
    for c in covariates:
        v = cov[c].values
        ok = np.isfinite(v)
        for r, name in enumerate(regulons):
            rho = stats.spearmanr(reg_arr[ok, r], v[ok]).statistic
            covrows.append({"regulon": name, "covariate": c, "spearman_rho": rho, "n_cells": int(ok.sum())})
    covdf = pd.DataFrame(covrows)
    covdf.to_csv(OUT / "regulon_activity_depth_covariate.csv", index=False)
    print("wrote regulon_activity_depth_covariate.csv")

    meta = {
        "script": "newAnno/stage08_grn/scripts/05_regulon_downstream.py",
        "inputs": {
            "aucell": str(AUC_PARQUET.relative_to(PROJECT_ROOT)).replace("\\", "/"),
            "adjacencies": str(ADJ.relative_to(PROJECT_ROOT)).replace("\\", "/"),
            "h5ad_obs": str(H5AD.relative_to(PROJECT_ROOT)).replace("\\", "/"),
        },
        "n_cells": int(len(obs)), "n_regulons": len(regulons), "n_edges": int(len(adj)),
        "n_tfs": int(len(hub)), "n_malignant": int(mal.sum()),
        "group_order": GROUP_ORDER,
        "python": sys.version.split()[0], "platform": platform.platform(),
        "pandas": pd.__version__, "numpy": np.__version__, "scipy": scipy.__version__,
        "runtime_min": round((time.time() - t0) / 60, 1),
    }
    (STAGE / "outputs" / "regulon_downstream_meta.json").write_text(json.dumps(meta, indent=2))
    print(f"done in {meta['runtime_min']} min")


if __name__ == "__main__":
    main()
