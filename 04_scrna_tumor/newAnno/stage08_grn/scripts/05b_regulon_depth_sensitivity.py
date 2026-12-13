"""05b — does the malignant Relapse-vs-Wildtype regulon shift survive sequencing-depth matching?

Script 05 reports, per regulon, the Cliff's delta of AUCell activity between the malignant
cells of Relapse and Wildtype. Those two stages differ in depth (median n_genes and
total_counts), and regulon AUC correlates with depth (script 05, regulon_activity_depth_
covariate.csv: median |Spearman rho| ~ 0.31 for n_genes / total_counts). This script
re-estimates every delta inside a depth stratum that both stages share, so the top-20
"Relapse program" of the figure can be quoted with or without that caveat.

Two strata are used, both defined on the malignant cells of the two stages only:
  n_genes      cells inside the overlap of the two stages' 10th-90th percentile n_genes range
  depth        the same construction on n_genes AND total_counts simultaneously

Inputs : newAnno/stage08_grn/outputs/aucell/aucell_regulon_activity.parquet
         newAnno/stage08_grn/outputs/tables/regulon_dynamics_malignant.csv
         newAnno/stage01_qc_integration/outputs/rds/scvi_gpu_final.h5ad   (obs)
Outputs: newAnno/stage08_grn/outputs/tables/regulon_depth_matched_sensitivity.csv
         newAnno/stage08_grn/outputs/tables/regulon_depth_matched_summary.csv
Run from the project root:
  S:\\python\\python.exe newAnno/stage08_grn/scripts/05b_regulon_depth_sensitivity.py
"""
import sys
import time
from importlib import import_module
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
_r5 = import_module("05_regulon_downstream")          # read_obs / cliffs_delta definitions

PROJECT_ROOT = Path(__file__).resolve().parents[3]
STAGE = PROJECT_ROOT / "newAnno" / "stage08_grn"
AUC_PARQUET = STAGE / "outputs" / "aucell" / "aucell_regulon_activity.parquet"
DYN = STAGE / "outputs" / "tables" / "regulon_dynamics_malignant.csv"
H5AD = PROJECT_ROOT / "newAnno" / "stage01_qc_integration" / "outputs" / "rds" / "scvi_gpu_final.h5ad"
OUT = STAGE / "outputs" / "tables"
OBS_COLS = ["cell_type_refined", "group", "n_genes", "total_counts", "pct_counts_mt"]
AP1_TFS = ["Jun", "Jund", "Junb", "Fos", "Fosb", "Fosl1", "Fosl2", "Atf1", "Atf2", "Atf3",
           "Atf4", "Atf5", "Atf6", "Atf7", "Batf", "Batf3", "Maf", "Mafa", "Mafb", "Mafg",
           "Mafk", "Maff", "Nfatc1", "Nfatc2", "Nfatc3", "Jdp2"]
TOP_N = 20


def in_range(v: np.ndarray, ref: np.ndarray, q=(0.10, 0.90)) -> tuple[float, float]:
    lo, hi = np.quantile(ref, q)
    return float(lo), float(hi)


def deltas(mat: pd.DataFrame, is_first: np.ndarray) -> np.ndarray:
    """Cliff's delta (first vs second group) for every regulon column, tie-corrected."""
    r = stats.rankdata(mat.values, axis=0)                    # average ranks, ties shared
    n1, n2 = int(is_first.sum()), int((~is_first).sum())
    u = r[is_first].sum(axis=0) - n1 * (n1 + 1) / 2
    return 2 * u / (n1 * n2) - 1


def main() -> None:
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)

    auc = pd.read_parquet(AUC_PARQUET)
    bc = auc.pop("barcode").astype(str).values
    auc.index = bc
    obs = _r5.read_obs(H5AD, OBS_COLS)
    obs = obs.loc[obs.index.intersection(bc)]
    auc = auc.loc[obs.index]

    mal = obs["cell_type_refined"].values == "Malignant"
    keep = mal & obs["group"].isin(["Wildtype", "Relapse"]).values
    a = auc.loc[keep]
    o = obs.loc[keep]
    print(f"malignant Wildtype+Relapse cells: {len(o):,} "
          f"(WT {int((o['group'] == 'Wildtype').sum()):,} / "
          f"Relapse {int((o['group'] == 'Relapse').sum()):,})")

    dyn = pd.read_csv(DYN)
    all_delta = dyn.set_index("regulon")["cliffs_delta_relapse_vs_wt"].reindex(auc.columns).values

    strata = {}
    ng = o["n_genes"].values.astype(float)
    tc = o["total_counts"].values.astype(float)
    for stage in ("Wildtype", "Relapse"):
        s = (o["group"] == stage).values
        print(f"  {stage}: n_genes median {np.median(ng[s]):.0f} "
              f"[{np.quantile(ng[s], 0.10):.0f}-{np.quantile(ng[s], 0.90):.0f}], "
              f"total_counts median {np.median(tc[s]):.0f} "
              f"[{np.quantile(tc[s], 0.10):.0f}-{np.quantile(tc[s], 0.90):.0f}]")
    wt, rel = (o["group"] == "Wildtype").values, (o["group"] == "Relapse").values

    def shared(x: np.ndarray, q: tuple[float, float]) -> tuple[float, float]:
        lo = max(in_range(x, x[wt], q)[0], in_range(x, x[rel], q)[0])
        hi = min(in_range(x, x[wt], q)[1], in_range(x, x[rel], q)[1])
        return lo, hi

    ng_lo, ng_hi = shared(ng, (0.10, 0.90))
    tc_lo, tc_hi = shared(tc, (0.10, 0.90))
    iq_ng = shared(ng, (0.25, 0.75))
    iq_tc = shared(tc, (0.25, 0.75))
    strata["n_genes"] = (ng >= ng_lo) & (ng <= ng_hi)
    strata["depth"] = strata["n_genes"] & (tc >= tc_lo) & (tc <= tc_hi)
    strata["depth_iqr"] = ((ng >= iq_ng[0]) & (ng <= iq_ng[1])
                           & (tc >= iq_tc[0]) & (tc <= iq_tc[1]))
    print(f"shared n_genes range [{ng_lo:.0f}, {ng_hi:.0f}], "
          f"shared total_counts range [{tc_lo:.0f}, {tc_hi:.0f}]")
    print(f"IQR-shared n_genes [{iq_ng[0]:.0f}, {iq_ng[1]:.0f}], "
          f"total_counts [{iq_tc[0]:.0f}, {iq_tc[1]:.0f}]")

    res = pd.DataFrame({"regulon": auc.columns, "cliffs_delta_all": all_delta})
    summary = []
    for name, mask in strata.items():
        sub, sub_obs = a.loc[mask], o.loc[mask]
        is_wt = (sub_obs["group"] == "Wildtype").values
        d = deltas(sub, ~is_wt)          # positive = Relapse > Wildtype, as in script 05
        res[f"cliffs_delta_matched_{name}"] = d
        res[f"n_Wildtype_matched_{name}"] = int(is_wt.sum())
        res[f"n_Relapse_matched_{name}"] = int((~is_wt).sum())
        ok = np.isfinite(d) & np.isfinite(all_delta)
        rho = stats.spearmanr(all_delta[ok], d[ok]).statistic
        if rho < 0:      # guard against the Relapse/Wildtype sign convention being flipped
            raise SystemExit(f"stratum {name}: matched delta anticorrelates with the script-05 "
                             f"delta (rho = {rho:.3f}); check the reference group")
        d_s = pd.Series(d, index=res.regulon)
        top_all = set(res.nlargest(TOP_N, "cliffs_delta_all").regulon)
        top_m = set(d_s.nlargest(TOP_N).index)
        summary.append(dict(stratum=name, n_cells=int(mask.sum()),
                            n_Wildtype=int(is_wt.sum()), n_Relapse=int((~is_wt).sum()),
                            median_abs_delta_all=float(np.nanmedian(np.abs(all_delta))),
                            median_abs_delta_matched=float(np.nanmedian(np.abs(d))),
                            spearman_all_vs_matched=float(rho),
                            top20_overlap=len(top_all & top_m),
                            top20_same_sign=int(sum(np.sign(d_s[r]) ==
                                                    np.sign(all_delta[list(res.regulon).index(r)])
                                                    for r in top_all))))

    summ = pd.DataFrame(summary)
    res["rank_all"] = res.cliffs_delta_all.rank(ascending=False)
    res["rank_matched_depth"] = res.cliffs_delta_matched_depth.rank(ascending=False)
    res["sign_kept_depth"] = np.sign(res.cliffs_delta_all) == np.sign(res.cliffs_delta_matched_depth)
    res["in_top20_all"] = res.regulon.isin(res.nlargest(TOP_N, "cliffs_delta_all").regulon)
    res["in_top20_matched_depth"] = res.regulon.isin(res.nlargest(TOP_N, "cliffs_delta_matched_depth").regulon)
    res = res.sort_values("cliffs_delta_all", ascending=False)

    res.to_csv(OUT / "regulon_depth_matched_sensitivity.csv", index=False)
    summ.to_csv(OUT / "regulon_depth_matched_summary.csv", index=False)

    print("\n=== summary ===")
    print(summ.to_string(index=False))
    print("\n=== AP-1 family: all vs depth-matched ===")
    ap = res[res.regulon.isin(AP1_TFS)][["regulon", "cliffs_delta_all",
                                         "cliffs_delta_matched_depth", "sign_kept_depth"]]
    print(ap.to_string(index=False))
    print(f"\ndone in {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
