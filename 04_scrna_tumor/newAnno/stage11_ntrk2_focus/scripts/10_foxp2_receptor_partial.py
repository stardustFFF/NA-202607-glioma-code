#!/usr/bin/env python
"""
fig6 support (human arm, step 3): receptor attribution for the FOXP2 - neurotrophic
axis, and the ligand gate that decides which receptor is an actionable axis.

Why this step exists
  Step 09 compared the three receptors to the neurotrophic programme and to FOXP2
  and found NTRK3 carrying the programme linkage and NTRK2 carrying the FOXP2
  linkage (marginal correlations). Two objections decide whether that split is
  real or an artefact:

  (a) Collinearity. NTRK2 and NTRK3 are co-expressed (r = 0.50 GLASS / 0.77 CGGA),
      so a marginal correlation cannot say which receptor FOXP2 is actually
      tracking. This script therefore reports the ASYMMETRY of the two partial
      correlations, r(FOXP2, NTRK2 | NTRK3) - r(FOXP2, NTRK3 | NTRK2), which is
      the quantity that distinguishes "FOXP2 tracks NTRK2" from "FOXP2 tracks
      NTRK3" from "FOXP2 tracks the shared module".

  (b) Mediation by the ligand. FOXP2 could be tracking NTRK2 only because BDNF
      and NTRK2 co-vary. r(FOXP2, NTRK2 | BDNF) is reported for that reason.
      (r(FOXP2, NTRK2) unaffected by conditioning on BDNF while r(FOXP2, BDNF) is
      ~0 means NTRK2 is the carrier, not the ligand.)

  Separately, the ligand gate: a receptor whose cognate ligand is not expressed in
  the same tumour is not a signalling axis. Detection and receptor+ligand
  co-detection are computed per receptor and per single ligand. The NTRK2 ligand
  union (BDNF|NTF4) is reported but FLAGGED, because a union inflates
  co-detection relative to the single-ligand rows for NTRK1 and NTRK3.

Cohorts (read from step 08's extraction, not from the raw matrices)
  human_GLASS    419 samples with the panel present; 177 primary/recurrence pairs
  human_CGGA693  693 samples; NTf4 is absent from this matrix

Sensitivity
  GLASS is longitudinal, so samples are not independent (a patient can contribute a
  primary and one or more recurrences). Every statistic is therefore also computed
  on one seeded sample per patient (scale = one_per_patient).

Adjustment
  raw        = log2(value + 1), z-scored per gene
  neural_adj = the same, residualised on neural-content score + log2 library size

Result-changing parameters
  N_BOOT = 3000 patient/sample-level bootstrap for the asymmetry CI, SEED = 20261001
  detection threshold: stored value > 1 (TPM for GLASS, RSEM expected count for
  CGGA - the two cohorts are NOT on an identical scale, so cross-cohort
  comparisons of the ligand gate are reported per cohort and never pooled)

No cell-line "87" data is read or produced.

Outputs -> newAnno/results/tables/ntrk2_focus_v1/human_layer_v1/
  human_foxp2_receptor_partial_v1.csv   marginal / partial / asymmetry statistics
  human_ligand_gate_v1.csv              per-gene detection and receptor+ligand
                                        co-detection, union rows flagged
  human_foxp2_receptor_partial_meta_v1.json
"""

from __future__ import annotations

import json
import pathlib
import sys

import numpy as np
import pandas as pd
import scipy
from scipy import stats

OUT = pathlib.Path(r"D:\wisp-sci\ScMice\newAnno\results\tables\ntrk2_focus_v1\human_layer_v1")
PANEL = {"human_GLASS": ("glass_panel_samples_v1.csv", "glass_sample_metadata_v1.csv", "TPM"),
         "human_CGGA693": ("cgga693_panel_samples_v1.csv", "cgga693_sample_metadata_v1.csv",
                           "RSEM expected count")}
SCORES = "human_program_sample_scores_v1.csv"

RECEPTORS = ["NTRK1", "NTRK2", "NTRK3"]
LIGAND_OF = {"NTRK1": ["NGF"], "NTRK2": ["BDNF", "NTF4"], "NTRK3": ["NTF3"]}
LIGANDS = ["NGF", "BDNF", "NTF3", "NTF4"]

N_BOOT = 3000
SEED = 20261001
THRESHOLD = 1.0


def zscore(df: pd.DataFrame) -> pd.DataFrame:
    """log2(x+1) then z-score each gene."""
    lg = np.log2(df + 1.0)
    return (lg - lg.mean()) / lg.std()


def residualise(Z: pd.DataFrame, cov: np.ndarray) -> pd.DataFrame:
    D = np.column_stack([np.ones(len(cov)), cov])
    return pd.DataFrame({g: Z[g].values - D @ np.linalg.lstsq(D, Z[g].values, rcond=None)[0]
                         for g in Z.columns}, index=Z.index)


def partial_r(x: np.ndarray, y: np.ndarray, ctrl: np.ndarray | None) -> float:
    if ctrl is None or np.size(ctrl) == 0:
        return float(stats.pearsonr(x, y)[0])
    C = np.asarray(ctrl, float)
    if C.ndim == 1:
        C = C[:, None]
    return float(partial_r(x - _proj(x, C), y - _proj(y, C), None))


def _proj(y: np.ndarray, C: np.ndarray) -> np.ndarray:
    D = np.column_stack([np.ones(len(y)), C])
    return D @ np.linalg.lstsq(D, y, rcond=None)[0]


def asymmetry(R: pd.DataFrame) -> float:
    """r(FOXP2,NTRK2|NTRK3) - r(FOXP2,NTRK3|NTRK2). Positive => FOXP2 tracks NTRK2."""
    a = partial_r(R.FOXP2.values, R.NTRK2.values, R[["NTRK3"]].values)
    b = partial_r(R.FOXP2.values, R.NTRK3.values, R[["NTRK2"]].values)
    return a - b


def boot_asymmetry(R: pd.DataFrame, n_boot: int, seed: int) -> tuple[float, float, float]:
    rng = np.random.default_rng(seed)
    n = len(R)
    vals = np.empty(n_boot)
    Arr = R.to_numpy()
    idx_all = rng.integers(0, n, size=(n_boot, n))
    for i in range(n_boot):
        s = Arr[idx_all[i]]
        sub = pd.DataFrame(s, columns=R.columns)
        vals[i] = partial_r(sub.FOXP2.values, sub.NTRK2.values, sub[["NTRK3"]].values) - \
            partial_r(sub.FOXP2.values, sub.NTRK3.values, sub[["NTRK2"]].values)
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return float(np.median(vals)), float(lo), float(hi)


def main() -> None:
    rows: list[dict] = []
    gate: list[dict] = []
    meta: dict = {"module": "stage11_ntrk2_focus/human arm, step 3 (FOXP2 receptor attribution + ligand gate)",
                  "reads": [SCORES] + [v[0] for v in PANEL.values()] + [v[1] for v in PANEL.values()],
                  "env": {"python": sys.version.split()[0], "pandas": pd.__version__,
                          "numpy": np.__version__, "scipy": scipy.__version__},
                  "n_boot": N_BOOT, "seed": SEED, "detection_threshold": f"stored value > {THRESHOLD}",
                  "scales": ["all", "one_per_patient (GLASS only)"],
                  "adjustments": ["raw", "neural_adj (neural-content score + log2 library size)"],
                  "cell_line_87_used": False,
                  "caveats": [
                      "the ligand gate threshold is applied to stored values: TPM for GLASS, RSEM expected count for CGGA, so the two cohorts are not on an identical scale and are never pooled",
                      "the BDNF|NTF4 union row for NTRK2 inflates co-detection relative to the NTRK3-NTF3 single-ligand row and is flagged in the table",
                      "asymmetry is a within-cohort contrast of two partial correlations and is not a p-value; the bootstrap CI is the reported interval",
                  ]}
    scores = pd.read_csv(OUT / SCORES)

    for cohort, (panel_f, meta_f, unit) in PANEL.items():
        X = pd.read_csv(OUT / panel_f, index_col=0)
        X.columns = [c.strip() for c in X.columns]
        X.index = X.index.astype(str)
        md = pd.read_csv(OUT / meta_f)
        sc = scores[scores.cohort == cohort][["sample", "neural_z", "lib_z"]].copy()
        sc["sample"] = sc["sample"].astype(str)
        M = sc.join(X, on="sample", how="inner")
        genes = [g for g in ["FOXP2"] + RECEPTORS + LIGANDS if g in M.columns]
        meta.setdefault("matched_samples", {})[cohort] = int(len(M))
        meta.setdefault("panel_genes_used", {})[cohort] = genes
        meta.setdefault("gene_absent", {})[cohort] = [g for g in ["FOXP2"] + RECEPTORS + LIGANDS
                                                      if g not in M.columns]

        cov = M[["neural_z", "lib_z"]].to_numpy(float)
        Zraw = zscore(M[genes])
        Zadj = residualise(Zraw, cov)

        # ---------------- scales ----------------
        scales: dict[str, np.ndarray | None] = {"all": None}
        if "case_barcode" in md.columns:
            mm = md[["sample_barcode", "case_barcode"]].copy()
            mm["sample_barcode"] = mm["sample_barcode"].astype(str)
            key = mm.drop_duplicates("sample_barcode").set_index("sample_barcode")["case_barcode"]
            lab = M["sample"].astype(str).map(key)  # M.index is a RangeIndex, not barcodes
            if lab.notna().any():
                keep = (pd.DataFrame({"lab": lab.values, "s": np.arange(len(lab))})
                        .dropna().sample(frac=1.0, random_state=SEED)
                        .drop_duplicates("lab")["s"].to_numpy())
                keep = np.sort(keep)
                scales["one_per_patient"] = keep
                meta.setdefault("scale_n", {})[cohort] = {"all": int(len(M)),
                                                          "one_per_patient": int(len(keep))}

        for scale, idx in scales.items():
            Zs = {"raw": Zraw if idx is None else Zraw.iloc[idx],
                  "neural_adj": Zadj if idx is None else Zadj.iloc[idx]}
            for adj, R in Zs.items():
                n = len(R)
                # marginal (only genes actually present: NTF4 is absent from CGGA)
                for g in [x for x in RECEPTORS + LIGANDS if x in R.columns]:
                    rows.append(dict(cohort=cohort, scale=scale, adjustment=adj, analysis="marginal",
                                     target="FOXP2", gene=g, controls="", n=n,
                                     statistic="pearson_r",
                                     value=float(stats.pearsonr(R.FOXP2, R[g])[0]),
                                     ci_lo=np.nan, ci_hi=np.nan))
                    rows.append(dict(cohort=cohort, scale=scale, adjustment=adj, analysis="marginal",
                                     target="FOXP2", gene=g, controls="", n=n,
                                     statistic="spearman_rho",
                                     value=float(stats.spearmanr(R.FOXP2, R[g])[0]),
                                     ci_lo=np.nan, ci_hi=np.nan))
                # partial: FOXP2 ~ each receptor, controlling siblings and ligand
                for g in RECEPTORS:
                    for ctrl in [["NTRK3"] if g == "NTRK2" else ["NTRK2"],
                                 LIGAND_OF[g], ["BDNF", "NTRK3"]]:
                        ctrl = [c for c in ctrl if c in R.columns and c != g]
                        if not ctrl:
                            continue
                        rows.append(dict(cohort=cohort, scale=scale, adjustment=adj,
                                         analysis="partial", target="FOXP2", gene=g,
                                         controls="+".join(ctrl), n=n, statistic="pearson_r_partial",
                                         value=partial_r(R.FOXP2.values, R[g].values, R[ctrl].values),
                                         ci_lo=np.nan, ci_hi=np.nan))
                # asymmetry with bootstrap CI (only on the full-sample scale in raw+adj)
                med, lo, hi = boot_asymmetry(R, N_BOOT, SEED)
                rows.append(dict(cohort=cohort, scale=scale, adjustment=adj, analysis="asymmetry",
                                 target="FOXP2", gene="NTRK2_vs_NTRK3",
                                 controls="each_other", n=n, statistic="asymmetry_index",
                                 value=asymmetry(R), ci_lo=lo, ci_hi=hi))

        # ---------------- ligand gate ----------------
        det = (X > THRESHOLD)
        for g in [x for x in RECEPTORS + LIGANDS if x in X.columns]:
            gate.append(dict(cohort=cohort, unit=unit, element=g, kind="gene",
                             ligand_set="", detection_pct=float(det[g].mean() * 100),
                             joint_pct=float("nan"), among_receptor_pct=float("nan"),
                             n=int(len(det)), union_flag=False))
        for r in RECEPTORS:
            avail = [l for l in LIGAND_OF[r] if l in X.columns]
            if r not in X.columns or not avail:
                continue
            # one row per SINGLE ligand (the fair comparison), plus a flagged union row.
            # A union must never be compared against another receptor's single ligand.
            combos = [(l, [l], False) for l in avail]
            if len(avail) > 1:
                combos.append(("|".join(avail), avail, True))
            for ligset, ligs, flag in combos:
                L = det[ligs].any(axis=1)
                nrec = int(det[r].sum())
                gate.append(dict(cohort=cohort, unit=unit, element=r,
                                 kind="receptor_plus_ligand", ligand_set=ligset,
                                 detection_pct=float("nan"),
                                 joint_pct=float((det[r] & L).mean() * 100),
                                 among_receptor_pct=float((det[r] & L).sum() / nrec * 100),
                                 n=nrec, union_flag=bool(flag)))

    pd.DataFrame(rows).to_csv(OUT / "human_foxp2_receptor_partial_v1.csv", index=False,
                              float_format="%.6g", lineterminator="\n")
    pd.DataFrame(gate).to_csv(OUT / "human_ligand_gate_v1.csv", index=False,
                              float_format="%.4f", lineterminator="\n")
    with open(OUT / "human_foxp2_receptor_partial_meta_v1.json", "w", encoding="utf-8") as fh:
        json.dump(meta, fh, indent=2, ensure_ascii=False)
        fh.write("\n")

    d = pd.DataFrame(rows)
    for cohort in PANEL:
        sub = d[(d.cohort == cohort) & (d.analysis == "asymmetry") & (d.scale == "all")]
        for _, r in sub.iterrows():
            print(f"{cohort:<15} asymmetry {r.adjustment:<11} {r.value:+.3f} "
                  f"[{r.ci_lo:+.3f}, {r.ci_hi:+.3f}]  n={r.n}")
    print(f"\nDONE -> {OUT}")


if __name__ == "__main__":
    main()
