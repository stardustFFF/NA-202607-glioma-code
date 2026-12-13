#!/usr/bin/env python
"""
fig6 support (human arm, step 2): receptor head-to-head on the receptor-stripped
NTRK signalling programme score (definition A) and the three ligand-receptor axes
(definition B), in GLASS (paired primary -> recurrence) and CGGA 693 (independent).

Both definitions are computed in parallel and reported side by side, so no single
score definition can carry the conclusion (user choice C, 2026-10-01).

Programme score (definition A) -- non-circular, externally pre-specified
  set = Reactome SIGNALING_BY_NTRKS genes present in the cohort
        MINUS the receptors {NTRK1,NTRK2,NTRK3}
        MINUS the ligands  {NGF,BDNF,NTF3,NTF4}
  score = mean z-score of the remaining genes (per cohort, z over all samples on
  log2(normalised expression)). Because the receptors are removed, regressing the
  score on receptor abundance is a legitimate head-to-head rather than a tautology.

Ligand-receptor axes (definition B)
  NGF-NTRK1, BDNF/NTF4-NTRK2, NTF3-NTRK3
  axis score = min(z(receptor), z(ligand)); NTRK2 uses the ligand union (max z of
  BDNF, NTF4). min() encodes "both arms must be available for the axis to act".

Controls that are reported, not buried
  - expression-matched null: the same-size mean-z score from genes matched to the
    programme genes' expression bins, 1000 seeded permutations -> empirical p
  - neural-content score (26 neuronal/astro/oligo/myeloid markers) and log
    library size as confounders; every test is run raw AND adjusted, and both
    results are written out
  - receptor detection rate, so an untestable receptor cannot look "negative"

Head-to-head verdict rule (one rule, two separation branches, applied to every axis)
  winner = largest statistic, always. Separation of the winner from each sibling
  is established in one of two ways, according to which statistic the axis is
  built on:
    - p-value branch (receptor detection rate, ligand availability, recurrence
      delta z): the winner must beat a sibling at BH-adjusted p<0.05, the family
      being the axis's receptor contrasts within the cohort (Fisher exact /
      McNemar / Wilcoxon as appropriate);
    - CI branch (programme linkage, FOXP2 link): the winner must beat a sibling
      with a patient-resampled bootstrap 95% CI on the difference that excludes
      zero. These axes therefore carry p=NaN and padj_BH=NaN in the head-to-head
      table by design; `boot_frac_hi_gt_lo` is their ordering-stability diagnostic.
  Beating both siblings makes the winner `supports` and both siblings `against`;
  beating only one makes the winner `supports` and only the beaten sibling
  `against`; otherwise the winner is `neutral`. Ties stay neutral instead of
  being forced.

No cell-line "87" data is read or produced anywhere in this module.

Outputs -> newAnno/results/tables/ntrk2_focus_v1/human_layer_v1/
  human_program_definition_v1.csv          the exact gene list used per cohort
  human_program_sample_scores_v1.csv       per sample: scores, z values, axes
  human_program_null_permutation_v1.csv    expression-matched null results
  human_ligand_receptor_axes_v1.csv        per-axis per-receptor statistics,
                                           incl. programme x receptor regression
  human_receptor_headtohead_v1.csv         the head-to-head contrast table
  human_receptor_axis_evidence_rows_v1.csv scorecard-schema rows (script 06 input)
  human_layer_analysis_meta_v1.json
"""

from __future__ import annotations

import json
import pathlib

import numpy as np
import pandas as pd
from scipy import stats

DIR = pathlib.Path(r"D:\wisp-sci\ScMice\newAnno\results\tables\ntrk2_focus_v1\human_layer_v1")
OUT6 = pathlib.Path(r"D:\wisp-sci\ScMice\newAnno\results\tables\ntrk2_focus_v1")

RECEPTORS = ["NTRK2", "NTRK1", "NTRK3"]
ROLE = {"NTRK2": "TrkB (BDNF/NTF4)", "NTRK1": "TrkA (NGF)", "NTRK3": "TrkC (NTF3)"}
LIGANDS = ["NGF", "BDNF", "NTF3", "NTF4"]
COGNATE = {"NTRK1": ["NGF"], "NTRK2": ["BDNF", "NTF4"], "NTRK3": ["NTF3"]}
N_BOOT = 3000
N_PERM = 1000
SEED = 20261001


# --------------------------------------------------------------------------- #
# helpers
# --------------------------------------------------------------------------- #
def bh(pvals) -> np.ndarray:
    p = np.asarray(pvals, float)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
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


def bh_map(keys, pvals):
    """BH-adjust a family and hand back a {key: padj} dict."""
    keys = list(keys)
    padj = bh([pvals[k] for k in keys])
    return {k: float(v) for k, v in zip(keys, padj)}


def pearson_r(x, y):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    m = np.isfinite(x) & np.isfinite(y)
    if m.sum() < 4:
        return np.nan, np.nan
    r = float(np.corrcoef(x[m], y[m])[0, 1])
    if not np.isfinite(r):
        return np.nan, np.nan
    t = r * np.sqrt((m.sum() - 2) / max(1e-12, 1 - r ** 2))
    return r, float(2 * stats.t.sf(abs(t), m.sum() - 2))


def spearman_r(x, y):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    m = np.isfinite(x) & np.isfinite(y)
    if m.sum() < 5:
        return np.nan
    rx = stats.rankdata(x[m])
    ry = stats.rankdata(y[m])
    r = float(np.corrcoef(rx, ry)[0, 1])
    return r if np.isfinite(r) else np.nan


def zscore(v: np.ndarray) -> np.ndarray:
    v = np.asarray(v, float)
    sd = np.nanstd(v, ddof=1)
    return (v - np.nanmean(v)) / sd if sd > 0 else np.full_like(v, np.nan)


def residualise(y: np.ndarray, conf: np.ndarray) -> np.ndarray:
    """Residual of y after OLS on [1, conf...], re-standardised."""
    m = np.isfinite(y) & np.isfinite(conf).all(axis=1)
    out = np.full(len(y), np.nan)
    if m.sum() < conf.shape[1] + 3:
        return out
    A = np.column_stack([np.ones(m.sum()), conf[m]])
    beta, *_ = np.linalg.lstsq(A, y[m], rcond=None)
    out[m] = y[m] - A @ beta
    return zscore(out)


def boot_median(x, n=N_BOOT, seed=SEED):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 3:
        return (np.nan, np.nan, np.nan, int(len(x)))
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(x), size=(n, len(x)))
    med = np.median(x[idx], axis=1)
    return (float(np.median(x)), float(np.quantile(med, .025)),
            float(np.quantile(med, .975)), int(len(x)))


def paired_delta_contrast(a, b, n=N_BOOT, seed=SEED):
    """Head-to-head on paired within-subject changes: a - b."""
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 5:
        return dict(n=int(m.sum()), median_diff=np.nan, ci_lo=np.nan, ci_hi=np.nan,
                    wilcoxon_p=np.nan, frac_a_gt_b=np.nan)
    diff = a[m] - b[m]
    med, lo, hi, nn = boot_median(diff, n=n, seed=seed)
    p = np.nan
    if m.sum() >= 8 and np.any(diff != 0):
        p = float(stats.wilcoxon(a[m], b[m]).pvalue)
    return dict(n=nn, median_diff=med, ci_lo=lo, ci_hi=hi, wilcoxon_p=p,
                frac_a_gt_b=float(np.mean(diff > 0)))


def unpaired_contrast(a, b, n=N_BOOT, seed=SEED):
    a = np.asarray(a, float); b = np.asarray(b, float)
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if len(a) < 3 or len(b) < 3:
        return dict(n_a=len(a), n_b=len(b), median_diff=np.nan, ci_lo=np.nan,
                    ci_hi=np.nan, mwu_p=np.nan, frac_a_gt_b=np.nan)
    rng = np.random.default_rng(seed)
    ia = rng.integers(0, len(a), size=(n, len(a)))
    ib = rng.integers(0, len(b), size=(n, len(b)))
    diff = np.median(a[ia], axis=1) - np.median(b[ib], axis=1)
    return dict(n_a=len(a), n_b=len(b),
                median_diff=float(np.median(a) - np.median(b)),
                ci_lo=float(np.quantile(diff, .025)), ci_hi=float(np.quantile(diff, .975)),
                mwu_p=float(stats.mannwhitneyu(a, b).pvalue),
                frac_a_gt_b=float(np.mean(a[:, None] > b[None, :])))


def mcnemar_exact(a_det: np.ndarray, b_det: np.ndarray):
    b = int(np.sum(a_det & ~b_det))
    c = int(np.sum(~a_det & b_det))
    if b + c == 0:
        return dict(n_discordant=0, p=np.nan, b=b, c=c)
    return dict(n_discordant=b + c, p=float(stats.binomtest(b, b + c, .5).pvalue),
                b=b, c=c)


def unpaired_delta_contrast(a_r, a_p, b_r, b_p, n=N_BOOT, seed=SEED):
    """Head-to-head for independent groups: (median a_R - median a_P) vs the same
    for receptor b. Resampling is shared across receptors within each group."""
    A = [np.asarray(v, float) for v in (a_r, a_p, b_r, b_p)]
    A = [v[np.isfinite(v)] for v in A]
    if min(len(v) for v in A) < 5:
        return dict(median_diff=np.nan, ci_lo=np.nan, ci_hi=np.nan, n_a=0, n_b=0)
    rng = np.random.default_rng(seed)
    idx = [rng.integers(0, len(v), size=(n, len(v))) for v in A]
    med = [np.median(v[i], axis=1) for v, i in zip(A, idx)]
    diff = (med[0] - med[1]) - (med[2] - med[3])
    point = (np.median(A[0]) - np.median(A[1])) - (np.median(A[2]) - np.median(A[3]))
    return dict(median_diff=float(point), ci_lo=float(np.quantile(diff, .025)),
                ci_hi=float(np.quantile(diff, .975)), n_a=int(len(A[0]) + len(A[1])),
                n_b=int(len(A[2]) + len(A[3])), frac_hi_gt_lo=float(np.mean(diff > 0)))


def std_betas(Y: np.ndarray, X: np.ndarray):
    """OLS of standardised Y on standardised columns of X; returns (betas, r2)."""
    m = np.isfinite(Y) & np.isfinite(X).all(axis=1)
    if m.sum() < X.shape[1] + 3:
        return None, np.nan, 0
    ys = zscore(Y[m])
    xs = np.column_stack([zscore(X[m, j]) for j in range(X.shape[1])])
    A = np.column_stack([np.ones(len(ys)), xs])
    beta, *_ = np.linalg.lstsq(A, ys, rcond=None)
    pred = A @ beta
    r2 = 1 - np.sum((ys - pred) ** 2) / np.sum((ys - ys.mean()) ** 2)
    return beta[1:], float(r2), int(m.sum())


def boot_beta_diff(Y, X, j_hi, j_lo, n=N_BOOT, seed=SEED):
    rng = np.random.default_rng(seed)
    m = np.isfinite(Y) & np.isfinite(X).all(axis=1)
    Y, X = Y[m], X[m]
    diffs = []
    for _ in range(n):
        idx = rng.integers(0, len(Y), size=len(Y))
        beta, _, nn = std_betas(Y[idx], X[idx])
        if beta is None:
            continue
        diffs.append(beta[j_hi] - beta[j_lo])
    if len(diffs) < 100:
        return dict(n_boot=len(diffs), median_diff=np.nan, ci_lo=np.nan, ci_hi=np.nan,
                    frac_hi_gt_lo=np.nan)
    diffs = np.asarray(diffs)
    return dict(n_boot=len(diffs), median_diff=float(np.median(diffs)),
                ci_lo=float(np.quantile(diffs, .025)),
                ci_hi=float(np.quantile(diffs, .975)),
                frac_hi_gt_lo=float(np.mean(diffs > 0)))


def boot_rho_diff(x, y_hi, y_lo, n=N_BOOT, seed=SEED):
    rng = np.random.default_rng(seed)
    m = np.isfinite(x) & np.isfinite(y_hi) & np.isfinite(y_lo)
    x, y_hi, y_lo = x[m], y_hi[m], y_lo[m]
    if len(x) < 10:
        return dict(n_boot=0, median_diff=np.nan, ci_lo=np.nan, ci_hi=np.nan)
    diffs = []
    for _ in range(n):
        idx = rng.integers(0, len(x), size=len(x))
        rh = spearman_r(x[idx], y_hi[idx])
        rl = spearman_r(x[idx], y_lo[idx])
        if np.isfinite(rh) and np.isfinite(rl):
            diffs.append(rh - rl)
    if len(diffs) < 100:
        return dict(n_boot=len(diffs), median_diff=np.nan, ci_lo=np.nan, ci_hi=np.nan)
    diffs = np.asarray(diffs)
    return dict(n_boot=len(diffs), median_diff=float(np.median(diffs)),
                ci_lo=float(np.quantile(diffs, .025)),
                ci_hi=float(np.quantile(diffs, .975)))


def verdicts_ci(values: dict[str, float], sep: dict[tuple[str, str], bool]
                ) -> dict[str, str]:
    """
    Same winner rule as verdicts(), for axes whose head-to-head separation is
    established by a bootstrapped CI that excludes zero rather than by a p-value.
    """
    if len(values) < 2 or not all(np.isfinite(list(values.values()))):
        return {r: "not_testable" for r in values}
    def sep_of(a, b):
        return bool(sep.get((a, b), sep.get((b, a), False)))
    win = max(values, key=values.get)
    others = [r for r in values if r != win]
    beats = {r: sep_of(win, r) for r in others}
    out = {}
    for r in others:
        out[r] = "against" if beats[r] else "neutral"
    out[win] = "supports" if any(beats.values()) else "neutral"
    return out


def verdicts(values: dict[str, float], padj: dict[tuple[str, str], float]
             ) -> dict[str, str]:
    """Head-to-head verdict rule (see module docstring). padj is symmetric in key order."""
    def get_p(a, b):
        if (a, b) in padj:
            return padj[(a, b)]
        if (b, a) in padj:
            return padj[(b, a)]
        return np.nan

    ok = {r: v for r, v in values.items() if np.isfinite(v)}
    if len(ok) < 2:
        return {r: "not_testable" for r in RECEPTORS}
    win = max(ok, key=ok.get)
    out = {}
    beats = {}
    for r in ok:
        if r == win:
            continue
        p = get_p(win, r)
        beats[r] = bool(np.isfinite(p) and p < 0.05)
    out[win] = "supports" if any(beats.values()) else "neutral"
    for r, b in beats.items():
        out[r] = "against" if b else "neutral"
    for r in RECEPTORS:
        out.setdefault(r, "not_testable")
    return out


# --------------------------------------------------------------------------- #
# cohort loading
# --------------------------------------------------------------------------- #
def load_glass():
    panel = pd.read_csv(DIR / "glass_panel_samples_v1.csv", index_col=0)
    meta = pd.read_csv(DIR / "glass_sample_metadata_v1.csv")
    meta["sample_barcode"] = meta["sample_barcode"].astype(str)
    meta = meta.drop_duplicates("sample_barcode").set_index("sample_barcode")
    meta = meta.reindex(panel.index)
    log2x = np.log2(panel.astype(float) + 1)
    det = panel.astype(float) > 1.0
    return dict(name="human_GLASS", log2x=log2x, det=det,
                lib=np.log2(panel.astype(float).sum(axis=1) + 1),
                group=meta["idh_status"].astype(str),
                unit="TPM>1", meta=meta)


def load_cgga693():
    panel = pd.read_csv(DIR / "cgga693_panel_samples_v1.csv", index_col=0)
    meta = pd.read_csv(DIR / "cgga693_sample_metadata_v1.csv")
    qc = pd.read_csv(DIR / "cgga693_sample_qc_v1.csv")
    meta["sample"] = meta["sample"].astype(str)
    meta = meta.drop_duplicates("sample").set_index("sample").reindex(panel.index)
    colsum = qc.set_index("sample").matrix_col_sum.reindex(panel.index)
    cpm = panel.astype(float).div(colsum, axis=0) * 1e6
    return dict(name="human_CGGA693", log2x=np.log2(cpm + 1), det=cpm > 1.0,
                lib=np.log2(cpm.sum(axis=1) + 1), group=meta["IDH_mutation_status"].astype(str),
                unit="CPM>1", meta=meta)


# --------------------------------------------------------------------------- #
# programme definition + score
# --------------------------------------------------------------------------- #
def program_genes(PANEL, cohort_flag, genes_available) -> list[str]:
    sub = PANEL[(PANEL.set_name == "NTRK_signalling_reactome") & PANEL[cohort_flag]]
    gl = [g for g in sub.gene.tolist() if g in genes_available]
    return sorted(set(gl) - set(RECEPTORS) - set(LIGANDS))


def program_score(log2x: pd.DataFrame, genes: list[str], neural_z: np.ndarray,
                  lib_z: np.ndarray):
    z = pd.DataFrame({g: zscore(log2x[g].values) for g in genes})
    raw = z.mean(axis=1).values
    conf = np.column_stack([neural_z, lib_z])
    return raw, residualise(raw, conf), z


def matched_null(log2x: pd.DataFrame, genes: list[str], pool: list[str], stat_fn,
                 pre_fn=None, n_bins=5, n_perm=N_PERM, seed=SEED):
    """
    Null distribution of the *same contrast statistic* for expression-bin-matched
    random gene sets.

    A mean-z score is ~0 in every sample by construction, so its raw mean cannot
    be null-tested. What must be tested is the contrast statistic actually
    reported (paired median change, or group difference): "would any
    expression-matched gene set of this size show the same recurrence change?".
    pre_fn, when given, is the confounder adjustment applied to each random score
    vector exactly as it is applied to the programme score.
    """
    pool = [g for g in pool if g in log2x.columns and g not in genes]
    if len(pool) < 50 or len(genes) < 10:
        return None
    all_mean = log2x.mean(axis=0)
    edges = all_mean[genes].quantile(np.linspace(0, 1, n_bins + 1)).values
    edges[0], edges[-1] = -np.inf, np.inf
    b_of = lambda g: int(np.searchsorted(edges, all_mean[g], side="right") - 1)
    prog_bins = pd.Series([b_of(g) for g in genes])
    pool_by_bin: dict[int, list[str]] = {}
    for g in pool:
        pool_by_bin.setdefault(b_of(g), []).append(g)
    for b in range(n_bins):
        if b not in pool_by_bin or not pool_by_bin[b]:
            nb = min(pool_by_bin, key=lambda k: abs(k - b)) if pool_by_bin else None
            pool_by_bin[b] = pool_by_bin.get(nb, []) if nb is not None else []
    cols = {g: i for i, g in enumerate(log2x.columns)}
    Z = np.column_stack([zscore(log2x[c].values) for c in log2x.columns])
    rng = np.random.default_rng(seed)
    nulls, drawn = [], []
    for _ in range(n_perm):
        idx = []
        for b in range(n_bins):
            k = int((prog_bins == b).sum())
            cand = pool_by_bin[b]
            if k and cand:
                idx.extend(cols[g] for g in
                           rng.choice(cand, size=min(k, len(cand)), replace=False))
        if len(idx) < 5:
            continue
        s = Z[:, idx].mean(axis=1)
        if pre_fn is not None:
            s = pre_fn(s)
        v = stat_fn(s)
        if np.isfinite(v):
            nulls.append(v)
        drawn.append(len(idx))
    nulls = np.asarray(nulls)
    if len(nulls) < 50:
        return None
    return dict(n_perm=int(len(nulls)), null_mean=float(nulls.mean()),
                null_sd=float(nulls.std(ddof=1)), nulls=nulls,
                n_genes_drawn=int(np.median(drawn)))


# --------------------------------------------------------------------------- #
# main
# --------------------------------------------------------------------------- #
def main() -> int:
    PANEL = pd.read_csv(DIR / "human_panel_genes_v1.csv")
    rows: list[dict] = []
    detail: list[dict] = []
    head2head: list[dict] = []
    prog_rows: list[dict] = []
    null_rows: list[dict] = []
    samples_out: list[pd.DataFrame] = []

    for cohort in (load_glass(), load_cgga693()):
        name = cohort["name"]
        cf = "in_glass" if name == "human_GLASS" else "in_cgga693"
        log2x = cohort["log2x"]
        genes = program_genes(PANEL, cf, set(log2x.columns))
        neural_genes = [g for g in sorted(
            PANEL[(PANEL.set_name == "neural_content_control") & PANEL[cf]].gene)
            if g in log2x.columns]
        neural_z = zscore(pd.DataFrame({g: zscore(log2x[g].values)
                                       for g in neural_genes}).mean(axis=1).values)
        lib_z = zscore(cohort["lib"].values)

        raw, adj, zmat = program_score(log2x, genes, neural_z, lib_z)

        # Programme definitions. A (Reactome NTRK signalling) is the primary
        # definition; NSD and union are sensitivity definitions, because a
        # literature-derived pathway set can favour the receptor whose
        # literature built it.
        DEFS = [("ReactomeNTRK", ["NTRK_signalling_reactome"],
                 "receptor-stripped Reactome SIGNALING_BY_NTRKS"),
                ("NSD", ["nervous_system_development"],
                 "receptor-stripped nervous-system-development"),
                ("union", ["NTRK_signalling_reactome", "nervous_system_development"],
                 "receptor-stripped union of both sets")]
        prog = {"ReactomeNTRK": dict(genes=genes, raw=raw, adj=adj, zmat=zmat,
                                     label=DEFS[0][2])}
        for dtag, d_sets, d_label in DEFS[1:]:
            dg = sorted({g for s_ in d_sets
                         for g in PANEL[(PANEL.set_name == s_) & PANEL[cf]].gene
                         if g in log2x.columns and g not in RECEPTORS and g not in LIGANDS})
            r_, a_, z_ = program_score(log2x, dg, neural_z, lib_z)
            prog[dtag] = dict(genes=dg, raw=r_, adj=a_, zmat=z_, label=d_label)
        zrec = {r: zscore(log2x[r].values) for r in RECEPTORS}
        zlig = {l: zscore(log2x[l].values) for l in LIGANDS if l in log2x.columns}
        zrec_adj = {r: residualise(zrec[r], np.column_stack([neural_z, lib_z]))
                    for r in RECEPTORS}
        zlig_adj = {l: residualise(zlig[l], np.column_stack([neural_z, lib_z]))
                    for l in zlig}

        for dtag, d in prog.items():
            for g in d["genes"]:
                prog_rows.append(dict(cohort=name, definition=dtag, gene=g,
                                      mean_log2=round(float(log2x[g].mean()), 4),
                                      mean_z=round(float(d["zmat"][g].mean()), 4),
                                      pct_detected=round(100 * float(cohort["det"][g].mean()), 3)))

        # Null pool: taken from the cohort matrix itself. The pool shipped by
        # step 08 was drawn from a different gene universe (13/1200 names present
        # in these matrices), which silently disabled every permutation.
        annotated = set(PANEL[PANEL.set_name != "random_null_pool"].gene)
        mean_expr = log2x.mean(axis=0)
        lo = float(mean_expr[genes].min())
        pool = [g for g in log2x.columns
                if g not in annotated and float(mean_expr[g]) >= lo]
        conf = np.column_stack([neural_z, lib_z])
        print("\n[%s] programme genes=%d | neural markers=%d | null pool=%d"
              % (name, len(genes), len(neural_genes), len(pool)))
        print("  rho(programme score, neural-content score) = %.3f (confound descriptor)"
              % spearman_r(raw, neural_z))

        # ---- receptor detection (abundance axis, no contrast) --------------
        detpct = {r: 100 * float(cohort["det"][r].mean()) for r in RECEPTORS}
        pw: dict[tuple[str, str], float] = {}
        for i, a in enumerate(RECEPTORS):
            for b in RECEPTORS[i + 1:]:
                mc = mcnemar_exact(cohort["det"][a].values, cohort["det"][b].values)
                pw[(a, b)] = mc["p"]
                detail.append(dict(cohort=name, axis="abundance_detection", receptor_a=a,
                                   receptor_b=b, n_discordant=mc["n_discordant"],
                                   a_only=mc["b"], b_only=mc["c"], mcnemar_exact_p=mc["p"],
                                   pct_detected_a=round(detpct[a], 3),
                                   pct_detected_b=round(detpct[b], 3)))
        pd_ = bh_map(pw.keys(), pw)
        vd = verdicts(detpct, pd_)
        for r in RECEPTORS:
            v = vd[r]
            if v == "not_testable":
                v = "supports" if detpct[r] == max(detpct.values()) else "against"
            rows.append(dict(arm=name, axis="abundance_detection", receptor=r,
                             receptor_role=ROLE[r], metric=f"pct samples detected ({cohort['unit']})",
                             value=round(detpct[r], 3), verdict=v,
                             source_table="human_program_sample_scores_v1.csv",
                             note="paired exact McNemar between receptors: "
                                  + "; ".join(f"{a} vs {b} p={pw[(a,b)]:.3g}"
                                              for (a, b) in pw)))
            detail.append(dict(cohort=name, axis="abundance_detection", receptor_a=r,
                               receptor_b="", n_discordant=np.nan, a_only=np.nan,
                               b_only=np.nan, mcnemar_exact_p=np.nan,
                               pct_detected_a=round(detpct[r], 3), pct_detected_b=np.nan))

        # ---- ligand-receptor axes (definition B) ---------------------------
        axis = {}
        for r in RECEPTORS:
            ligs = [l for l in COGNATE[r] if l in zlig]
            if not ligs:
                axis[r] = None
                continue
            lig_z = np.mean([zlig[l] for l in ligs], axis=0)
            lig_za = np.mean([zlig_adj[l] for l in ligs], axis=0)
            score = np.minimum(zrec[r], lig_z)
            score_adj = np.minimum(zrec_adj[r], lig_za)
            bothdet = (cohort["det"][r] & np.logical_or.reduce([cohort["det"][l] for l in ligs]))
            bothmed = ((log2x[r] > log2x[r].median()) &
                       (np.logical_or.reduce([log2x[l] > log2x[l].median() for l in ligs])))
            axis[r] = dict(ligands=ligs, score=score, score_adj=score_adj,
                           median=float(np.median(score)), median_adj=float(np.median(score_adj)),
                           pct_both_detected=100 * float(bothdet.mean()),
                           pct_both_above_median=100 * float(bothmed.mean()),
                           pct_receptor_high_with_ligand_high=100 * float(
                               np.mean(bothmed[log2x[r] > log2x[r].median()])),
                           per_ligand={l: float(np.median(np.minimum(zrec[r], zlig[l])))
                                       for l in ligs})
        pw_axis, pw_axis_adj = {}, {}
        for i, a in enumerate(RECEPTORS):
            for b in RECEPTORS[i + 1:]:
                if axis[a] and axis[b]:
                    x = unpaired_contrast(axis[a]["score"], axis[b]["score"])
                    xa = unpaired_contrast(axis[a]["score_adj"], axis[b]["score_adj"])
                    pw_axis[(a, b)] = x["mwu_p"]
                    pw_axis_adj[(a, b)] = xa["mwu_p"]
                    head2head.append(dict(cohort=name, axis="ligand_availability",
                                          contrast=f"{a} vs {b}", statistic="axis score (min z)",
                                          median_diff=x["median_diff"], ci_lo=x["ci_lo"],
                                          ci_hi=x["ci_hi"], p=x["mwu_p"], padj_BH=np.nan,
                                          n_a=x["n_a"], n_b=x["n_b"], mode="unpaired"))
                    head2head.append(dict(cohort=name, axis="ligand_availability_confounder_adj",
                                          contrast=f"{a} vs {b}",
                                          statistic="neural+library adjusted axis score",
                                          median_diff=xa["median_diff"], ci_lo=xa["ci_lo"],
                                          ci_hi=xa["ci_hi"], p=xa["mwu_p"], padj_BH=np.nan,
                                          n_a=xa["n_a"], n_b=xa["n_b"], mode="unpaired"))
        vals = {r: axis[r]["median"] for r in RECEPTORS if axis[r]}
        vals_adj = {r: axis[r]["median_adj"] for r in RECEPTORS if axis[r]}
        for axis_name, vv, pp in (("ligand_availability", vals, pw_axis),
                                  ("ligand_availability_confounder_adj", vals_adj, pw_axis_adj)):
            padj = bh_map(pp.keys(), pp)
            vd = verdicts(vv, padj)
            for r in RECEPTORS:
                a = axis[r]
                if a is None:
                    rows.append(dict(arm=name, axis=axis_name, receptor=r, receptor_role=ROLE[r],
                                     metric="ligand-receptor axis score (min z)",
                                     value=np.nan, verdict="not_testable",
                                     source_table="human_ligand_receptor_axes_v1.csv",
                                     note=f"cognate ligand absent from this cohort matrix"))
                    continue
                rows.append(dict(arm=name, axis=axis_name, receptor=r, receptor_role=ROLE[r],
                                 metric="median ligand-receptor axis score (min z)",
                                 value=round(a["median"], 4), verdict=vd[r],
                                 source_table="human_ligand_receptor_axes_v1.csv",
                                 note=f"ligand={'/'.join(a['ligands'])}; min z against the mean ligand z; "
                                      f"per-ligand medians "
                                      + ", ".join(f"{k}={v:.3f}" for k, v in a["per_ligand"].items())
                                      + f"; {a['pct_both_detected']:.1f}% of samples carry receptor+ligand "
                                      f"({cohort['unit']}); {a['pct_both_above_median']:.1f}% both above "
                                      f"median; adjusted-value={a['median_adj']:.4f}"))
                detail.append(dict(cohort=name, axis=axis_name, receptor_a=r, receptor_b="",
                                   n_discordant=np.nan, a_only=np.nan, b_only=np.nan,
                                   mcnemar_exact_p=np.nan, pct_detected_a=np.nan,
                                   pct_detected_b=np.nan,
                                   pct_both_receptor_and_ligand=round(a["pct_both_detected"], 3),
                                   pct_both_above_median=round(a["pct_both_above_median"], 3),
                                   per_ligand_median=json.dumps(
                                       {k: round(v, 4) for k, v in a["per_ligand"].items()})))

        # ---- programme x receptor regression (programme_linkage) -----------
        X = np.column_stack([zrec[r] for r in RECEPTORS])
        Xa = np.column_stack([zrec_adj[r] for r in RECEPTORS])
        for dtag, d in prog.items():
          for adj_tag, Y, XM in (("raw", d["raw"], X), ("neural_adj", d["adj"], Xa)):
            axis_name = f"programme_linkage_{dtag}_{adj_tag}"
            beta, r2, n_used = std_betas(Y, XM)
            rr = {}
            for jj, r in enumerate(RECEPTORS):
                m = np.isfinite(Y) & np.isfinite(XM[:, jj])
                pr, pp_ = pearson_r(Y[m], XM[m, jj])
                rr[r] = dict(pearson_r2=pr ** 2 if np.isfinite(pr) else np.nan,
                             spearman_rho=spearman_r(Y[m], XM[m, jj]), p=pp_)
            detail.append(dict(cohort=name, axis=axis_name, receptor_a="programme",
                               receptor_b=f"multivariate {adj_tag}", n_discordant=np.nan,
                               a_only=np.nan, b_only=np.nan, mcnemar_exact_p=np.nan,
                               r2_multivariate=round(r2, 4), n_used=n_used,
                               beta_NTRK2=round(float(beta[0]), 4) if beta is not None else np.nan,
                               beta_NTRK1=round(float(beta[1]), 4) if beta is not None else np.nan,
                               beta_NTRK3=round(float(beta[2]), 4) if beta is not None else np.nan,
                               r2_univ_NTRK2=round(rr["NTRK2"]["pearson_r2"], 4),
                               r2_univ_NTRK1=round(rr["NTRK1"]["pearson_r2"], 4),
                               r2_univ_NTRK3=round(rr["NTRK3"]["pearson_r2"], 4)))
            pbh = {}
            for a, b in (("NTRK2", "NTRK1"), ("NTRK2", "NTRK3"), ("NTRK1", "NTRK3")):
                ja, jb = RECEPTORS.index(a), RECEPTORS.index(b)
                bb = boot_beta_diff(Y, XM, ja, jb)
                rr_ = boot_rho_diff(Y, XM[:, ja], XM[:, jb])
                pbh[(a, b)] = bb
                head2head.append(dict(cohort=name, axis=axis_name,
                                      contrast=f"{a} vs {b}",
                                      statistic="standardised beta difference (programme ~ receptor z)",
                                      median_diff=bb["median_diff"], ci_lo=bb["ci_lo"],
                                      ci_hi=bb["ci_hi"], p=np.nan, padj_BH=np.nan,
                                      frac_support=np.nan, n_a=len(Y), n_b=len(Y),
                                      mode="bootstrap",
                                      boot_frac_hi_gt_lo=bb["frac_hi_gt_lo"],
                                      rho_diff_median=rr_["median_diff"],
                                      rho_diff_ci_lo=rr_["ci_lo"], rho_diff_ci_hi=rr_["ci_hi"]))
            betas = {r: float(beta[RECEPTORS.index(r)]) for r in RECEPTORS} if beta is not None else {}
            if betas:
                sep = {(a, b): bool(np.isfinite(v["ci_lo"]) and
                                    (v["ci_lo"] > 0 or v["ci_hi"] < 0))
                       for (a, b), v in pbh.items()}
                vd = verdicts_ci(betas, sep)
            else:
                vd = {r: "not_testable" for r in RECEPTORS}
            for r in RECEPTORS:
                jj = RECEPTORS.index(r)
                rows.append(dict(
                    arm=name, axis=axis_name, receptor=r, receptor_role=ROLE[r],
                    metric="standardised beta of programme score on receptor z",
                    value=round(float(beta[jj]), 4) if beta is not None else np.nan,
                    verdict=vd[r], source_table="human_ligand_receptor_axes_v1.csv",
                    note=f"definition={dtag} ({d['label']}, {len(d['genes'])} genes); "
                         f"univariate Pearson R2={rr[r]['pearson_r2']:.4f}, "
                         f"Spearman rho={rr[r]['spearman_rho']:.4f} (p={rr[r]['p']:.3g}); "
                         f"multivariate model R2={r2:.4f} over {n_used} samples; "
                         f"programme score is receptor-stripped so this is not circular"))

        # ---- FOXP2 link ----------------------------------------------------
        if "FOXP2" in log2x.columns:
            zf = zscore(log2x["FOXP2"].values)
            zf_adj = residualise(zf, np.column_stack([neural_z, lib_z]))
            rho, prho, rho_adj = {}, {}, {}
            for r in RECEPTORS:
                rho[r] = spearman_r(zf, zrec[r])
                _, prho[r] = pearson_r(stats.rankdata(zf),
                                       stats.rankdata(zrec[r]))
                rho_adj[r] = spearman_r(zf_adj, zrec_adj[r])
            padj = bh_map(RECEPTORS, prho)
            rho_ci = {}
            for a, b in (("NTRK2", "NTRK1"), ("NTRK2", "NTRK3"), ("NTRK1", "NTRK3")):
                rd = boot_rho_diff(zf, zrec[a], zrec[b])
                rho_ci[(a, b)] = bool(np.isfinite(rd["ci_lo"]) and
                                      (rd["ci_lo"] > 0 or rd["ci_hi"] < 0))
            vd = verdicts_ci({r: rho[r] for r in RECEPTORS}, rho_ci)
            for a, b in (("NTRK2", "NTRK1"), ("NTRK2", "NTRK3"), ("NTRK1", "NTRK3")):
                rd = boot_rho_diff(zf, zrec[a], zrec[b])
                head2head.append(dict(cohort=name, axis="foxp2_link", contrast=f"{a} vs {b}",
                                      statistic="Spearman rho(FOXP2, receptor) difference",
                                      median_diff=rd["median_diff"], ci_lo=rd["ci_lo"],
                                      ci_hi=rd["ci_hi"], p=np.nan, padj_BH=np.nan,
                                      n_a=len(zf), n_b=len(zf), mode="bootstrap"))
            for r in RECEPTORS:
                rows.append(dict(arm=name, axis="foxp2_link", receptor=r, receptor_role=ROLE[r],
                                 metric="Spearman rho(FOXP2 z, receptor z)",
                                 value=round(rho[r], 4), verdict=vd[r],
                                 source_table="human_program_sample_scores_v1.csv",
                                 note=f"p={prho[r]:.3g}, BH padj={padj[r]:.3g}; after neural+library "
                                      f"adjustment rho={rho_adj[r]:.4f}"))

        # ---- disease-state contrast, raw and confounder-adjusted -----------
        contrasts = build_contrasts(cohort)
        for tag, (mask_p, mask_r, paired_info, cname, unit) in contrasts.items():
            # contrast-matched permutation null for the programme score itself
            if paired_info is not None:
                ip, ir = paired_info["idx_p"], paired_info["idx_r"]
                stat_fn = lambda s, ip=ip, ir=ir: float(np.median(s[ir] - s[ip]))
            else:
                stat_fn = (lambda s, mp=mask_p, mr=mask_r:
                           float(np.median(s[mr]) - np.median(s[mp])))
            for adj_tag, pre in (("raw", None),
                                 ("neural_adj",
                                  lambda s, conf=conf: residualise(s, conf))):
                for dtag, d in prog.items():
                  nn = matched_null(log2x, d["genes"], pool, stat_fn, pre_fn=pre)
                  if not nn:
                      continue
                  d_raw = d["raw"]
                  obs = stat_fn(pre(d_raw) if pre is not None else d_raw)
                  cloud = nn.pop("nulls")
                  zsc = (obs - nn["null_mean"]) / nn["null_sd"] if nn["null_sd"] > 0 else np.nan
                  pemp = 2 * min(float((cloud >= obs).mean()), float((cloud <= obs).mean()))
                  pemp = float(min(max(pemp, 1.0 / len(cloud)), 1.0))
                  null_rows.append(dict(
                      cohort=name, contrast=tag, contrast_label=cname, adjustment=adj_tag,
                      definition=dtag, definition_label=d["label"],
                      n_genes=len(d["genes"]), n_perm=nn["n_perm"],
                      n_genes_drawn=nn["n_genes_drawn"],
                      observed_stat=round(float(obs), 5),
                      null_mean=round(nn["null_mean"], 5), null_sd=round(nn["null_sd"], 5),
                      z_vs_null=round(float(zsc), 3), empirical_p=round(pemp, 4)))
                  print("  [null] %-40s %-11s %-12s obs=%+.4f null=%+.4f (sd %.4f) z=%+.2f p=%.3g"
                      % (tag, adj_tag, dtag, obs, nn["null_mean"], nn["null_sd"], zsc, pemp))
            for adj_tag, use_adj in (("raw", False), ("neural_adj", True)):
                zz = zrec_adj if use_adj else zrec
                yy = prog["ReactomeNTRK"]["adj" if use_adj else "raw"]
                axis_name = ("disease_state_enrichment" if not use_adj
                             else "confounder_robustness")
                stats_r, stats_p = {}, {}
                for r in RECEPTORS:
                    if paired_info is not None:
                        a = zz[r][paired_info["idx_p"]]
                        b = zz[r][paired_info["idx_r"]]
                        d = b - a
                        med, lo, hi, nn = boot_median(d, seed=SEED)
                        m = np.isfinite(a) & np.isfinite(b)
                        wp = (float(stats.wilcoxon(a[m], b[m]).pvalue)
                              if m.sum() >= 8 and np.any(a[m] != b[m]) else np.nan)
                        stats_r[r] = dict(median_delta=med, ci_lo=lo, ci_hi=hi, n=nn,
                                          wilcoxon_p=wp, mode="paired")
                    else:
                        x = unpaired_contrast(zz[r][mask_r], zz[r][mask_p], seed=SEED)
                        stats_r[r] = dict(median_delta=x["median_diff"], ci_lo=x["ci_lo"],
                                          ci_hi=x["ci_hi"], n=x["n_a"] + x["n_b"],
                                          wilcoxon_p=x["mwu_p"], mode="unpaired")
                    stats_p[r] = stats_r[r]["wilcoxon_p"]
                padj = bh_map(RECEPTORS, stats_p)
                vd = verdicts({r: stats_r[r]["median_delta"] for r in RECEPTORS}, padj)
                for r in RECEPTORS:
                    s = stats_r[r]
                    rows.append(dict(
                        arm=name, axis=axis_name, receptor=r, receptor_role=ROLE[r],
                        metric=f"median delta z, {cname}",
                        value=round(s["median_delta"], 4) if np.isfinite(s["median_delta"]) else np.nan,
                        verdict=vd[r], source_table="human_receptor_headtohead_v1.csv",
                        note=f"{s['mode']}, n={s['n']}, bootstrap 95% CI "
                             f"[{s['ci_lo']:.3f}, {s['ci_hi']:.3f}], "
                             f"{'Wilcoxon' if s['mode']=='paired' else 'Mann-Whitney'} "
                             f"p={s['wilcoxon_p']:.3g}, BH padj={padj[r]:.3g}"
                             + ("" if not use_adj else "; both values and tests use "
                                "neural-content and library-size adjusted z")))
                for a, b in (("NTRK2", "NTRK1"), ("NTRK2", "NTRK3"), ("NTRK1", "NTRK3")):
                    zz_ = zrec_adj if use_adj else zrec
                    if paired_info is not None:
                        da = zz_[a][paired_info["idx_r"]] - zz_[a][paired_info["idx_p"]]
                        db = zz_[b][paired_info["idx_r"]] - zz_[b][paired_info["idx_p"]]
                        hh = paired_delta_contrast(da, db)
                        head2head.append(dict(
                            cohort=name, axis=f"{axis_name}::{tag}",
                            contrast=f"{a} vs {b}",
                            statistic="difference of paired delta z (bootstrap, patients resampled)",
                            median_diff=hh["median_diff"], ci_lo=hh["ci_lo"], ci_hi=hh["ci_hi"],
                            p=hh["wilcoxon_p"], padj_BH=np.nan, n_a=hh["n"], n_b=hh["n"],
                            mode="paired", boot_frac_hi_gt_lo=hh["frac_a_gt_b"]))
                    else:
                        hh = unpaired_delta_contrast(zz_[a][mask_r], zz_[a][mask_p],
                                                     zz_[b][mask_r], zz_[b][mask_p])
                        head2head.append(dict(
                            cohort=name, axis=f"{axis_name}::{tag}", contrast=f"{a} vs {b}",
                            statistic="difference of group recurrence deltas (independent bootstrap)",
                            median_diff=hh["median_diff"], ci_lo=hh["ci_lo"], ci_hi=hh["ci_hi"],
                            p=np.nan, padj_BH=np.nan, n_a=hh["n_a"], n_b=hh["n_b"],
                            mode="unpaired", boot_frac_hi_gt_lo=hh["frac_hi_gt_lo"]))

        # ---- per-sample score table ---------------------------------------
        out = pd.DataFrame({"sample": log2x.index, "cohort": name,
                            "grp": cohort["group"].values,
                            "lib_z": lib_z, "neural_z": neural_z})
        for dtag, d in prog.items():
            out[f"program_score_{dtag}_z"] = d["raw"]
            out[f"program_score_{dtag}_neural_adj"] = d["adj"]
        for r in RECEPTORS:
            out[f"z_{r}"] = zrec[r]
            out[f"z_{r}_neural_adj"] = zrec_adj[r]
        for l in zlig:
            out[f"z_{l}"] = zlig[l]
            out[f"z_{l}_neural_adj"] = zlig_adj[l]
        samples_out.append(out)

    # ---------------- write -------------------------------------------------
    pd.DataFrame(prog_rows).to_csv(DIR / "human_program_definition_v1.csv",
                                   index=False, encoding="utf-8-sig")
    pd.concat(samples_out, ignore_index=True).to_csv(
        DIR / "human_program_sample_scores_v1.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(null_rows).to_csv(DIR / "human_program_null_permutation_v1.csv",
                                   index=False, encoding="utf-8-sig")
    pd.DataFrame(detail).to_csv(DIR / "human_ligand_receptor_axes_v1.csv",
                                index=False, encoding="utf-8-sig")
    h2h = pd.DataFrame(head2head)
    h2h.to_csv(DIR / "human_receptor_headtohead_v1.csv", index=False, encoding="utf-8-sig")
    ev = pd.DataFrame(rows)
    ev.to_csv(DIR / "human_receptor_axis_evidence_rows_v1.csv", index=False,
              encoding="utf-8-sig")

    meta = dict(
        module="stage11_ntrk2_focus/human arm, step 2 (receptor head-to-head)",
        definitions=dict(
            A="receptor-stripped mean-z programme score. Primary set = Reactome "
              "SIGNALING_BY_NTRKS; sensitivity sets = nervous-system-development and the "
              "union of both. Receptors and the four neurotrophin ligands are removed from "
              "every set, so the programme score cannot contain the genes it is tested "
              "against.",
            B="three ligand-receptor axes, axis score = min(z(receptor), mean z of the "
              "receptor's cognate ligands); NTRK2 ligand union = BDNF|NTF4"),
        axes=["abundance_detection", "disease_state_enrichment", "confounder_robustness",
              "ligand_availability", "programme_linkage_<set>_<raw|neural_adj>", "foxp2_link"],
        null_permutation="expression-bin-matched random gene sets drawn from each cohort "
                         "matrix itself, scored with the same contrast statistic as the "
                         "observation, so the test asks whether the programme's recurrence "
                         "change exceeds that of expression-matched random gene sets",
        verdict_rule="winner = largest statistic per axis; separation by BH padj<0.05 "
                     "(McNemar/Wilcoxon/Mann-Whitney family within an axis) or, for the "
                     "programme-linkage and FOXP2 axes, by a patient-resampled bootstrap "
                     "95% CI on the difference that excludes zero; beats both siblings -> "
                     "supports/against; beats only one -> supports for the winner and "
                     "against for the beaten sibling; otherwise neutral",
        bootstraps=dict(n_boot=N_BOOT, n_perm=N_PERM, seed=SEED),
        confounders=["neural-content marker score (26 genes)", "log2 library size"],
        cohorts_used=["human_GLASS", "human_CGGA693"],
        hGBMscRNA_status="not usable locally (GSE131928 annotation only, GSE305549 n=2)",
        cell_line_87_used=False,
        caveat="CGGA693 primary vs recurrence is an independent-group comparison, not a "
               "paired one; GLASS carries the paired evidence",
    )
    (DIR / "human_layer_analysis_meta_v1.json").write_text(
        json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")

    # ---------------- console ----------------------------------------------
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 48)
    print("\n" + "=" * 110)
    print("HEAD-TO-HEAD (all rows)")
    print("=" * 110)
    print(h2h.to_string(index=False))
    print("\n" + "=" * 110)
    print("EVIDENCE ROWS (%d)" % len(ev))
    print("=" * 110)
    print(ev.drop(columns=["receptor_role"]).to_string(index=False))
    print("\nDONE ->", DIR)
    return 0


def build_contrasts(cohort):
    """Return {tag: (mask_primary, mask_recurrence, paired_idx_or_None, label, unit)}."""
    name = cohort["name"]
    meta = cohort["meta"]
    out = {}
    n = len(cohort["log2x"])
    if name == "human_GLASS":
        pairs = pd.read_csv(DIR / "glass_receptor_pairs_v1.csv")
        idx = pd.Series(np.arange(n), index=cohort["log2x"].index)
        pairs = pairs[pairs.primary_sample_barcode.isin(idx.index) &
                      pairs.recurrent_sample_barcode.isin(idx.index)]
        idh = pairs.primary_idh_status.fillna(
            pairs.recurrent_sample_barcode.map(meta["idh_status"]))
        for tag, keep, label in (
                ("IDHwt", idh == "IDHwt", "Relapse - Primary, IDHwt patients"),
                ("IDHmut", idh == "IDHmut", "Relapse - Primary, IDHmut patients"),
                ("all", pd.Series(True, index=pairs.index), "Relapse - Primary, all patients"),
                ("IDHwt_R1", (idh == "IDHwt") & (pairs.recurrence_type == "R1"),
                 "first recurrence - Primary, IDHwt patients")):
            sub = pairs[keep]
            if len(sub) < 8:
                continue
            out[tag] = (None, None,
                        dict(idx_p=idx[sub.primary_sample_barcode].values,
                             idx_r=idx[sub.recurrent_sample_barcode].values),
                        f"{label} (paired, n={len(sub)})", cohort["unit"])
    else:
        grp = meta["PRS_type"].astype(str)
        grade = meta["Grade"].astype(str)
        idhs = meta["IDH_mutation_status"].astype(str)
        for tag, msk, label in (
                ("IDHwt_WHOIV", (grp.isin(["Primary", "Recurrent"])) &
                 (idhs == "Wildtype") & (grade == "WHO IV"),
                 "Recurrent vs Primary, IDHwt WHO IV"),
                ("IDHwt_all", (grp.isin(["Primary", "Recurrent"])) & (idhs == "Wildtype"),
                 "Recurrent vs Primary, all IDHwt grades")):
            if msk.sum() < 20:
                continue
            out[tag] = ((msk & (grp == "Primary")).values, (msk & (grp == "Recurrent")).values,
                        None, f"{label} (independent groups)", cohort["unit"])
    return out


if __name__ == "__main__":
    raise SystemExit(main())
