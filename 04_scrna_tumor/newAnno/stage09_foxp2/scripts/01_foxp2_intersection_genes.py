"""Fig5b: obtain the FOXP2 intersection genes.

Set A = U251 retained-trace genes (WT-based, strict)                        n = 68
Set B = patient-tissue senescence DEGs used by the fig5b Venn, labelled
        "IDHwt-GB-Sene DEGs"                                                n = 836

The original set-B file (`R:/TissueBulk/DiffGenes/WT_High_vs_WT_Low.diffGenes.xlsx`, the
source recorded in `R:/BulkSeq/scripts/U251Trend/*.R`) is no longer present on `R:`, so set B
is reconstructed from the standardised copy that must be its derivative:
`251_4stage_gene_trace_v3_WT0_tissue_priority_final/tables/08_tissue_deg_standardized.csv`.
Three independent reconstruction routes are recorded (threshold rule and two top-N rankings);
a gene counts as fig5b-primary only if it falls in at least two of them.

CORRECTION (2026-10-01, after a high-resolution re-read of the reference figure)
The fig5b Venn has THREE sets, not two: the third is labelled
"Nervous System Development" n = 384. Region counts are A-only 61, A-and-B 3,
B-only 803, A-and-C 3, B-and-C 29, C-only 351, and the centre A-and-B-and-C is
labelled FOXP2; each labelled set size closes only with a centre count of 1.
Set B as reconstructed by the route "top836_by_tissue_pvalue" reproduces the
deck's A-side exactly (A-and-B = ANK3, FOXP2, HEY1, MCAM = 3 pairwise + 1 centre).
The 384-gene set C has no counterpart in MSigDB 26.1 or in the local Enrichr
libraries, so the three-set reading and the candidate-C tests are in
`03_fig5b_venn_3set_reading.R`; this script's two-set framing is superseded.

Outputs: newAnno/results/tables/foxp2_intersection_v1/
"""
from __future__ import annotations

import hashlib
import platform
import sys
from importlib.metadata import version
from pathlib import Path

import pandas as pd

EXT = Path(r"R:/BulkSeq/outputs/senescence")
RET_FILE = EXT / "251_4stage_gene_trace_v3_WT0/tables/07_WT_based_retained_trace_strict_genes.csv"
TIS_FILE = (EXT / "251_4stage_gene_trace_v3_WT0_tissue_priority_final/tables"
            / "08_tissue_deg_standardized.csv")
OV8_FILE = (EXT / "251_4stage_gene_trace_v3_WT0_tissue_priority_overlap8_final/tables"
            / "08_retained_x_tissue_supported_overlap_any.csv")

OUT = Path("newAnno/results/tables/foxp2_intersection_v1")
OUT.mkdir(parents=True, exist_ok=True)

FIG_B_N = 836                   # set-B size printed in the fig5b Venn
P_CUT, LFC_CUT = 0.012, 0.92    # fig5b reconstruction rule (see sweep table)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()[:16]


def load_sets():
    ret = pd.read_csv(RET_FILE)
    ret["sym"] = ret["gene_symbol"].astype(str).str.upper()
    A = set(ret["sym"])

    tis = pd.read_csv(TIS_FILE, low_memory=False)
    symcol = "gene_symbol_std" if "gene_symbol_std" in tis.columns else "gene_symbol"
    keep = list(dict.fromkeys([c for c in ["gene_symbol", symcol, "tissue_log2FC",
                                           "tissue_pvalue", "tissue_padj", "reported_sig",
                                           "tissue_sig_strict", "tissue_sig_nominal",
                                           "in_tissue_table"] if c in tis.columns]))
    tis = tis[keep].copy()
    tis["sym"] = tis[symcol].astype(str).str.upper()
    tis = tis[~tis["sym"].isin(["NAN", "NONE", ""])].drop_duplicates("sym")
    return ret, A, tis


def main():
    ret, A, tis = load_sets()
    p = tis["tissue_pvalue"].astype(float)
    l = tis["tissue_log2FC"].astype(float)

    # --- reconstruction routes for the fig5b set B -------------------------
    routes = {
        f"threshold_p<{P_CUT}_absLFC>={LFC_CUT}": set(tis.loc[(p < P_CUT) & (l.abs() >= LFC_CUT), "sym"]),
        f"top{FIG_B_N}_by_tissue_pvalue": set(tis.sort_values("tissue_pvalue").head(FIG_B_N)["sym"]),
        f"top{FIG_B_N}_by_abs_tissue_log2FC": set(
            tis.assign(_a=l.abs()).sort_values("_a", ascending=False).head(FIG_B_N)["sym"]),
    }
    from collections import Counter
    votes = Counter(g for B in routes.values() for g in (A & B))
    robust = {g for g, c in votes.items() if c >= 2}   # in >=2 of 3 reconstruction routes

    # --- threshold sweep (audit: how the 836 / 3-overlap point arises) -----
    sweep = []
    for pc in [1e-3, 5e-3, 0.01, 0.012, 0.015, 0.02, 0.03, 0.05]:
        for lc in [0.5, 0.75, 0.92, 1.0, 1.25]:
            B = set(tis.loc[(p < pc) & (l.abs() >= lc), "sym"])
            sweep.append(dict(p_cut=pc, lfc_cut=lc, n_setB=len(B), n_overlap_A_B=len(A & B),
                              n_setB_minus_836=len(B) - FIG_B_N,
                              overlap_genes=";".join(sorted(A & B))))
    sweep = pd.DataFrame(sweep).sort_values("n_setB_minus_836", key=lambda s: s.abs())
    sweep.to_csv(OUT / "fig5b_setB_reconstruction_sweep_v1.csv", index=False)

    # --- wide tier: retained x tissue-supported overlap --------------------
    ov8 = pd.read_csv(OV8_FILE)
    ov8["sym"] = ov8["gene_symbol"].astype(str).str.upper()
    if "tissue_support_any" in ov8.columns:
        ov8 = ov8[ov8["tissue_support_any"].astype(bool)]
    wide = set(ov8["sym"])

    tiers = {}
    for g in sorted(wide | robust):
        t = []
        if g in wide:
            t.append("tissue_supported_overlap")
        if g in robust:
            t.append("fig5b_reconstruction")
        tiers[g] = ";".join(t)

    # --- evidence table ----------------------------------------------------
    keep_ret = ["gene_symbol", "WT", "CIN", "Treat", "Relapse", "cin_gain", "treat_gain",
                "relapse_gain", "CIN_vs_WT_log2FC", "CIN_vs_WT_padj", "Treat_vs_WT_log2FC",
                "Treat_vs_WT_padj", "Relapse_vs_WT_log2FC", "Relapse_vs_WT_padj",
                "Relapse_vs_CIN_log2FC", "Relapse_vs_CIN_padj", "trajectory_shape",
                "retained_trace_strength", "retained_trace_class"]
    ev = ret[ret["sym"].isin(tiers)].copy()
    ev = ev[[c for c in keep_ret if c in ev.columns]]
    tis_map = tis.set_index("sym")
    for c in ["tissue_log2FC", "tissue_pvalue", "tissue_padj", "reported_sig",
              "tissue_sig_strict", "tissue_sig_nominal", "in_tissue_table"]:
        if c in tis_map.columns:
            ev[c] = ev["gene_symbol"].astype(str).str.upper().map(tis_map[c])
    ev["intersection_tier"] = ev["gene_symbol"].astype(str).str.upper().map(tiers)
    for name, B in routes.items():
        ev["in_" + name] = ev["gene_symbol"].astype(str).str.upper().isin(B)
    ev["is_foxp2"] = ev["gene_symbol"].astype(str).str.upper().eq("FOXP2")
    ev = ev.sort_values(["intersection_tier", "gene_symbol"]).reset_index(drop=True)
    ev.to_csv(OUT / "foxp2_intersection_genes_v1.csv", index=False)

    rows = [
        dict(item="fig5b_panel", value="retained genes (n=68) x IDHwt-GB-Sene DEGs (n=836)"),
        dict(item="set_A", value=f"U251 retained-trace strict; n={len(A)}"),
        dict(item="set_A_source", value=str(RET_FILE)),
        dict(item="set_A_sha256_16", value=sha(RET_FILE)),
        dict(item="set_B_label_n_in_figure", value=FIG_B_N),
        dict(item="set_B_reconstruction_source", value=str(TIS_FILE)),
        dict(item="set_B_reconstruction_source_sha256_16", value=sha(TIS_FILE)),
        dict(item="set_B_original_source_missing",
             value="R:/TissueBulk/DiffGenes/WT_High_vs_WT_Low.diffGenes.xlsx (absent from R:)"),
    ]
    rows += [dict(item=f"n_setB__{k}", value=len(v)) for k, v in routes.items()]
    rows += [dict(item=f"n_overlap__{k}", value=len(A & v)) for k, v in routes.items()]
    rows += [dict(item=f"overlap__{k}", value=";".join(sorted(A & v))) for k, v in routes.items()]
    rows += [
        dict(item="n_overlap_in_at_least_2_of_3_routes", value=len(robust)),
        dict(item="overlap_in_at_least_2_of_3_routes", value=";".join(sorted(robust))),
        dict(item="n_tissue_supported_overlap_wide", value=len(wide)),
        dict(item="tissue_supported_overlap_wide", value=";".join(sorted(wide))),
        dict(item="foxp2_in_wide_overlap", value="FOXP2" in wide),
        dict(item="foxp2_in_fig5b_reconstruction", value="FOXP2" in robust),
        dict(item="python", value=sys.version.split()[0]),
        dict(item="platform", value=platform.platform()),
    ]
    rows += [dict(item=f"pkg_{m}", value=version(m)) for m in ("pandas", "numpy")]
    pd.DataFrame(rows).to_csv(OUT / "foxp2_intersection_summary_v1.csv", index=False)

    print(pd.DataFrame(rows).to_string(index=False))
    print("\nintersection genes:")
    print(ev[["gene_symbol", "intersection_tier", "is_foxp2", "tissue_log2FC", "tissue_pvalue",
              "tissue_padj", "reported_sig", "CIN_vs_WT_log2FC", "Treat_vs_WT_log2FC",
              "Relapse_vs_CIN_log2FC"]].round(4).to_string(index=False))
    print("\nsweep (closest to n=836):")
    print(sweep.head(6).to_string(index=False))


if __name__ == "__main__":
    main()
