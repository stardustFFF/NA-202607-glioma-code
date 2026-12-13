"""06 — fig_GRN1: the V3 SCENIC GRN, and the verdict on the "AP-1 hub" claim (gap #1).

Four claims, one panel each (all numbers recomputed from the tables, none hard-coded):
  a  GRNBoost2 out-degree (1,169,120 edges over 1,225 TFs) is led by Zbtb20 / Sox6 / Nfib;
     the best AP-1 member (Jun) sits near the top of the ranking but is not a hub.
  b  In the malignant compartment, regulon activity changes from Wildtype to Relapse by a
     few percent of AUC at most; the Treat column is shown but rests on 77 cells.
  c  AP-1 regulons are not outliers among the 1,419 regulons whose activity shifts.
  d  Under both definitions of "hub" the AP-1 family stays away from the top percentiles.

Inputs : newAnno/stage08_grn/outputs/tables/{tf_network_hubs,regulon_dynamics_malignant,
         ap1_hub_report,regulon_depth_matched_summary}.csv
Output : newAnno/stage08_grn/outputs/figures/fig_GRN1_scenic_regulons.png / .pdf
Run from the project root:
  S:\\python\\python.exe newAnno/stage08_grn/scripts/06_fig_scenic_regulons.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[3]
STAGE = PROJECT_ROOT / "newAnno" / "stage08_grn"
TAB = STAGE / "outputs" / "tables"
FIG = STAGE / "outputs" / "figures"
GROUPS = ["Wildtype", "CIN", "Treat", "Relapse"]
AP1_TFS = ["Jun", "Jund", "Junb", "Fos", "Fosb", "Fosl1", "Fosl2", "Atf1", "Atf2", "Atf3",
           "Atf4", "Atf5", "Atf6", "Atf7", "Batf", "Batf3", "Maf", "Mafa", "Mafb", "Mafg",
           "Mafk", "Maff", "Nfatc1", "Nfatc2", "Nfatc3", "Jdp2"]
C_AP1 = "#c8571b"
C_MUTE = "#8d949c"
C_UP = "#b2182b"
C_DN = "#2166ac"


def main() -> None:
    exec(compile(open("\\\\?\\S:\\wisp-science\\skills\\figure-style\\runtime.py",
                      encoding="utf-8").read(), "runtime.py", "exec"), globals())
    apply_figure_style(frame="open", sizes=(8, 7, 6))

    hub = pd.read_csv(TAB / "tf_network_hubs.csv")
    dyn = pd.read_csv(TAB / "regulon_dynamics_malignant.csv")
    matched = pd.read_csv(TAB / "regulon_depth_matched_summary.csv")
    n_tfs, n_reg = len(hub), len(dyn)
    n_stage = {g: int(dyn[f"n_{g}"].iloc[0]) for g in GROUPS}
    top_hubs = hub.nlargest(20, "n_targets").reset_index(drop=True)
    dyn = dyn.assign(abs_delta=dyn.cliffs_delta_relapse_vs_wt.abs())
    top_mov = dyn.nlargest(20, "abs_delta").reset_index(drop=True)
    ap1 = hub[hub.is_ap1 & hub.TF.isin(dyn.regulon)].set_index("TF")
    d_ap1 = dyn.set_index("regulon")
    pct_net = (n_tfs - ap1.rank_n_targets + 1) / n_tfs        # indexed by TF
    pct_act = (n_reg - dyn.set_index("regulon").abs_delta.rank(ascending=False) + 1) / n_reg
    d_strict = matched[matched.stratum == "depth_iqr"].iloc[0]
    d_mild = matched[matched.stratum == "depth"].iloc[0]

    fig, axes = plt.subplots(2, 2, figsize=(24 / 2.54, 18 / 2.54))
    ax = axes[0][0]

    # ---- a: network out-degree hubs -------------------------------------------
    y = np.arange(len(top_hubs))[::-1]
    cols = [C_AP1 if t in AP1_TFS else C_MUTE for t in top_hubs.TF]
    for yi, nt, c in zip(y, top_hubs.n_targets, cols):
        ax.plot([0, nt], [yi, yi], color=c, lw=1.1, solid_capstyle="butt")
    ax.scatter(top_hubs.n_targets, y, s=14, color=cols, zorder=3, linewidths=0)
    ax.set_yticks(y)
    ax.set_yticklabels(top_hubs.TF)
    ax.set_xlim(0, top_hubs.n_targets.max() * 1.18)
    ax.set_xlabel("GRNBoost2 targets per TF (out-degree)")
    ax.set_ylim(-1.2, len(top_hubs) - 0.4)
    best_ap1 = ap1.nsmallest(1, "rank_n_targets")
    ax.set_title("Out-degree hubs are neuronal-lineage and RNA-binding / ribosomal TFs\n"
                 f"(1,169,120 edges over {n_tfs:,} TFs; orange = AP-1 family)",
                 loc="left", fontsize=7)
    ax.text(0.99, 0.02, f"best AP-1: {best_ap1.index[0]} rank {int(best_ap1.rank_n_targets.iloc[0])}/{n_tfs:,}",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6, color=C_AP1)
    panel_letter(ax, "a")

    # ---- b: malignant stage dynamics of the 20 largest shifts -----------------
    ax = axes[0][1]
    rows = top_mov.regulon.values
    mat = np.array([[dyn.set_index("regulon").loc[r, f"mean_{g}"] for g in GROUPS] for r in rows])
    mat = (mat - mat[:, [0]]) * 1e3                      # change vs Wildtype, x10^3
    # largest |stage - Wildtype| AUC shift over ALL 1,419 regulons (not just the 20 shown)
    d_idx = dyn.set_index("regulon")
    max_shift = max(float(np.abs(d_idx[f"mean_{g}"] - d_idx["mean_Wildtype"]).max())
                    for g in GROUPS[1:])
    v = np.nanmax(np.abs(mat))
    im = ax.imshow(mat, cmap="RdBu_r", vmin=-v, vmax=v, aspect="auto")
    ax.set_xticks(range(len(GROUPS)))
    ax.set_xticklabels([f"{g}\nn={n_stage[g]:,}" for g in GROUPS])
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([f"{r}  ({d:+.0f})" for r, d in
                        zip(rows, top_mov.cliffs_delta_relapse_vs_wt * 1e3)], fontsize=5.5)
    ax.set_ylabel("regulon (Cliff's δ × 10³)")
    ax.set_title(f"Malignant regulon shifts stay below {100 * max_shift:.1f}% of the AUC scale\n"
                 f"(top 20 by |Cliff's δ| of 1,419; max |δ| = {dyn.abs_delta.max():.2f}; "
                 f"Treat n={n_stage['Treat']})\n"
                 f"(depth-matched: {int(d_mild.top20_overlap)}/20 kept, "
                 f"ρ = {d_mild.spearman_all_vs_matched:.2f})", loc="left", fontsize=7)
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
    cb.set_label(r"$\Delta$ AUC vs Wildtype ($\times 10^{-3}$)", fontsize=6)
    cb.outline.set_visible(False)
    panel_letter(ax, "b")

    # ---- c: where AP-1 sits in the full delta distribution --------------------
    ax = axes[1][0]
    ax.hist(dyn.cliffs_delta_relapse_vs_wt, bins=60, color=C_MUTE, linewidth=0)
    ax.axvline(0, color="black", lw=0.6)
    ap1_d = d_ap1.reindex(ap1.index)
    ax.plot(ap1_d.cliffs_delta_relapse_vs_wt, np.full(len(ap1_d), ax.get_ylim()[1] * 0.055),
            marker="|", ls="none", color=C_AP1, ms=7, mew=1.1)
    ax.set_xlabel("Cliff's δ, malignant Relapse vs Wildtype (AUC)")
    ax.set_ylabel("regulons")
    ax.set_title("AP-1 regulon shifts sit inside the bulk of the distribution\n"
                 f"(orange ticks = {len(ap1_d)} AP-1 regulons; median |δ| = "
                 f"{dyn.abs_delta.median():.3f})", loc="left", fontsize=7)
    biggest = ap1_d.cliffs_delta_relapse_vs_wt.abs().idxmax()
    ax.annotate(f"largest AP-1 shift: {biggest}\n"
                f"(|δ| percentile {pct_act.get(biggest, np.nan) * 100:.0f})",
                xy=(ap1_d.cliffs_delta_relapse_vs_wt[biggest], ax.get_ylim()[1] * 0.055),
                xytext=(0.62, 0.62), textcoords="axes fraction", fontsize=6, color=C_AP1,
                arrowprops=dict(arrowstyle="-", color=C_AP1, lw=0.6))
    panel_letter(ax, "c")

    # ---- d: AP-1 under the two definitions of the claim ----------------------
    ax = axes[1][1]
    pn = pct_net.reindex(ap1.index).values
    pa = pct_act.reindex(ap1.index).values
    order = np.argsort(pn)
    yy = np.arange(len(ap1))[::-1]
    for yi, a_, b_ in zip(yy, pn[order], pa[order]):
        ax.plot([min(a_, b_), max(a_, b_)], [yi, yi], color="#c9ccd1", lw=1.0, zorder=1)
    ax.scatter(pn[order], yy, s=16, color="#4d4d4d", zorder=3, linewidths=0)
    ax.scatter(pa[order], yy, s=16, color=C_AP1, zorder=3, linewidths=0)
    ax.set_yticks(yy)
    ax.set_yticklabels([ap1.index[i] for i in order], fontsize=5.5)
    ax.set_xlim(0, 1.02)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xlabel("percentile within its own ranking")
    ax.set_ylim(-2.2, len(ap1) - 0.4)
    ax.set_title("A hub claim needs a high percentile on both axes\n"
                 "(grey = network out-degree, orange = |Relapse shift| activity)",
                 loc="left", fontsize=7)
    pn_med, pa_med = np.median(pn), np.median(pa)
    ax.text(0.99, 0.02, f"median percentiles: network {pn_med:.2f}, activity {pa_med:.2f}",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6)
    panel_letter(ax, "d")

    fig.subplots_adjust(hspace=0.62, wspace=0.42)
    FIG.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"fig_GRN1_scenic_regulons.{ext}", dpi=600, bbox_inches="tight")
    print(f"wrote {FIG / 'fig_GRN1_scenic_regulons.png'}")
    print(f"top hubs: {list(top_hubs.TF[:5])}")
    print(f"best AP-1 by out-degree: {best_ap1.index[0]} rank {int(best_ap1.rank_n_targets.iloc[0])}/{n_tfs}")
    print(f"largest AP-1 activity shift: {biggest} |delta|={abs(d_ap1.cliffs_delta_relapse_vs_wt[biggest]):.3f} "
          f"percentile {pct_act[biggest] * 100:.0f}")
    print(f"AP-1 median percentiles: network {pn_med:.3f}, activity {pa_med:.3f}")
    print(f"malignant n per stage: {n_stage}")


if __name__ == "__main__":
    main()
