#!/usr/bin/env python3
"""
cellchat_v3_celltype_figures.py  (per-cluster revision)
========================================================
CellChat V3 analysis at CELL-TYPE level, using PER-CLUSTER semantics.

The 18-group per-cluster CellChat result (cellchat_result_v3_ctcl.rds, the
only valid grouping) is aggregated to 10 cell types by summing the
source/target rows of the communication matrices:

  Malignant   = Malignant_{0,6,7,13}      Macrophage = Macrophage_{1,8,11}
  T_cell      = T_cell_{2,9}              Microglia  = Microglia_{3,5}
  Endothelial = Endothelial_{4,12}        Pericyte   = Pericyte_{10}
  Astrocyte   = Astrocyte_{14}            B_cell     = B_cell_{15}
  Neutrophil  = Neutrophil_{16}           Dendritic  = Dendritic_{17}

(Plasma_cell / Mast_cell have NO dominant cluster in the 18-cluster annotation
and are therefore absent — per-cluster semantics.)

Writes:
  figures/50..55_cellchat_*_v3.png                  — previews
  stage04/outputs/figures/cellchat/*_v3.{png,pdf}   — archival
  results/tables/stage04_cellchat_v3_*.csv          — numbers
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx

# --- figure style (portable) ---
# The published style module is resolved at run time instead of being
# pinned to one machine: $FIGURE_STYLE_RUNTIME, then a runtime.py or
# kernel.py shipped inside this repository, then the Wisp skills
# toolchain if installed. When none is found the script still runs,
# with a warning and matplotlib defaults, exactly as the original
# try/except fallback did.
def _load_figure_style():
    import os
    from pathlib import Path

    cands = []
    env = os.environ.get("FIGURE_STYLE_RUNTIME")
    if env:
        cands.append(Path(env))
    here = Path(__file__).resolve()
    for up in here.parents:
        cands.append(up / "figure-style" / "runtime.py")
        cands.append(up / "figure-style" / "kernel.py")
        if up.name == "NA202607_code":
            break
    cands.append(Path.home() / "wisp-science" / "skills"
                 / "figure-style" / "runtime.py")
    for c in cands:
        if c.is_file():
            g = {"__name__": "_figure_style"}
            exec(compile(c.read_text(encoding="utf-8"), str(c), "exec"), g)
            if "apply_figure_style" in g:
                return g["apply_figure_style"]
    return None


_style = _load_figure_style()
if _style is None:
    import sys as _sys
    print("[figure-style] style module not found; matplotlib defaults. "
          "Set FIGURE_STYLE_RUNTIME to reproduce the published look.",
          file=_sys.stderr)

    def apply_figure_style(*a, **k):
        return None
else:
    apply_figure_style = _style
apply_figure_style()

PROJ = r"D:\wisp-sci\ScMice\newAnno"
EXTR = os.path.join(PROJ, "stage04_cell_communication",
                    "outputs", "cellchat", "cellchat_v3_ctcl_extract")
CCDIR = os.path.join(PROJ, "stage04_cell_communication", "outputs", "cellchat")
FIGPREV = os.path.join(PROJ, "figures")
FIGSTAGE = os.path.join(PROJ, "stage04_cell_communication",
                        "outputs", "figures", "cellchat")
TBLDIR = os.path.join(PROJ, "results", "tables")
for d in (FIGPREV, FIGSTAGE, TBLDIR):
    os.makedirs(d, exist_ok=True)

# ── Unified palette (single source of truth) ──
exec(open(os.path.join(PROJ, "analysis", "scripts", "unified_palette.py"),
          encoding="utf-8").read())
CT_COLORS = dict(CELLTYPE_COLORS)          # 10 cell types (Astrocyte = #F781BF)
CT_COLORS.setdefault("Reactive_Astrocyte", CELLTYPE_COLORS.get("Astrocyte", "#F781BF"))
CT_COLORS.setdefault("Plasma_cell", "#6A3D9A")
CT_COLORS.setdefault("Mast_cell", "#B15928")
GROUP_COLORS = dict(GROUP_COLORS)          # Wildtype/CIN/Treat/Relapse
CT_ORDER = ["Malignant", "Macrophage", "Microglia", "T_cell", "Endothelial",
            "Pericyte", "Astrocyte", "B_cell", "Neutrophil", "Dendritic"]

def type_of(group):
    """map 18-group id -> 10 cell types (per-cluster semantics)."""
    t = group.rsplit("_", 1)[0]
    return t  # group ids are already "<Type>_<cluster>"

# ── load + aggregate 18-group ctcl result ───────────────────────────────────
nc18 = pd.read_csv(os.path.join(EXTR, "net_count_matrix.csv"), index_col=0)
nw18 = pd.read_csv(os.path.join(EXTR, "net_weight_matrix.csv"), index_col=0)
ia18 = pd.read_csv(os.path.join(EXTR, "interactions_all.csv"))

def agg_matrix(M):
    idx = pd.Series([type_of(c) for c in M.index], index=M.index)
    col = pd.Series([type_of(c) for c in M.columns], index=M.columns)
    out = M.groupby(idx, axis=0, sort=False).sum()
    out = out.T.groupby(col, axis=0, sort=False).sum().T
    return out.reindex(index=CT_ORDER, columns=CT_ORDER).fillna(0)

nc = agg_matrix(nc18)
nw = agg_matrix(nw18)

def agg_long(inter):
    d = inter.copy()
    d["source_type"] = d["source"].map(type_of)
    d["target_type"] = d["target"].map(type_of)
    return d

ia = agg_long(ia18)

# per-group aggregation
grp_nc = {}; grp_nw = {}
for g in GROUP_COLORS:
    nc_g = pd.read_csv(os.path.join(EXTR, f"net_count_{g}.csv"), index_col=0)
    nw_g = pd.read_csv(os.path.join(EXTR, f"net_weight_{g}.csv"), index_col=0)
    grp_nc[g] = agg_matrix(nc_g)
    grp_nw[g] = agg_matrix(nw_g)

def save(fig, name):
    for ext, d in [("png", FIGPREV), ("pdf", FIGSTAGE)]:
        fig.savefig(os.path.join(d, name + "." + ext), dpi=300,
                    bbox_inches="tight", facecolor="white", edgecolor="none")
    plt.close(fig)
    print(f"saved {name}.png/.pdf")

# ═══════════════════════════════════════════════════════════════════════════
# FIG 50 — 10×10 overview heatmap
# ═══════════════════════════════════════════════════════════════════════════
def fig50():
    nc_o = nc.loc[CT_ORDER, CT_ORDER].astype(int)
    nw_o = nw.loc[CT_ORDER, CT_ORDER]
    mal_i = CT_ORDER.index("Malignant")
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 6.0))
    for ax, M, title, cmap in [
        (axes[0], nc_o, "Number of inferred interactions (cell-type pair)", "YlOrRd"),
        (axes[1], nw_o, "Communication strength (aggregated probability)", "YlGnBu"),
    ]:
        vmax = M.values.max() if cmap == "YlGnBu" else None
        im = ax.imshow(M.values, cmap=cmap, aspect="auto")
        ax.set_xticks(range(10)); ax.set_xticklabels(CT_ORDER, rotation=45, ha="right", fontsize=9)
        ax.set_yticks(range(10)); ax.set_yticklabels(CT_ORDER, fontsize=9)
        ax.set_title(title, fontsize=11, fontweight="bold", pad=8)
        for i in range(10):
            for j in range(10):
                v = M.values[i, j]
                if v == 0: continue
                lab = f"{v:.0f}" if cmap == "YlOrRd" else f"{v:.1e}"
                hi = (cmap == "YlOrRd" and v > 30) or (cmap == "YlGnBu" and v > 0.5 * vmax)
                ax.text(j, i, lab, ha="center", va="center", fontsize=7,
                        color="white" if hi else "#111")
        for off in (-0.5, 0.5):
            ax.axhline(mal_i + off, color="#222", lw=1.8)
            ax.axvline(mal_i + off, color="#222", lw=1.8)
        cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
        cb.set_label("count" if cmap == "YlOrRd" else "probability", fontsize=9)
    fig.suptitle("CellChat V3 — per-cluster aggregated cell types (10 types, n=3,808 interactions)",
                 fontsize=12, fontweight="bold", y=1.02)
    fig.tight_layout()
    save(fig, "50_cellchat_overview_v3")

# ═══════════════════════════════════════════════════════════════════════════
# FIG 51 — degree
# ═══════════════════════════════════════════════════════════════════════════
def fig51():
    out_c = nc.sum(axis=1); in_c = nc.sum(axis=0)
    total = (out_c + in_c).sort_values()
    y = np.arange(len(total))
    fig, ax = plt.subplots(figsize=(8.2, 5.4))
    ax.barh(y - 0.18, out_c[total.index], height=0.36, color=[CT_COLORS[c] for c in total.index], alpha=0.85)
    ax.barh(y + 0.18, in_c[total.index], height=0.36, color=[CT_COLORS[c] for c in total.index], alpha=0.35)
    ax.set_yticks(y); ax.set_yticklabels(total.index, fontsize=9)
    ax.set_xlabel("number of inferred interactions")
    ax.set_title("Communication partners per cell type (per-cluster semantics)\n"
                 "Malignant is top target and top source", fontsize=11, fontweight="bold", pad=8)
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(facecolor="#4C72B0", alpha=0.85, label="outgoing (source)"),
                       Patch(facecolor="#4C72B0", alpha=0.35, label="incoming (target)")],
              loc="lower right", frameon=False, fontsize=9)
    ax.margins(x=0.06)
    save(fig, "51_cellchat_degree_v3")

# ═══════════════════════════════════════════════════════════════════════════
# FIG 52 — Malignant hub
# ═══════════════════════════════════════════════════════════════════════════
def fig52():
    pairs = ia.copy()
    to_mal = pairs[pairs["target_type"] == "Malignant"].groupby("source_type")["prob"].sum().sort_values(ascending=False)
    fr_mal = pairs[pairs["source_type"] == "Malignant"].groupby("target_type")["prob"].sum().sort_values(ascending=False)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.0))
    for ax, S, title in [(axes[0], to_mal, "Signals received by Malignant (type → Malignant)"),
                          (axes[1], fr_mal, "Signals sent by Malignant (Malignant → type)")]:
        y = np.arange(len(S))
        ax.barh(y, S.values * 1e5, color=[CT_COLORS[c] if c in CT_COLORS else "#888" for c in S.index],
                alpha=0.9, height=0.62)
        ax.set_yticks(y); ax.set_yticklabels(S.index, fontsize=9)
        for i, v in enumerate(S.values * 1e5):
            ax.text(v, i, f" {v:.2f}", va="center", fontsize=7.5)
        ax.set_xlabel("aggregated interaction probability (x1e-5)")
        ax.set_title(title, fontsize=10.5, fontweight="bold", pad=8)
        ax.margins(x=0.12)
    fig.suptitle("Malignant cell communication hub (CellChat V3, per-cluster)", fontsize=12,
                 fontweight="bold", y=1.02)
    fig.tight_layout()
    save(fig, "52_cellchat_malignant_hub_v3")

# ═══════════════════════════════════════════════════════════════════════════
# FIG 53 — pathway bubble
# ═══════════════════════════════════════════════════════════════════════════
def fig53():
    ptab = ia.pivot_table(index="pathway_name", columns="source_type", values="prob",
                          aggfunc="sum", fill_value=0)
    ptab = ptab.loc[ptab.sum(axis=1).sort_values(ascending=False).head(14).index]
    cols = [c for c in CT_ORDER if c in ptab.columns]
    ptab = ptab[cols]
    pmax = ptab.values.max()
    shown = ptab.where(ptab.values >= 0.04 * pmax, np.nan)
    fig, ax = plt.subplots(figsize=(9.6, 7.2))
    X, Y = np.meshgrid(range(len(cols)), range(len(ptab)))
    sizes = np.sqrt(np.nan_to_num(shown.values / pmax)) * 620 + 12
    sc = ax.scatter(X, Y, s=sizes, c=np.nan_to_num(shown.values), cmap="YlOrRd",
                    vmin=0, vmax=pmax, edgecolors="#333", linewidths=0.4)
    ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols, rotation=45, ha="right", fontsize=8.5)
    ax.set_yticks(range(len(ptab))); ax.set_yticklabels(ptab.index, fontsize=9)
    ax.set_xlabel("source cell type"); ax.set_ylabel("signaling pathway")
    cb = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.03)
    cb.set_label("aggregated interaction probability", fontsize=9)
    for frac, lab in [(1.0, f"{pmax:.1e}"), (0.3, f"{0.3*pmax:.1e}"), (0.08, f"{0.08*pmax:.1e}")]:
        ax.scatter([], [], s=np.sqrt(frac) * 620 + 12, c="#E8C15A", edgecolors="#333",
                   linewidths=0.4, label=lab)
    ax.legend(title="probability", loc="lower right", frameon=False, fontsize=8,
              title_fontsize=8, labelspacing=1.4, handletextpad=0.6)
    ax.set_title("Top signaling pathways by source cell type (CellChat V3, per-cluster; dots <4% suppressed)",
                 fontsize=11, fontweight="bold", pad=8)
    fig.tight_layout()
    save(fig, "53_cellchat_pathway_bubble_v3")

# ═══════════════════════════════════════════════════════════════════════════
# FIG 54 — group comparison
# ═══════════════════════════════════════════════════════════════════════════
def fig54():
    groups = list(GROUP_COLORS)
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.8))
    # a) total
    ax = axes[0]
    totals = {g: int(v.values.sum()) for g, v in grp_nc.items()}
    ax.bar(groups, [totals[g] for g in groups], color=[GROUP_COLORS[g] for g in groups], alpha=0.9)
    for i, g in enumerate(groups):
        ax.text(i, totals[g], f"{totals[g]:,}", ha="center", va="bottom", fontsize=9)
    ax.set_ylabel("inferred interactions"); ax.set_ylim(0, max(totals.values()) * 1.15)
    ax.set_title("Total interactions per group\n(≤5,000 cells/group, seed 42)", fontsize=10.5, fontweight="bold", pad=8)
    # b) Malignant in/out
    ax = axes[1]
    x = np.arange(len(groups)); w = 0.36
    outs = [int(grp_nc[g].loc["Malignant"].sum()) for g in groups]
    ins  = [int(grp_nc[g]["Malignant"].sum()) for g in groups]
    ax.bar(x - w/2, outs, w, color="#E41A1C", alpha=0.85, label="Malignant outgoing")
    ax.bar(x + w/2, ins, w, color="#E41A1C", alpha=0.4, label="Malignant incoming")
    ax.set_xticks(x); ax.set_xticklabels(groups, fontsize=9)
    ax.set_ylabel("interactions involving Malignant")
    ax.set_title("Malignant communication per group", fontsize=10.5, fontweight="bold", pad=8)
    ax.legend(frameon=False, fontsize=8.5, loc="upper right")
    # c) top-6 pathway strength per group
    ax = axes[2]
    pw_grp = {}
    for g in groups:
        ig = pd.read_csv(os.path.join(EXTR, f"interactions_{g}.csv"))
        ig["source_type"] = ig["source"].map(type_of)
        pw_grp[g] = ig.groupby("pathway_name")["prob"].sum() * 1e5
    pw_df = pd.DataFrame(pw_grp).fillna(0)
    top6 = pw_df.sum(axis=1).sort_values(ascending=False).head(6).index
    pw6 = pw_df.loc[top6, groups]
    x = np.arange(len(top6)); w = 0.2
    for i, g in enumerate(groups):
        ax.bar(x + (i - 1.5) * w, pw6[g], w, color=GROUP_COLORS[g], label=g, alpha=0.9)
    ax.set_xticks(x); ax.set_xticklabels(top6, fontsize=8.5, rotation=30, ha="right")
    ax.set_ylabel("pathway probability (x1e-5)")
    ax.set_title("Top-6 pathway strength across groups", fontsize=10.5, fontweight="bold", pad=8)
    ax.legend(frameon=False, fontsize=8, ncol=2, loc="upper right")
    fig.suptitle("CellChat V3 (per-cluster) — stage-group comparison (WT → CIN → Treat → Relapse)",
                 fontsize=12, fontweight="bold", y=1.04)
    fig.tight_layout()
    save(fig, "54_cellchat_group_comparison_v3")

# ═══════════════════════════════════════════════════════════════════════════
# FIG 55 — key network (top-20 edges)
# ═══════════════════════════════════════════════════════════════════════════
def fig55():
    top_pathways = ["APP", "MIF", "COLLAGEN", "FN1", "LAMININ", "GALECTIN", "MHC-II", "VEGF"]
    sub = ia[ia["pathway_name"].isin(top_pathways)].copy()
    sub = sub[sub["source_type"] != sub["target_type"]]
    edge_w = sub.groupby(["source_type", "target_type"])["prob"].sum().sort_values(ascending=False).head(20)
    G = nx.DiGraph()
    G.add_nodes_from(CT_ORDER)
    for (s, t), p in edge_w.items():
        G.add_edge(s, t, weight=p)
    pos = nx.circular_layout(G, scale=1.1)
    fig, ax = plt.subplots(figsize=(9.8, 9.2))
    deg = dict(G.degree())
    node_sizes = [150 + 260 * (deg[c] / max(deg.values())) for c in G.nodes]
    wmax = max(G[u][v]["weight"] for u, v in G.edges)
    nx.draw_networkx_edges(G, pos, ax=ax, width=[1.2 + 6 * G[u][v]["weight"] / wmax for u, v in G.edges],
                           alpha=0.6, edge_color="#444444", arrows=True, arrowsize=11,
                           node_size=node_sizes, arrowstyle="-|>", connectionstyle="arc3,rad=0.12")
    nx.draw_networkx_nodes(G, pos, ax=ax, node_color=[CT_COLORS[c] for c in G.nodes],
                           node_size=node_sizes, edgecolors="#333", linewidths=1.0)
    nx.draw_networkx_labels(G, pos, ax=ax, font_size=9, font_color="#111")
    ax.axis("off")
    ax.set_title("Key signaling networks (APP, MIF, COLLAGEN, FN1, LAMININ, GALECTIN, MHC-II, VEGF)\n"
                 "top-20 edges, per-cluster semantics; edge width ∝ probability; node size ∝ degree",
                 fontsize=10.5, fontweight="bold", pad=10)
    save(fig, "55_cellchat_key_network_v3")

# ═══════════════════════════════════════════════════════════════════════════
# Export tables
# ═══════════════════════════════════════════════════════════════════════════
def export_tables():
    deg = pd.DataFrame({"outgoing_count": nc.sum(axis=1), "incoming_count": nc.sum(axis=0),
                        "total_partners": nc.sum(axis=1) + nc.sum(axis=0)})
    deg["outgoing_share_%"] = (deg.outgoing_count / deg.outgoing_count.sum() * 100).round(2)
    deg["incoming_share_%"] = (deg.incoming_count / deg.incoming_count.sum() * 100).round(2)
    deg.to_csv(os.path.join(TBLDIR, "stage04_cellchat_v3_degree_summary.csv"))
    to_mal = ia[ia.target_type == "Malignant"].groupby("source_type").agg(
        n=("interaction_name", "count"), total_prob=("prob", "sum")).sort_values("total_prob", ascending=False)
    fr_mal = ia[ia.source_type == "Malignant"].groupby("target_type").agg(
        n=("interaction_name", "count"), total_prob=("prob", "sum")).sort_values("total_prob", ascending=False)
    hub = pd.concat([to_mal.assign(direction="-> Malignant"), fr_mal.assign(direction="Malignant ->")])
    hub.to_csv(os.path.join(TBLDIR, "stage04_cellchat_v3_malignant_hub.csv"))
    rows = []
    for g in GROUP_COLORS:
        ig = pd.read_csv(os.path.join(EXTR, f"interactions_{g}.csv"))
        ig["source_type"] = ig["source"].map(type_of)
        ig["target_type"] = ig["target"].map(type_of)
        sub = ig.groupby("pathway_name")["prob"].sum()
        for pw, v in sub.items():
            rows.append({"group": g, "pathway": pw, "total_prob": v})
    pwdf = pd.DataFrame(rows)
    pw_pivot = pwdf.pivot(index="pathway", columns="group", values="total_prob").fillna(0)
    pw_pivot["global_total"] = ia.groupby("pathway_name")["prob"].sum()
    pw_pivot = pw_pivot.sort_values("global_total", ascending=False)
    pw_pivot.to_csv(os.path.join(TBLDIR, "stage04_cellchat_v3_pathway_summary.csv"))
    nc.astype(int).to_csv(os.path.join(TBLDIR, "stage04_cellchat_v3_net_count.csv"))
    nw.to_csv(os.path.join(TBLDIR, "stage04_cellchat_v3_net_weight.csv"))
    print("exported tables")

if __name__ == "__main__":
    fig50(); fig51(); fig52(); fig53(); fig54(); fig55()
    export_tables()
    print("ALL DONE")




