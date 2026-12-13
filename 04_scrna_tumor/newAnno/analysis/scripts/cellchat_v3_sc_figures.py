#!/usr/bin/env python3
"""
cellchat_v3_sc_figures.py
==========================
CellChat V3 analysis: malignant subclusters (SC0-SC15) x non-malignant types.

Reads stage04/outputs/cellchat/cellchat_v3_sc_extract/*.csv
Writes:
  figures/70..75_cellchat_sc_*.png            — previews (project convention)
  stage04/outputs/figures/cellchat/*_sc_*.pdf — archival
  results/tables/stage04_cellchat_v3_sc_*.csv — numbers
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
                    "outputs", "cellchat", "cellchat_v3_sc_extract")
FIGPREV = os.path.join(PROJ, "figures")
FIGSTAGE = os.path.join(PROJ, "stage04_cell_communication",
                        "outputs", "figures", "cellchat")
TBLDIR = os.path.join(PROJ, "results", "tables")
for d in (FIGPREV, FIGSTAGE, TBLDIR):
    os.makedirs(d, exist_ok=True)

# SC colors: tab20 colormap (SC0-SC15) per unified palette convention
import matplotlib.colors as mcolors
# ── Unified palette (single source of truth) ──
exec(open(os.path.join(PROJ, "analysis", "scripts", "unified_palette.py"),
          encoding="utf-8").read())
SC_COLORS = {s: SUB_CLUSTER_COLORS[s] for s in SUB_CLUSTER_ORDER}   # SC0..SC15 (unified)
TYPE_COLORS = {k: v for k, v in CELLTYPE_COLORS.items() if k != "Malignant"}
TYPE_COLORS.setdefault("Reactive_Astrocyte", CELLTYPE_COLORS.get("Astrocyte", "#F781BF"))
GROUP_COLORS = dict(GROUP_COLORS)          # Wildtype/CIN/Treat/Relapse
ALL_COLORS = {**SC_COLORS, **TYPE_COLORS}

nc  = pd.read_csv(os.path.join(EXTR, "net_count_matrix.csv"), index_col=0)
nw  = pd.read_csv(os.path.join(EXTR, "net_weight_matrix.csv"), index_col=0)
ia  = pd.read_csv(os.path.join(EXTR, "interactions_all.csv"))
SC  = [c for c in nc.index if c.startswith("SC")]
SC_sorted = sorted(SC, key=lambda x: int(x[2:]))
TYPES = [c for c in nc.index if not c.startswith("SC")]

def save(fig, name):
    for ext, d in [("png", FIGPREV), ("pdf", FIGSTAGE)]:
        fig.savefig(os.path.join(d, name + "." + ext), dpi=300,
                    bbox_inches="tight", facecolor="white", edgecolor="none")
    plt.close(fig)
    print(f"saved {name}.png/.pdf")

# ═══════════════════════════════════════════════════════════════════════════
# FIG 70 — 25×25 overview (SC block + type block)
# ═══════════════════════════════════════════════════════════════════════════
def fig70():
    order = SC_sorted + TYPES
    M = nc.loc[order, order].astype(int)
    fig, ax = plt.subplots(figsize=(11.5, 10.5))
    im = ax.imshow(M.values, cmap="YlOrRd", aspect="auto")
    ax.set_xticks(range(25)); ax.set_xticklabels(order, rotation=90, fontsize=6)
    ax.set_yticks(range(25)); ax.set_yticklabels(order, fontsize=6)
    # SC/type boundary lines
    ax.axhline(len(SC) - 0.5, color="#222", lw=1.4)
    ax.axvline(len(SC) - 0.5, color="#222", lw=1.4)
    ax.set_title("CellChat V3 — malignant subclusters × TME types (25 groups, n=12,161)",
                 fontsize=11, fontweight="bold", pad=10)
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
    cb.set_label("number of interactions", fontsize=9)
    fig.tight_layout()
    save(fig, "70_cellchat_sc_overview_v3")

# ═══════════════════════════════════════════════════════════════════════════
# FIG 71 — SC → types communication (16×9 heatmap, out and in)
# ═══════════════════════════════════════════════════════════════════════════
def fig71():
    outM = nc.loc[SC_sorted, TYPES]
    inM  = nc.loc[TYPES, SC_sorted]
    fig, axes = plt.subplots(1, 2, figsize=(14, 7))
    for ax, M, title in [(axes[0], outM, "Subcluster → TME type (outgoing)"),
                          (axes[1], inM.T, "TME type → Subcluster (incoming)")]:
        im = ax.imshow(M.values, cmap="YlOrRd", aspect="auto")
        ax.set_xticks(range(M.shape[1])); ax.set_xticklabels(M.columns, rotation=45, ha="right", fontsize=8)
        ax.set_yticks(range(M.shape[0])); ax.set_yticklabels(M.index, fontsize=8)
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                v = M.values[i, j]
                if v > 0:
                    ax.text(j, i, str(int(v)), ha="center", va="center", fontsize=5.5,
                            color="white" if v >= 20 else "#111")
        ax.set_title(title, fontsize=11, fontweight="bold", pad=8)
        cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
        cb.set_label("interactions", fontsize=8)
    fig.suptitle("Malignant subcluster vs TME cell type communication (CellChat V3)",
                 fontsize=12, fontweight="bold", y=1.03)
    fig.tight_layout()
    save(fig, "71_cellchat_sc_type_heatmap_v3")

# ═══════════════════════════════════════════════════════════════════════════
# FIG 72 — top communication partners per subcluster (bars, out)
# ═══════════════════════════════════════════════════════════════════════════
def fig72():
    outM = nc.loc[SC_sorted, TYPES]
    total = outM.sum(axis=1).sort_values(ascending=False)
    top8 = total.head(8).index
    sub = outM.loc[top8]
    # normalize per-SC fraction of communication to each type
    frac = sub.div(sub.sum(axis=1), axis=0) * 100
    fig, ax = plt.subplots(figsize=(10.5, 5.2))
    y = np.arange(len(top8))
    left = np.zeros(len(top8))
    for t in TYPES:
        ax.barh(y, frac[t].values, left=left, height=0.62,
                color=TYPE_COLORS[t], label=t, alpha=0.9)
        left += frac[t].values
    ax.set_yticks(y)
    labels = [f"{s}  (n={int(nc.loc[s].sum() + nc[s].sum()):,} total)" for s in top8]
    ax.set_yticklabels(labels, fontsize=9)
    ax.set_xlabel("% of subcluster outgoing communication")
    ax.set_title("Top-8 communicating subclusters — partner type composition",
                 fontsize=11, fontweight="bold", pad=8)
    ax.legend(frameon=False, fontsize=7.5, ncol=3, loc="lower center", bbox_to_anchor=(0.5, -0.22))
    ax.margins(x=0.02)
    save(fig, "72_cellchat_sc_top_partners_v3")

# ═══════════════════════════════════════════════════════════════════════════
# FIG 73 — SC pathway fingerprint (16 SC × top pathways)
# ═══════════════════════════════════════════════════════════════════════════
def fig73():
    msrc = ia[ia.source.isin(SC_sorted)].groupby(["source", "pathway_name"])["prob"].sum().unstack(fill_value=0)
    top_pw = msrc.sum().sort_values(ascending=False).head(12).index
    M = msrc[top_pw].loc[SC_sorted]
    pmax = M.values.max()
    shown = M.where(M.values >= 0.03 * pmax, np.nan)
    fig, ax = plt.subplots(figsize=(11, 8))
    X, Y = np.meshgrid(range(M.shape[1]), range(M.shape[0]))
    sizes = np.sqrt(np.nan_to_num(shown.values / pmax)) * 520 + 10
    sc = ax.scatter(X, Y, s=sizes, c=np.nan_to_num(shown.values), cmap="YlOrRd",
                    vmin=0, vmax=pmax, edgecolors="#333", linewidths=0.4)
    ax.set_xticks(range(M.shape[1])); ax.set_xticklabels(top_pw, rotation=45, ha="right", fontsize=8.5)
    ax.set_yticks(range(M.shape[0])); ax.set_yticklabels(M.index, fontsize=8.5)
    ax.set_xlabel("signaling pathway"); ax.set_ylabel("malignant subcluster")
    cb = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.03)
    cb.set_label("aggregated interaction probability", fontsize=8)
    for frac, lab in [(1.0, f"{pmax:.1e}"), (0.2, f"{0.2*pmax:.1e}")]:
        ax.scatter([], [], s=np.sqrt(frac) * 520 + 10, c="#E8C15A", edgecolors="#333",
                   linewidths=0.4, label=lab)
    ax.legend(title="probability", loc="lower right", frameon=False, fontsize=7.5,
              title_fontsize=7.5, labelspacing=1.2)
    ax.set_title("Signaling pathway fingerprint of malignant subclusters (dots <3% suppressed)",
                 fontsize=11, fontweight="bold", pad=8)
    fig.tight_layout()
    save(fig, "73_cellchat_sc_pathway_fingerprint_v3")

# ═══════════════════════════════════════════════════════════════════════════
# FIG 74 — group dynamics: SC outgoing communication across WT/CIN/Treat/Relapse
# ═══════════════════════════════════════════════════════════════════════════
def fig74():
    groups = ["Wildtype", "CIN", "Treat", "Relapse"]
    tot = []
    sc_out = {g: [] for g in groups}
    for g in groups:
        ng = pd.read_csv(os.path.join(EXTR, f"net_count_{g}.csv"), index_col=0)
        tot.append(int(ng.values.sum()))
        mg = [c for c in ng.index if c.startswith("SC")]
        for s in SC_sorted:
            sc_out[g].append(int(ng.loc[s, [c for c in ng.columns if not c.startswith("SC")]].sum()) if s in ng.index else 0)
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8))
    ax = axes[0]
    x = np.arange(len(groups))
    ax.bar(x, tot, color=[GROUP_COLORS[g] for g in groups], alpha=0.9)
    for i, v in enumerate(tot):
        ax.text(i, v, f"{v:,}", ha="center", va="bottom", fontsize=9)
    ax.set_xticks(x); ax.set_xticklabels(groups, fontsize=9)
    ax.set_ylabel("total interactions"); ax.set_ylim(0, max(tot) * 1.15)
    ax.set_title("Total SC×type communication per group", fontsize=10.5, fontweight="bold", pad=8)
    ax = axes[1]
    bot = np.zeros(len(groups))
    for i, s in enumerate(SC_sorted):
        vals = np.array([sc_out[g][i] for g in groups])
        if vals.sum() == 0: continue
        ax.bar(x, vals, 0.62, bottom=bot, color=SC_COLORS[s], label=s, alpha=0.9)
        bot += vals
    ax.set_xticks(x); ax.set_xticklabels(groups, fontsize=9)
    ax.set_ylabel("subcluster outgoing to TME")
    ax.set_title("Subcluster outgoing communication per group", fontsize=10.5, fontweight="bold", pad=8)
    ax.set_ylim(0, max(bot) * 1.15)
    ax.legend(frameon=False, fontsize=6.5, ncol=2, loc="upper right")
    fig.suptitle("CellChat V3 (SC×type) — stage dynamics", fontsize=12, fontweight="bold", y=1.04)
    fig.tight_layout()
    save(fig, "74_cellchat_sc_group_dynamics_v3")

# ═══════════════════════════════════════════════════════════════════════════
# FIG 75 — SC↔type key network (top-25 edges)
# ═══════════════════════════════════════════════════════════════════════════
def fig75():
    sub = ia[(ia.source.isin(SC) | ia.target.isin(SC))].copy()
    sub = sub[sub.source != sub.target]
    edge_w = sub.groupby(["source", "target"])["prob"].sum().sort_values(ascending=False).head(25)
    G = nx.DiGraph()
    G.add_nodes_from(SC_sorted + TYPES)
    for (s, t), p in edge_w.items():
        G.add_edge(s, t, weight=p)
    # layout: SC left half, types right half
    sc_nodes = [n for n in G.nodes if n in SC]
    tp_nodes = [n for n in G.nodes if n not in SC]
    pos = {}
    for i, n in enumerate(sc_nodes):
        pos[n] = (-1.2, 1 - 2 * i / max(len(sc_nodes) - 1, 1))
    for i, n in enumerate(tp_nodes):
        pos[n] = (1.2, 1 - 2 * i / max(len(tp_nodes) - 1, 1))
    fig, ax = plt.subplots(figsize=(10.5, 9.5))
    deg = dict(G.degree())
    node_sizes = [80 + 300 * (deg[n] / max(deg.values())) for n in G.nodes]
    wmax = max(G[u][v]["weight"] for u, v in G.edges)
    nx.draw_networkx_edges(G, pos, ax=ax, width=[1.0 + 5 * G[u][v]["weight"] / wmax for u, v in G.edges],
                           alpha=0.6, edge_color="#777777", arrows=True, arrowsize=10,
                           node_size=node_sizes, arrowstyle="-|>", connectionstyle="arc3,rad=0.10")
    nx.draw_networkx_nodes(G, pos, ax=ax, node_color=[ALL_COLORS[n] for n in G.nodes],
                           node_size=node_sizes, edgecolors="#333", linewidths=1.0)
    nx.draw_networkx_labels(G, pos, ax=ax, font_size=8, font_color="#111")
    ax.axis("off")
    ax.set_title("Subcluster-TME communication network (top-25 edges, CellChat V3)",
                 fontsize=11, fontweight="bold", pad=10)
    save(fig, "75_cellchat_sc_network_v3")

# ═══════════════════════════════════════════════════════════════════════════
# tables
# ═══════════════════════════════════════════════════════════════════════════
def export_tables():
    # SC degree
    deg = pd.DataFrame({
        "n_cells": pd.read_csv(os.path.join(PROJ, "stage04_cell_communication",
                                            "outputs", "cellchat", "cell_metadata_v3_sc.csv"),
                               index_col=0)["celltype_group"].value_counts(),
        "outgoing_to_TME": nc.loc[SC].sum(axis=1),
        "incoming_from_TME": nc[SC].sum(axis=0),
        "total_comm": nc.loc[SC].sum(axis=1) + nc[SC].sum(axis=0),
    })
    deg = deg.sort_values("total_comm", ascending=False)
    deg.to_csv(os.path.join(TBLDIR, "stage04_cellchat_v3_sc_degree_summary.csv"))
    # SC×type matrices
    nc.loc[SC_sorted, TYPES].to_csv(os.path.join(TBLDIR, "stage04_cellchat_v3_sc_out_to_types.csv"))
    nc.loc[TYPES, SC_sorted].to_csv(os.path.join(TBLDIR, "stage04_cellchat_v3_sc_in_from_types.csv"))
    # SC pathway fingerprint
    msrc = ia[ia.source.isin(SC)].groupby(["source", "pathway_name"])["prob"].sum().unstack(fill_value=0)
    msrc.to_csv(os.path.join(TBLDIR, "stage04_cellchat_v3_sc_pathways.csv"))
    # per-group dynamics
    rows = []
    for g in ["Wildtype", "CIN", "Treat", "Relapse"]:
        ng = pd.read_csv(os.path.join(EXTR, f"net_count_{g}.csv"), index_col=0)
        for s in SC_sorted:
            out_v = int(ng.loc[s, [c for c in ng.columns if not c.startswith("SC")]].sum()) if s in ng.index else 0
            rows.append({"group": g, "subcluster": s, "outgoing_to_TME": out_v})
    pd.DataFrame(rows).to_csv(os.path.join(TBLDIR, "stage04_cellchat_v3_sc_group_dynamics.csv"), index=False)
    print("exported tables")

if __name__ == "__main__":
    fig70(); fig71(); fig72(); fig73(); fig74(); fig75()
    export_tables()
    print("ALL DONE")




