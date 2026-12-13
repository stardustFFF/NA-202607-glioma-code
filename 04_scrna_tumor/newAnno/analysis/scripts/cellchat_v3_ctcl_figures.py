#!/usr/bin/env python3
"""
cellchat_v3_ctcl_figures.py
============================
Fine-grained CellChat V3 analysis grouped by CELLTYPE+CLUSTER.

Reads stage04/outputs/cellchat/cellchat_v3_ctcl_extract/*.csv
Writes:
  figures/60..64_cellchat_ctcl_*.png            — previews (project convention)
  stage04/outputs/figures/cellchat/*_ctcl_*.pdf — archival
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba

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
FIGPREV = os.path.join(PROJ, "figures")
FIGSTAGE = os.path.join(PROJ, "stage04_cell_communication",
                        "outputs", "figures", "cellchat")
os.makedirs(FIGPREV, exist_ok=True)
os.makedirs(FIGSTAGE, exist_ok=True)

# ── Unified palette (single source of truth) ──
exec(open(os.path.join(PROJ, "analysis", "scripts", "unified_palette.py"),
          encoding="utf-8").read())
GROUP_COLORS = dict(GROUP_COLORS)          # Wildtype/CIN/Treat/Relapse
CELLTYPE_COLORS = dict(CELLTYPE_COLORS)    # 10 cell types
# Clone colours: aligned with PARENT_CLUSTER_COLORS (C0/C6/C7)
CLONE_COLORS = {
    "Malignant_0": PARENT_CLUSTER_COLORS["C0"],   # #E41A1C red
    "Malignant_6": PARENT_CLUSTER_COLORS["C6"],   # #4DBBD5 teal
    "Malignant_7": PARENT_CLUSTER_COLORS["C7"],   # #FFD92F golden
}
CT_COLORS = dict(CELLTYPE_COLORS)
CT_COLORS.setdefault("Plasma_cell", "#6A3D9A")
CT_COLORS.setdefault("Mast_cell", "#B15928")
CT_COLORS.setdefault("Reactive_Astrocyte", CELLTYPE_COLORS.get("Astrocyte", "#F781BF"))

nc  = pd.read_csv(os.path.join(EXTR, "net_count_matrix.csv"),  index_col=0)
nw  = pd.read_csv(os.path.join(EXTR, "net_weight_matrix.csv"), index_col=0)
ia  = pd.read_csv(os.path.join(EXTR, "interactions_all.csv"))
mal = [c for c in nc.index if c.startswith("Malignant")]
mal_sorted = ["Malignant_0", "Malignant_6", "Malignant_7"]
mal_sorted = [m for m in mal_sorted if m in nc.index]

def save(fig, name):
    for ext, d in [("png", FIGPREV), ("pdf", FIGSTAGE)]:
        fig.savefig(os.path.join(d, name + "." + ext), dpi=300,
                    bbox_inches="tight", facecolor="white", edgecolor="none")
    plt.close(fig)
    print(f"saved {name}.png/.pdf")

# ═══════════════════════════════════════════════════════════════════════════
# FIG 60 — 28×28 overview heatmap (count), Malignant rows/cols highlighted
# ═══════════════════════════════════════════════════════════════════════════
def fig60_overview():
    order = sorted(nc.index, key=lambda c: -(nc.loc[c].sum() + nc[c].sum()))
    M = nc.loc[order, order].astype(int)
    fig, ax = plt.subplots(figsize=(11, 10))
    im = ax.imshow(M.values, cmap="YlOrRd", aspect="auto")
    ax.set_xticks(range(len(order))); ax.set_xticklabels(order, rotation=90, fontsize=5.5)
    ax.set_yticks(range(len(order))); ax.set_yticklabels(order, fontsize=5.5)
    ax.set_title("CellChat V3 — celltype+cluster communication counts (18 per-cluster groups, n=3,808)",
                 fontsize=11, fontweight="bold", pad=10)
    for i, g in enumerate(order):
        if g.startswith("Malignant"):
            ax.axhline(i - 0.5, color=CELLTYPE_COLORS["Malignant"], lw=1.2)
            ax.axhline(i + 0.5, color=CELLTYPE_COLORS["Malignant"], lw=1.2)
            ax.axvline(i - 0.5, color=CELLTYPE_COLORS["Malignant"], lw=1.2)
            ax.axvline(i + 0.5, color=CELLTYPE_COLORS["Malignant"], lw=1.2)
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
    cb.set_label("number of interactions", fontsize=9)
    fig.tight_layout()
    save(fig, "60_cellchat_ctcl_overview_v3")

# ═══════════════════════════════════════════════════════════════════════════
# FIG 61 — Malignant clone in/out + clone composition
# ═══════════════════════════════════════════════════════════════════════════
def fig61_clones():
    meta = pd.read_csv(os.path.join(PROJ, "stage04_cell_communication",
                                    "outputs", "cellchat", "cell_metadata_v3_ctcl.csv"), index_col=0)
    n_clone = meta["celltype_cluster"].value_counts()
    out_c = nc.loc[mal_sorted].sum(axis=1)
    in_c  = nc[mal_sorted].sum(axis=0)
    y = np.arange(len(mal_sorted))
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), gridspec_kw={"width_ratios": [1.15, 1]})
    # a) in/out
    ax = axes[0]
    ax.barh(y - 0.18, out_c.values, height=0.36, color=[CLONE_COLORS[c] for c in mal_sorted],
            alpha=0.85, label="outgoing")
    ax.barh(y + 0.18, in_c.values, height=0.36, color=[CLONE_COLORS[c] for c in mal_sorted],
            alpha=0.35, label="incoming")
    ax.set_yticks(y)
    labels = [f"{c}  (n={int(n_clone.get(c, 0)):,})" for c in mal_sorted]
    ax.set_yticklabels(labels, fontsize=9)
    ax.set_xlabel("inferred interactions")
    ax.set_title("Communication volume per malignant clone", fontsize=10.5, fontweight="bold", pad=8)
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(facecolor="#4C72B0", alpha=0.85, label="outgoing (source)"),
                       Patch(facecolor="#4C72B0", alpha=0.35, label="incoming (target)")],
              loc="lower right", frameon=False, fontsize=8.5)
    ax.margins(x=0.08)
    # b) share of Malignant communication
    ax = axes[1]
    shares = (out_c + in_c) / (out_c + in_c).sum() * 100
    ax.barh(y, shares.values, color=[CLONE_COLORS[c] for c in mal_sorted], alpha=0.9, height=0.6)
    ax.set_yticks(y); ax.set_yticklabels(mal_sorted, fontsize=9)
    for i, v in enumerate(shares.values):
        ax.text(v, i, f" {v:.1f}%", va="center", fontsize=9)
    ax.set_xlabel("share of all malignant communication (%)")
    ax.set_title("Share of malignant communication by clone", fontsize=10.5, fontweight="bold", pad=8)
    ax.margins(x=0.14)
    fig.suptitle("CellChat V3 (celltype+cluster) — malignant clone communication", fontsize=12,
                 fontweight="bold", y=1.02)
    fig.tight_layout()
    save(fig, "61_cellchat_ctcl_malignant_clones_v3")

# ═══════════════════════════════════════════════════════════════════════════
# FIG 62 — Malignant clones × communication partners (count heatmap)
# ═══════════════════════════════════════════════════════════════════════════
def fig62_partners():
    partners = [c for c in nc.index if not c.startswith("Malignant")]
    outM = nc.loc[mal_sorted, partners]
    inM  = nc.loc[partners, mal_sorted]
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.6))
    for ax, M, title in [(axes[0], outM, "Malignant clone → partner (outgoing)"),
                          (axes[1], inM.T, "Partner → Malignant clone (incoming)")]:
        im = ax.imshow(M.values, cmap="YlOrRd", aspect="auto")
        ax.set_xticks(range(M.shape[1])); ax.set_xticklabels(M.columns, rotation=45, ha="right", fontsize=7)
        ax.set_yticks(range(M.shape[0])); ax.set_yticklabels(M.index, fontsize=8)
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                v = M.values[i, j]
                if v > 0:
                    ax.text(j, i, str(int(v)), ha="center", va="center", fontsize=6,
                            color="white" if v >= 40 else "#111")
        ax.set_title(title, fontsize=10.5, fontweight="bold", pad=8)
        cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
        cb.set_label("interactions", fontsize=8)
    fig.suptitle("CellChat V3 (celltype+cluster) — malignant clone × partner communication",
                 fontsize=12, fontweight="bold", y=1.03)
    fig.tight_layout()
    save(fig, "62_cellchat_ctcl_malignant_partners_v3")

# ═══════════════════════════════════════════════════════════════════════════
# FIG 63 — pathway fingerprint of malignant clones (bubble)
# ═══════════════════════════════════════════════════════════════════════════
def fig63_pathway():
    msrc = ia[ia.source.isin(mal_sorted)].groupby(["source", "pathway_name"])["prob"].sum().unstack(fill_value=0)
    top_pw = msrc.sum().sort_values(ascending=False).head(12).index
    M = msrc[top_pw].loc[mal_sorted]
    pmax = M.values.max()
    fig, ax = plt.subplots(figsize=(9.6, 5.2))
    X, Y = np.meshgrid(range(M.shape[1]), range(M.shape[0]))
    shown = M.where(M.values >= 0.03 * pmax, np.nan)
    sizes = np.sqrt(np.nan_to_num(shown.values / pmax)) * 520 + 10
    sc = ax.scatter(X, Y, s=sizes, c=np.nan_to_num(shown.values), cmap="YlOrRd",
                    vmin=0, vmax=pmax, edgecolors="#333", linewidths=0.4)
    ax.set_xticks(range(M.shape[1])); ax.set_xticklabels(top_pw, rotation=45, ha="right", fontsize=8.5)
    ax.set_yticks(range(M.shape[0])); ax.set_yticklabels(M.index, fontsize=9)
    ax.set_xlabel("signaling pathway"); ax.set_ylabel("malignant clone")
    cb = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.03)
    cb.set_label("aggregated interaction probability", fontsize=8)
    for frac, lab in [(1.0, f"{pmax:.1e}"), (0.25, f"{0.25*pmax:.1e}")]:
        ax.scatter([], [], s=np.sqrt(frac) * 520 + 10, c="#E8C15A", edgecolors="#333",
                   linewidths=0.4, label=lab)
    ax.legend(title="probability", loc="lower right", frameon=False, fontsize=7.5,
              title_fontsize=7.5, labelspacing=1.2)
    ax.set_title("Signaling pathway fingerprint of malignant clones (dots <3% of max suppressed)",
                 fontsize=10.5, fontweight="bold", pad=8)
    fig.tight_layout()
    save(fig, "63_cellchat_ctcl_pathway_fingerprint_v3")

# ═══════════════════════════════════════════════════════════════════════════
# FIG 64 — Malignant clone communication across WT/CIN/Treat/Relapse
# ═══════════════════════════════════════════════════════════════════════════
def fig64_group_dynamics():
    groups = ["Wildtype", "CIN", "Treat", "Relapse"]
    out_g = {g: [] for g in groups}
    in_g  = {g: [] for g in groups}
    tot_g = []
    for g in groups:
        ng = pd.read_csv(os.path.join(EXTR, f"net_count_{g}.csv"), index_col=0)
        mg = [c for c in ng.index if c.startswith("Malignant") and c in ng.columns]
        for m in mal_sorted:
            out_g[g].append(int(ng.loc[m, [c for c in ng.columns if not c.startswith("Malignant")]].sum()) if m in ng.index else 0)
            in_g[g].append(int(ng.loc[[c for c in ng.index if not c.startswith("Malignant")], m].sum()) if m in ng.columns else 0)
        tot_g.append(int(ng.values.sum()))
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8))
    # a) total communication per group
    ax = axes[0]
    x = np.arange(len(groups))
    ax.bar(x, tot_g, color=[GROUP_COLORS[g] for g in groups], alpha=0.9)
    for i, v in enumerate(tot_g):
        ax.text(i, v, f"{v:,}", ha="center", va="bottom", fontsize=9)
    ax.set_xticks(x); ax.set_xticklabels(groups, fontsize=9)
    ax.set_ylabel("total interactions"); ax.set_ylim(0, max(tot_g) * 1.15)
    ax.set_title("Total celltype+cluster communication per group\n(≤5,000 cells/group, seed 42)", fontsize=10, fontweight="bold", pad=8)
    # b) malignant clone out (stacked, per group)
    ax = axes[1]
    bot = np.zeros(len(groups))
    for i, m in enumerate(mal_sorted):
        vals = np.array([out_g[g][i] for g in groups])
        ax.bar(x, vals, 0.62, bottom=bot, color=CLONE_COLORS[m], label=m, alpha=0.9)
        bot += vals
    ax.set_xticks(x); ax.set_xticklabels(groups, fontsize=9)
    ax.set_ylabel("malignant outgoing interactions")
    ax.set_title("Malignant clone outgoing communication per group", fontsize=10, fontweight="bold", pad=8)
    ax.set_ylim(0, max(sum(out_g[g][i] for i in range(len(mal_sorted))) for g in groups) * 1.15)
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    fig.suptitle("CellChat V3 (celltype+cluster) — stage dynamics of malignant communication",
                 fontsize=12, fontweight="bold", y=1.04)
    fig.tight_layout()
    save(fig, "64_cellchat_ctcl_group_dynamics_v3")

if __name__ == "__main__":
    fig60_overview()
    fig61_clones()
    fig62_partners()
    fig63_pathway()
    fig64_group_dynamics()
    print("ALL DONE")




