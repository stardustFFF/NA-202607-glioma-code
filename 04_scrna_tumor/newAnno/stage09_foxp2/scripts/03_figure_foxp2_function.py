#!/usr/bin/env python
"""Render the two-panel figure for the fig5b FOXP2 intersection / FOXP2 function module.

Panel a: over-representation analysis of the FOXP2 ChIP consensus target set (genes bound in >=2 of
         5 FOXP2 ChIP sets); every term at BH FDR < 0.05 with >=15 annotated genes is shown.
Panel b: FOXP2-set membership of the fig5b intersection genes (ANK3, FOXP2, HEY1) plus the fig6b
         intersection genes (NTRK2, PCSK5).

Outputs
  newAnno/figures/fig_foxp2_function_ora_v1.png          (composite)
  newAnno/stage09_foxp2/outputs/figure_outline_foxp2_function_v1.json
"""
from __future__ import annotations

import json
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

exec(compile(open("\\\\?\\S:\\wisp-science\\skills\\figure-style\\runtime.py", encoding="utf-8").read(),
             "figure_style_runtime.py", "exec"))
exec(compile(open("\\\\?\\S:\\wisp-science\\skills\\figure-composer\\runtime.py", encoding="utf-8").read(),
             "figure_composer_runtime.py", "exec"))

ROOT = Path("D:/wisp-sci/ScMice")
TAB = ROOT / "newAnno/results/tables/foxp2_function_v1"
FIG = ROOT / "newAnno/figures"
PANEL_DIR = ROOT / ".cache/figure-style/stage09_panels"
OUTLINE_JSON = ROOT / "newAnno/stage09_foxp2/outputs/figure_outline_foxp2_function_v1.json"
PANEL_DIR.mkdir(parents=True, exist_ok=True)
OUTLINE_JSON.parent.mkdir(parents=True, exist_ok=True)

DB_ABBR = {
    "GO_Biological_Process_2023": "GO BP",
    "KEGG_2021_Human": "KEGG",
    "Reactome_Pathways_2024": "Reactome",
    "WikiPathways_2024_Human": "WikiPath.",
    "MSigDB_Hallmark_2020": "Hallmark",
}
SET_ORDER = [
    ("FOXP2_ChIP_NEURO2A_MOUSE_ChEA2016", "ChIP Neuro2A (mouse)"),
    ("FOXP2_ChIP_ENCODE_HUMAN", "ChIP ENCODE"),
    ("FOXP2_ChIP_PFSK1_HUMAN", "ChIP PFSK-1"),
    ("FOXP2_ChIP_SKNMC_HUMAN", "ChIP SK-N-MC"),
    ("FOXP2_ChIP_PFSK1_SKNMC_HUMAN", "ChIP PFSK-1+SK-N-MC"),
    ("FOXP2_ChIP_consensus_ge2of5", "ChIP consensus ≥2/5"),
    ("FOXP2_ChIP_union_5sets", "ChIP union (5 sets)"),
    ("FOXP2_OE_SHSY5Y_UP_HUMAN", "FOXP2 OE SHSY5Y up"),
    ("FOXP2_OE_SHSY5Y_DOWN_HUMAN", "FOXP2 OE SHSY5Y dn"),
    ("FOXP2_TRRUST_HUMAN", "TRRUST FOXP2"),
]
GENE_ORDER = ["FOXP2", "ANK3", "HEY1", "NTRK2", "PCSK5"]


FDR_CUT = 0.05        # rows shown are the enriched ones; the previous top-5-per-library rule also showed FDR 0.18-0.44 rows
MIN_DB_GENES = 15     # a 9-gene term reached FDR 0.029 on 3 genes and inflated the gene-ratio bubble area


def shorten(text: str, n: int = 38) -> str:
    """Wrap a term name to <=3 lines instead of truncating it at a fixed width."""
    text = text.split(" (GO:")[0].strip()
    lines = textwrap.wrap(text, n)
    if len(lines) > 3:
        lines = lines[:3]
        lines[-1] = lines[-1][: n - 1].rstrip() + "…"
    return "\n".join(lines)


def render_panel_a(path: Path, size: tuple[int, int]) -> None:
    ora = pd.read_csv(TAB / "foxp2_target_ora_v1.csv")
    q = ora[ora.query_set == "FOXP2_ChIP_consensus_ge2of5"]
    n_tested = len(q)
    sub = q[(q.fdr_bh < FDR_CUT) & (q.n_db_genes >= MIN_DB_GENES)].copy()
    sub["db_abbr"] = sub.database.map(DB_ABBR)
    sub = sub.sort_values(["database", "fdr_bh"])
    sub["label"] = [f"{shorten(t)} · {a}" for t, a in zip(sub.term, sub.db_abbr)]
    sub = sub.iloc[::-1].reset_index(drop=True)
    sub["nlog"] = -np.log10(sub.fdr_bh.clip(lower=1e-12))
    sub["ratio"] = sub.n_overlap / sub.n_db_genes

    dpi = 300
    fig = plt.figure(figsize=(size[0] / dpi, size[1] / dpi), dpi=dpi)
    ax = fig.add_axes([0.50, 0.115, 0.425, 0.775])
    y = np.arange(len(sub))
    sizes = 12 + 210 * (sub["ratio"] / sub["ratio"].max())
    sc = ax.scatter(sub.nlog, y, s=sizes, c=sub.nlog, cmap="viridis", linewidths=0.4,
                    edgecolors="white", zorder=3)
    ax.hlines(y, 0, sub.nlog, color="#c9c9c9", lw=0.8, zorder=1)
    ax.axvline(-np.log10(FDR_CUT), color="#b03a2e", lw=0.7, ls=(0, (3, 2)), zorder=2)
    ax.text(-np.log10(FDR_CUT) - 0.04, len(sub) - 0.4, "FDR 0.05", fontsize=5.4,
            color="#b03a2e", ha="right", va="top")
    ax.set_yticks(y)
    ax.set_yticklabels(sub.label, fontsize=5.2)
    ax.set_ylim(-0.7, len(sub) - 0.3)
    ax.set_xlabel("−log10 FDR (BH)", fontsize=7)
    ax.set_xlim(0, max(sub.nlog) * 1.12)
    ax.tick_params(axis="x", labelsize=6)
    ax.set_title("", fontsize=7)
    fig.text(0.10, 0.985, "FOXP2 ChIP-consensus targets (199 genes): enriched terms",
             fontsize=7.2, ha="left", va="top")
    fig.text(0.10, 0.935, f"{len(sub)} terms shown (FDR < 0.05 and ≥{MIN_DB_GENES} genes); "
                          f"{int((q.fdr_bh < FDR_CUT).sum())} of {n_tested:,} tested terms pass FDR < 0.05",
             fontsize=5.6, color="#6b7480", ha="left", va="top")
    cax = fig.add_axes([0.938, 0.32, 0.012, 0.36])
    cb = fig.colorbar(sc, cax=cax)
    cb.set_label("−log10 FDR", fontsize=6)
    cb.ax.tick_params(labelsize=5.5)
    fig.savefig(path, dpi=dpi, bbox_inches=None, pad_inches=0)
    plt.close(fig)


def render_panel_b(path: Path, size: tuple[int, int]) -> None:
    mem = pd.read_csv(TAB / "foxp2_target_membership_key_genes_v1.csv").set_index("gene")
    mat = pd.DataFrame(
        [[int(mem.loc[g, s]) if g in mem.index and s in mem.columns else 0 for g in GENE_ORDER]
         for s, _ in SET_ORDER],
        index=[lab for _, lab in SET_ORDER], columns=GENE_ORDER)

    dpi = 300
    fig = plt.figure(figsize=(size[0] / dpi, size[1] / dpi), dpi=dpi)
    ax = fig.add_axes([0.54, 0.145, 0.40, 0.71])
    ax.imshow(mat.values, cmap=matplotlib.colors.ListedColormap(["#f2f2f2", "#1f4e79"]),
              vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(len(GENE_ORDER)))
    ax.set_xticklabels(GENE_ORDER, fontsize=6.2, rotation=90)
    ax.set_yticks(range(len(mat)))
    ax.set_yticklabels(mat.index, fontsize=5.4)
    for i, g in enumerate(GENE_ORDER):
        if g in ("ANK3", "NTRK2"):
            ax.get_xticklabels()[i].set_fontweight("bold")
    ax.set_xticks(np.arange(-0.5, len(GENE_ORDER), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(mat), 1), minor=True)
    ax.grid(which="minor", color="white", lw=0.6)
    ax.tick_params(which="minor", length=0)
    fig.text(0.24, 0.975, "fig5b/fig6b intersection\ngenes in FOXP2 sets",
             fontsize=6.6, ha="left", va="top")
    fig.savefig(path, dpi=dpi, bbox_inches=None, pad_inches=0)
    plt.close(fig)


def main() -> None:
    apply_figure_style()
    plt.rcParams["savefig.bbox"] = "standard"  # panels must keep their exact grid size for the composer
    outline = {
        "claim": ("Of the three fig5b intersection genes (ANK3, FOXP2, HEY1), FOXP2's own ChIP-consensus bound target "
                  "set (199 genes) is enriched for mitophagy/autophagy, ubiquitin-dependent catabolism, hypoxia and "
                  "growth-factor-receptor signal transduction (13 of 2,763 tested terms at FDR < 0.05). Among the "
                  "intersection genes, only ANK3 sits in a FOXP2 set (the SHSY5Y over-expression up set) and only "
                  "NTRK2 (fig6b) sits in a direct FOXP2 ChIP set (mouse Neuro2A); FOXP2 does not bind the other "
                  "intersection genes themselves."),
        "width_mm": 170,
        "ncol": 12,
        "row_heights_mm": [96],
        "panels": [
            {"letter": "a", "role": "primary", "chart_family": "ORA bubble plot",
             "message": "FOXP2 ChIP-consensus targets are enriched for mitophagy, ubiquitin-dependent catabolism, hypoxia and growth-factor-receptor signal transduction; 13 of 2,763 tested terms reach FDR < 0.05.",
             "data_path": "newAnno/results/tables/foxp2_function_v1/foxp2_target_ora_v1.csv",
             "data_desc": "all terms with FDR < 0.05 and >=15 annotated genes, query_set = FOXP2_ChIP_consensus_ge2of5",
             "row": 0, "col": 0, "colspan": 8, "label_budget": 5,
             "ask": "Bubble plot: y = term with library tag, x = −log10 BH FDR, size = gene ratio, colour = −log10 FDR."},
            {"letter": "b", "role": "supporting", "chart_family": "membership matrix",
             "message": "ANK3 sits in the FOXP2 over-expression up set (SHSY5Y) and NTRK2 in the mouse Neuro2A FOXP2 ChIP set; HEY1 and PCSK5 are in none of the nine FOXP2 sets.",
             "data_path": "newAnno/results/tables/foxp2_function_v1/foxp2_target_membership_key_genes_v1.csv",
             "data_desc": "binary FOXP2-set membership for FOXP2, ANK3, HEY1, NTRK2, PCSK5",
             "row": 0, "col": 8, "colspan": 4, "label_budget": 4,
             "ask": "Binary matrix, FOXP2 sets as rows and the five genes as columns; filled = member."},
        ],
    }
    OUTLINE_JSON.write_text(json.dumps(outline, indent=2, ensure_ascii=False), encoding="utf-8")

    for letter, renderer in (("a", render_panel_a), ("b", render_panel_b)):
        px = panel_px(outline, letter)
        out = PANEL_DIR / f"panel_{letter}.png"
        renderer(out, px)
        print(letter, "rendered", out.name, Image.open(out).size, "target", px)

    composite = FIG / "fig_foxp2_function_ora_v1.png"
    compose_figure(outline, {l: str(PANEL_DIR / f"panel_{l}.png") for l in "ab"}, str(composite))
    save_panel_crops(str(composite), compose_crops(outline))
    print("composite:", composite, Image.open(composite).size)
    print(figure_style_self_check(str(composite)) if "figure_style_self_check" in dir() else "no self-check")


if __name__ == "__main__":
    main()
