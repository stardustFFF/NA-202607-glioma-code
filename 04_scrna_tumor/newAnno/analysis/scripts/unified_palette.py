"""
Unified Master Colour Palette — ScMice Project
================================================
Single source of truth for all colour mappings across stage01–06.
Import this module from any figure-generation script to guarantee consistency.

Categories:
  GROUP_COLORS     — Experimental stages (Wildtype, CIN, Treat, Relapse)
  CELLTYPE_COLORS  — 10 cell-type annotations
  PARENT_CLUSTER_COLORS — C0/C6/C7/C13 (malignant origin clusters)
  SUB_CLUSTER_COLORS — SC0–SC15 (malignant subclusters)
  NEFTEL_COLORS    — Neftel 2019 states (NPC, OPC, AC, MES)
  SENESCENCE_COLORS — Senescence module bars
"""

# ── Experimental groups ────────────────────────────────────
GROUP_ORDER   = ["Wildtype", "CIN", "Treat", "Relapse"]
GROUP_COLORS  = {
    "Wildtype": "#4DBBD5",
    "CIN":      "#E64B35",
    "Treat":    "#F39B7F",
    "Relapse":  "#00A087",
}

# ── Cell types (10, annotated on full dataset) ─────────────
CELLTYPE_ORDER = [
    "Malignant", "Macrophage", "Microglia", "T_cell",
    "Endothelial", "Pericyte", "Astrocyte",
    "B_cell", "Neutrophil", "Dendritic",
]
CELLTYPE_COLORS = {
    "Malignant":          "#E41A1C",  # red
    "Macrophage":         "#377EB8",  # blue
    "Microglia":          "#FF7F00",  # orange
    "T_cell":             "#4DAF4A",  # green
    "Endothelial":        "#984EA3",  # purple
    "Pericyte":           "#A65628",  # brown
    "Astrocyte":          "#F781BF",  # pink
    "B_cell":             "#525252",  # dark grey
    "Neutrophil":         "#E69F00",  # gold / amber
    "Dendritic":          "#00CED1",  # dark turquoise
}

# ── Parent malignant clusters (all Malignant; distinguished for trajectory) ─
PARENT_CLUSTER_ORDER = ["C0", "C6", "C7", "C13"]
PARENT_CLUSTER_COLORS = {
    "C0":  "#E41A1C",  # primary malignant red
    "C6":  "#4DBBD5",  # teal
    "C7":  "#FFD92F",  # golden yellow
    "C13": "#B15928",  # burnt orange/brown
}

# ── Malignant subclusters SC0–SC15 (fixed tab20-derived order) ─
SUB_CLUSTER_ORDER = [f"SC{i}" for i in range(16)]
SUB_CLUSTER_COLORS = {
    "SC0":  "#1f77b4", "SC1":  "#aec7e8",
    "SC2":  "#ff7f0e", "SC3":  "#ffbb78",
    "SC4":  "#2ca02c", "SC5":  "#98df8a",
    "SC6":  "#d62728", "SC7":  "#ff9896",
    "SC8":  "#9467bd", "SC9":  "#c5b0d5",
    "SC10": "#8c564b", "SC11": "#c49c94",
    "SC12": "#e377c2", "SC13": "#f7b6d2",
    "SC14": "#7f7f7f", "SC15": "#c7c7c7",
}

# ── Neftel 2019 states ─────────────────────────────────────
NEFTEL_ORDER  = ["NPC", "OPC", "AC", "MES"]
NEFTEL_COLORS = {
    "NPC": "#E41A1C",
    "OPC": "#377EB8",
    "AC":  "#4DAF4A",
    "MES": "#FF7F00",
}

# ── Senescence modules ─────────────────────────────────────
SENESCENCE_ORDER = ["Core", "DDR", "SASP", "SCAPs", "SenMayo"]
SENESCENCE_COLORS = {
    "Core":    "#D62728",
    "DDR":     "#FF7F0E",
    "SASP":    "#9467BD",
    "SCAPs":   "#2CA02C",
    "SenMayo": "#1F77B4",
}

# ── Convenience: hex helper ─────────────────────────────────
def hex_to_rgb(h: str):
    """'#E41A1C' → (0.894, 0.102, 0.110)"""
    h = h.lstrip("#")
    return tuple(int(h[i:i+2], 16) / 255 for i in (0, 2, 4))

