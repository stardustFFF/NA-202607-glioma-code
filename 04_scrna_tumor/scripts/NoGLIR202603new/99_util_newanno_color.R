
sample_colors <- c(
  "GL_1"     = "#1F77B4",
  "GL_2"     = "#AEC7E8",
  "GL_3"     = "#2CA02C",
  "GL_4"     = "#98DF8A",
  "AZ_1"     = "#FF7F0E",
  "AZ_2"     = "#FFBB78",
  "AZ_3"     = "#D62728",
  "AZIR_1"   = "#9467BD",
  "AZIR_2"   = "#C5B0D5",
  "AZIR_3"   = "#8C564B",
  "AZIR_4"   = "#C49C94",
  "AZIRre_1" = "#E377C2",
  "AZIRre_2" = "#F7B6D2",
  "AZIRre_3" = "#7F7F7F"
)

group_colors <- c(
  "Wildtype" = "#3C5488",
  "CIN"      = "#E64B35",
  "Treat"    = "#00A087",
  "Relapse"  = "#F39B7F"
)
celltype_colors <- c(
  "Malignant_Cells"         = "#D73027",
  "Microglia_Macrophages"   = "#FDBF6F",
  "Endothelial_Cells"       = "#33A02C",
  "Pericytes"               = "#B2DF8A",
  "NKT_cells"               = "#1F78B4",
  "proliferative_NKT_cells" = "#6A3D9A",
  "T_cells"                 = "#A6CEE3",
  "NK_cells"                = "#984EA3",
  "B_cells"                 = "#FB9A99",
  "Neutrophils"             = "#F4A6C1",
  "Dendritic_cells"         = "#CAB2D6",
  "Astrocytes"              = "#FF7F00",
  "Radial_Glia_Cells"       = "#8DA0CB",
  "Ribo_high_state"         = "#FFD92F"
)


cluster_colors <- c(
  "0"  = "#F46D6B",  # Malignant_Cells_0
  "1"  = "#FEE08B",  # Microglia_Macrophages_1
  "2"  = "#FDC97A",  # Microglia_Macrophages_2
  "3"  = "#E34A42",  # Malignant_Cells_3
  "4"  = "#7BC87C",  # Endothelial_Cells_4
  "5"  = "#1F78B4",  # NKT_cells_5
  "6"  = "#FDBF6F",  # Microglia_Macrophages_6
  "7"  = "#D73027",  # Malignant_Cells_7
  "8"  = "#FFD92F",  # Ribo_high_state_8
  "9"  = "#F4A259",  # Microglia_Macrophages_9
  "10" = "#A6CEE3",  # T_cells_10
  "11" = "#984EA3",  # NK_cells_11
  "12" = "#CAB2D6",  # Dendritic_cells_12
  "13" = "#E08214",  # Microglia_Macrophages_13
  "14" = "#33A02C",  # Endothelial_Cells_14
  "15" = "#B2DF8A",  # Pericytes_15
  "16" = "#8DA0CB",  # Radial_Glia_Cells_16
  "17" = "#FB9A99",  # B_cells_17
  "18" = "#6A3D9A",  # proliferative_NKT_cells_18
  "19" = "#F4A6C1",  # Neutrophils_19
  "20" = "#FDAE61",  # Astrocytes_20
  "21" = "#E66101",  # Astrocytes_21
  "22" = "#B71C1C",  # Malignant_Cells_22
  "23" = "#1B7837",  # Endothelial_Cells_23
  "24" = "#8E1515",  # Malignant_Cells_24
  "25" = "#B35806"   # Microglia_Macrophages_25
)
cluster_colorsC <- c(
  "C0"  = "#F46D6B",  # Malignant_Cells_0
  "C1"  = "#FEE08B",  # Microglia_Macrophages_1
  "C2"  = "#FDC97A",  # Microglia_Macrophages_2
  "C3"  = "#E34A42",  # Malignant_Cells_3
  "C4"  = "#7BC87C",  # Endothelial_Cells_4
  "C5"  = "#1F78B4",  # NKT_cells_5
  "C6"  = "#FDBF6F",  # Microglia_Macrophages_6
  "C7"  = "#D73027",  # Malignant_Cells_7
  "C8"  = "#FFD92F",  # Ribo_high_state_8
  "C9"  = "#F4A259",  # Microglia_Macrophages_9
  "C10" = "#A6CEE3",  # T_cells_10
  "C11" = "#984EA3",  # NK_cells_11
  "C12" = "#CAB2D6",  # Dendritic_cells_12
  "C13" = "#E08214",  # Microglia_Macrophages_13
  "C14" = "#33A02C",  # Endothelial_Cells_14
  "C15" = "#B2DF8A",  # Pericytes_15
  "C16" = "#8DA0CB",  # Radial_Glia_Cells_16
  "C17" = "#FB9A99",  # B_cells_17
  "C18" = "#6A3D9A",  # proliferative_NKT_cells_18
  "C19" = "#F4A6C1",  # Neutrophils_19
  "C20" = "#FDAE61",  # Malignant_Cells_20
  "C21" = "#E66101",  # Astrocytes_21
  "C22" = "#B71C1C",  # Malignant_Cells_22
  "C23" = "#1B7837",  # Endothelial_Cells_23
  "C24" = "#8E1515",  # Malignant_Cells_24
  "C25" = "#B35806"   # Microglia_Macrophages_25
)
ct_cluster_colors_fixed <- c(
  "Malignant_Cells_0"             = "#F46D6B",
  "Microglia_Macrophages_1"       = "#FEE08B",
  "Microglia_Macrophages_2"       = "#FDC97A",
  "Malignant_Cells_3"             = "#E34A42",
  "Endothelial_Cells_4"           = "#7BC87C",
  "NKT_cells_5"                   = "#1F78B4",
  "Microglia_Macrophages_6"       = "#FDBF6F",
  "Malignant_Cells_7"             = "#D73027",
  "Ribo_high_state_8"             = "#FFD92F",
  "Microglia_Macrophages_9"       = "#F4A259",
  "T_cells_10"                    = "#A6CEE3",
  "NK_cells_11"                   = "#984EA3",
  "Dendritic_cells_12"            = "#CAB2D6",
  "Microglia_Macrophages_13"      = "#E08214",
  "Endothelial_Cells_14"          = "#33A02C",
  "Pericytes_15"                  = "#B2DF8A",
  "Radial_Glia_Cells_16"          = "#8DA0CB",
  "B_cells_17"                    = "#FB9A99",
  "proliferative_NKT_cells_18"    = "#6A3D9A",
  "Neutrophils_19"                = "#F4A6C1",
  "Malignant_Cells_20"            = "#FDAE61",
  "Astrocytes_21"                 = "#E66101",
  "Malignant_Cells_22"            = "#B71C1C",
  "Endothelial_Cells_23"          = "#1B7837",
  "Malignant_Cells_24"            = "#8E1515",
  "Microglia_Macrophages_25"      = "#B35806"
)


