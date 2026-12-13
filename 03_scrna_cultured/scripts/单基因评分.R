### 单基因评分
library(openxlsx)
library(Seurat)
library(readr)
library(tibble)
library(dplyr)
library(tidyr)
library(ggpubr)
library(export)
named_colors_1 <- c("0" = "#a6cee3", "1" = "#1f78b4", "2" = "#b2df8a",
                    "3" = "#e31a1c", "4" = "#fb9a99", "5" ="#33a02c" ,
                    "6" = "#fdbf6f", "7" = "#ff7f00", "8" = "#cab2d6", "9" = "#6a3d9a")

if (!require("ggsignif")) install.packages("ggsignif")

All251_harmony0.6 <- readRDS("resource/All251_harmony0.6.rds")


