# 00_project_setup.R - 项目初始化

cat(strrep("=", 80), "\n")
cat("胶质瘤CIN70和SenMayo评分分析项目初始化\n")
cat(strrep("=", 80), "\n\n")

# ============================================================================
# 1. 创建项目目录结构
# ============================================================================

cat("1. 创建项目目录结构...\n")

project_name <- "Glioma_CIN_Senescence_Analysis"



directories <- c(
  "data/raw/TCGA",
  "data/raw/CGGA",
  "data/processed",
  "results/01_data_summary",
  "results/02_score_calculation",
  "results/03_survival_analysis",
  "results/04_machine_learning",
  "results/05_mechanism_exploration",
  "results/06_clinical_translation",
  "results/07_validation",
  "figures",
  "scripts",
  "reports"
)

for (dir in directories) {
  if (!dir.exists(dir)) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    cat("  创建目录:", dir, "\n")
  } else {
    cat("  目录已存在:", dir, "\n")
  }
}

cat("  目录结构创建完成\n\n")

# ============================================================================
# 2. 检查和安装必需的R包
# ============================================================================

cat("2. 检查和安装必需的R包...\n")

cran_packages <- c(
  "tidyverse", "survival", "survminer", "ggplot2", "ggpubr",
  "pheatmap", "RColorBrewer", "reshape2", "gridExtra",
  "glmnet", "caret", "pROC", "randomForest", "xgboost",
  "rms", "Hmisc", "corrplot", "VennDiagram",
  "meta", "forestplot", "devtools"
)

bioc_packages <- c(
  "TCGAbiolinks", "SummarizedExperiment", "biomaRt",
  "limma", "edgeR", "DESeq2", "GSVA", "GSEABase",
  "clusterProfiler", "org.Hs.eg.db", "enrichplot",
  "ComplexHeatmap", "circlize", "maftools"
)

cat("\n  检查CRAN包...\n")
for (pkg in cran_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    cat("    安装:", pkg, "\n")
    install.packages(pkg, dependencies = TRUE)
  } else {
    cat("    ✓", pkg, "\n")
  }
}

cat("\n  检查Bioconductor包...\n")
if (!require("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

for (pkg in bioc_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    cat("    安装:", pkg, "\n")
    BiocManager::install(pkg, update = FALSE)
  } else {
    cat("    ✓", pkg, "\n")
  }
}

cat("\n  所有必需包检查完成\n\n")

# ============================================================================
# 3. 创建基因集文件
# ============================================================================

cat("3. 创建基因集文件...\n")

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)

CIN70_genes <- c(
  "TPX2", "PRC1", "FOXM1", "CDK1",          # CDC2 更新为 CDK1
  "RAB5IF",          # C20orf24 更新为 RAB5IF
  "MCM2", "H2AFZ", "TOP2A", "PCNA", "UBE2C", "MELK", "TRIP13", 
  "NCAPD2",          # CNAP1 更新为 NCAPD2
  "MCM7", "RNASEH2A", "RAD51AP1", "KIF20A", 
  "CDC45",           # CDC45L 更新为 CDC45
  "MAD2L1", "ESPL1", "CCNB2", "FEN1", "TTK", "CCT5", "RFC4", "ATAD2", 
  "CKAP5", "NUP205", "CDC20", "CKS2", "RRM2", "ELAVL1", "CCNB1", "RRM1", 
  "AURKB", "MSH6", "EZH2", "CTPS1",         # CTPS 更新为 CTPS1
  "DKC1", "OIP5", "CDCA8", "PTTG1", "CEP55", "H2AFX", "CMAS", 
  "NCAPH",           # BRRN1 更新为 NCAPH
  "MCM10", "LSM4", "NCAPG2", "ASF1B", "ZWINT", "PBK", 
  "ZWILCH",             # FLJ10036 是 ZWILCH 的别名，此处保留 PBK
  "CDCA3", "ECT2", "CDC6", "UNG", "MTCH2", "RAD21", "ACTL6A", "GPI", 
  "SRSF2",           # SFRS2 更新为 SRSF2
  "HDGF", "NXT1", "NEK2", "DHCR7", 
  "AURKA",           # STK6 更新为 AURKA
  "KIF4A", "RACGAP1"
)

SenMayo_genes <- c(
  "ACVR1B","ANG","ANGPT1","ANGPTL4","AREG","AXL","BEX3","BMP2","BMP6",
  "C3","CCL1","CCL13","CCL16","CCL2","CCL20","CCL24","CCL26","CCL3","CCL3L1","CCL4","CCL5","CCL7","CCL8","CD55","CD9","CSF1","CSF2",
  "CSF2RB","CST4","CTNNB1","CTSB","CXCL1","CXCL10","CXCL12","CXCL16","CXCL2","CXCL3","CXCL8","CXCR2","DKK1",
  "EDN1","EGF","EGFR","EREG","ESM1","ETS2","FAS","FGF1","FGF2","FGF7","GDF15","GEM","GMFG","HGF","HMGB1",
  "ICAM1","ICAM3","IGF1","IGFBP1","IGFBP2","IGFBP3","IGFBP4","IGFBP5","IGFBP6","IGFBP7",
  "IL10","IL13","IL15","IL18","IL1A","IL1B","IL2","IL32","IL6","IL6ST","IL7","INHA","IQGAP2","ITGA2","ITPKA","JUN","KITLG","LCP1",
  "MIF","MMP1","MMP10","MMP12","MMP13","MMP14","MMP2","MMP3","MMP9","NAP1L4","NRG1",
  "PAPPA","PECAM1","PGF","PIGF","PLAT","PLAU","PLAUR","PTBP1","PTGER2","PTGES","RPS6KA5",
  "SCAMP4","SELPLG","SEMA3F","SERPINB4","SERPINE1","SERPINE2","SPP1","SPX",
  "TIMP2","TNF","TNFRSF10C","TNFRSF11B","TNFRSF1A","TNFRSF1B","TUBGCP2","VEGFA","VEGFC","VGF","WNT16","WNT2"
)

gene_sets <- list(
  CIN70 = CIN70_genes,
  SenMayo = SenMayo_genes
)

saveRDS(gene_sets, "data/processed/gene_sets.rds")

max_length <- max(length(CIN70_genes), length(SenMayo_genes))
gene_sets_df <- data.frame(
  CIN70 = c(CIN70_genes, rep(NA, max_length - length(CIN70_genes))),
  SenMayo = c(SenMayo_genes, rep(NA, max_length - length(SenMayo_genes)))
)
write.csv(gene_sets_df, "data/processed/gene_sets.csv", row.names = FALSE)

cat("  基因集文件已创建\n")
cat("    CIN70基因数:", length(CIN70_genes), "\n")
cat("    SenMayo基因数:", length(SenMayo_genes), "\n\n")

# ============================================================================
# 4. 创建项目配置文件
# ============================================================================

cat("4. 创建项目配置文件...\n")

config <- list(
  project_name = project_name,
  creation_date = Sys.Date(),
  r_version = R.version.string,
  data_source = "TCGA (LGG + GBM)",
  gene_sets = names(gene_sets),
  directories = directories
)

saveRDS(config, "project_config.rds")
cat("  配置文件已保存\n\n")

# ============================================================================
# 5. 生成README文件
# ============================================================================

cat("5. 生成README文件...\n")

readme_content <- paste0(
  "# ", project_name, "\n\n",
  "## 项目概述\n",
  "本项目分析TCGA胶质瘤数据中CIN70和SenMayo评分的预后价值\n\n",
  "## 目录结构\n",
  "- `data/`: 数据文件\n",
  "  - `raw/`: 原始TCGA数据\n",
  "  - `processed/`: 处理后的数据\n",
  "- `results/`: 分析结果\n",
  "- `figures/`: 图表输出\n",
  "- `scripts/`: R脚本\n",
  "- `reports/`: 分析报告\n\n",
  "## 分析流程\n",
  "1. `00_project_setup.R` - 项目初始化\n",
  "2. `00_download_TCGA_data.R` - 数据下载\n",
  "3. `01_data_preparation.R` - 数据预处理\n",
  "4. `02_score_calculation.R` - 评分计算\n",
  "5. `03_survival_analysis.R` - 生存分析\n",
  "6. `04_machine_learning.R` - 机器学习\n",
  "7. `05_mechanism_exploration.R` - 机制探索\n",
  "8. `06_clinical_translation.R` - 临床转化\n",
  "9. `07_validation.R` - 外部验证\n\n",
  "## 使用方法\n",
  "```r\n",
  "source('scripts/08_master_script.R')\n",
  "```\n\n",
  "## 创建日期\n",
  format(Sys.Date(), "%Y-%m-%d"), "\n\n",
  "## R版本\n",
  R.version.string, "\n\n",
  "## 数据来源\n",
  "- TCGA-LGG: https://portal.gdc.cancer.gov/projects/TCGA-LGG\n",
  "- TCGA-GBM: https://portal.gdc.cancer.gov/projects/TCGA-GBM\n",
  "- CGGA: http://www.cgga.org.cn/\n"
)

writeLines(readme_content, "README.md")
cat("  README.md已生成\n\n")

cat(strrep("=", 80), "\n")
cat("项目初始化完成！\n")
cat(strrep("=", 80), "\n")
cat("下一步: 运行 01_data_preparation.R 进行数据预处理\n\n")

