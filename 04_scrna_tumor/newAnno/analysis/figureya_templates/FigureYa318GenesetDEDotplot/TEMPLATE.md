# FigureYa318GenesetDEDotplot

This Scientific Figure Library template contains an untouched upstream FigureYa
module selected as reference material. Adapt it in a separate file; do not edit
`upstream/`.

## Why this module exists

Requirements Description 代谢分析最后的f图，他是怎么算70多条代谢通路在单细胞里面跟其他基因集相关性的。 The final figure f in the metabolic analysis, how does it calculate the correlation between over 70 metabolic pathways and other gene sets in single cells. 出自： https://bmcbiol.biomedcentral.com/articles/10.1186/s12915-023-01540-2 图1 利用单细胞RNA测序解析动脉粥样硬化的免疫图谱 (f) 点图显示AC和PA组织中全局细胞类型间差异富集的通路 Source: https://bmcbiol.biomedcentral.com/articles/10.1186/s12915-023-01540-2 Fig. 1 Dissection of the immune landscape in atherosclerosis with scRNA-seq. (f) Dot plots showing differentially enriched pathways in the global cell type between AC and PA tissues

## Expected inputs

s Seurat对象：这步跟FigureYa317RoeDot相同。包含样本来源（Group）和细胞类型（Celltypes）信息。从GEO下载输入数据， https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE159677 ，下载Supplementary file表格里的 GSE159677_RAW.tar ，和Download family里的 Series Matrix File(s) ，存放在InputData文件夹里。 Seurat object: This step is the same as FigureYa317RoeDot. It contains sample source (Group) and cell type (Celltypes) information. Download input data from GEO, https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE159677 , download GSE159677_RAW.tar from the Supplementary file table, and Series Matrix File(s) from Download family, and store them in the InputData folder. h.all.v7.5.1.symbols.gmt，基因集文件，存放基因与通路的关联关系 GenesetInfo.txt，通路信息文件，标识通路及其所属分类 h.all.v7.5.1.symbols.gmt - Gene set file containing gene-pathway associations GenesetInfo.txt - Pathway information file identifying pathways and their respective categories # 单细胞数据的准备 # 目标：生成一个注释好的Seurat对象，以备作图需求 # Seurat对象应包含以下信息: # 样本分组（group）和细胞类型（Celltypes） # Preparation of Single-Cell Data # Objective: Generate an annotated Seurat object for plotting purposes # The Seurat object should contain the following information: # Sample grouping (group) and Cell types (Celltypes) # 设置存放输入数据的路径 # Set the path for input data storage data.path <- file.path("InputData") # 读取样本信息 # Read sample information sample.info <- getGEO(filename = file.path(data.path,"GSE159677_series_matrix.txt.gz")) sample.info <- as.data.frame(sample.info) sample.info$title <- gsub(" scRNA-seq", "", sample.info$title) sample.info <- data.frame( "geo" = sample.info$geo_accession, "patient" = gsub("(.+)\ (.+)\ (.+)", "\\1\\2", sample.info$title), "group" = gsub("(.+)\ (.+)\ (.+)", "\\3", sample.info$title) ) # 批量读取表达矩阵 # Batch read expression matrices samples <- list.dirs("InputData", full.names = T)[-1] mtx.list <- la

## Safety

- No downloaded code has been executed.
- Do not run `install_dependencies.R` automatically.
- Review network access, package installation, and file paths before execution.

## Provenance

- FigureYa source: https://github.com/ying-ge/FigureYa/tree/f627917b79f28558779fb2e3ea2014cede41b89e/FigureYa318GenesetDEDotplot
- FigureYa commit: `f627917b79f28558779fb2e3ea2014cede41b89e`
- Compressed repository commit: `7268ae379e6ed49595643fb59d547ce418db0c21`
- Archive source: source-pack
- Archive location: F:\wisp-日常\FigureYaSourcePack\FigureYa318GenesetDEDotplot.zip
- Download SHA-256: `bf964e5979e2e3128eb1712dc3d16c17b89af78074cfc1aa462433973608fa1e`
- License: CC BY-NC-SA 4.0
- Citation: Lu, X. et al. (2025). FigureYa: A Standardized Visualization Framework for Enhancing Biomedical Data Interpretation and Research Efficiency. iMetaMed 1:e70005. https://doi.org/10.1002/imm3.70005
