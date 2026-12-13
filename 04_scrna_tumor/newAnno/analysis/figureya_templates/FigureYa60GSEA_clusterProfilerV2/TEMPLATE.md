# FigureYa60GSEA_clusterProfilerV2

This Scientific Figure Library template contains an untouched upstream FigureYa
module selected as reference material. Adapt it in a separate file; do not edit
`upstream/`.

## Why this module exists

clusterProfiler的GSEA结果作为输入，画出像paper里这样美的GSEA结果图。 Use the GSEA results from clusterProfiler as input to draw a GSEA result plot as beautiful as those in paper. 出自 https://www.nature.com/articles/s41467-018-06944-1 from https://www.nature.com/articles/s41467-018-06944-1

## Expected inputs

的准备 Input file preparation 下面这段代码仅仅为了获得clusterProfiler格式的GSEA结果。 The following code is just to get the GSEA results in clusterProfiler format. 把clusterProfiler的GSEA结果输出到文件 Output the GSEA results of clusterProfiler to file easy_input_rnk.txt：包含两列，基因名（SYMBOL）、变化倍数（logFC） 参考《 听说你有RNAseq数据却不知道怎么跑GSEA 》 easy_input_rnk.txt: contains two columns, gene name (SYMBOL), fold change (logFC) Refer to 《 I heard you have RNAseq data but don’t know how to run GSEA 》 gsym.fc <- read.table("easy_input_rnk.txt", header = T) dim(gsym.fc) head(gsym.fc) #把gene symbol转换为ENTREZ ID #此处物种是人，其他物种的ID转换方法，请参考FigureYa52GOplot #convert gene symbol to ENTREZ ID. #the species here is human, for ID conversion methods of other species, please refer to FigureYa52GOplot gsym.id <- bitr(gsym.fc$SYMBOL, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db") #head(gsym.id) #dim(gsym.id) #让基因名、ENTREZID、foldchange对应起来 #make gene names, ENTREZID, foldchange correspond gsym.fc.id <- merge(gsym.fc, gsym.id, by="SYMBOL", all=F) #head(gsym.fc.id) #按照foldchange排序 #sort by foldchange gsym.fc.id.sorted <- gsym.fc.id[order(gsym.fc.id$logFC, decreasing = T),] #head(gsym.fc.id.sorted) #获得ENTREZID、foldchange列表，做为GSEA的输入 #get ENTREZID, foldchange list as input to GSEA id.fc <- gsym.fc.id.sorted$logFC names(id.fc) <- gsym.fc.id.sorted$ENTREZID #head(id.fc) #查看clusterProfiler用法 #view clusterProfiler usage #browseVignettes("clusterProfiler") #这一条语句就做完了KEGG的GSEA分析 #this single statement does the GSEA analysis of KEGG kk <- gseKEGG(id.fc, organism = "hsa") dim(kk) #head(kk) #把ENTREZ ID转为gene symbol，便于查看通路里的基因 #convert ENTREZ ID to gene symbol for easy viewing of genes in the pathway kk.gsym <- setReadable(kk, 'org.Hs.eg.db', #物种 species 'ENTREZID') #按照enrichment score从高到低排序，便于查看富集的通路 #sort by enrichment score from hi

## Safety

- No downloaded code has been executed.
- Do not run `install_dependencies.R` automatically.
- Review network access, package installation, and file paths before execution.

## Provenance

- FigureYa source: https://github.com/ying-ge/FigureYa/tree/f627917b79f28558779fb2e3ea2014cede41b89e/FigureYa60GSEA_clusterProfilerV2
- FigureYa commit: `f627917b79f28558779fb2e3ea2014cede41b89e`
- Compressed repository commit: `7268ae379e6ed49595643fb59d547ce418db0c21`
- Archive source: source-pack
- Archive location: F:\wisp-日常\FigureYaSourcePack\FigureYa60GSEA_clusterProfilerV2.zip
- Download SHA-256: `c91a3d2724a3c664f3322079222f0c82607c87cbd35413d8feec300b79fd6f1b`
- License: CC BY-NC-SA 4.0
- Citation: Lu, X. et al. (2025). FigureYa: A Standardized Visualization Framework for Enhancing Biomedical Data Interpretation and Research Efficiency. iMetaMed 1:e70005. https://doi.org/10.1002/imm3.70005
