rm(list=ls())
gc()
###重启R会话，去掉内存加载的包进行##


library(ggplot2)
library(openxlsx)  # 读取Excel
library(clusterProfiler)  # 富集分析核心包

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
if (!require("org.Mm.eg.db"))BiocManager::install("org.Mm.eg.db")# 小鼠注释数据库org.Mm.eg.db
if (!require("org.Hs.eg.db"))BiocManager::install("org.Hs.eg.db")# 如果是人类用org.Hs.eg.db

library(enrichplot)  # 可视化

Alldiff_genes <- read.csv(file = "outputs/All2510.6Marker.csv",row.names = 1)

################cluster-enrichment#############

table(Alldiff_genes$cluster)
for (i in c(0:9)) {
  diff_genes <- subset(x = Alldiff_genes,cluster==i)

print(paste0("cluster ",i))
print(dim(diff_genes))
# summary(diff_genes)

# 3. 筛选显著差异基因（标准：adj.p < 0.05 & |log2FC| > 0.25）
sig_genes <- diff_genes%>%
  filter(p_val_adj < 0.05, abs(avg_log2FC) > 0.5)

# 获取基因列表

gene_list <- sig_genes$gene # 必须加载！
# 1. 将基因符号转换为ENTREZ ID
# 注意：根据您的物种选择合适的数据库
# 小鼠：org.Mm.eg.db
# 人类：org.Hs.eg.db

gene_entrez <- bitr(gene_list, fromType = "SYMBOL", 
                    toType = c("ENTREZID","ENSEMBL"), OrgDb = org.Hs.eg.db)
# 自定义一个绘图函数，可以通过富集分析返回的数据框绘制气泡图
# erich2plot <- function(data4plot){
#   library(ggplot2)
#   data4plot <- data4plot[order(data4plot$qvalue,decreasing = F)[1:20],]
#   data4plot$BgRatio<-
#     apply(data4plot,1,function(x){
#       as.numeric(strsplit(x[3],'/')[[1]][1])
#     })/apply(data4plot,1,function(x){
#       as.numeric(strsplit(x[4],'/')[[1]][1])
#     })
#   
#   p <- ggplot(data4plot,aes(BgRatio,Description))
#   p<-p + geom_point()
#   
#   pbubble <- p + geom_point(aes(size=Count,color=-1*log10(qvalue)))
#   
#   pr <- pbubble + scale_colour_gradient(low="blue",high="red") + 
#     labs(color=expression(-log[10](qvalue)),size="observed.gene.count", 
#          x="Richfactor", y="term.description",title="Enrichment Process")
#   
#   pr <- pr + theme_bw()
#   pr
#   
# }


# 2. GO富集分析（包含BP, CC, MF三个部分）
egoALL <- enrichGO(gene = gene_entrez$ENTREZID,
                   OrgDb = org.Hs.eg.db,
                   keyType = "ENTREZID",
                   ont = "ALL",  # 或分开运行 "BP", "CC", "MF"
                   pAdjustMethod = "BH",
                   qvalueCutoff = 0.05,
                   readable = TRUE)
egoBP <- enrichGO(gene = gene_entrez$ENTREZID,
                  OrgDb = org.Hs.eg.db,
                  keyType = "ENTREZID",
                  ont = "BP",  # 或分开运行 "BP", "CC", "MF"
                  pAdjustMethod = "BH",
                  qvalueCutoff = 0.05,
                  readable = TRUE)
egoCC <- enrichGO(gene = gene_entrez$ENTREZID,
                  OrgDb = org.Hs.eg.db,
                  keyType = "ENTREZID",
                  ont = "CC",  # 或分开运行 "BP", "CC", "MF"
                  pAdjustMethod = "BH",
                  qvalueCutoff = 0.05,
                  readable = TRUE)
egoMF <- enrichGO(gene = gene_entrez$ENTREZID,
                  OrgDb = org.Hs.eg.db,
                  keyType = "ENTREZID",
                  ont = "MF",  # 或分开运行 "BP", "CC", "MF"
                  pAdjustMethod = "BH",
                  qvalueCutoff = 0.05,
                  readable = TRUE)
write.csv(egoALL,file = paste0("outputs/cluster_enrichment/GO/cluster ",i,"GOALL.csv"))
# 3. 可视化GO富集结果
# 点图（推荐）
p1 <- dotplot(egoALL, showCategory = 15,) +
  ggtitle(paste0("GOALL Enrichment of Cluster",i)) +
  theme_bw()
p1
export::graph2pdf(p1, paste0("~/smzy_cell_scRNA/outputs/cluster_enrichment/GO/GO_ALL Enrichment of Cluster",i,".pdf"), width = 9, height = 6)

p2 <- dotplot(egoBP) + 
  ggtitle(paste0("GOBP Enrichment of Cluster",i)) +
  theme_bw()
p2
export::graph2pdf(p2, paste0("~/smzy_cell_scRNA/outputs/cluster_enrichment/GO/GO_BP Enrichment of Cluster",i,".pdf"), width = 9, height = 6)

p3 <- dotplot(egoCC) + 
  ggtitle(paste0("GOCC Enrichment of Cluster",i)) +
  theme_bw()
p3
export::graph2pdf(p3, paste0("~/smzy_cell_scRNA/outputs/cluster_enrichment/GO/GO_CC Enrichment of Cluster",i,".pdf"), width = 9, height = 6)

p4 <- dotplot(egoMF) + 
  ggtitle(paste0("GOMF Enrichment of Cluster",i)) +
  theme_bw()
p4
export::graph2pdf(p4, paste0("~/smzy_cell_scRNA/outputs/cluster_enrichment/GO/GO_MF Enrichment of Cluster",i,".pdf"), width = 9, height = 6)



# # 条形图
# barplot(egoALL, showCategory = 15,) + 
#   ggtitle("GO Enrichment of Cluster 7")
# barplot(egoBP, showCategory = 15,) + 
#   ggtitle("GO BP Enrichment of Cluster 7")
# barplot(egoCC, showCategory = 15,) + 
#   ggtitle("GO CC Enrichment of Cluster 7")
# barplot(egoMF, showCategory = 15,) + 
#   ggtitle("GO MF Enrichment of Cluster 7")
# # 基因网络图（cnetplot）
# cnetplot(egoALL, showCategory = 10)
# cnetplot(egoBP, showCategory = 10)
# cnetplot(egoCC, showCategory = 10)
# cnetplot(egoMF, showCategory = 10)

######基于筛选出的差异基因，以下是针对性筛选衰老相关通路的完整流程：
#########一、运行富集分析

library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(reactome.db)  # Reactome数据库
library(ReactomePA)

# 1. 确保gene_entrez已成功转换
gene_listID <- gene_entrez$ENTREZID

# 2. KEGG富集分析（人类hsa，小鼠mmu）
kk <- enrichKEGG(gene = gene_listID,
                 organism = 'hsa',  # 根据你的物种修改
                 pvalueCutoff = 0.05,
                 qvalueCutoff = 0.1)  # 适当放宽阈值

# 3. Reactome富集分析
reactome <- enrichPathway(gene = gene_listID,
                          #OrgDb = org.Hs.eg.db,
                          pvalueCutoff = 0.05,
                          qvalueCutoff = 0.1)
#saveRDS(object = c(kk,reactome),file = "resource/KEGG_reactome.rds")
write.csv(reactome@result,file = paste0("outputs/cluster_enrichment/kegg+reactome/cluster ",i,"reactome.csv"))
# 检查结果
# print(kk) 
# print(ekegg)# 查看KEGG结果
# print(reactome)  # 查看Reactome结果

# 1. 点图（最推荐）- 同时展示p值和基因数
p1 <- dotplot(kk,showCategory = 15) + 
  ggtitle(paste0("Cluster",i,"KEGG Pathways")) +
  theme_bw() +
  scale_color_gradientn(colors = c("#2E8B57", "#FFD700", "#CD2626")) # 自定义配色
export::graph2pdf(p1, paste0("outputs/cluster_enrichment/kegg+reactome/cluster ",i,"KEGG.pdf"), width = 9, height = 6)

p2 <- dotplot(reactome, showCategory = 15,) + 
  ggtitle(paste0("Cluster",i,"Reactome Pathways") )+
  theme_bw() +
  scale_color_gradientn(colors = c("#2E8B57", "#FFD700", "#CD2626"))
p2
export::graph2pdf(p2, paste0("outputs/cluster_enrichment/kegg+reactome/cluster ",i,"reactome.pdf"), width = 9, height = 6)

saveRDS(object = c(egoALL,egoBP,egoCC,egoMF,kk,reactome),file = paste0("outputs/cluster_enrichment/cluster ",i,"enrich_all.rds"))

print(paste0("cluster ",i,"done"))
}



# 并排展示
p1 + p2

# 2. 条形图 - 展示log10(p值)
p3 <- barplot(kk, showCategory = 15) + 
  ggtitle("KEGG Barplot") +
  theme_bw()
p3

p4 <- barplot(reactome, showCategory = 15) + 
  ggtitle("Reactome Barplot") +
  theme_bw()
p4
# 3. 网络图 - 展示通路间基因重叠
# 假设 'kk' 是你的富集分析结果对象
kk <- pairwise_termsim(kk)
reactome <- pairwise_termsim(reactome)
# 然后再运行你的绘图代码
p3 <- barplot(kk, showCategory = 15) + 
  ggtitle("KEGG Barplot") +
  theme_bw()

p5 <- emapplot(kk, showCategory = 15) + 
  ggtitle("KEGG Network") +
  theme_bw()
p5
p6 <- emapplot(reactome, showCategory = 15) + 
  ggtitle("Reactome Network") +
  theme_bw()
p6










#####cluster6---------
diff_genes <- read.csv(file = "outputs/All251_0.4Marker.csv",row.names = 1)
diff_genes6 <- subset(x = diff_genes,cluster==6)
# 2. 查看数据概况
head(diff_genes6)
summary(diff_genes6)

# 3. 筛选显著差异基因（标准：adj.p < 0.05 & |log2FC| > 0.25）
sig_genes <- diff_genes6%>%
  filter(p_val_adj < 0.05, abs(avg_log2FC) > 0.5)

# 获取基因列表（假设基因名是行名）
gene_list <- rownames(sig_genes) # 必须加载！
# 1. 将基因符号转换为ENTREZ ID
# 注意：根据您的物种选择合适的数据库
# 小鼠：org.Mm.eg.db
# 人类：org.Hs.eg.db
gene_entrez <- bitr(gene_list, fromType = "SYMBOL", 
                    toType = c("ENTREZID","ENSEMBL"), OrgDb = org.Hs.eg.db)
# 自定义一个绘图函数，可以通过富集分析返回的数据框绘制气泡图
erich2plot <- function(data4plot){
  library(ggplot2)
  data4plot <- data4plot[order(data4plot$qvalue,decreasing = F)[1:20],]
  data4plot$BgRatio<-
    apply(data4plot,1,function(x){
      as.numeric(strsplit(x[3],'/')[[1]][1])
    })/apply(data4plot,1,function(x){
      as.numeric(strsplit(x[4],'/')[[1]][1])
    })
  
  p <- ggplot(data4plot,aes(BgRatio,Description))
  p<-p + geom_point()
  
  pbubble <- p + geom_point(aes(size=Count,color=-1*log10(qvalue)))
  
  pr <- pbubble + scale_colour_gradient(low="blue",high="red") + 
    labs(color=expression(-log[10](qvalue)),size="observed.gene.count", 
         x="Richfactor", y="term.description",title="Enrichment Process")
  
  pr <- pr + theme_bw()
  pr
}


# 2. GO富集分析（包含BP, CC, MF三个部分）
egoALL <- enrichGO(gene = gene_entrez$ENTREZID,
                   OrgDb = org.Hs.eg.db,
                   keyType = "ENTREZID",
                   ont = "ALL",  # 或分开运行 "BP", "CC", "MF"
                   pAdjustMethod = "BH",
                   qvalueCutoff = 0.05,
                   readable = TRUE)
egoBP <- enrichGO(gene = gene_entrez$ENTREZID,
                  OrgDb = org.Hs.eg.db,
                  keyType = "ENTREZID",
                  ont = "BP",  # 或分开运行 "BP", "CC", "MF"
                  pAdjustMethod = "BH",
                  qvalueCutoff = 0.05,
                  readable = TRUE)
egoCC <- enrichGO(gene = gene_entrez$ENTREZID,
                  OrgDb = org.Hs.eg.db,
                  keyType = "ENTREZID",
                  ont = "CC",  # 或分开运行 "BP", "CC", "MF"
                  pAdjustMethod = "BH",
                  qvalueCutoff = 0.05,
                  readable = TRUE)
egoMF <- enrichGO(gene = gene_entrez$ENTREZID,
                  OrgDb = org.Hs.eg.db,
                  keyType = "ENTREZID",
                  ont = "MF",  # 或分开运行 "BP", "CC", "MF"
                  pAdjustMethod = "BH",
                  qvalueCutoff = 0.05,
                  readable = TRUE)
saveRDS(object = c(egoALL,egoBP,egoCC,egoMF),file = "resource/GO.rds")
# 3. 可视化GO富集结果
# 点图（推荐）
p <- dotplot(egoALL, showCategory = 15) + 
  ggtitle("GO Enrichment of Cluster 7") +
  theme_bw()
export::graph2pdf(p, "outputs/clusters7_GO_ALL.pdf", width = 9, height = 6)

dotplot(egoBP) + 
  ggtitle("GO BP Enrichment of Cluster 7") +
  theme_bw()

dotplot(egoCC) + 
  ggtitle("GO CC Enrichment of Cluster 7") +
  theme_bw()

dotplot(egoMF) + 
  ggtitle("GO MF Enrichment of Cluster 7") +
  theme_bw()

# 条形图
barplot(egoALL, showCategory = 15,) + 
  ggtitle("GO Enrichment of Cluster 7")
barplot(egoBP, showCategory = 15,) + 
  ggtitle("GO BP Enrichment of Cluster 7")
barplot(egoCC, showCategory = 15,) + 
  ggtitle("GO CC Enrichment of Cluster 7")
barplot(egoMF, showCategory = 15,) + 
  ggtitle("GO MF Enrichment of Cluster 7")
# 基因网络图（cnetplot）
cnetplot(egoALL, showCategory = 10)
cnetplot(egoBP, showCategory = 10)
cnetplot(egoCC, showCategory = 10)
cnetplot(egoMF, showCategory = 10)

######基于筛选出的差异基因，以下是针对性筛选衰老相关通路的完整流程：
#########一、运行富集分析

library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(reactome.db)  # Reactome数据库
library(ReactomePA)

# 1. 确保gene_entrez已成功转换
gene_listID <- gene_entrez$ENTREZID

# 2. KEGG富集分析（人类hsa，小鼠mmu）
kk <- enrichKEGG(gene = gene_listID,
                 organism = 'hsa',  # 根据你的物种修改
                 pvalueCutoff = 0.05,
                 qvalueCutoff = 0.1)  # 适当放宽阈值

# 3. Reactome富集分析
reactome <- enrichPathway(gene = gene_listID,
                          #OrgDb = org.Hs.eg.db,
                          pvalueCutoff = 0.05,
                          qvalueCutoff = 0.1)
saveRDS(object = c(kk,reactome),file = "resource/KEGG_reactome.rds")
write.csv(reactome@result,file = "outputs/cluster6_reactome_enrichment.csv")
# 检查结果
print(kk) 
print(ekegg)# 查看KEGG结果
print(reactome)  # 查看Reactome结果

# 1. 点图（最推荐）- 同时展示p值和基因数
p1 <- dotplot(kk,showCategory = 15) + 
  ggtitle("KEGG Pathways") +
  theme_bw() +
  scale_color_gradientn(colors = c("#2E8B57", "#FFD700", "#CD2626")) # 自定义配色
p1

p2 <- dotplot(reactome, showCategory = 15,) + 
  ggtitle("Reactome Pathways") +
  theme_bw() +
  scale_color_gradientn(colors = c("#2E8B57", "#FFD700", "#CD2626"))
p2
# 并排展示
p1 + p2
export::graph2pdf(p1 + p2, "outputs/kegg+reactome.pdf", width = 15, height = 6)
# 2. 条形图 - 展示log10(p值)
p3 <- barplot(kk, showCategory = 15) + 
  ggtitle("KEGG Barplot") +
  theme_bw()
p3

p4 <- barplot(reactome, showCategory = 15) + 
  ggtitle("Reactome Barplot") +
  theme_bw()
p4
# 3. 网络图 - 展示通路间基因重叠
# 假设 'kk' 是你的富集分析结果对象
kk <- pairwise_termsim(kk)
reactome <- pairwise_termsim(reactome)
# 然后再运行你的绘图代码
p3 <- barplot(kk, showCategory = 15) + 
  ggtitle("KEGG Barplot") +
  theme_bw()

p5 <- emapplot(kk, showCategory = 15) + 
  ggtitle("KEGG Network") +
  theme_bw()
p5
p6 <- emapplot(reactome, showCategory = 15) + 
  ggtitle("Reactome Network") +
  theme_bw()
p6
















#############cluster7-------------
# 1. 读取数据
diff_genes7 <- read.csv("outputs/cluster7diff.csv",row.names = 1)  #

# 2. 查看数据概况
head(diff_genes7)
summary(diff_genes7)

# 3. 筛选显著差异基因（标准：adj.p < 0.05 & |log2FC| > 0.25）
sig_genes <- diff_genes7 %>%
  filter(p_val_adj < 0.05, abs(avg_log2FC) > 0.5)

# 获取基因列表（假设基因名是行名）
gene_list <- rownames(sig_genes) # 必须加载！
# 1. 将基因符号转换为ENTREZ ID
# 注意：根据您的物种选择合适的数据库
# 小鼠：org.Mm.eg.db
# 人类：org.Hs.eg.db
gene_entrez <- bitr(gene_list, fromType = "SYMBOL", 
                    toType = c("ENTREZID","ENSEMBL"), OrgDb = org.Hs.eg.db)
# 自定义一个绘图函数，可以通过富集分析返回的数据框绘制气泡图
erich2plot <- function(data4plot){
  library(ggplot2)
  data4plot <- data4plot[order(data4plot$qvalue,decreasing = F)[1:20],]
  data4plot$BgRatio<-
    apply(data4plot,1,function(x){
      as.numeric(strsplit(x[3],'/')[[1]][1])
    })/apply(data4plot,1,function(x){
      as.numeric(strsplit(x[4],'/')[[1]][1])
    })
  
  p <- ggplot(data4plot,aes(BgRatio,Description))
  p<-p + geom_point()
  
  pbubble <- p + geom_point(aes(size=Count,color=-1*log10(qvalue)))
  
  pr <- pbubble + scale_colour_gradient(low="blue",high="red") + 
    labs(color=expression(-log[10](qvalue)),size="observed.gene.count", 
         x="Richfactor", y="term.description",title="Enrichment Process")
  
  pr <- pr + theme_bw()
  pr
}





# 2. GO富集分析（包含BP, CC, MF三个部分）
egoALL <- enrichGO(gene = gene_entrez$ENTREZID,
                  OrgDb = org.Hs.eg.db,
                  keyType = "ENTREZID",
                  ont = "ALL",  # 或分开运行 "BP", "CC", "MF"
                  pAdjustMethod = "BH",
                  qvalueCutoff = 0.05,
                  readable = TRUE)
egoBP <- enrichGO(gene = gene_entrez$ENTREZID,
                OrgDb = org.Hs.eg.db,
                keyType = "ENTREZID",
                ont = "BP",  # 或分开运行 "BP", "CC", "MF"
                pAdjustMethod = "BH",
                qvalueCutoff = 0.05,
                readable = TRUE)
egoCC <- enrichGO(gene = gene_entrez$ENTREZID,
                  OrgDb = org.Hs.eg.db,
                  keyType = "ENTREZID",
                  ont = "CC",  # 或分开运行 "BP", "CC", "MF"
                  pAdjustMethod = "BH",
                  qvalueCutoff = 0.05,
                  readable = TRUE)
egoMF <- enrichGO(gene = gene_entrez$ENTREZID,
                  OrgDb = org.Hs.eg.db,
                  keyType = "ENTREZID",
                  ont = "MF",  # 或分开运行 "BP", "CC", "MF"
                  pAdjustMethod = "BH",
                  qvalueCutoff = 0.05,
                  readable = TRUE)
saveRDS(object = c(egoALL,egoBP,egoCC,egoMF),file = "resource/GO.rds")
# 3. 可视化GO富集结果
# 点图（推荐）
p <- dotplot(egoALL, showCategory = 15) + 
  ggtitle("GO Enrichment of Cluster 7") +
  theme_bw()
export::graph2pdf(p, "outputs/clusters7_GO_ALL.pdf", width = 9, height = 6)

dotplot(egoBP) + 
  ggtitle("GO BP Enrichment of Cluster 7") +
  theme_bw()

dotplot(egoCC) + 
  ggtitle("GO CC Enrichment of Cluster 7") +
  theme_bw()

dotplot(egoMF) + 
  ggtitle("GO MF Enrichment of Cluster 7") +
  theme_bw()

# 条形图
barplot(egoALL, showCategory = 15,) + 
  ggtitle("GO Enrichment of Cluster 7")
barplot(egoBP, showCategory = 15,) + 
  ggtitle("GO BP Enrichment of Cluster 7")
barplot(egoCC, showCategory = 15,) + 
  ggtitle("GO CC Enrichment of Cluster 7")
barplot(egoMF, showCategory = 15,) + 
  ggtitle("GO MF Enrichment of Cluster 7")
# 基因网络图（cnetplot）
cnetplot(egoALL, showCategory = 10)
cnetplot(egoBP, showCategory = 10)
cnetplot(egoCC, showCategory = 10)
cnetplot(egoMF, showCategory = 10)

######基于筛选出的差异基因，以下是针对性筛选衰老相关通路的完整流程：
#########一、运行富集分析

library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(reactome.db)  # Reactome数据库
library(ReactomePA)

# 1. 确保gene_entrez已成功转换
gene_listID <- gene_entrez$ENTREZID

# 2. KEGG富集分析（人类hsa，小鼠mmu）
kk <- enrichKEGG(gene = gene_listID,
                 organism = 'hsa',  # 根据你的物种修改
                 pvalueCutoff = 0.05,
                 qvalueCutoff = 0.1)  # 适当放宽阈值

# 3. Reactome富集分析
reactome <- enrichPathway(gene = gene_listID,
                          #OrgDb = org.Hs.eg.db,
                          pvalueCutoff = 0.05,
                          qvalueCutoff = 0.1)
saveRDS(object = c(kk,reactome),file = "resource/KEGG_reactome.rds")
# 检查结果
print(kk) 
print(ekegg)# 查看KEGG结果
print(reactome)  # 查看Reactome结果

# 1. 点图（最推荐）- 同时展示p值和基因数
p1 <- dotplot(kk,showCategory = 15) + 
  ggtitle("KEGG Pathways") +
  theme_bw() +
  scale_color_gradientn(colors = c("#2E8B57", "#FFD700", "#CD2626")) # 自定义配色

p2 <- dotplot(reactome, showCategory = 15,) + 
  ggtitle("Reactome Pathways") +
  theme_bw() +
  scale_color_gradientn(colors = c("#2E8B57", "#FFD700", "#CD2626"))
# 并排展示
p1 + p2
export::graph2pdf(p1 + p2, "outputs/kegg+reactome.pdf", width = 15, height = 6)
# 2. 条形图 - 展示log10(p值)
p3 <- barplot(kk, showCategory = 15) + 
  ggtitle("KEGG Barplot") +
  theme_bw()
p3

p4 <- barplot(reactome, showCategory = 15) + 
  ggtitle("Reactome Barplot") +
  theme_bw()
p4
# 3. 网络图 - 展示通路间基因重叠
# 假设 'kk' 是你的富集分析结果对象
kk <- pairwise_termsim(kk)
reactome <- pairwise_termsim(reactome)
# 然后再运行你的绘图代码
p3 <- barplot(kk, showCategory = 15) + 
  ggtitle("KEGG Barplot") +
  theme_bw()

p5 <- emapplot(kk, showCategory = 15) + 
  ggtitle("KEGG Network") +
  theme_bw()
p5
p6 <- emapplot(reactome, showCategory = 15) + 
  ggtitle("Reactome Network") +
  theme_bw()
p6







###############筛选衰老相关通路-----------------
# 定义衰老相关关键词
aging_keywords <- c(
  "aging", "senescence", "senescent", "longevity", "lifespan",
  "age-related", "age-associated", "cellular senescence",
  "DNA damage", "oxidative stress", "mitochondrial",
  "telomere", "autophagy", "proteostasis", "inflammaging"
)

# 函数：筛选含关键词的通路
filter_aging_pathways <- function(enrich_result, keywords) {
  if(is.null(enrich_result) || length(enrich_result) == 0) {
    return(NULL)
  }
  
  # 提取通路描述
  pathways <- enrich_result@result
  
  # 匹配关键词（不区分大小写）
  mask <- sapply(pathways$Description, function(desc) {
    any(grepl(paste(keywords, collapse = "|"), desc, ignore.case = TRUE))
  })
  
  # 筛选结果
  filtered <- enrich_result[mask]
  
  if(length(filtered) == 0) {
    message("未找到明确标注衰老的通路，建议人工审核所有结果")
    return(NULL)
  }
  
  return(filtered)
}

# 筛选KEGG和Reactome
kk_aging <- filter_aging_pathways(kk, aging_keywords)
reactome_aging <- filter_aging_pathways(reactome, aging_keywords)



