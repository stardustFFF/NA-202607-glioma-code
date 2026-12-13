library(openxlsx)
library(Seurat)
library(readr)
library(tibble)
library(dplyr)
library(tidyr)
library(ggpubr)
library(export)

if (!require("ggsignif")) install.packages("ggsignif")

All251_harmony0.6 <- readRDS("resource/All251_harmony0.6.rds")

geneset <- read.csv("resource/geneset/geneset.csv",header = T)
colnames(geneset)

All251_harmony0.6$time <- factor(All251_harmony0.6$time,levels = c("WT","CIN" ,"Treat","Relapse"))


REACTOME_CELLULAR_SENESCENCE <- as.data.frame(geneset[,1])                                                                     
SAUL_SEN_MAYO <-  as.data.frame(geneset[,2])                                                                                    
FRIDMAN_SENESCENCE_UP <-  as.data.frame(geneset[,3])                                                                            
REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE<- as.data.frame(geneset[,4])                                       
REACTOME_ONCOGENE_INDUCED_SENESCENCE <- as.data.frame(geneset[,5])                                                             
METASENESCENCE <- as.data.frame(geneset[,6])
FRIDMAN_SENESCENCE_DN <- as.data.frame(geneset[,7])
# my_comparisons <- list(
#   c("0", "1"), c("1", "2"), c("2", "3"), c("3", "4"), c("4", "5"), c("5", "6"), c("6", "7"), c("7", "8"), c("8", "9"),
#   c("0", "2"), c("1", "3"), c("2", "4"), c("3", "5"), c("4", "6"), c("5", "7"), c("6", "8"), c("7", "9"),
#   c("0", "3"), c("1", "4"), c("2", "5"), c("3", "6"), c("4", "7"), c("5", "8"), c("6", "9")
# )
# my7_comparisons <- list( c("0", "7"), c("1", "7"),  c("2", "7"),c("3", "7"),c("4", "7"), c("5", "7"),  c("6", "7"),c("8", "7") ,c("9","7"))
######              cluster         ###############

named_colors_1 <- c("0" = "#a6cee3", "1" = "#1f78b4", "2" = "#b2df8a",
                    "3" = "#e31a1c", "4" = "#fb9a99", "5" ="#33a02c" ,
                    "6" = "#fdbf6f", "7" = "#ff7f00", "8" = "#cab2d6", "9" = "#6a3d9a")


All251_harmony0.6_Sene<- AddModuleScore(All251_harmony0.6,features=REACTOME_CELLULAR_SENESCENCE,name ="REACTOME_CELLULAR_SENESCENCE")
data <- as.data.frame(All251_harmony0.6_Sene@meta.data)
p1 <- ggplot(All251_harmony0.6_Sene@meta.data,aes(seurat_clusters,REACTOME_CELLULAR_SENESCENCE1))+
  stat_boxplot(geom = 'errorbar',width=0.2,aes(color=seurat_clusters))+ # 添加箱子的bar为最大、小值
  geom_boxplot(aes(color=seurat_clusters))+
  #stat_compare_means(comparisons=my7_comparisons,method = "wilcox.test")+##添加统计比较
  geom_jitter(aes(color=seurat_clusters),width=0.2,size=0.7)+  #加上抖点
  scale_color_manual(values = named_colors_1)+
  theme_classic()
plot(p1)
ggsave(p1,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/REACTOME_CELLULAR_SENESCENCE.png",width=8,height=3)
ggsave(p1,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/REACTOME_CELLULAR_SENESCENCE.pdf",width=9,height=4.4)

All251_harmony0.6_Sene<- AddModuleScore(All251_harmony0.6,features=SAUL_SEN_MAYO,name ="SAUL_SEN_MAYO")
p2 <- ggplot(All251_harmony0.6_Sene@meta.data,aes(seurat_clusters,SAUL_SEN_MAYO1))+
  stat_boxplot(geom = 'errorbar',width=0.2,aes(color=seurat_clusters))+ # 添加箱子的bar为最大、小值
  geom_boxplot(aes(color=seurat_clusters))+
  #stat_compare_means(comparisons=my7_comparisons,method = "wilcox.test")+
  geom_jitter(aes(color=seurat_clusters),width=0.2,size=0.7)+  #加上抖点
  scale_color_manual(values = named_colors_1)+
  theme_classic()
plot(p2)
ggsave(p2,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/SAUL_SEN_MAYO.png",width=8,height=3)
ggsave(p2,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/SAUL_SEN_MAYO.pdf",width=9,height=4.4)

All251_harmony0.6_Sene<- AddModuleScore(All251_harmony0.6,features= FRIDMAN_SENESCENCE_UP,name ="FRIDMAN_SENESCENCE_UP")
p3 <- ggplot(All251_harmony0.6_Sene@meta.data,aes(seurat_clusters,FRIDMAN_SENESCENCE_UP1))+
  stat_boxplot(geom = 'errorbar',width=0.2,aes(color=seurat_clusters))+ # 添加箱子的bar为最大、小值
  geom_boxplot(aes(color=seurat_clusters))+
  geom_jitter(aes(color=seurat_clusters),width=0.2,size=0.7)+  #加上抖点
  scale_color_manual(values = named_colors_1)+
  theme_classic()
plot(p3)
ggsave(p3,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/FRIDMAN_SENESCENCE_UP.png",width=8,height=3)
ggsave(p3,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/FRIDMAN_SENESCENCE_UP.pdf",width=9,height=4.4)

All251_harmony0.6_Sene<- AddModuleScore(All251_harmony0.6,features= REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE,
                                        name ="REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE")
p4 <- ggplot(All251_harmony0.6_Sene@meta.data,aes(seurat_clusters,REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE1))+
  stat_boxplot(geom = 'errorbar',width=0.2,aes(color=seurat_clusters))+ # 添加箱子的bar为最大、小值
  geom_boxplot(aes(color=seurat_clusters))+
  geom_jitter(aes(color=seurat_clusters),width=0.2,size=0.7)+  #加上抖点
  scale_color_manual(values = named_colors_1)+
  theme_classic()
plot(p4)
ggsave(p4,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE.png",width=8,height=3)
ggsave(p4,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE.pdf",width=9,height=4.4)

All251_harmony0.6_Sene<- AddModuleScore(All251_harmony0.6,features= REACTOME_ONCOGENE_INDUCED_SENESCENCE,name ="REACTOME_ONCOGENE_INDUCED_SENESCENCE")
p5 <- ggplot(All251_harmony0.6_Sene@meta.data,aes(seurat_clusters,REACTOME_ONCOGENE_INDUCED_SENESCENCE1))+
  stat_boxplot(geom = 'errorbar',width=0.2,aes(color=seurat_clusters))+ # 添加箱子的bar为最大、小值
  geom_boxplot(aes(color=seurat_clusters))+
  geom_jitter(aes(color=seurat_clusters),width=0.2,size=0.7)+  #加上抖点
  scale_color_manual(values = named_colors_1)+
  theme_classic()
plot(p5)
ggsave(p5,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/REACTOME_ONCOGENE_INDUCED_SENESCENCE.png",width=8,height=3)
ggsave(p5,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/REACTOME_ONCOGENE_INDUCED_SENESCENCE.pdf",width=9,height=4.4)

All251_harmony0.6_Sene<- AddModuleScore(All251_harmony0.6,features= METASENESCENCE,name ="METASENESCENCE")
p6 <- ggplot(All251_harmony0.6_Sene@meta.data,aes(seurat_clusters,METASENESCENCE1))+
  stat_boxplot(geom = 'errorbar',width=0.2,aes(color=seurat_clusters))+ # 添加箱子的bar为最大、小值
  geom_boxplot(aes(color=seurat_clusters))+
  geom_jitter(aes(color=seurat_clusters),width=0.2,size=0.7)+  #加上抖点
  scale_color_manual(values = named_colors_1)+
  theme_classic()
plot(p6)
ggsave(p6,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/METASENESCENCE.png",width=8,height=3)
ggsave(p6,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/METASENESCENCE.pdf",width=9,height=4.4)

All251_harmony0.6_Sene<- AddModuleScore(All251_harmony0.6,features= FRIDMAN_SENESCENCE_DN,name ="FRIDMAN_SENESCENCE_DN")
p7 <- ggplot(All251_harmony0.6_Sene@meta.data,aes(seurat_clusters,FRIDMAN_SENESCENCE_DN1))+
  stat_boxplot(geom = 'errorbar',width=0.2,aes(color=seurat_clusters))+ # 添加箱子的bar为最大、小值
  geom_boxplot(aes(color=seurat_clusters))+
  geom_jitter(aes(color=seurat_clusters),width=0.2,size=0.7)+  #加上抖点
  scale_color_manual(values = named_colors_1)+
  theme_classic()
plot(p7)
ggsave(p7,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/FRIDMAN_SENESCENCE_DN.png",width=8,height=3)
ggsave(p7,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/FRIDMAN_SENESCENCE_DN.pdf",width=9,height=4.4)











#######   time           ##############################

group_colors <- c(
  "WT" = "#3C5488",
  "CIN"      = "#E64B35",
  "Treat"    = "#00A087",
  "Relapse"  = "#F39B7F"
)




All251_harmony0.6_Sene<- AddModuleScore(All251_harmony0.6,features=REACTOME_CELLULAR_SENESCENCE,name ="REACTOME_CELLULAR_SENESCENCE")
data <- as.data.frame(All251_harmony0.6_Sene@meta.data)
p1 <- ggplot(All251_harmony0.6_Sene@meta.data,aes(time,REACTOME_CELLULAR_SENESCENCE1))+
  stat_boxplot(geom = 'errorbar',width=0.2,aes(color=time))+ # 添加箱子的bar为最大、小值
  geom_boxplot(aes(color=time))+
  #stat_compare_means(comparisons=my7_comparisons,method = "wilcox.test")+##添加统计比较
  geom_jitter(aes(color=time),width=0.2,size=0.7)+  #加上抖点
  scale_color_manual(values = group_colors)+
  theme_classic()
plot(p1)
ggsave(p1,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/time_REACTOME_CELLULAR_SENESCENCE.png",width=8,height=3)
ggsave(p1,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/time_REACTOME_CELLULAR_SENESCENCE.pdf",width=9,height=4.4)

All251_harmony0.6_Sene<- AddModuleScore(All251_harmony0.6,features=SAUL_SEN_MAYO,name ="SAUL_SEN_MAYO")
p2 <- ggplot(All251_harmony0.6_Sene@meta.data,aes(time,SAUL_SEN_MAYO1))+
  stat_boxplot(geom = 'errorbar',width=0.2,aes(color=time))+ # 添加箱子的bar为最大、小值
  geom_boxplot(aes(color=time))+
  #stat_compare_means(comparisons=my7_comparisons,method = "wilcox.test")+
  geom_jitter(aes(color=time),width=0.2,size=0.7)+  #加上抖点
  scale_color_manual(values = group_colors)+
  theme_classic()
plot(p2)
ggsave(p2,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/time_SAUL_SEN_MAYO.png",width=8,height=3)
ggsave(p2,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/time_SAUL_SEN_MAYO.pdf",width=9,height=4.4)

All251_harmony0.6_Sene<- AddModuleScore(All251_harmony0.6,features= FRIDMAN_SENESCENCE_UP,name ="FRIDMAN_SENESCENCE_UP")
p3 <- ggplot(All251_harmony0.6_Sene@meta.data,aes(time,FRIDMAN_SENESCENCE_UP1))+
  stat_boxplot(geom = 'errorbar',width=0.2,aes(color=time))+ # 添加箱子的bar为最大、小值
  geom_boxplot(aes(color=time))+
  geom_jitter(aes(color=time),width=0.2,size=0.7)+  #加上抖点
  scale_color_manual(values = group_colors)+
  theme_classic()
plot(p3)
ggsave(p3,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/time_FRIDMAN_SENESCENCE_UP.png",width=8,height=3)
ggsave(p3,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/time_FRIDMAN_SENESCENCE_UP.pdf",width=9,height=4.4)

All251_harmony0.6_Sene<- AddModuleScore(All251_harmony0.6,features= REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE,
                                        name ="REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE")
p4 <- ggplot(All251_harmony0.6_Sene@meta.data,aes(time,REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE1))+
  stat_boxplot(geom = 'errorbar',width=0.2,aes(color=time))+ # 添加箱子的bar为最大、小值
  geom_boxplot(aes(color=time))+
  geom_jitter(aes(color=time),width=0.2,size=0.7)+  #加上抖点
  scale_color_manual(values = group_colors)+
  theme_classic()
plot(p4)
ggsave(p4,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/time_REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE.png",width=8,height=3)
ggsave(p4,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/time_REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE.pdf",width=9,height=4.4)

All251_harmony0.6_Sene<- AddModuleScore(All251_harmony0.6,features= REACTOME_ONCOGENE_INDUCED_SENESCENCE,name ="REACTOME_ONCOGENE_INDUCED_SENESCENCE")
p5 <- ggplot(All251_harmony0.6_Sene@meta.data,aes(time,REACTOME_ONCOGENE_INDUCED_SENESCENCE1))+
  stat_boxplot(geom = 'errorbar',width=0.2,aes(color=time))+ # 添加箱子的bar为最大、小值
  geom_boxplot(aes(color=time))+
  geom_jitter(aes(color=time),width=0.2,size=0.7)+  #加上抖点
  scale_color_manual(values = group_colors)+
  theme_classic()
plot(p5)
ggsave(p5,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/time_REACTOME_ONCOGENE_INDUCED_SENESCENCE.png",width=8,height=3)
ggsave(p5,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/time_REACTOME_ONCOGENE_INDUCED_SENESCENCE.pdf",width=9,height=4.4)

All251_harmony0.6_Sene<- AddModuleScore(All251_harmony0.6,features= METASENESCENCE,name ="METASENESCENCE")
p6 <- ggplot(All251_harmony0.6_Sene@meta.data,aes(time,METASENESCENCE1))+
  stat_boxplot(geom = 'errorbar',width=0.2,aes(color=time))+ # 添加箱子的bar为最大、小值
  geom_boxplot(aes(color=time))+
  geom_jitter(aes(color=time),width=0.2,size=0.7)+  #加上抖点
  scale_color_manual(values = group_colors)+
  theme_classic()
plot(p6)
ggsave(p6,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/time_METASENESCENCE.png",width=8,height=3)
ggsave(p6,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/time_METASENESCENCE.pdf",width=9,height=4.4)

All251_harmony0.6_Sene<- AddModuleScore(All251_harmony0.6,features= FRIDMAN_SENESCENCE_DN,name ="FRIDMAN_SENESCENCE_DN")
p7 <- ggplot(All251_harmony0.6_Sene@meta.data,aes(time,FRIDMAN_SENESCENCE_DN1))+
  stat_boxplot(geom = 'errorbar',width=0.2,aes(color=time))+ # 添加箱子的bar为最大、小值
  geom_boxplot(aes(color=time))+
  geom_jitter(aes(color=time),width=0.2,size=0.7)+  #加上抖点
  scale_color_manual(values = group_colors)+
  theme_classic()
plot(p7)
ggsave(p7,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/time_FRIDMAN_SENESCENCE_DN.png",width=8,height=3)
ggsave(p7,file="~/smzy_cell_scRNA/outputs/res0.6/AddModuleScore_boxplot/time_FRIDMAN_SENESCENCE_DN.pdf",width=9,height=4.4)