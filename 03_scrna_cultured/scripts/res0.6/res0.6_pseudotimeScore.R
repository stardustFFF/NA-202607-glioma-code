library(openxlsx)
library(Seurat)
library(readr)
library(tibble)
library(dplyr)
library(tidyr)
library(ggpubr)
library(export)
library(monocle3)


if (!require("ggsignif")) install.packages("ggsignif")

named_colors_1 <- c("0" = "#a6cee3", "1" = "#1f78b4", "2" = "#b2df8a",
                    "3" = "#e31a1c", "4" = "#fb9a99", "5" ="#33a02c" ,
                    "6" = "#fdbf6f", "7" = "#ff7f00", "8" = "#cab2d6", "9" = "#6a3d9a")

sobj <- readRDS("resource/All251_harmony0.6.rds")
cds <- load_monocle_objects(directory_path = "resource/All251_CDS0.6")
geneset <- read.csv("resource/geneset/geneset.csv",header = T)
colnames(geneset)

REACTOME_CELLULAR_SENESCENCE <- as.data.frame(geneset[,1])                                                                     
SAUL_SEN_MAYO <-  as.data.frame(geneset[,2])                                                                                    
FRIDMAN_SENESCENCE_UP <-  as.data.frame(geneset[,3])                                                                            
REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE<- as.data.frame(geneset[,4])                                       
REACTOME_ONCOGENE_INDUCED_SENESCENCE <- as.data.frame(geneset[,5])                                                             
METASENESCENCE <- as.data.frame(geneset[,6])
FRIDMAN_SENESCENCE_DN <- as.data.frame(geneset[,7])

sobj<- AddModuleScore(sobj,features=REACTOME_CELLULAR_SENESCENCE,name ="REACTOME_CELLULAR_SENESCENCE")


sobj<- AddModuleScore(sobj,features=SAUL_SEN_MAYO,name ="SAUL_SEN_MAYO")

sobj<- AddModuleScore(sobj,features= FRIDMAN_SENESCENCE_UP,name ="FRIDMAN_SENESCENCE_UP")

sobj<- AddModuleScore(sobj,features= REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE,
                      name ="REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE")

sobj<- AddModuleScore(sobj,features= REACTOME_ONCOGENE_INDUCED_SENESCENCE,name ="REACTOME_ONCOGENE_INDUCED_SENESCENCE")

sobj<- AddModuleScore(sobj,features= METASENESCENCE,name ="METASENESCENCE")

sobj<- AddModuleScore(sobj,features= FRIDMAN_SENESCENCE_DN,name ="FRIDMAN_SENESCENCE_DN")

score_name <- "SAUL_SEN_MAYO1"
colData(cds)[[score_name]] <- sobj@meta.data[colnames(cds), score_name]
score_name <- "FRIDMAN_SENESCENCE_UP1"
colData(cds)[[score_name]] <- sobj@meta.data[colnames(cds), score_name]
score_name <- "REACTOME_CELLULAR_SENESCENCE1"
colData(cds)[[score_name]] <- sobj@meta.data[colnames(cds), score_name]
score_name <- "FRIDMAN_SENESCENCE_DN1"
colData(cds)[[score_name]] <- sobj@meta.data[colnames(cds), score_name]




library(ggplot2)

df <- data.frame(
  pseudotime = pseudotime(cds),
  score = colData(cds)$SAUL_SEN_MAYO1
)
df1 <- data.frame(
  pseudotime = pseudotime(cds),
  score = colData(cds)$FRIDMAN_SENESCENCE_UP1
)
ggplot(df, aes(x = pseudotime, y = score)) +
  geom_point(size = 0.4, alpha = 0.4) +
  geom_smooth(
    method = "loess",
    color = "#d73027",
    se = FALSE,
    linewidth = 1
  ) +
  theme_classic() +
  labs(
    x = "Pseudotime",
    y = "SAUL_SEN_MAYO score",
    title = "SAUL_SEN_MAYO along pseudotime"
  )


scores <- c("REACTOME_CELLULAR_SENESCENCE1", "SAUL_SEN_MAYO1", "FRIDMAN_SENESCENCE_UP1")

df <- data.frame(
  pseudotime = pseudotime(cds),
  colData(cds)[, scores]
)

library(tidyr)
df_long <- pivot_longer(
  df,
  cols = all_of(scores),
  names_to = "Module",
  values_to = "Score"
)

ggplot(df_long, aes(pseudotime, Score, color = Module)) +
  geom_smooth(se = FALSE) +
  theme_classic()





if (!requireNamespace("msigdbr", quietly = TRUE))
  install.packages("msigdbr")

library(msigdbr)
library(dplyr)

msig_h <- msigdbr(
  species = "Homo sapiens",
  category = "H"
)











