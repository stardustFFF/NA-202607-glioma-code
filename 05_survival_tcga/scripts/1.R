library(readxl)
library(data.table)
library(tidyr)
library(dplyr)
library(tidyverse)


gene <- fread("resource/gene_tpm_matrix_all_samples.tsv")
recur <- fread("resource/tumor_pairs.tsv",header = T) %>% 
         dplyr::select(-c(1,2))

Tgene <- t(gene)
Tgene <- as.data.frame(Tgene)
colnames(Tgene) <- Tgene[1,]
Tgene <- Tgene[-1,]
test <- Tgene[1:100,1:100]


colnames(gene) <- gsub("[.]","_",colnames(gene)) ##处理一下，不然会报错
recur$tumor_barcode_a <- gsub("-","_",recur$tumor_barcode_a) 
recur$tumor_barcode_b <- gsub("-","_",recur$tumor_barcode_b) 
recur$tumor_pair_barcode <- gsub("-","_",recur$tumor_pair_barcode) 
recur$case_barcode <- gsub("-","_",recur$case_barcode) 

recurLong <- dplyr::filter(recur,recur$comparison_type == "longitudinal")
