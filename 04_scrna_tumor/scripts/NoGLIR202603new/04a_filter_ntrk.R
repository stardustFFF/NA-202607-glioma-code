CellChatDB <- CellChatDB.mouse
subset(CellChatDB$interaction, grepl("Ntrk|Ngf|Bdnf|Ntf3|Ntf4", ligand, ignore.case = TRUE) |
         grepl("Ntrk|Ngf|Bdnf|Ntf3|Ntf4", receptor, ignore.case = TRUE))


cellchat_celltype@netP$pathways
grep("Ntrk|Ngf|Bdnf|Ntf3|Ntf4", rownames(cellchat_celltype@LR$LRsig), value = TRUE, ignore.case = TRUE)

grep("Ntrk|Ngf|Bdnf|Ntf3|Ntf4", rownames(cellchat_celltype@LR$LRsig), value = TRUE, ignore.case = TRUE)


cellchat_celltype@LR$LRsig[
  grep("Ntrk|Ngf|Bdnf|Ntf3|Ntf4", rownames(cellchat_celltype@LR$LRsig), ignore.case = TRUE),
  c("interaction_name", "pathway_name", "ligand", "receptor", "annotation")
]
lr_use <- grep("Ntrk|Ngf|Bdnf|Ntf3|Ntf4", dimnames(cellchat_celltype@net$prob)[[3]], value = TRUE, ignore.case = TRUE)
lr_use
cellchat_celltype@net$prob[ , , lr_use, drop = FALSE]
cellchat_celltype@net$pval[ , , lr_use, drop = FALSE]


df.net <- subsetCommunication(cellchat_celltype)
head(df.net)

df_ntrk <- subset(
  df.net,
  grepl("Ntrk|Ngf|Bdnf|Ntf3|Ntf4", interaction_name, ignore.case = TRUE) |
    grepl("Ntrk|Ngf|Bdnf|Ntf3|Ntf4", ligand, ignore.case = TRUE) |
    grepl("Ntrk|Ngf|Bdnf|Ntf3|Ntf4", receptor, ignore.case = TRUE)
)

df_ntrk
unique(df_ntrk$pathway_name)
#   ntrk没有被富集到    #