
suppressMessages(library(survival))
OUT <- "D:/wisp-sci/foxp2-ntrk2-glioma-senescence/02_Manuscript_Planning/figs_CIAS"
say <- function(...) cat(paste0(..., collapse=""), "\n")
full <- readRDS(file.path(OUT,"CIAS_scores_full.rds"))
cl <- readRDS("D:/bioinfo数据分析/Aging cell/GliomaCINSene/Glioma_CIN_Senescence_Analysis/data/processed/clinical_with_CSscores.rds")
say("score cache n=", nrow(full), " | clinical n=", nrow(cl))
idx <- match(full$sample, cl$sample_id)
say("matched to clinical: ", sum(!is.na(idx)), "/", nrow(full))
full$who2021 <- as.character(cl$IDH_codel_subtype[idx])
full$hist    <- as.character(cl$histology[idx])
full$grade   <- as.character(cl$grade[idx])
full$codel   <- as.character(cl$codeletion_1p19q[idx])
say(""); say("=== IDH_codel_subtype (WHO2021 三分型) ==="); print(table(full$who2021, useNA="ifany"))
say(""); say("=== histology ==="); print(table(full$hist, useNA="ifany"))
say(""); say("=== grade x subtype ==="); print(table(full$grade, full$who2021, useNA="ifany"))
say(""); say("=== 1p19q x subtype ==="); print(table(full$codel, full$who2021, useNA="ifany"))
say(""); say("=== SenMayo 可用性 by subtype (sen + os + st) ===")
ok <- !is.na(full$os) & full$os>0 & !is.na(full$st) & !is.na(full$sen)
print(table(full$who2021[ok], useNA="ifany"))
say(""); say("=== 其他字段可用性（用于校正/替代）===")
for (v in c("age","mgmt","grade")) {
  x <- cl[[v]][idx]; say(sprintf("  %-6s  non-NA=%4d  levels=%s", v, sum(!is.na(x)), paste(head(unique(x[!is.na(x)]),8), collapse="|"))) }
saveRDS(full, file.path(OUT,"_who2021_frame.rds"))
