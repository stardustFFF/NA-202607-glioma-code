# Extract CellChat V3 ctcl per-group communication tables for downstream Python plotting.
setwd("D:/wisp-sci/ScMice/newAnno/stage04_cell_communication/outputs/cellchat")
library(CellChat)
outdir <- "cellchat_v3_ctcl_extract"
dir.create(outdir, showWarnings = FALSE)

cc <- readRDS("cellchat_result_v3_ctcl.rds")
write.csv(cc@net$count, file.path(outdir, "net_count_matrix.csv"))
write.csv(cc@net$weight, file.path(outdir, "net_weight_matrix.csv"))
write.csv(subsetCommunication(cc), file.path(outdir, "interactions_all.csv"), row.names = FALSE)
cat("Global done\n")

groups <- c("Wildtype", "CIN", "Treat", "Relapse")
for (g in groups) {
  f <- sprintf("cellchat_v3_%s_ctcl.rds", g)
  if (!file.exists(f)) next
  ccg <- readRDS(f)
  write.csv(ccg@net$count, file.path(outdir, sprintf("net_count_%s.csv", g)))
  write.csv(ccg@net$weight, file.path(outdir, sprintf("net_weight_%s.csv", g)))
  intg <- tryCatch(subsetCommunication(ccg), error = function(e) NULL)
  if (!is.null(intg)) write.csv(intg, file.path(outdir, sprintf("interactions_%s.csv", g)), row.names = FALSE)
  cat(sprintf("[OK] %s\n", g))
}
cat("ALL DONE\n")

