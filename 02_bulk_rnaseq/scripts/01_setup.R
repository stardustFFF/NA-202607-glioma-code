getwd()
# 项目根目录
proj_dir <- "R:/BulkSeq"
sub_dirs <- c(
  "data/raw",
  "data/processed",
  "scripts/functions",
  "outputs/tables",
  "outputs/figures",
  "outputs/logs",
  "resource/annotation",
  "resource/pathway",
  "resource/motif"
)

for (d in sub_dirs) {
  dir.create(file.path(proj_dir, d), showWarnings = FALSE, recursive = TRUE)
}

list.dirs(proj_dir, recursive = TRUE)


