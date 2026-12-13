


# 一  #########################
  # 整合文件


dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/tables", showWarnings = FALSE, recursive = TRUE)

library(readxl)
library(dplyr)
library(purrr)
library(stringr)
library(tibble)
            #定义文件路径：
count_files <- list.files(
  path = "data/Read_count",
  pattern = "\\.Genes\\.Count\\.xlsx$",
  full.names = TRUE
)

length(count_files)
count_files
          #定义注释列名：
anno_cols <- c(
  "ensembl_gene_id", "gene_name", "chromosome_name", "start_position",
  "end_position", "strand", "gene_length", "gene_biotype",
  "description", "tf_family"
)


        #  函数，提取每个文件中的样本列：
get_sample_cols <- function(file, anno_cols) {
  dat <- read_xlsx(file, n_max = 5)
  cols <- colnames(dat)
  sample_cols <- setdiff(cols, anno_cols)
  
  tibble(
    file = basename(file),
    sample = sample_cols
  )
}

sample_map <- map_dfr(count_files, get_sample_cols, anno_cols = anno_cols)

sample_map

length(unique(sample_map$sample))
sort(unique(sample_map$sample))

sample_dup_stat <- sample_map %>%
  count(sample, sort = TRUE)

sample_dup_stat

write.csv(sample_map, "outputs/tables/sample_file_map.csv", row.names = FALSE)
write.csv(sample_dup_stat, "outputs/tables/sample_dup_stat.csv", row.names = FALSE)

## 二 ##########################
   # 2 写一个“读取并提取 count + 注释”的函数

read_count_file <- function(file, anno_cols) {
  dat <- read_xlsx(file)
  dat <- as.data.frame(dat)
  
  # 找样本列
  sample_cols <- setdiff(colnames(dat), anno_cols)
  
  # count部分
  count_part <- dat[, c("ensembl_gene_id", sample_cols), drop = FALSE]
  
  # 注释部分
  anno_part <- dat[, intersect(anno_cols, colnames(dat)), drop = FALSE]
  
  list(
    count = count_part,
    anno = anno_part,
    samples = sample_cols,
    file = basename(file)
  )
}
         #  建立一个统一注释表
all_list <- map(count_files, read_count_file, anno_cols = anno_cols)

# 用第一个文件做基础注释
gene_anno <- all_list[[1]]$anno %>%
  distinct(ensembl_gene_id, .keep_all = TRUE)

head(gene_anno)
dim(gene_anno)
write.csv(gene_anno, "data/processed/gene_annotation.csv", row.names = FALSE)

gene_anno_simple <- gene_anno %>%
  dplyr::select(ensembl_gene_id, gene_name) %>%
  distinct(ensembl_gene_id, .keep_all = TRUE)

write.csv(
  gene_anno_simple,
  "data/processed/gene_annotation_simple.csv",
  row.names = FALSE
)


#   三   #############################   
       #      整合所有文件中的 count 列

merged_counts <- gene_anno %>%
  select(ensembl_gene_id)

conflict_log <- list()
added_samples <- c()

for (obj in all_list) {
  dat <- obj$count
  
  # 确保唯一
  dat <- dat %>% distinct(ensembl_gene_id, .keep_all = TRUE)
  
  current_samples <- setdiff(colnames(dat), "ensembl_gene_id")
  
  for (s in current_samples) {
    if (!(s %in% colnames(merged_counts))) {
      # 新样本，直接并入
      merged_counts <- merged_counts %>%
        left_join(dat[, c("ensembl_gene_id", s), drop = FALSE], by = "ensembl_gene_id")
      
      added_samples <- c(added_samples, s)
      
    } else {
      # 已存在同名样本，需要检查是否一致
      old_vec <- merged_counts[[s]]
      new_vec <- dat[[s]][match(merged_counts$ensembl_gene_id, dat$ensembl_gene_id)]
      
      same_flag <- isTRUE(all.equal(old_vec, new_vec, check.attributes = FALSE))
      
      if (!same_flag) {
        conflict_log[[length(conflict_log) + 1]] <- data.frame(
          sample = s,
          file = obj$file,
          conflict = TRUE
        )
      }
    }
  }
}

dim(merged_counts)
head(merged_counts[, 1:min(6, ncol(merged_counts))])
length(added_samples)

if (length(conflict_log) > 0) {
  conflict_df <- bind_rows(conflict_log)
} else {
  conflict_df <- data.frame(sample = character(), file = character(), conflict = logical())
}

conflict_df
write.csv(conflict_df, "outputs/tables/sample_conflict_log.csv", row.names = FALSE)

#  四    ######################################### 
    #  把注释表和 count matrix 合并成最终文件

count_matrix <- merged_counts
rownames(count_matrix) <- count_matrix$ensembl_gene_id
count_matrix <- count_matrix[, setdiff(colnames(count_matrix), "ensembl_gene_id"), drop = FALSE]

dim(count_matrix)
head(count_matrix[, 1:min(6, ncol(count_matrix))])

write.csv(
  data.frame(ensembl_gene_id = rownames(count_matrix), count_matrix, check.names = FALSE),
  "data/processed/all_samples_count_matrix.csv",
  row.names = FALSE
)

final_count_anno <- gene_anno %>%
  left_join(merged_counts, by = "ensembl_gene_id")

write.csv(
  final_count_anno,
  "data/processed/all_samples_count_with_annotation.csv",
  row.names = FALSE
)

# 五   #########################
       #区分 251 和 87 两个细胞系

sample_names <- colnames(count_matrix)
sample_names

samples_251 <- sample_names[str_detect(sample_names, "251")]
samples_87  <- sample_names[str_detect(sample_names, "87")]

length(samples_251)
length(samples_87)

samples_251
samples_87

count_251 <- count_matrix[, samples_251, drop = FALSE]
count_87  <- count_matrix[, samples_87, drop = FALSE]

write.csv(
  data.frame(ensembl_gene_id = rownames(count_251), count_251, check.names = FALSE),
  "data/processed/count_matrix_251.csv",
  row.names = FALSE
)

write.csv(
  data.frame(ensembl_gene_id = rownames(count_87), count_87, check.names = FALSE),
  "data/processed/count_matrix_87.csv",
  row.names = FALSE
)

#################################################
#   建立样本信息表 metadata

library(dplyr)
library(stringr)
library(purrr)
library(tibble)

parse_sample_info <- function(x) {
  
  # 1. 细胞系
  cell_line <- case_when(
    str_detect(x, "251") ~ "251",
    str_detect(x, "87")  ~ "87",
    TRUE ~ NA_character_
  )
  
  # 2. 样本分类：只按你关心的4类来定义
  sample_type <- case_when(
    str_detect(x, "^U") & str_detect(x, "Az") ~ "CIN",
    str_detect(x, "^U") ~ "WT",
    
    str_detect(x, "^A") & str_detect(x, "Rmo") & !str_detect(x, "Az") ~ "Relapse",
    str_detect(x, "^A") & str_detect(x, "R") & !str_detect(x, "Rmo") ~ "Treat",
    
    TRUE ~ "Other"
  )
  
  # 3. 重复编号
  replicate <- case_when(
    str_detect(x, "_\\d+$") ~ str_extract(x, "(?<=_)\\d+$"),
    str_detect(x, "Az\\d+$") ~ str_extract(x, "(?<=Az)\\d+$"),
    TRUE ~ NA_character_
  )
  
  tibble(
    sample = x,
    cell_line = cell_line,
    sample_type = sample_type,
    replicate = replicate
  )
}

metadata <- map_dfr(colnames(count_matrix), parse_sample_info)

metadata
write.csv(metadata, "data/processed/sample_metadata_all.csv", row.names = FALSE)

keep_groups <- c("WT", "CIN", "Treat", "Relapse")

metadata_sub <- metadata %>%
  filter(sample_type %in% keep_groups)

metadata_sub

metadata_sub$sample_type <- factor(
  metadata_sub$sample_type,
  levels = c("WT", "CIN", "Treat", "Relapse")
)
table(metadata_sub$cell_line, metadata_sub$sample_type)

write.csv(metadata_sub, "data/processed/sample_metadata_4groups.csv", row.names = FALSE)

#################
# 同步筛选 count matrix

count_matrix_sub <- count_matrix[, metadata_sub$sample, drop = FALSE]

dim(count_matrix_sub)
colnames(count_matrix_sub)
write.csv(
  data.frame(ensembl_gene_id = rownames(count_matrix_sub), count_matrix_sub, check.names = FALSE),
  "data/processed/count_matrix_4groups.csv",
  row.names = FALSE
)

metadata_251 <- metadata_sub %>% filter(cell_line == "251")
metadata_87  <- metadata_sub %>% filter(cell_line == "87")

metadata_251$sample_type <- factor(
  metadata_251$sample_type,
  levels = c("WT", "CIN", "Treat", "Relapse")
)
metadata_87$sample_type <- factor(
  metadata_87$sample_type,
  levels = c("WT", "CIN", "Treat", "Relapse")
)


count_251_sub <- count_matrix[, metadata_251$sample, drop = FALSE]
count_87_sub  <- count_matrix[, metadata_87$sample, drop = FALSE]

write.csv(
  data.frame(ensembl_gene_id = rownames(count_251_sub), count_251_sub, check.names = FALSE),
  "data/processed/count_matrix_251_4groups.csv",
  row.names = FALSE
)

write.csv(
  data.frame(ensembl_gene_id = rownames(count_87_sub), count_87_sub, check.names = FALSE),
  "data/processed/count_matrix_87_4groups.csv",
  row.names = FALSE
)

write.csv(metadata_251, "data/processed/sample_metadata_251_4groups.csv", row.names = FALSE)
write.csv(metadata_87, "data/processed/sample_metadata_87_4groups.csv", row.names = FALSE)




























































