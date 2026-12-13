# 02_score_calculation.R - CIN70和SenMayo评分计算

library(tidyverse)
library(GSVA)
library(pheatmap)
library(ggpubr)
library(patchwork)



cat("=== 步骤2: CIN70+SenMayo评分计算 ===\n")

# 加载数据
expr_data <- readRDS("data/processed/expression_matrix.rds")
clinical_data <- readRDS("data/processed/clinical_data.rds")
gene_sets <- readRDS("data/processed/gene_sets.rds")

# ============================================================================
# 2.1 使用GSVA计算单样本评分
# ============================================================================

cat("\n计算GSVA评分...\n")

# 准备基因集列表
gsva_gene_sets <- list(
  CS_Score=unique(c(gene_sets$CIN70,gene_sets$SenMayo))
)

# 检查基因集在表达矩阵中的覆盖率
for (gs_name in names(gsva_gene_sets)) {
  genes_in_data <- sum(gsva_gene_sets[[gs_name]] %in% rownames(expr_data))
  cat("  ", gs_name, ":", genes_in_data, "/", 
      length(gsva_gene_sets[[gs_name]]), "基因在数据中\n")
}

# 计算GSVA评分
gsva_param <- ssgseaParam(
  exprData = as.matrix(expr_data),
  geneSets = gsva_gene_sets,
  normalize = TRUE
)
gsva_scores <- gsva(gsva_param, verbose = TRUE)



# 转置为样本×评分格式
score_matrix <- t(gsva_scores)
colnames(score_matrix) <- "CS_Score"

# Z-score标准化
score_matrix_scaled <- scale(score_matrix)

cat("\n评分计算完成\n")
cat("  CINSEN评分范围:", round(range(score_matrix[, "CS_Score"]), 3), "\n")
# ============================================================================
# 2.2 将评分添加到临床数据
# ============================================================================

clinical_with_scores <- clinical_data %>%
  mutate(
    CS_Score = score_matrix[sample_id, "CS_Score"],
    CS_Score_scaled = score_matrix_scaled[sample_id, "CS_Score"],
    # 基于中位数分组
    CS_group = ifelse(CS_Score > median(CS_Score), "High", "Low")
  )


# ==2.5 可视化==============================================================

cat("\n生成可视化图表...\n")

pdf("figures/02CS_score_distribution.pdf", width = 14, height = 10)

# 布局
layout(matrix(c(1,2,3), nrow = 1, byrow = TRUE))

# 1. 评分分布直方图
hist(clinical_with_scores$CS_Score, breaks = 30,
     main = "CS Score Distribution", xlab = "CS Score",
     col = "lightblue", border = "white")
abline(v = median(clinical_with_scores$CS_Score), col = "red", lwd = 2, lty = 2)

# 2. 按Grade分组的箱线图
boxplot(CS_Score ~ grade, data = clinical_with_scores,
        col = c("#E69F00", "#56B4E9", "#009E73"),
        main = "CS Score by WHO Grade",
        ylab = "CS Score", xlab = "WHO Grade")

# 3. 按IDH状态分组的箱线图
boxplot(CS_Score ~ IDH_status, data = clinical_with_scores,
        col = c("#F0E442", "#0072B2"),
        main = "CS Score", xlab = "IDH Status")

dev.off()

# 使用ggplot2创建更精美的图
# 先过滤掉NA
plot_data <- clinical_with_scores[!is.na(clinical_with_scores$grade), ]

p1 <- ggplot(plot_data, aes(x = grade, y = CS_Score, fill = grade)) +
  geom_boxplot(alpha = 0.7) +
  geom_jitter(width = 0.2, alpha = 0.3, size = 0.5) +
  stat_compare_means(method = "wilcox.test", 
                     comparisons = list(c("G2", "G3"),
                                        c("G2","G4"),
                                        c("G3","G4")),
                     label = "p.format") +
  scale_fill_brewer(palette = "Set2") +
  theme_classic() +
  labs(title = "CS Score by WHO Grade",
       x = "WHO Grade", y = "CS Score") +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold"))

# 先过滤掉NA
plot_data <- clinical_with_scores[!is.na(clinical_with_scores$IDH_status), ]

p2 <- ggplot(plot_data, aes(x = IDH_status, y = CS_Score, fill = IDH_status)) +
  geom_boxplot(alpha = 0.7) +
  geom_jitter(width = 0.2, alpha = 0.3, size = 0.5) +
  stat_compare_means(method = "wilcox.test", 
                     comparisons = list(c("Mutant", "WT")),
                     label = "p.format") +
  scale_fill_manual(values = c("#F0E442", "#0072B2")) +
  theme_classic() +
  labs(title = "CS Score by IDH Status",
       x = "IDH Status", y = "CS Score") +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold"))
# 先过滤掉NA
plot_data <- clinical_with_scores[!is.na(clinical_with_scores$IDH_codel_subtype), ]

p3 <- ggplot(plot_data, aes(x = IDH_codel_subtype, y = CS_Score, fill = IDH_codel_subtype)) +
  geom_boxplot(alpha = 0.7) +
  geom_jitter(width = 0.2, alpha = 0.3, size = 0.5) +
  stat_compare_means(method = "wilcox.test", 
                     comparisons = list(c("IDHmut-non-codel","IDHmut-codel" ),
                                        c("IDHmut-codel","IDHwt"),
                                        c("IDHmut-non-codel","IDHwt")
                                        ),
                     label = "p.format") +
  scale_fill_manual(values = c("lightgreen", "#0072B2","pink")) +
  theme_classic() +
  labs(title = "CS Score by IDH_codel_subtype",
       x = "IDH_codel_subtype", y = "CS Score") +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold"))
# 组合图
# 方案2：分两页/两组
p1|p2|p3

ggsave("figures/02CS_score_clinical_association.pdf",
       plot = p1|p2|p3,
       width = 18, height = 10)





# 热图展示评分分布
score_heatmap_data <- clinical_with_scores %>%
  arrange(CS_Score) %>%
  dplyr::select(sample_id, CS_Score, grade, IDH_status,OS_status,
         IDH_codel_subtype,histology,                                              
         MGMT_status,TERT_status) %>%
  column_to_rownames("sample_id")

annotation_col <- score_heatmap_data %>%
  dplyr::select(grade, IDH_status, grade, IDH_status,OS_status,
         IDH_codel_subtype,histology,                                              
         MGMT_status,TERT_status)

score_matrix_for_heatmap <- score_heatmap_data %>%
  dplyr::select(CS_Score) %>%
  t()

pdf("figures/02CS_score_heatmap.pdf", width = 12, height = 6)
pheatmap(score_matrix_for_heatmap,
         annotation_col = annotation_col,
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         show_colnames = FALSE,
         color = colorRampPalette(c("blue", "white", "red"))(100),
         main = "CIN70 and SenMayo Scores across Samples")
dev.off()

# ============================================================================
# 2.6 保存结果
# ============================================================================

saveRDS(clinical_with_scores, "data/processed/clinical_with_CSscores.rds")
write.csv(clinical_with_scores, 
          "data/processed/clinical_with_CSscores.csv", 
          row.names = FALSE)

# 保存评分矩阵
write.csv(score_matrix, 
          "results/02_score_calculation/CS_score_matrix.csv")
write.csv(score_matrix_scaled,
          "results/02_score_calculation/CS_score_matrix_scaled.csv")

cat("\n=== 步骤2完成 ===\n")
cat("结果保存在: results/02_score_calculation/\n")

